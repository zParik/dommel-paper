#include "devices/damper_certificate.hpp"

#include "dommel/errors.hpp"

#include "devices/nyquist_damper.hpp"
#include "devices/nyquist_null.hpp"
#include "devices/passive_cover.hpp"
#include "util/arctangent.hpp"
#include "util/elementary.hpp"
#include "util/finite_checks.hpp"
#include "util/magnitude.hpp"
#include <Eigen/Core>
#include <Eigen/Eigenvalues>

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <format>
#include <limits>
#include <numbers>
#include <string>

namespace dommel::devices {

using cd = std::complex<double>;
using util::divide;
using util::magnitude;

namespace {

/// Whether a chain of the loop rests on a limit or band edge.
bool any_chain_on_edge(const PllLoop& p) {
  for (std::size_t u = 0; u < p.chains.size(); ++u) {
    if (((p.chains_in_loop >> u) & 1U) != 0 && !p.chains[u].rest_on_edge.empty()) {
      return true;
    }
  }
  return false;
}

/// Largest grid cell: pi / 64.
constexpr double kMaxGridCell = std::numbers::pi / 64.0;
/// Refinements one terminal's search may take before it is reported
/// unresolved (a bound on the loop, far above the few dozen a
/// resolved pole or zero costs).
constexpr std::size_t kMaxRefinements = 4096;

constexpr double kRho = 1.0 + DamperCertificate::kEpsilon;
/// A solve cache slot's key when it is free: the bits of -1.0 (a folded key
/// is never negative).
constexpr std::uint64_t kEmptyKey = std::bit_cast<std::uint64_t>(-1.0);
/// Slots of the off-grid solve cache (a power of two, at least twice the
/// solves one search can take).
constexpr std::size_t kCacheSlots = std::size_t{1} << 14U;
/// Slots of the open loop's point cache. A point a full table does not take
/// is solved again when it is read again, so the size bounds the memory and
/// the solves saved, not the result.
constexpr std::size_t kOpenCacheSlots = std::size_t{1} << 13U;

/// The delay w = z^-1 at z = rho e^{j theta}.
cd delay_at(double theta) {
  return {util::cosine(theta) / kRho, -util::sine(theta) / kRho};
}

/// theta reduced to (-pi, pi].
double reduced(double theta) {
  const double two_pi = 2.0 * std::numbers::pi;
  while (theta > std::numbers::pi) {
    theta -= two_pi;
  }
  while (theta <= -std::numbers::pi) {
    theta += two_pi;
  }
  return theta;
}

/// The PLL's closed-loop shapes at the rest frame's delay w_s.
struct PllShape {
  cd g;         // G = A / (1 + v_t0 A): the frame angle phi per Im(s_v^dq) / v_pk
  cd g_dw;      // C / (1 + v_t0 A): the frequency deviation dw per Im(s_v^dq) / v_pk
  cd lead;      // A' / A: the sample's angle psi per phi
  cd kappa;     // kappa = 1 + j tan(phi_b / 2)
  cd one_back;  // 1 + e^{-j phi_b} w: the mean's two samples; K = kappa one_back / 2
};

PllShape pll_shape(const PllLoop& p, cd w_s) {
  // A = num / den with num = w w_b h (3 - w) (Kp (1 - w) + (h/2) Ki (1 + w))
  // and den = 2 (1 - w)^2; G = A / (1 + v_t0 A) = num / (den + v_t0 num),
  // finite at w = 1 where the PLL's two integrators put A's double pole.
  const cd one_minus = 1.0 - w_s;
  const cd c_num = (p.kp * one_minus) + (0.5 * p.h_s * p.ki * (1.0 + w_s));
  const cd num = w_s * p.wb_rad_s * p.h_s * (3.0 - w_s) * c_num;
  const cd den = 2.0 * one_minus * one_minus;
  const cd closed = den + (p.vt0_pu * num);
  const cd g = divide(num, closed);
  // C = c_num / (1 - w), so C / (1 + v_t0 A) = 2 (1 - w) c_num / closed,
  // zero at w = 1 (a static frame offset moves no frequency).
  const cd g_dw = divide(2.0 * one_minus * c_num, closed);
  const double phi_b = p.wb_rad_s * p.h_s;
  const cd kappa{1.0, util::sine(0.5 * phi_b) / util::cosine(0.5 * phi_b)};
  const cd back{util::cosine(phi_b), -util::sine(phi_b)};
  // The sample's frame leads by mu = kFrameLead of a step at the mean of the
  // last two frequencies, psi = phi + mu w_b h w (1 + w) dw / 2, so psi =
  // (A' / A) phi with A' / A = 1 + mu (1 - w^2) / (3 - w);
  // |3 - w| >= 2 on the disc.
  const cd lead = 1.0 + divide(kFrameLead * (1.0 - (w_s * w_s)), 3.0 - w_s);
  return {.g = g, .g_dw = g_dw, .lead = lead, .kappa = kappa, .one_back = 1.0 + (back * w_s)};
}

/// L(w) = ((1 + l) - l w) w, the compensation's one-solve delay and
/// the envelope's lead l = kEnvelopeLead.
cd comp_delay(cd w_s) {
  return ((1.0 + kEnvelopeLead) - (kEnvelopeLead * w_s)) * w_s;
}

/// The PLL path P_dq from the shape `s` at w_s;
/// the shape depends on the loop's PLL constants only, not on its rest
/// command.
cd admittance_of(const PllLoop& p, const PllShape& s) {
  return p.ipk_a * p.e0_pu * s.kappa * s.one_back * s.lead * s.g / (4.0 * p.vpk_v);
}

/// H_dq = (i_pk / v_pk) K L Y_c.
cd comp_direct_of(const PllLoop& p, const PllShape& s, cd w_s) {
  return p.ipk_a * s.kappa * s.one_back * comp_delay(w_s) * p.comp_pu / (2.0 * p.vpk_v);
}

/// P_c = (i_pk / v_pk) K Y_c v_t0 ((A'/A - L) G - j L G_dw) / 2.
cd comp_pll_of(const PllLoop& p, const PllShape& s, cd w_s) {
  const cd l = comp_delay(w_s);
  const cd path = ((s.lead - l) * s.g) - (cd{0.0, 1.0} * l * s.g_dw);
  return p.ipk_a * s.kappa * s.one_back * p.comp_pu * p.vt0_pu * path / (4.0 * p.vpk_v);
}

/// A signal's coefficients on (a, b, e, f), the transforms of
/// s_v^dq / v_pk, of its conjugate sequence, of the command's change E and of
/// its conjugate sequence.
using Coef = std::array<cd, 4>;

Coef scaled(cd k, const Coef& x) {
  return {k * x[0], k * x[1], k * x[2], k * x[3]};
}

Coef sum(const Coef& x, const Coef& y) {
  return {x[0] + y[0], x[1] + y[1], x[2] + y[2], x[3] + y[3]};
}

/// X = (I - A w)^-1 B by Gaussian elimination with partial
/// pivoting in `work` (n x n, then n x kChainInputs), and T = A_E w X +
/// B_E (2 w - w^2), the command's change per input [2 x kChainInputs].
std::array<std::array<cd, kChainInputs>, 2> chain_transfer(const ChainLoop& c, cd w,
                                                           std::span<cd> work) {
  const std::size_t n = c.n;
  const std::span<cd> m = work.first(n * n);
  const std::span<cd> x = work.subspan(n * n, n * kChainInputs);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < n; ++j) {
      m[(i * n) + j] = (i == j ? cd{1.0, 0.0} : cd{}) - (c.a[(i * n) + j] * w);
    }
    for (std::size_t k = 0; k < kChainInputs; ++k) {
      x[(i * kChainInputs) + k] = c.b[(i * kChainInputs) + k];
    }
  }
  for (std::size_t k = 0; k < n; ++k) {
    std::size_t piv = k;
    for (std::size_t i = k + 1; i < n; ++i) {
      piv = magnitude(m[(i * n) + k]) > magnitude(m[(piv * n) + k]) ? i : piv;
    }
    if (!(magnitude(m[(piv * n) + k]) > 0.0)) {
      throw Error("damper certificate: the linearised chain's I - A w is singular on the contour");
    }
    if (piv != k) {
      std::swap_ranges(m.begin() + static_cast<std::ptrdiff_t>(k * n),
                       m.begin() + static_cast<std::ptrdiff_t>((k + 1) * n),
                       m.begin() + static_cast<std::ptrdiff_t>(piv * n));
      std::swap_ranges(x.begin() + static_cast<std::ptrdiff_t>(k * kChainInputs),
                       x.begin() + static_cast<std::ptrdiff_t>((k + 1) * kChainInputs),
                       x.begin() + static_cast<std::ptrdiff_t>(piv * kChainInputs));
    }
    for (std::size_t i = k + 1; i < n; ++i) {
      const cd f = divide(m[(i * n) + k], m[(k * n) + k]);
      for (std::size_t j = k + 1; j < n; ++j) {
        m[(i * n) + j] -= f * m[(k * n) + j];
      }
      for (std::size_t q = 0; q < kChainInputs; ++q) {
        x[(i * kChainInputs) + q] -= f * x[(k * kChainInputs) + q];
      }
    }
  }
  for (std::size_t k = n; k-- > 0;) {
    for (std::size_t q = 0; q < kChainInputs; ++q) {
      cd v = x[(k * kChainInputs) + q];
      for (std::size_t j = k + 1; j < n; ++j) {
        v -= m[(k * n) + j] * x[(j * kChainInputs) + q];
      }
      x[(k * kChainInputs) + q] = divide(v, m[(k * n) + k]);
    }
  }
  const cd extrapolated = (2.0 * w) - (w * w);
  std::array<std::array<cd, kChainInputs>, 2> t{};
  for (std::size_t r = 0; r < 2; ++r) {
    for (std::size_t q = 0; q < kChainInputs; ++q) {
      cd v = c.b_e[(r * kChainInputs) + q] * extrapolated;
      for (std::size_t j = 0; j < n; ++j) {
        v += c.a_e[(r * n) + j] * w * x[(j * kChainInputs) + q];
      }
      t.at(r).at(q) = v;
    }
  }
  return t;
}

/// Each chain input's coefficients on (a, b, e, f), in the
/// order of kChainInputs, at the rest frame's delay w_s.
std::array<Coef, kChainInputs> chain_inputs_of(const ChainLoop& c, const PllShape& s, double phi_b,
                                               cd w_s) {
  const cd j{0.0, 1.0};
  const Coef sigma{-0.5 * j, 0.5 * j, cd{}, cd{}};  // Im(s_v^dq) / v_pk
  const Coef phi = scaled(s.g, sigma);
  const Coef psi = scaled(s.lead * s.g, sigma);
  const Coef dv = sum({1.0, 0.0, 0.0, 0.0}, scaled(-j * c.vt0_pu, phi));
  const Coef dv_bar = sum({0.0, 1.0, 0.0, 0.0}, scaled(j * c.vt0_pu, phi));
  // The injection's mean of two samples, K = kappa (1 + e^{-j phi_b} w) / 2,
  // and its conjugate sequence's conj K(conj w).
  const cd k = 0.5 * s.kappa * s.one_back;
  const cd k_bar = 0.5 * std::conj(s.kappa) * (1.0 + (util::polar(1.0, phi_b) * w_s));
  const Coef du = scaled(k, sum(scaled(j * c.e0_inj, psi), {0.0, 0.0, 1.0, 0.0}));
  const Coef du_bar =
      scaled(k_bar, sum(scaled(-j * std::conj(c.e0_inj), psi), {0.0, 0.0, 0.0, 1.0}));
  // The measured command is the injection in the measurement's frame.
  const Coef di = sum(du, scaled(-j * c.e0_inj, phi));
  const Coef di_bar = sum(du_bar, scaled(j * std::conj(c.e0_inj), phi));
  // S = P + j Q = v conj(i), at rest v_t0 conj(E_0).
  const Coef ds = sum(scaled(std::conj(c.e0_cmd), dv), scaled(c.vt0_pu, di_bar));
  const Coef ds_bar = sum(scaled(c.e0_cmd, dv_bar), scaled(c.vt0_pu, di));
  const Coef re_v = scaled(0.5, sum(dv, dv_bar));
  return {re_v,
          re_v,
          scaled(-0.5 * j, sum(dv, scaled(-1.0, dv_bar))),
          scaled(0.5, sum(ds, ds_bar)),
          scaled(-0.5 * j, sum(ds, scaled(-1.0, ds_bar))),
          scaled(s.g_dw, sigma),
          scaled(0.5, sum(di, di_bar)),
          scaled(-0.5 * j, sum(di, scaled(-1.0, di_bar)))};
}

/// One unit's alpha and beta.
ChainTerms unit_chain_terms(const ChainLoop& c, const PllShape& s, double phi_b, cd w_s,
                            std::span<cd> work) {
  const cd j{0.0, 1.0};
  const auto t = chain_transfer(c, w_s, work);
  const std::array<Coef, kChainInputs> in = chain_inputs_of(c, s, phi_b, w_s);
  // R = Q T IN with E = Ip - j Iq and its conjugate sequence Ip + j Iq.
  std::array<Coef, 2> r{};
  for (std::size_t q = 0; q < kChainInputs; ++q) {
    r[0] = sum(r[0], scaled(t[0].at(q) - (j * t[1].at(q)), in.at(q)));
    r[1] = sum(r[1], scaled(t[0].at(q) + (j * t[1].at(q)), in.at(q)));
  }
  // [e; f] = R [a; b; e; f]: K = (I - R_ef)^-1 R_ab, first row.
  const cd m00 = 1.0 - r[0][2];
  const cd m01 = -r[0][3];
  const cd m10 = -r[1][2];
  const cd m11 = 1.0 - r[1][3];
  const cd det = (m00 * m11) - (m01 * m10);
  const cd k0 = divide((m11 * r[0][0]) - (m01 * r[1][0]), det);
  const cd k1 = divide((m11 * r[0][1]) - (m01 * r[1][1]), det);
  const cd scale = 0.5 * s.kappa * s.one_back * c.ipk_a / c.vpk_v;
  return {.alpha = scale * k0, .beta = scale * k1};
}

/// D = (Y_a - P_a - alpha_a)(Y_b - P_b - alpha_b) - (P_a - beta_a)
/// (P_b - beta_b), the determinant of the characteristic function's 2 x 2
/// with the injection's change alpha s + beta conj s in each row (the
/// PLL's alpha = P, beta = -P).
/// mu = |D| / (|Y_a| |Y_b - A_b| + |Y_b| |Y_a - A_a| + |B_a| |B_b|), A and B
/// the rows' totals: a relative change delta of Y_a and Y_b moves D by at
/// most delta times the first two terms, so 2 delta / mu bounds the unbalance
/// the compensation's loop needs.
struct LoopEval {
  cd d;
  double mu;
};
LoopEval loop_det_parts(cd ya, cd yb, cd pa, cd pb, const ChainTerms& ca, const ChainTerms& cb) {
  const cd aa = pa + ca.alpha;
  const cd ab = pb + cb.alpha;
  const cd ba = ca.beta - pa;
  const cd bb = cb.beta - pb;
  const cd d = ((ya - aa) * (yb - ab)) - (ba * bb);
  const double scale = (magnitude(ya) * magnitude(yb - ab)) + (magnitude(yb) * magnitude(ya - aa)) +
                       (magnitude(ba) * magnitude(bb));
  return {.d = d, .mu = scale > 0.0 ? magnitude(d) / scale : 0.0};
}

/// u in grid units reduced to theta in (-pi, pi], then folded onto |u|
/// (Y_1(conj z) = conj Y_1(z): the network's and y_e's coefficients are real).
struct Folded {
  double a;
  bool mirrored;
};
Folded fold(double u, double turn_u) {
  const double half = 0.5 * turn_u;
  if (u > half) {
    u -= turn_u;
  } else if (u <= -half) {
    u += turn_u;
  }
  return {.a = std::abs(u), .mirrored = u < 0.0};
}

}  // namespace

cd pll_admittance_dq(const PllLoop& p, cd w_s) {
  return admittance_of(p, pll_shape(p, w_s));
}

ChainTerms chain_terms_dq(const PllLoop& p, cd w_s, std::span<cd> work) {
  ChainTerms out{};
  if (p.chains.empty()) {
    return out;
  }
  const PllShape s = pll_shape(p, w_s);
  const double phi_b = p.wb_rad_s * p.h_s;
  for (std::size_t u = 0; u < p.chains.size(); ++u) {
    if (((p.chains_in_loop >> u) & 1U) == 0) {
      continue;
    }
    const ChainLoop& c = p.chains[u];
    if (c.n > kMaxChainStates || work.size() < c.n * (c.n + kChainInputs)) {
      throw Error(std::format(
          "damper certificate: a linearised chain of {} states exceeds the workspace of {}", c.n,
          kMaxChainStates));
    }
    const ChainTerms t = unit_chain_terms(c, s, phi_b, w_s, work);
    out.alpha += t.alpha;
    out.beta += t.beta;
  }
  return out;
}

std::vector<cd> chain_stiff_bus_modes(const ChainLoop& c, double phi_b) {
  // z_{n-1} = (x_{n-1}, in_{n-1}, in_{n-2}, Ip_{n-1}, Iq_{n-1}).
  // With the terminal voltage held and the PLL at rest, the injection's
  // change is K (E_n + e^{-j phi_b} E_{n-1}), K = kappa / 2, and the chain
  // measures it as its own command: i = du, S = v_t0 conj(i).
  const std::size_t n = c.n;
  const std::size_t in1 = n;
  const std::size_t in2 = n + kChainInputs;
  const std::size_t e1 = n + (2 * kChainInputs);
  const std::size_t dim = e1 + 2;
  const cd kappa{1.0, util::tangent(0.5 * phi_b)};
  const cd back = util::polar(1.0, -phi_b);
  Eigen::MatrixXd step =
      Eigen::MatrixXd::Zero(static_cast<Eigen::Index>(dim), static_cast<Eigen::Index>(dim));
  std::vector<double> z(dim);
  std::vector<double> next(dim);
  for (std::size_t col = 0; col < dim; ++col) {
    std::ranges::fill(z, 0.0);
    z[col] = 1.0;
    std::array<double, 2> e{};
    for (std::size_t r = 0; r < 2; ++r) {
      for (std::size_t j = 0; j < n; ++j) {
        e.at(r) += c.a_e[(r * n) + j] * z[j];
      }
      for (std::size_t q = 0; q < kChainInputs; ++q) {
        e.at(r) += c.b_e[(r * kChainInputs) + q] * ((2.0 * z[in1 + q]) - z[in2 + q]);
      }
    }
    const cd di = 0.5 * kappa * (cd{e[0], -e[1]} + (back * cd{z[e1], -z[e1 + 1]}));
    const std::array<double, kChainInputs> in{
        0.0, 0.0, 0.0, c.vt0_pu * di.real(), -c.vt0_pu * di.imag(), 0.0, di.real(), di.imag()};
    for (std::size_t i = 0; i < n; ++i) {
      double v = 0.0;
      for (std::size_t j = 0; j < n; ++j) {
        v += c.a[(i * n) + j] * z[j];
      }
      for (std::size_t q = 0; q < kChainInputs; ++q) {
        v += c.b[(i * kChainInputs) + q] * in.at(q);
      }
      next[i] = v;
    }
    for (std::size_t q = 0; q < kChainInputs; ++q) {
      next[in1 + q] = in.at(q);
      next[in2 + q] = z[in1 + q];
    }
    next[e1] = e[0];
    next[e1 + 1] = e[1];
    for (std::size_t i = 0; i < dim; ++i) {
      step(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(col)) = next[i];
    }
  }
  const Eigen::EigenSolver<Eigen::MatrixXd> eig(step, false);
  if (eig.info() != Eigen::Success) {
    throw SolverError(
        "damper certificate: the eigenvalues of a linearised chain on a stiff bus did not "
        "converge");
  }
  std::vector<cd> modes;
  for (Eigen::Index i = 0; i < eig.eigenvalues().size(); ++i) {
    modes.push_back(eig.eigenvalues()(i));
  }
  return modes;
}

cd cover_comp_direct_dq(const PllLoop& p, cd w_s) {
  return comp_direct_of(p, pll_shape(p, w_s), w_s);
}

cd cover_comp_pll_dq(const PllLoop& p, cd w_s) {
  return comp_pll_of(p, pll_shape(p, w_s), w_s);
}

cd pll_admittance_continuous(const PllLoop& p, cd s) {
  // The PLL's open-loop A at w = e^{-s h}, h -> 0, is w_b (Kp s + Ki) / s^2.
  const cd a = divide(p.wb_rad_s * ((p.kp * s) + p.ki), s * s);
  const cd g = divide(a, 1.0 + (p.vt0_pu * a));
  return p.ipk_a * p.e0_pu * g / (2.0 * p.vpk_v);
}

namespace {

/// Bisections of the real root's bracket: 200 halvings take any double
/// interval to its last bit.
constexpr int kRootBisections = 200;
/// Newton's polish on N: its bound (the power flow's cap) and its step test.
constexpr int kPolishCap = 30;
constexpr double kPolishTol = 1e-15;

/// The roots of a w^2 + b w + c (a != 0) in real arithmetic.
std::array<cd, 2> real_quadratic_roots(double a, double b, double c) {
  const double disc = (b * b) - (4.0 * a * c);
  if (disc >= 0.0) {
    const double q = -0.5 * (b + std::copysign(std::sqrt(disc), b));
    return {cd{q / a, 0.0}, cd{q != 0.0 ? c / q : 0.0, 0.0}};
  }
  const double re = -b / (2.0 * a);
  const double im = std::sqrt(-disc) / (2.0 * std::abs(a));
  return {cd{re, im}, cd{re, -im}};
}

/// A real root of the cubic c[3] w^3 + ... + c[0] (c[3] != 0), by bisection
/// on Cauchy's bound, where the odd degree gives a change of sign.
double real_cubic_root(const std::array<double, 4>& c) {
  const auto at = [&c](double w) { return (((c[3] * w + c[2]) * w) + c[1]) * w + c[0]; };
  const double bound =
      1.0 + (std::max({std::abs(c[2]), std::abs(c[1]), std::abs(c[0])}) / std::abs(c[3]));
  double lo = -bound;
  double hi = bound;
  const bool lo_negative = at(lo) < 0.0;
  for (int i = 0; i < kRootBisections; ++i) {
    const double mid = 0.5 * (lo + hi);
    if (mid == lo || mid == hi) {
      break;
    }
    ((at(mid) < 0.0) == lo_negative ? lo : hi) = mid;
  }
  return 0.5 * (lo + hi);
}

/// Newton's polish of root w on the polynomial c (degree 3, c[3] may be 0).
cd polished(const std::array<double, 4>& c, cd w) {
  for (int it = 0; it < kPolishCap; ++it) {  // bounded: kPolishCap
    const cd n = (((c[3] * w + c[2]) * w) + c[1]) * w + c[0];
    const cd d = ((3.0 * c[3] * w + 2.0 * c[2]) * w) + c[1];
    const cd step = divide(n, d);
    if (!util::finite(step)) {
      break;
    }
    w -= step;
    if (magnitude(step) <= kPolishTol * magnitude(w)) {
      break;
    }
  }
  return w;
}

}  // namespace

std::array<cd, 3> pll_denominator_roots(const PllLoop& p) {
  // N(w) = 2 (1 - w)^2 + V w (3 - w) (alpha + beta' w), the
  // denominator den + v_t0 num of pll_admittance_dq with (3 - w) cancelled
  // against the frame lead's pole.
  const double alpha = p.kp + (0.5 * p.h_s * p.ki);
  const double beta = (0.5 * p.h_s * p.ki) - p.kp;
  const double v = p.vt0_pu * p.wb_rad_s * p.h_s;
  const std::array<double, 4> c{2.0, -4.0 + (3.0 * v * alpha), 2.0 + (v * ((3.0 * beta) - alpha)),
                                -v * beta};
  const double inf = std::numeric_limits<double>::infinity();
  if (c[3] == 0.0) {
    if (c[2] == 0.0) {
      throw Error("pll_denominator_roots: N(w) has degree below 2");
    }
    const std::array<cd, 2> q = real_quadratic_roots(c[2], c[1], c[0]);
    return {polished(c, q[0]), polished(c, q[1]), cd{inf, inf}};
  }
  const double r = real_cubic_root(c);
  // Deflation by w - r: from the leading coefficient when |r| < 1, from the
  // constant one when |r| >= 1 (dividing by r, not multiplying), so the
  // rounding of the quotient is not amplified by r. With small gains the
  // real root is huge (about 2 / (V beta')) and the leading-end quotient
  // lost the pair near w = 1 to cancellation: real roots 1e-2 off instead
  // of the complex pair, which Newton from a real start cannot reach.
  std::array<double, 3> q{};  // the quadratic q[2] w^2 + q[1] w + q[0]
  if (std::abs(r) < 1.0) {
    q[2] = c[3];
    q[1] = c[2] + (c[3] * r);
    q[0] = c[1] + (q[1] * r);
  } else {
    q[0] = -c[0] / r;
    q[1] = (q[0] - c[1]) / r;
    q[2] = (q[1] - c[2]) / r;
  }
  const std::array<cd, 2> pair = real_quadratic_roots(q[2], q[1], q[0]);
  return {polished(c, cd{r, 0.0}), polished(c, pair[0]), polished(c, pair[1])};
}

DamperCertificate::DamperCertificate(emt::detail::LoopNetwork& net, double phi_b)
    : net_(net),
      phi_b_(phi_b),
      terms_(net.terminal_count()),
      y_cache_(kCacheSlots, terms_),
      open_cache_(kOpenCacheSlots, kOpenLoads.size()) {
  if (!(phi_b > 0.0 && phi_b < std::numbers::pi)) {
    throw Error("damper certificate: the rated angle per step w_b h must lie in (0, pi)");
  }
  m_ = std::max(1.0, std::ceil(2.0 * phi_b / kMaxGridCell));
  delta_ = 2.0 * phi_b / m_;
  turn_u_ = 2.0 * std::numbers::pi / delta_;
  k_ = static_cast<long>(std::floor((std::numbers::pi / delta_) + 0.5));
  table_.assign(static_cast<std::size_t>(k_) * terms_, cd{});
  base_.assign(2 * static_cast<std::size_t>(k_), Eval{});
  base_ok_.assign(2 * static_cast<std::size_t>(k_), 0);
  y_counts_.assign(terms_, 0);
  y_unresolved_.assign(terms_, 0);
  g_s_.assign(terms_, 0.0);
  open_table_.assign(kOpenLoads.size() * static_cast<std::size_t>(k_), cd{});
  lanes_.resize(net_.lane_count());
  for (std::size_t i = 0; i < lanes_.size(); ++i) {
    Lane& ln = lanes_[i];
    ln.net = &net_.lane(i);
    ln.y.assign(terms_, cd{});
    ln.open_spill.assign(kOpenLoads.size(), cd{});
    ln.shunts.assign(kOpenLoads.size() * terms_, cd{});
    for (std::vector<cd>& z : ln.zt) {
      z.assign(terms_ * terms_, cd{});
    }
    for (std::vector<cd>& m : ln.lu) {
      m.assign(terms_ * terms_, cd{});
    }
    ln.chain_work.assign(kMaxChainStates * (kMaxChainStates + kChainInputs), cd{});
  }
  cell_turn_.assign(base_.size(), 0.0);
  cell_verdict_.assign(base_.size(), CertificateVerdict{});
  cell_error_.assign(base_.size(), nullptr);
}

void DamperCertificate::sample(bool fresh_allowed, std::span<const double> damper_g_s) {
  if (damper_g_s.size() != terms_) {
    throw Error("damper certificate: the open loop's count needs one damper gain per terminal");
  }
  std::ranges::copy(damper_g_s, g_s_.begin());
  net_.clear_unbalanced();
  open_error_ = 0.0;
  open_sens_ = 0.0;
  // The rows are independent. Row 0 goes first on this thread, so
  // the network's kept pivots are those of its first solve as they are on
  // one thread; the rest run on the lanes.
  const std::size_t rows = static_cast<std::size_t>(k_);
  base_row(0, fresh_allowed, lanes_.front());
  std::ranges::fill(cell_error_, nullptr);
  if (rows > 1) {
    net_.run_lanes(rows - 1, [&](std::size_t i, std::size_t lane) {
      try {
        base_row(i + 1, fresh_allowed, lanes_[lane]);
      } catch (...) {
        cell_error_[i + 1] = std::current_exception();
      }
    });
  }
  merge_lanes();
  for (std::size_t k = 0; k < rows; ++k) {
    if (cell_error_[k]) {
      std::rethrow_exception(cell_error_[k]);
    }
  }
  y_cache_.clear();
  open_cache_.clear();
  count_poles(fresh_allowed);
}

void DamperCertificate::base_row(std::size_t k, bool fresh_allowed, Lane& ln) {
  const cd w = delay_at((static_cast<double>(k) + 0.5) * delta_);
  ln.net->admittances(w, ln.y, fresh_allowed);
  std::ranges::copy(ln.y, table_.begin() + static_cast<std::ptrdiff_t>(k * terms_));
  std::array<cd, kOpenLoads.size()> g{};
  if (!open_loop_ratios(w, ln, g)) {
    g = open_loop_values(w, ln);
  }
  for (std::size_t i = 0; i < g.size(); ++i) {
    open_table_[(i * static_cast<std::size_t>(k_)) + k] = g.at(i);
  }
}

void DamperCertificate::merge_lanes() {
  for (Lane& ln : lanes_) {
    open_error_ = std::max(open_error_, ln.open_error);
    open_sens_ = std::max(open_sens_, ln.open_sens);
    comp_change_ = std::max(comp_change_, ln.comp_change);
    ln.open_error = 0.0;
    ln.open_sens = 0.0;
    ln.comp_change = 0.0;
  }
}

void DamperCertificate::count_poles(bool fresh_allowed) {
  // N(G) once, N(Y_1) at every terminal, on the same
  // contour, grid, cell rule and floor as D, and from the same solves.
  comp_ = Comp::kNone;
  // Two passive splits: each N(G) is -N(det A_1), so a
  // difference between them is a miss of one count.
  counted_ = Counted::kOpenLoop;
  OpenLoopCount open_count;
  for (std::size_t i = 0; i < kOpenLoads.size(); ++i) {
    load_ = i;
    CertificateVerdict open{.min_mu = 1.0};
    open_count.n_g.at(i) = count(0, PllLoop{}, 0.0, fresh_allowed, open);
    open_count.unresolved = open_count.unresolved || open.unresolved;
  }
  counted_ = Counted::kAdmittance;
  for (std::size_t t = 0; t < terms_; ++t) {
    CertificateVerdict y{.min_mu = 1.0};
    y_counts_[t] = count(t, PllLoop{}, 0.0, fresh_allowed, y);
    y_unresolved_[t] = y.unresolved ? 1 : 0;
  }
  counted_ = Counted::kLoop;
  // G is the determinant of the positive-sequence network's terminal
  // matrix only when the network is balanced.
  unbalanced_terminals_ = 0;
  first_unbalanced_ = 0;
  // A terminal held balanced within the solve's rounding carries an
  // unbalance up to unbalance(t) > kMaxUnbalance. The sequences couple G at
  // second order in it; the bound is read for one terminal only, so with
  // several such a terminal leaves G unproven, as an unbalanced one does.
  double within_rounding = 0.0;
  for (std::size_t t = 0; t < terms_; ++t) {
    const bool rounded = !net_.unbalanced(t) && net_.rounding(t) > 0.0;
    if (rounded) {
      within_rounding = std::max(within_rounding, net_.unbalance(t));
    }
    if (net_.unbalanced(t) || (rounded && terms_ > 1)) {
      first_unbalanced_ = unbalanced_terminals_ == 0 ? t : first_unbalanced_;
      ++unbalanced_terminals_;
    }
  }
  open_count.unbalanced = unbalanced_terminals_ > 0;
  open_count.error = open_error_ + (within_rounding * within_rounding * open_sens_ * open_sens_);
  open_zeros_ = -open_count.n_g[0];
  open_zeros_split_ = -open_count.n_g[1];
  open_unresolved_ = open_count.unresolved;
  open_unproven_ = !open_count.proven();
}

bool OpenLoopCount::proven() const {
  static_assert(DamperCertificate::kOpenLoads.size() == 2, "the two-load guard compares two");
  return !unresolved && n_g[0] <= 0 && n_g[1] == n_g[0] && !unbalanced &&
         error <= DamperCertificate::kOpenError;
}

CoverVerdict cover_verdict(const CertificateVerdict& v, bool compensation_follows) {
  // The cover's passivity bounds the network with its dampers, not
  // the loop the PLL closes through it, so the count decides. U <= U_0 with
  // U_0 > 0 and no active path beside the inverter's limited current: the
  // network and the PLL without any damper have at least as many unstable
  // zeros, and the instability is the operating point's.
  if (v.unbalanced || v.chain_on_edge) {
    return CoverVerdict::kUnbalanced;
  }
  if (v.unbalanced_terminals > 0) {
    // another terminal's unbalance leaves p unproven, but
    // U - U_0 = N(D) - N(D_0) is proven on resolved counts of D.
    return !v.unresolved && !compensation_follows && v.unstable <= v.unstable_without
               ? CoverVerdict::kUnbalancedElsewhere
               : CoverVerdict::kNotProven;
  }
  if (v.unresolved || v.poles_unresolved) {
    return CoverVerdict::kNotProven;
  }
  if (v.unstable == 0) {
    return CoverVerdict::kProven;
  }
  return !compensation_follows && v.unstable_without > 0 && v.unstable <= v.unstable_without
             ? CoverVerdict::kUnstableAtRest
             : CoverVerdict::kNotProven;
}

bool meets_cell_rule(cd a, cd b) {
  return magnitude(b - a) <= DamperCertificate::kEta * std::min(magnitude(a), magnitude(b));
}

void fold_cell(const CertificateVerdict& c, CertificateVerdict& v) {
  // What cell_turn() writes, in the order it would have written it: the
  // least mu by strict comparison (the first point that reached it), the
  // first unresolved cell, the held floor cells' tally and flags.
  if (c.min_mu < v.min_mu) {
    v.min_mu = c.min_mu;
    v.worst_theta = c.worst_theta;
  }
  if (!v.unresolved && c.unresolved) {
    v.unresolved_theta = c.unresolved_theta;
    v.unresolved_mu = c.unresolved_mu;
    v.unresolved_width = c.unresolved_width;
    v.unresolved_stop = c.unresolved_stop;
  }
  v.unresolved = v.unresolved || c.unresolved;
  v.held_pole_cells += c.held_pole_cells;
  v.comp_unresolved = v.comp_unresolved || c.comp_unresolved;
}

void note_held_floor_cell(cd qa, cd qb, CertificateVerdict& v) {
  // Near a pole of Y_a (a terminal capacitor's at z = -1), D_0 / Y_a = Y_b
  // - P_b - P_a Y_b / Y_a stays smooth, and the ratio Rouche's bound needs
  // is (D - D_0) / Y_a over it.
  const bool q_ok = meets_cell_rule(qa, qb);
  v.held_pole_cells += q_ok ? 1 : 0;
  v.comp_unresolved = v.comp_unresolved || !q_ok;
}

std::array<cd, DamperCertificate::kOpenLoads.size()> DamperCertificate::open_loop_values(cd w,
                                                                                         Lane& ln) {
  // G = det(I - Y_n Z_T), Y_n = diag(g_t (y_e(w) - k y_p(w))),
  // y_p = (1 - w) / 2, the passive part k g_t y_p left in the network, for
  // each load k of kOpenLoads; from the accepted solves and again from the
  // solves plus their response-accuracy corrections, whose difference
  // estimates G's error.
  const cd y_e = NyquistDamper::admittance_at_delay(w);
  const cd y_p = 0.5 * (1.0 - w);
  for (std::size_t pass = 0; pass < 2; ++pass) {
    ln.net->terminal_impedances(ln.zt.at(pass), pass == 1);
  }
  // The four matrices and their determinants are the lane's own
  // arithmetic; the threads run cells, not determinants.
  std::array<cd, 2 * kOpenLoads.size()> dets{};
  for (std::size_t k = 0; k < dets.size(); ++k) {
    const std::size_t load = k / 2;
    const std::size_t pass = k % 2;
    const cd y_n = y_e - (kOpenLoads.at(load) * y_p);
    const std::span<const cd> zt = ln.zt.at(pass);
    const std::span<cd> m = ln.lu.at(k);
    for (std::size_t s = 0; s < terms_; ++s) {
      for (std::size_t t = 0; t < terms_; ++t) {
        const std::size_t i = (s * terms_) + t;
        m[i] = (s == t ? cd{1.0, 0.0} : cd{}) - (g_s_[s] * y_n * zt[i]);
      }
    }
    dets.at(k) = dense_determinant(m);
  }
  std::array<cd, kOpenLoads.size()> out{};
  for (std::size_t load = 0; load < kOpenLoads.size(); ++load) {
    const std::array<cd, 2> g = {dets.at(2 * load), dets.at((2 * load) + 1)};
    const double error = magnitude(g[0]) > 0.0 ? magnitude(g[1] - g[0]) / magnitude(g[0])
                                               : std::numeric_limits<double>::infinity();
    note_open(ln, g[0], error);
    out.at(load) = g[0];
  }
  return out;
}

void DamperCertificate::note_open(Lane& ln, cd g, double error) {
  ln.open_error = std::max(ln.open_error, error);
  // |1 - G| / |G|, G's sensitivity to a relative change of Z_T.
  const double sens = magnitude(g) > 0.0 ? magnitude(1.0 - g) / magnitude(g)
                                         : std::numeric_limits<double>::infinity();
  ln.open_sens = std::max(ln.open_sens, sens);
}

bool DamperCertificate::open_loop_ratios(cd w, Lane& ln, std::array<cd, kOpenLoads.size()>& g) {
  // G = det(A_1 - E Y_n E^T) / det A_1, Y_n as in open_loop_values().
  const cd y_e = NyquistDamper::admittance_at_delay(w);
  const cd y_p = 0.5 * (1.0 - w);
  for (std::size_t load = 0; load < kOpenLoads.size(); ++load) {
    const cd y_n = y_e - (kOpenLoads.at(load) * y_p);
    for (std::size_t t = 0; t < terms_; ++t) {
      ln.shunts[(load * terms_) + t] = -(g_s_[t] * y_n);
    }
  }
  std::array<double, kOpenLoads.size()> error{};
  if (!ln.net->terminal_shunt_ratios(w, ln.shunts, g, error)) {
    return false;
  }
  for (std::size_t load = 0; load < kOpenLoads.size(); ++load) {
    note_open(ln, g.at(load), error.at(load));
  }
  return true;
}

cd DamperCertificate::dense_determinant(std::span<cd> a) const {
  // Gaussian elimination with partial pivoting in place (row-major,
  // terms_ x terms_); 0 for a singular matrix.
  const std::size_t n = terms_;
  cd det{1.0, 0.0};
  for (std::size_t k = 0; k < n; ++k) {
    std::size_t piv = k;
    double best = magnitude(a[(k * n) + k]);
    for (std::size_t i = k + 1; i < n; ++i) {
      if (magnitude(a[(i * n) + k]) > best) {
        best = magnitude(a[(i * n) + k]);
        piv = i;
      }
    }
    if (!(best > 0.0)) {
      return cd{};
    }
    if (piv != k) {
      std::swap_ranges(a.begin() + static_cast<std::ptrdiff_t>(k * n),
                       a.begin() + static_cast<std::ptrdiff_t>((k + 1) * n),
                       a.begin() + static_cast<std::ptrdiff_t>(piv * n));
      det = -det;
    }
    const cd pivot = a[(k * n) + k];
    det *= pivot;
    for (std::size_t i = k + 1; i < n; ++i) {
      const cd f = util::divide(a[(i * n) + k], pivot);
      for (std::size_t j = k + 1; j < n; ++j) {
        a[(i * n) + j] -= f * a[(k * n) + j];
      }
    }
  }
  return det;
}

cd DamperCertificate::open_at(double u, bool fresh_allowed, Lane& ln) {
  // As y_at: G(conj z) = conj G(z).
  const auto [a, mirrored] = fold(u, turn_u_);
  const double k = a - 0.5;
  cd g;
  if (k == std::floor(k) && k < static_cast<double>(k_)) {
    g = open_table_[(load_ * static_cast<std::size_t>(k_)) + static_cast<std::size_t>(k)];
  } else {
    g = open_point(a, fresh_allowed, ln)[load_];
  }
  return mirrored ? std::conj(g) : g;
}

const cd* DamperCertificate::open_point(double a, bool fresh_allowed, Lane& ln) {
  // One point gives every split's G; the counts of both
  // splits bisect onto many of the same points, and a point and its mirror
  // fold onto one key. G at w on the sampled network and its kept pivots is
  // a function of w alone, so a stored point reads as its evaluation would.
  if (const cd* hit = open_cache_.find(a)) {
    return hit;
  }
  const cd w = delay_at(a * delta_);
  std::array<cd, kOpenLoads.size()> g{};
  if (!open_loop_ratios(w, ln, g)) {
    // The solve G then needs is the one an N(Y_1) count would make here.
    ln.net->admittances(w, ln.y, fresh_allowed);
    g = open_loop_values(w, ln);
    (void)y_cache_.store(a, ln.y);
  }
  std::ranges::copy(g, ln.open_spill.begin());
  const cd* stored = open_cache_.store(a, ln.open_spill);
  return stored != nullptr ? stored : ln.open_spill.data();
}

DamperCertificate::SolveCache::SolveCache(std::size_t slots, std::size_t stride_values)
    : keys(slots),
      ready(slots),
      values(slots * stride_values),
      stride(stride_values),
      shift(64U - static_cast<unsigned>(std::countr_zero(slots))) {
  if (!std::has_single_bit(slots)) {
    throw Error("damper certificate: a solve cache needs a power-of-two slot count");
  }
  clear();
}

void DamperCertificate::SolveCache::clear() {
  for (std::atomic<std::uint64_t>& k : keys) {
    k.store(kEmptyKey, std::memory_order_relaxed);
  }
  for (std::atomic<char>& r : ready) {
    r.store(0, std::memory_order_relaxed);
  }
  used.store(0, std::memory_order_release);
}

std::size_t DamperCertificate::SolveCache::home(std::uint64_t bits) const {
  // The keys are bisection midpoints: dyadic rationals whose bits differ in
  // the top of the mantissa alone, so a hash must mix every bit into the
  // slot index. splitmix64's finaliser (Steele, Lea, Flood, "Fast splittable
  // pseudorandom number generators", OOPSLA 2014, the mix64 of its
  // constants) does, and the index takes its top bits.
  std::uint64_t x = bits;
  x ^= x >> 30U;
  x *= 0xBF58476D1CE4E5B9ULL;
  x ^= x >> 27U;
  x *= 0x94D049BB133111EBULL;
  x ^= x >> 31U;
  return static_cast<std::size_t>(x >> shift);
}

const cd* DamperCertificate::SolveCache::find(double key) const {
  // Open addressing with linear probing (bounded: one probe per slot). A
  // claimed slot's key is visible before its values; the ready flag,
  // published after them, says when they may be read. A claimed slot not
  // ready yet is another lane's solve under way: the caller solves too.
  const std::size_t mask = keys.size() - 1;
  const auto bits = std::bit_cast<std::uint64_t>(key);
  std::size_t slot = home(bits);
  for (std::size_t probe = 0; probe < keys.size(); ++probe) {
    const std::uint64_t k = keys[slot].load(std::memory_order_acquire);
    if (k == bits) {
      return ready[slot].load(std::memory_order_acquire) != 0 ? &values[slot * stride] : nullptr;
    }
    if (k == kEmptyKey) {
      return nullptr;
    }
    slot = (slot + 1) & mask;
  }
  return nullptr;
}

const cd* DamperCertificate::SolveCache::store(double key, std::span<const cd> v) {
  if (v.size() != stride) {
    throw Error("damper certificate: a solve cache entry needs one value per stride");
  }
  const auto bits = std::bit_cast<std::uint64_t>(key);
  if (bits == kEmptyKey) {
    throw Error("damper certificate: a solve cache key must not be -1");
  }
  // The first empty slot from the key's home, claimed by one exchange of
  // its key; a slot another lane took meanwhile is probed past, and the
  // key already there (that lane's copy of this point) ends the search.
  // At most half full, so every probe ends on an empty slot: a lane that
  // passes the test while others claim overshoots by at most a lane's slot.
  const std::size_t mask = keys.size() - 1;
  std::size_t slot = home(bits);
  for (std::size_t probe = 0; probe < keys.size(); ++probe) {
    if (used.load(std::memory_order_relaxed) + 1 >= keys.size() / 2) {
      return nullptr;
    }
    std::uint64_t k = keys[slot].load(std::memory_order_acquire);
    if (k == kEmptyKey) {
      if (keys[slot].compare_exchange_strong(k, bits, std::memory_order_acq_rel)) {
        used.fetch_add(1, std::memory_order_relaxed);
        cd* out = &values[slot * stride];
        std::ranges::copy(v, out);
        ready[slot].store(1, std::memory_order_release);
        return out;
      }
    }
    if (k == bits) {
      return nullptr;
    }
    slot = (slot + 1) & mask;
  }
  return nullptr;
}

const cd* DamperCertificate::cached(double key, bool fresh_allowed, Lane& ln) {
  // A full table solves without storing.
  if (const cd* hit = y_cache_.find(key)) {
    return hit;
  }
  ln.net->admittances(delay_at(key * delta_), ln.y, fresh_allowed);
  const cd* stored = y_cache_.store(key, ln.y);
  return stored != nullptr ? stored : ln.y.data();
}

cd DamperCertificate::y_at(std::size_t t, double u, bool fresh_allowed, Lane& ln) {
  const auto [a, mirrored] = fold(u, turn_u_);
  const double k = a - 0.5;
  cd y;
  if (k == std::floor(k) && k < static_cast<double>(k_)) {
    y = table_[(static_cast<std::size_t>(k) * terms_) + t];
  } else {
    y = cached(a, fresh_allowed, ln)[t];
  }
  return mirrored ? std::conj(y) : y;
}

DamperCertificate::Eval DamperCertificate::d_at(double u, std::size_t t, const PllLoop& pll,
                                                double extra_g_s, bool fresh_allowed, Lane& ln) {
  // D = Y_a Y_b - P_a Y_b - P_b Y_a at z = rho e^{j theta}.
  if (counted_ == Counted::kAdmittance) {
    return {.d = y_at(t, u, fresh_allowed, ln), .mu = 1.0};  // Y_1 alone
  }
  if (counted_ == Counted::kOpenLoop) {
    return {.d = open_at(u, fresh_allowed, ln), .mu = 1.0};  // the open loop's G
  }
  const double theta = u * delta_;
  const cd w = delay_at(theta);
  const cd rot{util::cosine(phi_b_), util::sine(phi_b_)};
  cd ya = y_at(t, u, fresh_allowed, ln) + (extra_g_s * own_shape(w));
  cd yb = y_at(t, u - m_, fresh_allowed, ln) + (extra_g_s * own_shape(w * rot * rot));
  const cd w_a = w * rot;
  const cd w_b = std::conj(w) * std::conj(rot);
  const PllShape sa = pll_shape(pll, w_a);
  const PllShape sb = pll_shape(pll, w_b);
  cd pa = admittance_of(pll, sa);
  cd pb = std::conj(admittance_of(pll, sb));
  // The chain's paths in both rows, as P's (row b at the mirror).
  const ChainTerms ca = chain_terms_dq(pll, w_a, ln.chain_work);
  const ChainTerms cb_dq = chain_terms_dq(pll, w_b, ln.chain_work);
  const ChainTerms cb{.alpha = std::conj(cb_dq.alpha), .beta = std::conj(cb_dq.beta)};
  if (comp_ == Comp::kNone || pll.comp_pu == cd{}) {
    if (!pll.chains.empty()) {
      const LoopEval e = loop_det_parts(ya, yb, pa, pb, ca, cb);
      return {.d = e.d, .mu = e.mu};
    }
    const cd d = (ya * yb) - (pa * yb) - (pb * ya);
    const double scale = magnitude(ya * yb) + magnitude(pa * yb) + magnitude(pb * ya);
    return {.d = d, .mu = scale > 0.0 ? magnitude(d) / scale : 0.0};
  }
  // The compensation, an injection, takes its direct path from Y_1
  // and adds its PLL path to P, in both rows (D); held at its rest it is the
  // constant C_0 = Y_c v_t0 that turns with the frame, part of E_0 (D_0).
  const cd yac = ya - comp_direct_of(pll, sa, w_a);
  const cd ybc = yb - std::conj(comp_direct_of(pll, sb, w_b));
  const cd pac = pa + comp_pll_of(pll, sa, w_a);
  const cd pbc = pb + std::conj(comp_pll_of(pll, sb, w_b));
  PllLoop held = pll;
  held.e0_pu = pll.comp_pu * pll.vt0_pu;
  const cd pa0 = pa + admittance_of(held, sa);
  const cd pb0 = pb + std::conj(admittance_of(held, sb));
  if (!pll.chains.empty()) {
    // The compensation's direct path joins Y, its PLL path P, and the chain's
    // paths join both counts alike.
    const LoopEval follow = loop_det_parts(yac, ybc, pac, pbc, ca, cb);
    if (comp_ == Comp::kFollow) {
      return {.d = follow.d, .mu = follow.mu};
    }
    const LoopEval kept = loop_det_parts(ya, yb, pa0, pb0, ca, cb);
    const double change = magnitude(kept.d) > 0.0 ? magnitude(follow.d - kept.d) / magnitude(kept.d)
                                                  : std::numeric_limits<double>::infinity();
    ln.comp_change = std::max(ln.comp_change, change);
    return {.d = kept.d, .mu = kept.mu, .q = divide(kept.d, ya)};
  }
  const cd dc = (yac * ybc) - (pac * ybc) - (pbc * yac);
  const cd d0 = (ya * yb) - (pa0 * yb) - (pb0 * ya);
  if (comp_ == Comp::kFollow) {
    const double scale = magnitude(yac * ybc) + magnitude(pac * ybc) + magnitude(pbc * yac);
    return {.d = dc, .mu = scale > 0.0 ? magnitude(dc) / scale : 0.0};
  }
  // The held loop is counted, the change the following
  // compensation makes is measured against it.
  const double change = magnitude(d0) > 0.0 ? magnitude(dc - d0) / magnitude(d0)
                                            : std::numeric_limits<double>::infinity();
  ln.comp_change = std::max(ln.comp_change, change);
  const double scale = magnitude(ya * yb) + magnitude(pa0 * yb) + magnitude(pb0 * ya);
  return {.d = d0, .mu = scale > 0.0 ? magnitude(d0) / scale : 0.0, .q = divide(d0, ya)};
}

std::string CertificateVerdict::counts_text() const {
  // The counts are those of the closed loop;
  // the flags that fail the terminal, each with its
  // cause, are verdict_flags'.
  std::string out = std::format(
      "{} unstable modes, {} without the damper; U = N(D) + 2 p with N(D) {}, p = N(det A_1) - "
      "N(Y_1) = {} - {} = {}",
      unstable, unstable_without, d_count, open_zeros, y_count, short_poles);
  return out + verdict_flags(*this);
}

bool CertificateVerdict::compensation_holds() const {
  // The unbalance delta couples the loop at z with its
  // network mirror at conj z, a relative change of D of at most 2 delta /
  // mu to first order; it must stay inside the same share.
  return !chain_on_edge && comp_change < DamperCertificate::kCompShare && !comp_unresolved &&
         2.0 * unbalance < DamperCertificate::kCompShare * held_min_mu;
}

cd DamperCertificate::own_shape(cd w) const {
  const cd y_e = NyquistDamper::admittance_at_delay(w);
  return cover_ ? y_e + PassiveCover::admittance_at_delay(w) : y_e;
}

void DamperCertificate::note(const Eval& e, double u, CertificateVerdict& v) const {
  if (e.mu < v.min_mu) {
    v.min_mu = e.mu;
    v.worst_theta = reduced(u * delta_);
  }
}

double DamperCertificate::cell_turn(std::size_t t, Cell c, const PllLoop& pll, double extra_g_s,
                                    bool fresh_allowed, Lane& ln, CertificateVerdict& v) {
  // The cell's argument step, bisected while |D_b - D_a| > eta min |D|
  // or, while the cell beside it at its own width fails that rule.
  const double floor_u = kFloorCell / delta_;
  double turn = 0.0;
  std::size_t top = 0;
  std::size_t refinements = 0;
  std::array<Cell, 64>& stack = ln.stack;
  stack[top++] = c;
  while (top > 0) {  // bounded: kMaxRefinements splits, each at most stack.size() deep
    const Cell x = stack[--top];
    const bool floor = x.b - x.a <= floor_u;
    // A cell kept whole beside a failing one is not proven, except
    // at the floor, where the failing neighbour is unresolved itself.
    // nor is a cell of D whose chord a PLL pole sees under more than
    // a right angle, where a closed-loop zero beside it could hide.
    const bool pole_near = counted_ == Counted::kLoop && !floor && pll_pole_beside(x.a, x.b);
    const bool ok = meets_cell_rule(x.da, x.db) && (!x.beside_failure || floor) && !pole_near;
    if (ok || floor || top + 2 > stack.size() || refinements >= kMaxRefinements) {
      if (!ok && !v.unresolved) {
        v.unresolved_theta = reduced(x.a * delta_);
        v.unresolved_mu = magnitude(x.da) > 0.0 ? magnitude(x.db - x.da) / magnitude(x.da) : 0.0;
        v.unresolved_width = (x.b - x.a) * delta_;
        v.unresolved_stop = x.b - x.a <= floor_u     ? UnresolvedStop::kFloor
                            : top + 2 > stack.size() ? UnresolvedStop::kStack
                                                     : UnresolvedStop::kRefinements;
      }
      v.unresolved = v.unresolved || !ok;
      if (!ok && comp_ == Comp::kHeld) {
        note_held_floor_cell(x.qa, x.qb, v);  // Rouche's bound on the held cell
      }
      const cd q = util::multiply(x.db, std::conj(x.da));
      turn += util::full_angle(q.imag(), q.real());
      continue;
    }
    ++refinements;
    const double mid = 0.5 * (x.a + x.b);
    const Eval e = d_at(mid, t, pll, extra_g_s, fresh_allowed, ln);
    note(e, mid, v);
    // Each half is checked beside its sibling, the cell of its width
    // that shares its inner end.
    const bool left_meets = meets_cell_rule(x.da, e.d);
    const bool right_meets = meets_cell_rule(e.d, x.db);
    stack[top++] = {.a = mid,
                    .b = x.b,
                    .da = e.d,
                    .db = x.db,
                    .qa = e.q,
                    .qb = x.qb,
                    .beside_failure = !left_meets};
    stack[top++] = {.a = x.a,
                    .b = mid,
                    .da = x.da,
                    .db = e.d,
                    .qa = x.qa,
                    .qb = e.q,
                    .beside_failure = !right_meets};
  }
  return turn;
}

int DamperCertificate::count(std::size_t t, const PllLoop& pll, double extra_g_s,
                             bool fresh_allowed, CertificateVerdict& v) {
  // The base grid u_i = -k + 1/2 + i, i < 2 k; cell i runs from u_i to
  // u_{i+1}, the last (the wrap cell) across theta = pi to u_0 + 2 pi.
  const std::size_t n = base_.size();
  const double u0 = static_cast<double>(-k_) + 0.5;
  for (std::size_t i = 0; i < n; ++i) {
    const double u = u0 + static_cast<double>(i);
    base_[i] = d_at(u, t, pll, extra_g_s, fresh_allowed, lanes_.front());
    note(base_[i], u, v);
  }
  for (std::size_t i = 0; i < n; ++i) {
    base_ok_[i] = meets_cell_rule(base_[i].d, base_[(i + 1) % n].d) ? 1 : 0;
  }
  // Each base cell's bisection is a search of its own, whose turn
  // and verdict rest on its points alone, so the cells run on the lanes.
  // Their turns are summed and their verdicts folded in cell order, so the
  // count is the one thread's count bit for bit whichever lanes ran them.
  std::ranges::fill(cell_error_, nullptr);
  net_.run_lanes(n, [&](std::size_t i, std::size_t lane) {
    // A base cell is checked beside both its neighbours.
    const std::size_t next = (i + 1) % n;
    const bool beside_failure = base_ok_[(i + n - 1) % n] == 0 || base_ok_[next] == 0;
    const double a = u0 + static_cast<double>(i);
    const double b = next == 0 ? u0 + turn_u_ : a + 1.0;
    cell_verdict_[i] = CertificateVerdict{.min_mu = std::numeric_limits<double>::infinity()};
    try {
      cell_turn_[i] = cell_turn(t,
                                {.a = a,
                                 .b = b,
                                 .da = base_[i].d,
                                 .db = base_[next].d,
                                 .qa = base_[i].q,
                                 .qb = base_[next].q,
                                 .beside_failure = beside_failure},
                                pll, extra_g_s, fresh_allowed, lanes_[lane], cell_verdict_[i]);
    } catch (...) {
      cell_error_[i] = std::current_exception();
    }
  });
  merge_lanes();
  double turn = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    if (cell_error_[i]) {
      std::rethrow_exception(cell_error_[i]);
    }
    fold_cell(cell_verdict_[i], v);
    turn += cell_turn_[i];
  }
  // The zeros outside the contour are minus the winding in theta.
  return -static_cast<int>(std::lround(turn / (2.0 * std::numbers::pi)));
}

void DamperCertificate::set_pll_poles(const PllLoop& pll) {
  // P_a = P_dq(w_s) at w_s = e^{j phi_b} / z and P_b = conj P_dq at
  // w_s = conj(e^{j phi_b} / z), so a root omega of P_dq's denominator
  // puts D's poles at z = e^{j phi_b} / omega and e^{j phi_b} / conj(omega).
  // The compensation's PLL path shares that denominator. Without a
  // PLL current (E_0 and Y_c zero) or without gains, P is zero: no pole.
  pll_pole_count_ = 0;
  const cd rot{util::cosine(phi_b_), util::sine(phi_b_)};
  set_chain_poles(pll, rot);
  const bool no_current = pll.e0_pu == cd{} && pll.comp_pu == cd{};
  if (no_current || (pll.kp == 0.0 && pll.ki == 0.0)) {
    return;
  }
  for (const cd omega : pll_denominator_roots(pll)) {
    if (!std::isfinite(omega.real()) || !std::isfinite(omega.imag()) || omega == cd{}) {
      continue;  // a degree drop's missing root, or none at w = 0
    }
    for (const cd z : {util::divide(rot, omega), util::divide(rot, std::conj(omega))}) {
      if (!(magnitude(z) < kRho)) {
        throw Error(std::format(
            "damper certificate: the PLL's closed-loop pole z = ({}, {}) lies outside the contour "
            "(kp {}, ki {}, v_t0 {}); D would have a pole the count does not hold",
            z.real(), z.imag(), pll.kp, pll.ki, pll.vt0_pu));
      }
      pll_poles_.at(pll_pole_count_++) = z;
    }
  }
}

void DamperCertificate::set_chain_poles(const PllLoop& pll, cd rot) {
  // alpha and beta have their poles at the units' modes on a
  // stiff bus (and at P_dq's, above): a mode lambda in the rest frame puts
  // poles at z = e^{j phi_b} lambda and e^{j phi_b} conj(lambda). A mode
  // further than a base cell's chord from the contour is never beside a cell.
  constexpr double kNearContour = 0.5;
  for (std::size_t u = 0; u < pll.chains.size(); ++u) {
    if (((pll.chains_in_loop >> u) & 1U) == 0) {
      continue;
    }
    for (const cd lambda : pll.chains[u].modes) {
      if (!(magnitude(lambda) < kRho)) {
        throw Error(std::format(
            "damper certificate: the inverter's linearised chain on a stiff bus has the mode "
            "lambda = ({}, {}) on or outside the contour; D would have a pole the count does not "
            "hold",
            lambda.real(), lambda.imag()));
      }
      if (magnitude(lambda) < kNearContour) {
        continue;
      }
      for (const cd z : {rot * lambda, rot * std::conj(lambda)}) {
        if (pll_pole_count_ >= pll_poles_.size()) {
          throw Error("damper certificate: more loop poles than the certificate holds");
        }
        pll_poles_.at(pll_pole_count_++) = z;
      }
    }
  }
}

bool DamperCertificate::pll_pole_beside(double a, double b) const {
  // The chord from z_a to z_b subtends more than a right angle at p
  // exactly when p lies inside the circle with the chord as its diameter
  // (Thales), so Re((z_b - p) conj(z_a - p)) < 0.
  const cd za = kRho * cd{util::cosine(a * delta_), util::sine(a * delta_)};
  const cd zb = kRho * cd{util::cosine(b * delta_), util::sine(b * delta_)};
  for (std::size_t i = 0; i < pll_pole_count_; ++i) {
    const cd p = pll_poles_[i];
    if (((zb - p) * std::conj(za - p)).real() < 0.0) {
      return true;
    }
  }
  return false;
}

CertificateVerdict DamperCertificate::certify(std::size_t t, const PllLoop& pll, double own_g_s,
                                              double extra_g_s, bool cover, bool fresh_allowed) {
  CertificateVerdict v{.min_mu = 1.0};
  if (any_chain_on_edge(pll)) {
    // No derivative, so no linearised loop to count.
    v.chain_on_edge = true;
    return v;
  }
  cover_ = cover;
  comp_ = Comp::kFollow;
  set_pll_poles(pll);
  // U = N(D) + 2 p, p = N(det A_1) - N(Y_1), the same p for the
  // count with the damper, without it and held.
  v.d_count = count(t, pll, extra_g_s, fresh_allowed, v);
  v.y_count = y_counts_[t];
  v.open_zeros = open_zeros_;
  v.short_poles = open_zeros_ - y_counts_[t];
  const int two_p = 2 * v.short_poles;
  v.unstable = v.d_count + two_p;
  v.comp_follows = cover && pll.comp_pu != cd{};
  if (v.comp_follows) {
    // The cover alone, its compensation held, and the change
    // the following compensation makes to its D.
    comp_ = Comp::kHeld;
    comp_change_ = 0.0;
    CertificateVerdict held{.min_mu = 1.0};
    v.unstable_held = count(t, pll, extra_g_s, fresh_allowed, held) + two_p;
    v.held_unresolved = held.unresolved;
    v.held_pole_cells = held.held_pole_cells;
    v.comp_unresolved = held.comp_unresolved;
    v.held_min_mu = held.min_mu;
    v.comp_change = comp_change_;
  }
  // On an unbalanced network U is not proven, so U_0 is
  // counted whatever U reads, for U - U_0 = N(D) - N(D_0).
  if (v.unstable > 0 || unbalanced_terminals_ > 0) {
    CertificateVerdict bare{.min_mu = 1.0};
    comp_ = Comp::kNone;  // without the damper, the cover and the compensation
    v.unstable_without = count(t, pll, -own_g_s, fresh_allowed, bare) + two_p;
    if (bare.unresolved && !v.unresolved) {
      v.unresolved_theta = bare.unresolved_theta;
      v.unresolved_width = bare.unresolved_width;
      v.unresolved_mu = bare.unresolved_mu;
      v.unresolved_stop = bare.unresolved_stop;
      v.unresolved_without = true;
    }
    v.unresolved = v.unresolved || bare.unresolved;
  }
  // p >= 0 and U >= 0, or the counts are wrong somewhere.
  v.open_unproven = open_unproven_;
  v.open_zeros_split = open_zeros_split_;
  v.open_unresolved = open_unresolved_;
  v.open_unbalanced = unbalanced_terminals_ > 0;
  v.open_error = open_error_;
  v.y_unresolved = y_unresolved_[t] != 0;
  v.poles_unresolved = v.open_unproven || v.y_unresolved || v.short_poles < 0 || v.unstable < 0 ||
                       v.unstable_without < 0;
  v.unbalanced = net_.unbalanced(t);
  v.unbalance = net_.unbalance(t);
  v.rounding = net_.rounding(t);
  // Held balanced within the solve's rounding, the terminal carries
  // an unbalance up to v.unbalance, which moves D by at most 2 delta / mu
  // relative; Rouche's share bounds it, or the scalar loop is
  // not proven to hold the terminal.
  if (!v.unbalanced && v.rounding > 0.0 && !(2.0 * v.unbalance < kCompShare * v.min_mu)) {
    v.unbalanced = true;
  }
  v.unbalanced_terminals = unbalanced_terminals_;
  v.first_unbalanced = first_unbalanced_;
  return v;
}

namespace {

const char* stop_name(UnresolvedStop s) {
  switch (s) {
    case UnresolvedStop::kFloor:
      return "the floor cell";
    case UnresolvedStop::kStack:
      return "the search stack's depth";
    case UnresolvedStop::kRefinements:
      return "the count's refinement bound";
    case UnresolvedStop::kNone:
      break;
  }
  return "no stop recorded";
}

/// Each part of poles_unresolved that holds, "; "
/// before every part after the first.
std::string pole_parts(const CertificateVerdict& v) {
  std::string out;
  const auto add = [&](const std::string& part) { out += out.empty() ? part : "; " + part; };
  if (v.open_unresolved) {
    add("the open loop's count N(G) is unresolved");
  }
  if (v.open_zeros_split != v.open_zeros) {
    add(std::format("the passive splits' N(det A_1) differ, {} and {}", v.open_zeros,
                    v.open_zeros_split));
  }
  if (v.open_zeros < 0) {
    add(std::format("N(det A_1) = {} < 0", v.open_zeros));
  }
  if (v.open_unbalanced) {
    add("a terminal's network is unbalanced, so G is not det A_1");
  }
  if (!(v.open_error <= DamperCertificate::kOpenError)) {
    add(std::format("G's error estimate {:.3g} exceeds {:.3g}", v.open_error,
                    DamperCertificate::kOpenError));
  }
  if (v.y_unresolved) {
    add("this terminal's count N(Y_1) is unresolved");
  }
  if (v.short_poles < 0) {
    add(std::format("p = N(det A_1) - N(Y_1) = {} - {} < 0", v.open_zeros, v.y_count));
  }
  if (v.unstable < 0) {
    add(std::format("U = N(D) + 2 p = {} + 2 ({}) < 0", v.d_count, v.short_poles));
  }
  if (v.unstable_without < 0) {
    add(std::format("U without the damper = {} < 0", v.unstable_without));
  }
  return out;
}

}  // namespace

std::string verdict_flags(const CertificateVerdict& v) {
  std::string out;
  if (v.unresolved) {
    out += std::format(
        "; unresolved: the count {} the damper fails the cell rule at {:.6f} pi rad per step "
        "(cell {:.3g} rad, |D_b - D_a| / |D_a| = {:.3g}, stopped by {})",
        v.unresolved_without ? "without" : "with", v.unresolved_theta / std::numbers::pi,
        v.unresolved_width, v.unresolved_mu, stop_name(v.unresolved_stop));
  }
  if (v.poles_unresolved) {
    out += std::format("; poles_unresolved: {} (N(D) {}, N(Y_1) {}, N(det A_1) {})", pole_parts(v),
                       v.d_count, v.y_count, v.open_zeros);
  }
  if (v.unbalanced) {
    out += std::format("; unbalanced: |Z_2| / |Z_1| = {:.3g}", v.unbalance);
  }
  if (v.chain_on_edge) {
    out += "; a chain rests on a limit or band edge, so nothing was counted";
  }
  return out;
}

}  // namespace dommel::devices
