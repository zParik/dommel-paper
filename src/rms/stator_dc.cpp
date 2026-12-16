#include "rms/stator_dc.hpp"

#include "dommel/errors.hpp"

#include "util/elementary.hpp"
#include "util/held_bytes.hpp"
#include "util/magnitude.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <format>
#include <limits>
#include <span>
#include <stdexcept>
#include <string_view>

namespace dommel::rms::detail {

namespace {

using cd = std::complex<double>;

using util::divide;
using util::norm2;

/// c1 x1 + c2 x2 for x = (j omega I - A)^{-1} r, the axis's matrix A and
/// its unit-current input r: the numerator over the determinant of
/// j omega I - A, by its adjugate.
cd axis_transfer(const devices::genrou::Axis& ax, double c1, double c2, double omega) {
  const cd num{(-c1 * ax.a22 * ax.r1) + (c1 * ax.a12 * ax.r2) + (c2 * ax.a21 * ax.r1) -
                   (c2 * ax.a11 * ax.r2),
               omega * ((c1 * ax.r1) + (c2 * ax.r2))};
  const cd det{(ax.a11 * ax.a22) - (ax.a12 * ax.a21) - (omega * omega), -omega * (ax.a11 + ax.a22)};
  return divide(num, det);
}

/// Im{conj(a) b}.
double cross(cd a, cd b) {
  return (a.real() * b.imag()) - (a.imag() * b.real());
}

/// The Jacobi rotation (c, s) that zeroes s_pq of a symmetric matrix
/// (Golub and Van Loan, Matrix Computations, 4th ed., Algorithm 8.5.1).
struct Rotation {
  double c, s;
};

Rotation jacobi_rotation(double app, double aqq, double apq) {
  // Above 1e150, 1 + tau^2 overflows; sqrt(1 + tau^2) is |tau| to rounding.
  constexpr double kLargeTau = 1e150;
  const double tau = (aqq - app) / (2.0 * apq);
  const double root = std::abs(tau) > kLargeTau ? std::abs(tau) : std::sqrt(1.0 + (tau * tau));
  const double t = tau >= 0.0 ? 1.0 / (tau + root) : -1.0 / (-tau + root);
  const double c = 1.0 / std::sqrt(1.0 + (t * t));
  return {.c = c, .s = t * c};
}

}  // namespace

AxisTransfers axis_transfers(const devices::genrou::RotorConstants& k, double omega_rad_s) {
  return {.hd = axis_transfer(devices::genrou::d_axis(k, 1.0, 0.0, 0.0), k.k1d, k.k2d, omega_rad_s),
          .hq = -axis_transfer(devices::genrou::q_axis(k, 1.0, 0.0), k.k1q, k.k2q, omega_rad_s)};
}

DcConstants dc_constants(const AxisTransfers& t) {
  return {.hbar = t.mean(), .dh_half = 0.5 * t.diff(), .c_dd_pu = t.c_dd()};
}

cd decay_factor(cd s_per_s, double dt_s) {
  const double m = util::exponential(-s_per_s.real() * dt_s);
  const double a = s_per_s.imag() * dt_s;
  return {m * util::cosine(a), -m * util::sine(a)};
}

RateWeights rate_weights(cd s_per_s, double dt_s) {
  const cd z = s_per_s * dt_s;
  if (norm2(z) < kSeriesBelow * kSeriesBelow) {
    // W0 = dt sum (-z)^n / (n + 1)!, W1 = dt sum (-z)^n / (n! (n + 2)),
    // term = (-z)^n / n! built up one factor at a time.
    cd term{1.0, 0.0};
    cd w0{}, w1{};
    for (int n = 0; n <= kSeriesTerms; ++n) {
      w0 += term / static_cast<double>(n + 1);
      w1 += term / static_cast<double>(n + 2);
      term = util::multiply(term, -z / static_cast<double>(n + 1));
    }
    return {.w0 = dt_s * w0, .w1 = dt_s * w1};
  }
  const cd e = decay_factor(s_per_s, dt_s);
  const double s2 = norm2(s_per_s);
  const cd inv_s{s_per_s.real() / s2, -s_per_s.imag() / s2};
  const cd w0 = util::multiply(cd{1.0, 0.0} - e, inv_s);
  const cd w1 = util::multiply(w0 - (dt_s * e), inv_s) / dt_s;
  return {.w0 = w0, .w1 = w1};
}

DcModes::DcModes(std::size_t n_max)
    : n_max_(n_max),
      r_(n_max * n_max),
      x_(n_max * n_max),
      c_(n_max * n_max),
      s_(n_max * n_max),
      q_(n_max * n_max),
      w_(n_max * n_max),
      lambda_(n_max),
      v_(n_max * n_max) {}

// The buffers are sized n_max x n_max at construction and indexed below n.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

void DcModes::solve(std::size_t n, double wb_rad_s, std::string_view where) {
  if (n > n_max_) {
    throw std::logic_error(
        std::format("{}: {} modes against a mode buffer of {}", where, n, n_max_));
  }
  n_ = n;
  if (n == 0) {
    return;
  }
  symmetrise();
  cholesky(where);
  reduce();
  jacobi(where);
  modes(wb_rad_s, where);
}

/// The leading blocks of M_X and M_R made exactly symmetric (their caller
/// forms both halves by the same sums, so this only removes rounding of
/// the summation order).
void DcModes::symmetrise() {
  const std::size_t n = n_, m = n_max_;
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = i + 1; j < n; ++j) {
      for (std::vector<double>* a : {&x_, &r_}) {
        const double e = 0.5 * ((*a)[(i * m) + j] + (*a)[(j * m) + i]);
        (*a)[(i * m) + j] = e;
        (*a)[(j * m) + i] = e;
      }
    }
  }
}

/// X = C C^T, C lower triangular (c_).
void DcModes::cholesky(std::string_view where) {
  const std::size_t n = n_, m = n_max_;
  for (std::size_t j = 0; j < n; ++j) {
    double d = x_[(j * m) + j];
    for (std::size_t k = 0; k < j; ++k) {
      d -= c_[(j * m) + k] * c_[(j * m) + k];
    }
    if (!(d > 0.0)) {
      throw SolverError(std::format(
          "{}: the DC network's reactance matrix N^T X N is not positive definite (pivot of loop "
          "{} = {:.6g})",
          where, j, d));
    }
    const double cjj = std::sqrt(d);
    c_[(j * m) + j] = cjj;
    for (std::size_t i = j + 1; i < n; ++i) {
      double e = x_[(i * m) + j];
      for (std::size_t k = 0; k < j; ++k) {
        e -= c_[(i * m) + k] * c_[(j * m) + k];
      }
      c_[(i * m) + j] = e / cjj;
    }
    for (std::size_t i = 0; i < j; ++i) {
      c_[(i * m) + j] = 0.0;
    }
  }
}

/// S = C^{-1} R C^{-T} (s_), symmetrised: W = C^{-1} R by forward
/// substitution (w_), then S = C^{-1} W^T, since W^T = R C^{-T}.
void DcModes::reduce() {
  const std::size_t n = n_, m = n_max_;
  const auto forward = [&](const std::vector<double>& b, bool transpose_b,
                           std::vector<double>& out) {
    for (std::size_t col = 0; col < n; ++col) {
      for (std::size_t i = 0; i < n; ++i) {
        double e = transpose_b ? b[(col * m) + i] : b[(i * m) + col];
        for (std::size_t k = 0; k < i; ++k) {
          e -= c_[(i * m) + k] * out[(k * m) + col];
        }
        out[(i * m) + col] = e / c_[(i * m) + i];
      }
    }
  };
  forward(r_, false, w_);
  forward(w_, true, s_);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = i + 1; j < n; ++j) {
      const double a = 0.5 * (s_[(i * m) + j] + s_[(j * m) + i]);
      s_[(i * m) + j] = a;
      s_[(j * m) + i] = a;
    }
  }
}

/// Cyclic Jacobi on S (s_), accumulating Q (q_): S = Q M Q^T on return.
void DcModes::jacobi(std::string_view where) {
  const std::size_t n = n_, m = n_max_;
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < n; ++j) {
      q_[(i * m) + j] = i == j ? 1.0 : 0.0;
    }
  }
  for (int sweep = 0; sweep <= kMaxJacobiSweeps; ++sweep) {
    if (jacobi_converged()) {
      return;
    }
    if (sweep == kMaxJacobiSweeps) {
      break;
    }
    for (std::size_t p = 0; p + 1 < n; ++p) {
      for (std::size_t q = p + 1; q < n; ++q) {
        if (s_[(p * m) + q] != 0.0) {
          rotate(p, q);
        }
      }
    }
  }
  throw SolverError(std::format("{}: the DC modes' Jacobi iteration did not converge in {} sweeps",
                                where, kMaxJacobiSweeps));
}

/// Whether S's off-diagonal sum of squares is at most kJacobiTol^2 times
/// the whole matrix's: 45 ulp of relative size.
bool DcModes::jacobi_converged() const {
  constexpr double kJacobiTol = 1e-14;
  const std::size_t n = n_, m = n_max_;
  double off = 0.0, total = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < n; ++j) {
      const double e = s_[(i * m) + j];
      total += e * e;
      off += i == j ? 0.0 : e * e;
    }
  }
  return off <= kJacobiTol * kJacobiTol * total;
}

/// The rotation that zeroes s_pq, applied to S's columns and rows p and q
/// and accumulated into Q's columns.
void DcModes::rotate(std::size_t p, std::size_t q) {
  const std::size_t n = n_, m = n_max_;
  const Rotation rot = jacobi_rotation(s_[(p * m) + p], s_[(q * m) + q], s_[(p * m) + q]);
  for (std::size_t k = 0; k < n; ++k) {  // columns p and q
    const double sp = s_[(k * m) + p], sq = s_[(k * m) + q];
    s_[(k * m) + p] = (rot.c * sp) - (rot.s * sq);
    s_[(k * m) + q] = (rot.s * sp) + (rot.c * sq);
  }
  for (std::size_t k = 0; k < n; ++k) {  // rows p and q
    const double sp = s_[(p * m) + k], sq = s_[(q * m) + k];
    s_[(p * m) + k] = (rot.c * sp) - (rot.s * sq);
    s_[(q * m) + k] = (rot.s * sp) + (rot.c * sq);
  }
  for (std::size_t k = 0; k < n; ++k) {
    const double qp = q_[(k * m) + p], qq = q_[(k * m) + q];
    q_[(k * m) + p] = (rot.c * qp) - (rot.s * qq);
    q_[(k * m) + q] = (rot.s * qp) + (rot.c * qq);
  }
}

/// lambda = w_b diag(M), V = C^{-T} Q by back substitution.
void DcModes::modes(double wb_rad_s, std::string_view where) {
  const std::size_t n = n_, m = n_max_;
  double mu_max = 0.0;
  for (std::size_t k = 0; k < n; ++k) {
    mu_max = std::max(mu_max, std::abs(s_[(k * m) + k]));
  }
  for (std::size_t k = 0; k < n; ++k) {
    const double mu = s_[(k * m) + k];
    if (mu < -kNegativeModeTol * mu_max) {
      throw SolverError(std::format(
          "{}: the DC mode {} grows (mu = {:.6g} against {:.6g}): the DC network's resistances "
          "are not passive (a negative resistance or conductance)",
          where, k, mu, mu_max));
    }
    lambda_[k] = wb_rad_s * mu;
  }
  for (std::size_t col = 0; col < n; ++col) {
    for (std::size_t ii = n; ii-- > 0;) {
      double e = q_[(ii * m) + col];
      for (std::size_t k = ii + 1; k < n; ++k) {
        e -= c_[(k * m) + ii] * v_[(k * m) + col];
      }
      v_[(ii * m) + col] = e / c_[(ii * m) + ii];
    }
  }
}

namespace {

using util::held_bytes;

}  // namespace

std::size_t DcModes::bytes() const {
  return held_bytes(r_) + held_bytes(x_) + held_bytes(c_) + held_bytes(s_) + held_bytes(q_) +
         held_bytes(w_) + held_bytes(lambda_) + held_bytes(v_);
}

std::size_t DcModes::bytes_for(std::size_t n_max) {
  return ((7 * n_max * n_max) + n_max) * sizeof(double);
}

std::size_t DcWeights::bytes() const {
  return held_bytes(single) + held_bytes(decay) + held_bytes(pair_real) + held_bytes(pair);
}

std::size_t DcWeights::bytes_for(std::size_t n_max) {
  return (n_max * (sizeof(RateWeights) + sizeof(cd))) +
         (n_max * n_max * (sizeof(double) + sizeof(RateWeights)));
}

DcWeights::DcWeights(std::size_t n)
    : n_max(n), single(n), decay(n), pair_real(n * n), pair(n * n) {}

void DcWeights::form(std::span<const double> lambda, double wb_rad_s, double dt) {
  if (lambda.size() > n_max) {
    throw std::logic_error(
        std::format("DcWeights: {} modes against a buffer of {}", lambda.size(), n_max));
  }
  dt_s = dt;
  const std::size_t n = lambda.size();
  for (std::size_t k = 0; k < n; ++k) {
    const cd s{lambda[k], wb_rad_s};
    single[k] = rate_weights(s, dt);
    decay[k] = decay_factor(s, dt);
    for (std::size_t l = 0; l < n; ++l) {
      const double sum = lambda[k] + lambda[l];
      pair_real[(k * n_max) + l] = rate_weights({sum, 0.0}, dt).w0.real();
      pair[(k * n_max) + l] = rate_weights({sum, 2.0 * wb_rad_s}, dt);
    }
  }
}

DcStep dc_step(std::span<const cd> amp, std::span<const std::uint32_t> mode, const DcWeights& w,
               const DcConstants& c, const DcStart& start) {
  const std::size_t n = amp.size();
  DcStep out{
      .active = false, .j0_pu_s = 0.0, .p1 = {}, .r1 = {}, .hbar = c.hbar, .dh_half = c.dh_half};
  cd p0{}, r0{};
  double q0 = 0.0;
  for (std::size_t j = 0; j < n; ++j) {
    const cd a = amp[j];
    const std::size_t k = mode[j];
    if (a == cd{}) {
      continue;
    }
    out.active = true;
    p0 += util::multiply(a, w.single[k].w0 - w.single[k].w1);
    out.p1 += util::multiply(a, w.single[k].w1);
    for (std::size_t i = 0; i < n; ++i) {
      const cd b = amp[i];
      const std::size_t l = mode[i];
      const RateWeights& pw = w.pair[(k * w.n_max) + l];
      q0 += ((a.real() * b.real()) + (a.imag() * b.imag())) * w.pair_real[(k * w.n_max) + l];
      r0 += util::multiply(util::multiply(a, b), pw.w0 - pw.w1);
      out.r1 += util::multiply(util::multiply(a, b), pw.w1);
    }
  }
  if (!out.active) {
    return out;
  }
  // E = e^{-j 2 delta} = -conj(F)^2 for F = e^{j(delta - pi/2)}.
  const cd f = start.frame;
  const cd e = -util::multiply(std::conj(f), std::conj(f));
  const cd g = util::multiply(e, start.i_pu);
  out.j0_pu_s = (c.c_dd_pu * q0) + cross(start.psi_pu, p0) +
                util::multiply(util::multiply(c.hbar, start.i_pu), std::conj(p0)).imag() -
                util::multiply(util::multiply(c.dh_half, g), p0).imag() -
                util::multiply(util::multiply(c.dh_half, e), r0).imag();
  return out;
}

double dc_torque_integral(const DcStep& dc, cd psi_pu, cd i_pu, cd frame) {
  if (!dc.active) {
    return 0.0;
  }
  const cd e = -util::multiply(std::conj(frame), std::conj(frame));
  return dc.j0_pu_s + cross(psi_pu, dc.p1) +
         util::multiply(util::multiply(dc.hbar, i_pu), std::conj(dc.p1)).imag() -
         util::multiply(util::multiply(util::multiply(dc.dh_half, e), i_pu), dc.p1).imag() -
         util::multiply(util::multiply(dc.dh_half, e), dc.r1).imag();
}

DcBoundTerms dc_bound_terms(const DcConstants& c, double psi_pu, double i_pu, double two_h_s) {
  const double dh = util::magnitude(c.dh_half);
  return {.fixed_pu = psi_pu + ((util::magnitude(c.hbar) + dh) * i_pu),
          .per_dc = c.c_dd_pu + dh,
          .two_h_s = two_h_s};
}

double dc_speed_bound_pu(std::span<const cd> amp, std::span<const std::uint32_t> mode,
                         std::span<const double> lambda, const DcBoundTerms& b) {
  double l_s = 0.0, sum = 0.0;
  for (std::size_t j = 0; j < amp.size(); ++j) {
    const double a = util::magnitude(amp[j]);
    if (a == 0.0) {
      continue;
    }
    const double rate = lambda[mode[j]];
    if (!(rate > 0.0)) {
      return std::numeric_limits<double>::infinity();
    }
    l_s += a / rate;
    sum += a;
  }
  return (l_s / b.two_h_s) * (b.fixed_pu + (b.per_dc * sum));
}

std::size_t truncate_modes(std::span<cd> amp, std::span<std::uint32_t> mode, std::size_t count,
                           std::span<const double> lambda, const DcBoundTerms& b, double budget_pu,
                           double& dropped_pu, std::span<DcModeBound> work) {
  double sum = 0.0;
  for (std::size_t j = 0; j < count; ++j) {
    sum += util::magnitude(amp[j]);
  }
  const double scale = (b.fixed_pu + (2.0 * b.per_dc * sum)) / b.two_h_s;
  for (std::size_t j = 0; j < count; ++j) {
    const double rate = lambda[mode[j]];
    work[j] = {.bound_pu = rate > 0.0 ? util::magnitude(amp[j]) / rate * scale
                                      : std::numeric_limits<double>::infinity(),
               .slot = static_cast<std::uint32_t>(j)};
  }
  const std::span<DcModeBound> w = work.first(count);
  std::ranges::sort(w, [](const DcModeBound& x, const DcModeBound& y) {
    return x.bound_pu < y.bound_pu || (x.bound_pu == y.bound_pu && x.slot < y.slot);
  });
  std::size_t drop = 0;
  double spent = dropped_pu;
  while (drop < count && spent + w[drop].bound_pu <= budget_pu) {
    spent += w[drop].bound_pu;
    ++drop;
  }
  if (drop == 0) {
    return count;
  }
  dropped_pu = spent;
  constexpr std::uint32_t kDropped = std::numeric_limits<std::uint32_t>::max();
  for (std::size_t j = 0; j < drop; ++j) {
    mode[w[j].slot] = kDropped;
  }
  std::size_t kept = 0;
  for (std::size_t j = 0; j < count; ++j) {
    if (mode[j] != kDropped) {
      amp[kept] = amp[j];
      mode[kept] = mode[j];
      ++kept;
    }
  }
  return kept;
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

// With q = conj(F) P1 and c = Hbar conj(q) + (dH/2) q, the variable part of J
// is Im{conj(psi'') q} + Im{c i} + Im{(dH/2) conj(F)^2 R1}; dq = -j q
// d delta and d conj(F)^2 = -2j conj(F)^2 d delta.
DcGradient dc_torque_gradient(const DcStep& dc, cd psi_rot, cd i_rot, double beta_d, double beta_q,
                              cd frame) {
  const cd rot = std::conj(frame);
  const cd q = util::multiply(rot, dc.p1);
  const cd c = util::multiply(dc.hbar, std::conj(q)) + util::multiply(dc.dh_half, q);
  return {.t_id_pu_s = (beta_d * q.imag()) + c.imag(),
          .t_iq_pu_s = (-beta_q * q.real()) + c.real(),
          .u_delta_pu_s =
              -util::multiply(std::conj(psi_rot), q).real() +
              util::multiply(util::multiply(dc.hbar, i_rot), std::conj(q)).real() -
              util::multiply(util::multiply(dc.dh_half, i_rot), q).real() -
              (2.0 *
               util::multiply(util::multiply(util::multiply(dc.dh_half, rot), rot), dc.r1).real())};
}

}  // namespace dommel::rms::detail
