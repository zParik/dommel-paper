#include "control/gfl_probe.hpp"

#include "dommel/control/params.hpp"
#include "dommel/errors.hpp"

#include "util/elementary.hpp"
#include "util/magnitude.hpp"

#include <cmath>
#include <complex>
#include <cstddef>
#include <format>
#include <numbers>
#include <span>
#include <vector>

namespace dommel::control {

namespace {

using Poly = std::vector<std::complex<double>>;

// Each operation below is the probe's in its
// order of evaluation, written on the real and imaginary parts as the probe
// writes them, so that the two agree to rounding and, in practice, bit for
// bit.

Poly lin(double c0, double c1) {
  return {{c0, 0.0}, {c1, 0.0}};
}

Poly mul(const Poly& a, const Poly& b) {
  std::vector<double> re(a.size() + b.size() - 1, 0.0);
  std::vector<double> im(re.size(), 0.0);
  for (std::size_t i = 0; i < a.size(); ++i) {
    for (std::size_t k = 0; k < b.size(); ++k) {
      re[i + k] += (a[i].real() * b[k].real()) - (a[i].imag() * b[k].imag());
      im[i + k] += (a[i].real() * b[k].imag()) + (a[i].imag() * b[k].real());
    }
  }
  Poly c(re.size());
  for (std::size_t k = 0; k < c.size(); ++k) {
    c[k] = {re[k], im[k]};
  }
  return c;
}

/// a + s b.
Poly add(const Poly& a, const Poly& b, std::complex<double> s) {
  Poly c(std::max(a.size(), b.size()));
  for (std::size_t k = 0; k < c.size(); ++k) {
    const std::complex<double> x = k < a.size() ? a[k] : std::complex<double>{};
    const std::complex<double> y = k < b.size() ? b[k] : std::complex<double>{};
    c[k] = {(x.real() + (s.real() * y.real())) - (s.imag() * y.imag()),
            (x.imag() + (s.real() * y.imag())) + (s.imag() * y.real())};
  }
  return c;
}

/// a(e^{j phi} w): a dq block acting on stationary signals.
Poly hat(const Poly& a, double phi) {
  Poly c(a.size());
  for (std::size_t k = 0; k < a.size(); ++k) {
    const double cr = util::cosine(static_cast<double>(k) * phi);
    const double sn = util::sine(static_cast<double>(k) * phi);
    c[k] = {(a[k].real() * cr) - (a[k].imag() * sn), (a[k].real() * sn) + (a[k].imag() * cr)};
  }
  return c;
}

/// The trapezoidal unity lag a (1 + w) / ((1 + a) - (1 - a) w), a = h / (2
/// T); T = 0 the identity. Numerator and denominator.
struct Ratio {
  Poly n, d;
};
Ratio lag(double t_s, double h_s) {
  if (t_s == 0.0) {
    return {.n = {{1.0, 0.0}}, .d = {{1.0, 0.0}}};
  }
  const double a = h_s / (2.0 * t_s);
  return {.n = lin(a, a), .d = lin(1.0 + a, -(1.0 - a))};
}

/// H_d(w) = f w^(M-1) + (1 - f) w^M, M = ceil(q), q = T_d / h snapped
/// to an integer within 1e-9 (a ratio such as 1.5e-4 / 5e-5 is not exactly 3
/// in binary).
Poly delay(double td_s, double h_s) {
  double q = td_s / h_s;
  const double nearest = std::floor(q + 0.5);
  if (q - nearest < 1e-9 && nearest - q < 1e-9) {
    q = nearest;
  }
  double m = std::floor(q);
  if (m < q) {
    m += 1.0;
  }
  const double f = m - q;
  if (m == 0.0) {
    return {{1.0, 0.0}};
  }
  const auto mi = static_cast<std::size_t>(m);
  Poly p(mi + 1, {0.0, 0.0});
  p[mi - 1] += f;
  p[mi] += 1.0 - f;
  return p;
}

/// The series R-L companion's numerator (2 L_s / h + R) - (2 L_s / h - R) w.
Poly rl(double ls, double r, double h_s) {
  return lin((2.0 * ls / h_s) + r, -((2.0 * ls / h_s) - r));
}

struct Blocks {
  Poly nl, pn, pd, hd, imn, imd, ffn, ffd, kn, kd, dn;
};

Blocks blocks(const GflLoop& l) {
  const double wb = 2.0 * std::numbers::pi * l.f_hz;
  const double h = l.h_s;
  const double phi = wb * h;
  const double cs = l.bf / wb;
  const Poly nc = lin(l.rd + (h / (2.0 * cs)), -(l.rd - (h / (2.0 * cs))));
  const Poly ng = rl(l.xg / wb, l.rg, h);
  const Poly a1 = mul(lin(1.0, -1.0), ng);
  const Poly a2 = mul(lin(1.0, 1.0), nc);
  const Ratio im = lag(l.tim_s, h);
  const Ratio ff = lag(l.tff_s, h);
  return {.nl = rl(l.xf / wb, l.rf, h),
          .pn = add(a1, a2, {1.0, 0.0}),
          .pd = mul(nc, ng),
          .hd = delay(l.td_s, h),
          .imn = hat(im.n, phi),
          .imd = hat(im.d, phi),
          .ffn = hat(ff.n, phi),
          .ffd = hat(ff.d, phi),
          .kn = hat(lin(l.kpc + (h / 2.0 * l.kic), -l.kpc + (h / 2.0 * l.kic)), phi),
          .kd = hat(lin(1.0, -1.0), phi),
          .dn = hat({{0.0, l.xh}}, phi)};
}

}  // namespace

GflLoop gfl_loop(const GflParams& p, double h_s, double f_hz, std::complex<double> z_grid_pu) {
  if (!(z_grid_pu.real() >= 0.0) || !(z_grid_pu.imag() >= 0.0)) {
    throw Error(
        std::format("control::gfl_loop: the grid impedance {} + j {} pu has a negative "
                    "part; the probe's grid is a series R-L branch",
                    z_grid_pu.real(), z_grid_pu.imag()));
  }
  return {.h_s = h_s,
          .f_hz = f_hz,
          .xf = p.filter.xf,
          .rf = p.filter.rf,
          .bf = p.filter.bf,
          .rd = p.filter.rd,
          .xg = z_grid_pu.imag(),
          .rg = z_grid_pu.real(),
          .td_s = p.converter.td_s,
          .tim_s = p.current.tim_s,
          .tff_s = p.current.tff_s,
          .kff = p.current.kff,
          .kpc = p.current.kpc,
          .kic = p.current.kic,
          .xh = p.current.xh};
}

std::vector<std::complex<double>> gfl_char_poly(const GflLoop& l) {
  const Blocks b = blocks(l);
  const Poly one_plus = lin(1.0, 1.0);
  // T1 = N_L P_n Kd^ Him_d^ Hff_d^
  const Poly ki = mul(b.kd, b.imd);
  const Poly kif = mul(ki, b.ffd);
  const Poly t1 = mul(mul(b.nl, b.pn), kif);
  // T2 = (1 + w) H_d (Dn^ Kd^ Him_d^ - Kn^ Him_n^) P_n Hff_d^
  const Poly b4 = add(mul(b.dn, ki), mul(b.kn, b.imn), {-1.0, 0.0});
  const Poly t2 = mul(mul(mul(mul(one_plus, b.hd), b4), b.pn), b.ffd);
  // T3 = (1 + w) P_d (Kd^ Him_d^ Hff_d^ - k_ff H_d Hff_n^ Kd^ Him_d^)
  const Poly b10 = add(kif, mul(mul(b.hd, b.ffn), ki), {-l.kff, 0.0});
  const Poly t3 = mul(mul(one_plus, b.pd), b10);
  Poly c = add(add(t1, t2, {-1.0, 0.0}), t3, {1.0, 0.0});
  while (c.size() > 1 && c.back() == std::complex<double>{}) {
    c.pop_back();
  }
  return c;
}

bool gfl_modes_inside(std::span<const std::complex<double>> c, double r) {
  std::size_t n = c.size() - 1;
  std::vector<std::complex<double>> a(c.size());
  double s = 1.0;
  for (std::size_t i = 0; i <= n; ++i) {
    a[i] = {c[n - i].real() * s, c[n - i].imag() * s};
    s *= r;
  }
  std::vector<std::complex<double>> b(c.size());
  while (n > 0) {
    const std::complex<double> a0 = a[0];
    const std::complex<double> an = a[n];
    if (util::magnitude(an) <= util::magnitude(a0)) {
      return false;
    }
    double m = 0.0;
    for (std::size_t k = 0; k < n; ++k) {
      const std::complex<double> x = a[k + 1];
      const std::complex<double> y{a[n - k - 1].real(), -a[n - k - 1].imag()};
      b[k] = {((an.real() * x.real()) + (an.imag() * x.imag())) -
                  ((a0.real() * y.real()) - (a0.imag() * y.imag())),
              ((an.real() * x.imag()) - (an.imag() * x.real())) -
                  ((a0.real() * y.imag()) + (a0.imag() * y.real()))};
      m = util::magnitude(b[k]) > m ? util::magnitude(b[k]) : m;
    }
    if (m == 0.0) {
      return false;  // the reduced polynomial vanishes: a mode on |z| = r
    }
    --n;
    for (std::size_t k = 0; k <= n; ++k) {
      a[k] = {b[k].real() / m, b[k].imag() / m};
    }
  }
  return true;
}

double gfl_spectral_radius(const GflLoop& l) {
  // Each doubling of hi halves |c_0| r^n against |c_n|; 64 doublings reach
  // r = 2^64, far past any mode a stable or unstable loop of the probe's model
  // has.
  constexpr int kMaxDoublings = 64;
  constexpr int kMaxBisections = 200;
  const std::vector<std::complex<double>> c = gfl_char_poly(l);
  double lo = 0.0;
  double hi = 1.0;
  for (int i = 0; !gfl_modes_inside(c, hi); ++i) {
    if (i == kMaxDoublings) {
      throw Error("control::gfl_spectral_radius: no radius up to 2^64 holds every mode");
    }
    hi *= 2.0;
  }
  for (int it = 0; it < kMaxBisections && hi - lo > 1e-13 * hi; ++it) {
    const double mid = (lo + hi) / 2.0;
    (gfl_modes_inside(c, mid) ? hi : lo) = mid;
  }
  return hi;
}

bool gfl_fast_stable(const GflLoop& l) {
  return gfl_modes_inside(gfl_char_poly(l), 1.0);
}

namespace {

/// kpc_margin of the probe: `up` scans upward from Kpc x 1.
double kpc_margin(GflLoop l, bool up) {
  constexpr int kMaxBisections = 60;
  const double k0 = l.kpc;
  double lo = 1.0;
  double m = 1.0;
  for (; m <= 100.0 && m >= 0.01; m = up ? m * 1.01 : m / 1.01) {
    l.kpc = k0 * m;
    if (!gfl_fast_stable(l)) {
      break;
    }
    lo = m;
  }
  if (m > 100.0 || m < 0.01) {
    return 0.0;
  }
  double hi = m;
  for (int it = 0; it < kMaxBisections && std::abs(hi - lo) > 1e-6 * lo; ++it) {
    m = (lo + hi) / 2.0;
    l.kpc = k0 * m;
    (gfl_fast_stable(l) ? lo : hi) = m;
  }
  return hi;
}

/// delay_margin of the probe.
double delay_margin(GflLoop l) {
  constexpr int kMaxBisections = 80;
  const double t0 = l.td_s;
  double lo = t0;
  double t = t0;
  for (; t <= 3.0 * t0; t += t0 / 400.0) {
    l.td_s = t;
    if (!gfl_fast_stable(l)) {
      break;
    }
    lo = t;
  }
  if (t > 3.0 * t0) {
    return 0.0;
  }
  double hi = t;
  for (int it = 0; it < kMaxBisections && hi - lo > 1e-9; ++it) {
    t = (lo + hi) / 2.0;
    l.td_s = t;
    (gfl_fast_stable(l) ? lo : hi) = t;
  }
  return hi;
}

}  // namespace

GflFastMargins gfl_fast_margins(const GflLoop& l) {
  GflFastMargins out{.r = gfl_spectral_radius(l)};
  if (out.r < 1.0) {
    out.kpc_above = kpc_margin(l, true);
    out.kpc_below = kpc_margin(l, false);
    out.td_from_s = delay_margin(l);
  }
  return out;
}

}  // namespace dommel::control
