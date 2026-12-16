#include "emt/refine_excitation.hpp"

#include "dommel/errors.hpp"

#include "emt/mode_finder.hpp"
#include "util/elementary.hpp"
#include "util/magnitude.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <numbers>
#include <vector>

namespace dommel::emt::detail {

using cd = std::complex<double>;

namespace {

/// The eighth roots of unity, with sqrt(1/2) correctly rounded.
std::array<cd, 8> eighth_roots() {
  const double c = std::sqrt(0.5);
  return {cd{1.0, 0.0},  cd{c, c},   cd{0.0, 1.0},  cd{-c, c},
          cd{-1.0, 0.0}, cd{-c, -c}, cd{0.0, -1.0}, cd{c, -c}};
}

}  // namespace

cd residue_z(const TransferFn& z_fn, cd z_k, double radius) {
  std::array<cd, 1> out{};
  residues_z([&z_fn](cd z, std::span<cd> v) { v[0] = z_fn(z); }, z_k, radius, out);
  return out[0];
}

void residues_z(const VectorFn& sample, cd z_k, double radius, std::span<cd> r_z) {
  residues_and_regular_z(sample, z_k, radius, {}, r_z, {});
}

void residues_and_regular_z(const VectorFn& sample, cd z_k, double radius, std::span<const cd> w,
                            std::span<cd> r_z, std::span<cd> regular) {
  if (!(radius > 0.0)) {
    throw Error("residue_z: the circle needs a radius above 0");
  }
  const std::size_t n = r_z.size();
  if (regular.size() != w.size() * n) {
    throw Error("residues_and_regular_z: one regular value per point and transfer");
  }
  // (1 / 2 pi j) contour Z dz with z = z_k + r u, dz = j r u dtheta: the
  // trapezoid rule's sum (r / 8) sum_i Z(z_k + r u_i) u_i.
  const std::array<cd, 8> roots = eighth_roots();
  std::vector<cd> v(8 * n);
  std::ranges::fill(r_z, cd{});
  for (std::size_t i = 0; i < roots.size(); ++i) {
    const std::span<cd> vi(v.data() + (i * n), n);
    sample(z_k + (radius * roots[i]), vi);
    for (std::size_t o = 0; o < n; ++o) {
      r_z[o] += vi[o] * roots[i];
    }
  }
  for (cd& r : r_z) {
    r *= radius / 8.0;
  }
  // Z - R_z / (z - z_k) is analytic within four radii; Cauchy's
  // formula (1 / 2 pi) integral f u / (u - w) dtheta on eight points,
  // times 1 - w^8, is the degree-7 interpolant at w.
  std::ranges::fill(regular, cd{});
  for (std::size_t p = 0; p < w.size(); ++p) {
    if (!(util::magnitude(w[p]) <= 0.5)) {
      throw Error("residues_and_regular_z: a point beyond half the radius");
    }
    const cd w2 = w[p] * w[p];
    const cd w4 = w2 * w2;
    const cd scale = (1.0 - (w4 * w4)) / 8.0;
    for (std::size_t i = 0; i < roots.size(); ++i) {
      const cd kernel = util::divide(roots[i], roots[i] - w[p]) * scale;
      const cd pole = util::divide(cd{1.0, 0.0}, radius * roots[i]);
      for (std::size_t o = 0; o < n; ++o) {
        regular[(p * n) + o] += (v[(i * n) + o] - (r_z[o] * pole)) * kernel;
      }
    }
  }
}

cd residue_s(cd r_z, cd z_k, double h_s) {
  // ds/dz = (2/h) 2 / (z + 1)^2.
  const cd zp = z_k + 1.0;
  return r_z * util::divide(cd{4.0 / h_s, 0.0}, zp * zp);
}
double port_bound(const PortBound& q, cd s_k, double w0_rad_s, std::span<const char> convolved) {
  // |s cos phi - w0 sin phi| <= |s| + w0 over |s^2 + w0^2| = |s - j w0|
  // |s + j w0| exactly (valid below f0 too); |s + 1/tau| >=
  // |Im s| for every tau > 0.
  const cd jw0{0.0, w0_rad_s};
  const double den = util::magnitude(s_k - jw0) * util::magnitude(s_k + jw0);
  const double im = std::abs(s_k.imag());
  if (!(den > 0.0 && im > 0.0)) {
    throw SolverError(std::format(
        "refine sizing: the mode s = ({:.6g}, {:.6g}) 1/s sits at the system frequency or on "
        "the real axis, where the port bound has no finite value",
        s_k.real(), s_k.imag()));
  }
  if (!convolved.empty() && convolved.size() != q.rings.size()) {
    throw Error("port_bound: one convolution flag per earlier ring");
  }
  double u = (q.i_sym * (util::magnitude(s_k) + w0_rad_s) / den) + (q.i_dc / im);
  for (std::size_t j = 0; j < q.rings.size(); ++j) {
    const auto& [s_j, a_j] = q.rings[j];
    if (!convolved.empty() && convolved[j] != 0) {
      // The near member is in the mode's own ring; the far one stays here.
      u += a_j / (2.0 * util::magnitude(s_k - std::conj(nearer_member(s_k, s_j))));
      continue;
    }
    // A real ring is the pair s_j, conj s_j: the nearer of the two.
    const double d1 = util::magnitude(s_k - s_j);
    const double d2 = util::magnitude(s_k - std::conj(s_j));
    const double d = d1 < d2 ? d1 : d2;
    if (!(d > 0.0)) {
      throw SolverError(
          "refine sizing: an earlier ring sits on the mode itself and the pair does not take "
          "the convolution form: one of the two does not decay");
    }
    u += a_j / d;
  }
  return u;
}

cd nearer_member(cd s_k, cd s_j) {
  return util::magnitude(s_k - s_j) <= util::magnitude(s_k - std::conj(s_j)) ? s_j : std::conj(s_j);
}

bool convolution_form(cd s_k, cd s_n, double w_abs) {
  const double sigma = std::min(-s_k.real(), -s_n.real());
  return w_abs <= 0.5 && util::magnitude(s_k - s_n) < std::numbers::e * sigma;
}

double ring_amplitude(cd r_s, double u_bound) {
  return 2.0 * util::magnitude(r_s) * u_bound;
}

double warped_frequency_hz(double f_hz, double h_s) {
  const double x = 2.0 * std::numbers::pi * f_hz * h_s;
  return f_hz * (1.0 - (x * x / 12.0));
}

namespace {

/// |f - f0|, refused at f0 itself, where a ring is indistinguishable from
/// the fundamental.
double offset_hz(double f_hz, double f0_hz, const char* who) {
  const double d = std::abs(f_hz - f0_hz);
  if (!(d > 0.0 && f0_hz > 0.0)) {
    throw SolverError(std::format(
        "refine sizing: a mode at {:.9g} Hz sits at the system frequency, where the {} gain is "
        "unbounded",
        f_hz, who));
  }
  return d;
}

}  // namespace

double phasor_gain(double f_hz, double f0_hz) {
  const double t0 = 1.0 / f0_hz;
  return (1.0 / (std::numbers::pi * offset_hz(f_hz, f0_hz, "phasor") * t0)) +
         (1.0 / (std::numbers::pi * (f_hz + f0_hz) * t0));
}

double pll_angle_mean_gain(const PllRingGain& p, double f_hz, double f0_hz) {
  if (!(p.t_f_s > 0.0 && p.vt0_pu > 0.0)) {
    throw Error("pll_angle_mean_gain: needs a window and a rest voltage");
  }
  // In the PLL's frame the ring turns at |w - w0| or w + w0; the slower bounds both.
  const double w = 2.0 * std::numbers::pi * offset_hz(f_hz, f0_hz, "f_meas");
  // The closed loop's sensitivity |1 / (1 + L(j w))| <= 1 / (1 + Re L),
  // Re L = -v_t0 w_b K_i / w^2.
  const double margin = 1.0 - (p.vt0_pu * p.wb_rad_s * p.ki / (w * w));
  if (!(margin > 0.0)) {
    throw SolverError(std::format(
        "refine sizing: at {:.6g} Hz the PLL's sensitivity bound 1 / (1 - v w_b Ki / w^2) has no "
        "finite value (margin {:.3g})",
        f_hz, margin));
  }
  return 2.0 * p.wb_rad_s * (p.kp + (p.ki / w)) / (std::numbers::pi * w * p.t_f_s * margin);
}

}  // namespace dommel::emt::detail

namespace dommel::emt::detail {

namespace {

/// The cell rule's eta and the floor: 2^-40 of an initial cell.
constexpr double kInnerEta = 0.5;
constexpr int kInnerMaxDepth = 40;

struct ArcCell {
  double t0, t1;
  std::size_t i0, i1;  // the samples' first observable in the pool
  int depth;
};
/// Samples one inner circle may take (a bound on the pool; 128 initial
/// samples refined a few levels need a few hundred).
constexpr std::size_t kInnerMaxSamples = std::size_t{1} << 16U;

/// One sweep of the inner circle |z| = rho for every observable at
/// once, its samples' observables kept in one pool (n_obs per sample).
class InnerSweep {
 public:
  InnerSweep(const VectorTransferFn& x_fn, double rho, std::span<double> bounds)
      : x_fn_(x_fn), rho_(rho), bounds_(bounds), n_obs_(bounds.size()) {
    std::ranges::fill(bounds_, 0.0);
  }

  /// Samples the circle at the fraction t of a turn; returns the sample's
  /// first observable in the pool.
  std::size_t at(double t) {
    if (pool_.size() / n_obs_ >= kInnerMaxSamples) {
      throw SolverError(
          std::format("refine sizing: the inner circle |z| = {} needs more than {} samples", rho_,
                      kInnerMaxSamples));
    }
    const double two_pi = 2.0 * std::numbers::pi;
    const std::size_t first = pool_.size();
    pool_.resize(first + n_obs_);
    x_fn_(cd{rho_ * util::cosine(two_pi * t), rho_ * util::sine(two_pi * t)},
          std::span<cd>(pool_).subspan(first, n_obs_));
    for (std::size_t k = 0; k < n_obs_; ++k) {
      bounds_[k] = std::max(bounds_[k], util::magnitude(pool_[first + k]));
    }
    return first;
  }

  /// Bisects the initial cell `c` until the cell rule accepts every piece.
  void refine(ArcCell c) {
    std::array<ArcCell, (2 * kInnerMaxDepth) + 2> stack{};
    std::size_t top = 0;
    stack.at(top++) = c;
    while (top > 0) {  // bounded: kInnerMaxDepth levels per initial cell, kInnerMaxSamples
      const ArcCell p = stack.at(--top);
      if (passes(p.i0, p.i1)) {
        continue;
      }
      if (p.depth >= kInnerMaxDepth) {
        throw SolverError(std::format(
            "refine sizing: the inner circle |z| = {} has a cell that fails the cell rule at its "
            "floor (a zero of X on it)",
            rho_));
      }
      const double tm = 0.5 * (p.t0 + p.t1);
      const std::size_t im = at(tm);
      stack.at(top++) = {.t0 = tm, .t1 = p.t1, .i0 = im, .i1 = p.i1, .depth = p.depth + 1};
      stack.at(top++) = {.t0 = p.t0, .t1 = tm, .i0 = p.i0, .i1 = im, .depth = p.depth + 1};
    }
  }

 private:
  /// The cell rule on every observable at once: a cell is accepted when
  /// each passes.
  [[nodiscard]] bool passes(std::size_t a, std::size_t b) const {
    for (std::size_t k = 0; k < n_obs_; ++k) {
      const cd xa = pool_[a + k];
      const cd xb = pool_[b + k];
      if (util::magnitude(xb - xa) >
          kInnerEta * std::min(util::magnitude(xa), util::magnitude(xb))) {
        return false;
      }
    }
    return true;
  }

  const VectorTransferFn& x_fn_;
  double rho_;
  std::span<double> bounds_;
  std::size_t n_obs_;
  std::vector<cd> pool_;
};

}  // namespace

void inner_ring_bounds(const VectorTransferFn& x_fn, double rho, std::size_t samples,
                       std::span<double> bounds) {
  if (!(rho > 0.0 && rho < 1.0) || samples < 4 || bounds.empty()) {
    throw Error("inner_ring_bounds: needs 0 < rho < 1, at least four samples and an observable");
  }
  InnerSweep sweep(x_fn, rho, bounds);
  const std::size_t first = sweep.at(0.0);
  std::size_t prev = first;
  for (std::size_t i = 0; i < samples; ++i) {
    const double t1 = static_cast<double>(i + 1) / static_cast<double>(samples);
    const std::size_t next = i + 1 == samples ? first : sweep.at(t1);
    sweep.refine({.t0 = static_cast<double>(i) / static_cast<double>(samples),
                  .t1 = t1,
                  .i0 = prev,
                  .i1 = next,
                  .depth = 0});
    prev = next;
  }
  for (double& b : bounds) {
    b *= 1.0 + kInnerEta;
  }
}

double inner_phasor_bound(double m_bound, double rho, double n_w) {
  if (!(n_w >= 1.0) || !(rho > 0.0 && rho < 1.0)) {
    throw Error("inner_phasor_bound: needs a read window (n_w >= 1) and 0 < rho < 1");
  }
  return 2.0 * m_bound * rho / (n_w * (1.0 - rho));
}

double inner_injection_bound(const PortBound& q, double rho, double h_s) {
  if (!(rho > 0.0 && rho < kOffsetPoleMin) || !(h_s > 0.0)) {
    throw Error("inner_injection_bound: needs 0 < rho < 3/4 and a step");
  }
  // A real ring (A/2)(e^{j phi} z_j^n + e^{-j phi} conj(z_j)^n) has
  // the transform (A/2) z (e^{j phi} / (z - z_j) + e^{-j phi} / (z - conj z_j)),
  // at most A rho / (|z_j| - rho) on |z| = rho; the 60 Hz part has |z_j| = 1.
  double out = (q.i_sym * rho / (1.0 - rho)) + (q.i_dc * rho / (kOffsetPoleMin - rho));
  for (const auto& [s_j, a_j] : q.rings) {
    const double z_abs = util::magnitude(bilinear_zero(s_j, h_s));
    if (!(z_abs > rho)) {
      throw SolverError(std::format(
          "refine sizing: an earlier ring at s = {} {}j 1/s has |z| = {} inside the inner circle "
          "{}",
          s_j.real(), s_j.imag(), z_abs, rho));
    }
    out += a_j * rho / (z_abs - rho);
  }
  return out;
}

}  // namespace dommel::emt::detail
