#include "control/blocks.hpp"

#include "control/zero_time.hpp"
#include "util/magnitude.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>
#include <string>

namespace dommel::control {

// ---------------------------------------------------------------------------
// The exact mean of a clamp over the step
// ---------------------------------------------------------------------------

namespace {

/// -1 below lo, 0 in [lo, hi], 1 above hi.
int limit_region(double w, double lo, double hi) {
  return w < lo ? -1 : (w > hi ? 1 : 0);
}

}  // namespace

double clamp_mean_excess(double w0, double w1, double lo, double hi) {
  // One region: the two means agree, and this return is also what makes
  // span > 0 below. At a clamped rest (w0 == w1 beyond a limit) the
  // fractions would be (b - max(hi, a)) / span = 0 / 0, a NaN in the
  // trapezoid of every block downstream.
  if (limit_region(w0, lo, hi) == limit_region(w1, lo, hi)) {
    return 0.0;
  }
  // The regions differ, so a < b and every limit the interpolant crosses
  // is finite; an infinite one enters only through max / min below.
  const double a = std::min(w0, w1);
  const double b = std::max(w0, w1);
  const double span = b - a;
  const double in_lo = std::max(lo, a);
  const double in_hi = std::min(hi, b);
  double mean = 0.0;
  if (in_hi > in_lo) {
    mean += ((in_hi - in_lo) / span) * (0.5 * (in_lo + in_hi));
  }
  if (lo > a) {
    mean += ((std::min(lo, b) - a) / span) * lo;
  }
  if (hi < b) {
    mean += ((b - std::max(hi, a)) / span) * hi;
  }
  return mean - (0.5 * (std::clamp(w0, lo, hi) + std::clamp(w1, lo, hi)));
}

// ---------------------------------------------------------------------------
// Lag
// ---------------------------------------------------------------------------

Lag::Lag(double k, double t, double lo, double hi) : k_(k), t_(t), lo_(lo), hi_(hi) {
  if (t < 0.0) {
    throw dommel::NetlistError("Lag: T must be >= 0, got " + std::to_string(t));
  }
  if (lo > hi) {
    throw dommel::NetlistError("Lag: lo must be <= hi, got lo=" + std::to_string(lo) +
                               ", hi=" + std::to_string(hi));
  }
}

void Lag::initialise(double u0) {
  u_prev_ = u0;
  y_ = std::clamp(k_ * u0, lo_, hi_);
}

void Lag::throw_mean_excess_on_half_step() {
  throw std::logic_error(
      "Lag: a mean excess on a backward-Euler half step, which reads the end value alone");
}

// ---------------------------------------------------------------------------
// LeadLag
// ---------------------------------------------------------------------------

LeadLag::LeadLag(double tn, double td) : tn_(tn), td_(td), bypass_(td <= kZeroTime) {
  if (td < 0.0) {
    throw dommel::NetlistError("LeadLag: Td must be >= 0, got " + std::to_string(td));
  }
  if (bypass_ && std::abs(tn) > kZeroTime) {
    throw dommel::NetlistError(
        "LeadLag: Td == 0 with Tn != 0 (a \"pure lead\" block) is not implemented, got Tn=" +
        std::to_string(tn));
  }
  if (!bypass_) {
    lag_ = Lag(1.0, td_);
  }
}

void LeadLag::initialise(double u0) {
  if (!bypass_) {
    lag_.initialise(u0);
  }
}

// ---------------------------------------------------------------------------
// SecondOrderFilter
// ---------------------------------------------------------------------------

SecondOrderFilter::SecondOrderFilter(double a1, double a2, double b1, double b2)
    : reduced_(a2 <= kZeroTime), a1_(a1), a2_(a2) {
  if (a1 < 0.0 || a2 < 0.0) {
    throw dommel::NetlistError("SecondOrderFilter: A1 and A2 must be >= 0, got A1=" +
                               std::to_string(a1) + ", A2=" + std::to_string(a2));
  }
  if (reduced_ && std::abs(b2) > kZeroTime) {
    throw dommel::NetlistError(
        "SecondOrderFilter: A2 == 0 with a nonzero s^2 numerator term (B2/A6) is improper "
        "(degree-2 numerator over a degree-1 denominator), got B2=" +
        std::to_string(b2));
  }
  if (reduced_) {
    reduced_block_ = LeadLag(b1, a1);
  } else {
    d0_ = b2 / a2;
    c1_ = b1 - (d0_ * a1);
    c0_ = 1.0 - d0_;
  }
}

void SecondOrderFilter::initialise(double u0) {
  if (reduced_) {
    reduced_block_.initialise(u0);
    return;
  }
  x1_ = u0;
  x2_ = 0.0;
  u_prev_ = u0;
}

double SecondOrderFilter::step(double u, double h, Rule rule) {
  if (reduced_) {
    return reduced_block_.step(u, h, rule);
  }

  // x' = A x + B u, A = [[0,1],[-1/a2,-a1/a2]], B = [0,1/a2]; bilinear at
  // c = h/2 for Trapezoidal, backward Euler at dt = h/2 for the CDA half
  // step (same c). Solve (I - c A) x1 = rhs (2x2, closed-form inverse).
  const double c = h / 2.0;
  const double det = 1.0 + (c * a1_ / a2_) + (c * c / a2_);

  double rhs1 = 0.0;
  double rhs2 = 0.0;
  if (rule == Rule::Trapezoidal) {
    // rhs = (I + c A) x0 + c B (u_prev + u). Unlike Lag (1 state, whose
    // trapezoidal formula only needs the previous input implicitly through
    // its own recurrence), this 2-state system's rhs2 term needs u_prev
    // explicitly, so it is tracked in u_prev_ (set at the end of every
    // step and by initialise()).
    rhs1 = x1_ + (c * x2_);
    rhs2 = (-c / a2_ * x1_) + ((1.0 - (c * a1_ / a2_)) * x2_) + (c / a2_ * (u_prev_ + u));
  } else {
    rhs1 = x1_;
    rhs2 = x2_ + (c / a2_ * u);
  }
  u_prev_ = u;

  x1_ = ((1.0 + (c * a1_ / a2_)) * rhs1 + (c * rhs2)) / det;
  x2_ = ((-c / a2_ * rhs1) + rhs2) / det;

  return (d0_ * u) + (c0_ * x1_) + (c1_ * x2_);
}

// ---------------------------------------------------------------------------
// Washout
// ---------------------------------------------------------------------------

Washout::Washout(double ks, double t5, double t6) : ks_(ks), t5_(t5), t6_(t6) {
  if (t6 < 0.0) {
    throw dommel::NetlistError("Washout: T6 must be >= 0, got " + std::to_string(t6));
  }
  if (t6_ > kZeroTime) {
    lag_ = Lag(1.0, t6_);
  }
}

void Washout::initialise(double u0) {
  if (t6_ > kZeroTime) {
    lag_.initialise(u0);
  }
}

double Washout::step(double u, double h, Rule rule) {
  if (t6_ <= kZeroTime) {
    return 0.0;
  }
  const double z = lag_.step(u, h, rule);
  return ks_ * t5_ * (u - z) / t6_;
}

DenominatorPoles denominator_poles(double c1, double c2) {
  if (c2 <= kZeroTime) {
    return c1 > kZeroTime ? DenominatorPoles{.t_s = {c1, 0.0}, .count = 1} : DenominatorPoles{};
  }
  // The complex square root of the real discriminant d, written out: (sqrt d, 0)
  // for d >= 0, (0, sqrt(-d)) below (std::sqrt of a complex is not required to
  // be correctly rounded).
  const double d = (c1 * c1) - (4.0 * c2);
  const std::complex<double> disc =
      d >= 0.0 ? std::complex<double>(std::sqrt(d), 0.0) : std::complex<double>(0.0, std::sqrt(-d));
  return {
      .t_s = {(2.0 * c2) / util::magnitude(-c1 + disc), (2.0 * c2) / util::magnitude(-c1 - disc)},
      .count = 2};
}

}  // namespace dommel::control
