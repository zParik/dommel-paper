#pragma once

// Reusable control-block primitives for the PSS/E-style exciter, governor
// and stabiliser models (SEXS, GAST, TGOV1, IEEEST) in this directory.
//
// Every block is discretised at the caller's step with the bilinear
// (trapezoidal) rule; a CDA half step (Rule::BackwardEulerHalf) instead uses
// backward Euler with step h/2, so control states do not chatter across a
// network event -- exactly the emt engine's own convention for companion
// models (src/emt/circuit.hpp's detail::Rule), reproduced here as a small,
// self-contained enum so this directory has no dependency on emt internals
// (the GENROU device store wires them in, where the emt::detail::Rule of
// that step maps onto this one).
//
// A block's `step(u, h, rule)` always receives the full step h (the
// network's dt); under BackwardEulerHalf it halves h internally before
// applying the backward-Euler recurrence, and is called twice per CDA event
// step (once per half step), matching Simulator::advance().
//
// Non-windup limits (Lag's optional [lo, hi]) follow PSS/E convention: the
// state is clamped to the bound, and while the state sits exactly on a
// bound and its free derivative would push further past it, the derivative
// is treated as zero (the state holds at the bound) instead of being
// computed from the unclamped recurrence and clamped after the fact -- the
// two give different results because the unclamped recurrence's history
// term would otherwise "remember" being past the limit. See Lag::step.
//
// Every block is allocation-free per step (no heap-owning members).

#include "dommel/control/params.hpp"
#include "dommel/errors.hpp"

#include "control/zero_time.hpp"

#include <algorithm>
#include <array>
#include <cstdint>

namespace dommel::control {

/// Integration rule for one block step. Trapezoidal is the bilinear rule at
/// the full step h; BackwardEulerHalf is backward Euler at h/2, used for
/// both half-solves of a CDA (critical damping adjustment) event step.
enum class Rule : std::uint8_t { Trapezoidal, BackwardEulerHalf };

/// How a trapezoidal step takes the mean of a clamped control output over
/// the step. EndPoints: the trapezoid's own
/// (y_n + y_{n+1}) / 2, the EMT engine's rule. Exact: on a step whose
/// unclamped signal changes limit region, the exact mean of the clamp over
/// the linear interpolant of the unclamped signal (clamp_mean_excess), the
/// RMS engine's rule; every other step is the same as under EndPoints.
enum class ClampMean : std::uint8_t { EndPoints, Exact };

/// The reference a model's step reads: `ref` with a reference tap's offset
/// (a set-point or a ramp on Vref or a
/// governor's Pref), the stored reference untouched. A zero offset returns
/// `ref` itself, not ref + 0.0, which would turn a reference of -0.0 into
/// +0.0.
[[nodiscard]] inline double with_offset(double ref, double offset) {
  return offset == 0.0 ? ref : ref + offset;
}

/// The mean of clamp(w, lo, hi) over a step on which w is linear
/// from `w0` to `w1`, less the end-point mean (clamp(w0) + clamp(w1)) / 2.
/// Exactly 0 when w0 and w1 lie in one region (below lo, in [lo, hi],
/// above hi), where the two means agree; otherwise the fractions of the
/// step spent below, inside and above, from the crossings of the
/// interpolant. Requires lo <= hi.
[[nodiscard]] double clamp_mean_excess(double w0, double w1, double lo, double hi);

/// First-order lag K/(1+sT), optionally non-windup limited to [lo, hi] on
/// its output (which is also its only state). T == 0 degenerates to the
/// pure (unlimited-dynamics) gain y = clamp(K u, lo, hi), computed fresh
/// every step with no memory. Throws `dommel::NetlistError` for T < 0
/// (unstable) or lo > hi (undefined by `std::clamp`).
class Lag {
 public:
  Lag() = default;
  Lag(double k, double t, double lo = kNoLower, double hi = kNoUpper);

  /// Sets the state to the steady-state output for input `u0` (K u0,
  /// clamped), so the block's derivative is zero at t = 0. `u0` becomes the
  /// stored previous input for the first Trapezoidal step.
  void initialise(double u0);

  /// Advances by one step of size `h` under `rule` and returns the new
  /// output (== new state). `mean_excess` is the input's mean over the step
  /// less the trapezoid's end-point mean (u_prev + u) / 2 (a clamped
  /// input that changes limit region, clamp_mean_excess), so the
  /// trapezoidal step integrates u_prev + u + 2 mean_excess; 0 for every
  /// other input. A nonzero `mean_excess` under BackwardEulerHalf, whose
  /// step reads the end value alone, throws `std::logic_error`.
  /// Inline here: GENROU's controls call it several times per machine per
  /// solve.
  double step(double u, double h, Rule rule, double mean_excess = 0.0) {
    if (mean_excess != 0.0 && rule != Rule::Trapezoidal) [[unlikely]] {
      throw_mean_excess_on_half_step();
    }
    if (t_ <= kZeroTime) {
      y_ = std::clamp(k_ * u, lo_, hi_);
      u_prev_ = u;
      return y_;
    }

    // Non-windup: if the state sits on a bound and the free derivative would
    // push it further past that bound, hold it there instead of integrating.
    const double free_derivative = (k_ * u - y_) / t_;
    const bool held_high = y_ >= hi_ && free_derivative > 0.0;
    const bool held_low = y_ <= lo_ && free_derivative < 0.0;

    if (held_high || held_low) {
      y_ = held_high ? hi_ : lo_;
      u_prev_ = u;
      return y_;
    }

    y_ = std::clamp(integrated(u, h, rule, mean_excess), lo_, hi_);
    u_prev_ = u;
    return y_;
  }

  /// The current state (output), without advancing.
  [[nodiscard]] double value() const {
    return y_;
  }

 private:
  /// The new state of a step that integrates (T > 0, not held at a bound),
  /// before the output clamp.
  [[nodiscard]] double integrated(double u, double h, Rule rule, double mean_excess) const {
    if (rule == Rule::Trapezoidal) {
      const double a = h / (2.0 * t_);
      // twice the input's mean over the step; the end-point sum
      // itself, bit for bit, when no clamp upstream changed region.
      const double u_sum = mean_excess == 0.0 ? u_prev_ + u : u_prev_ + u + (2.0 * mean_excess);
      return (y_ * (1.0 - a) + k_ * a * u_sum) / (1.0 + a);
    }
    const double dt = h / 2.0;
    const double b = t_ / dt;
    return (b * y_ + k_ * u) / (b + 1.0);
  }

  /// A backward-Euler half step reads its input's end value alone, so
  /// a mean excess there is a caller's error (std::logic_error).
  [[noreturn]] static void throw_mean_excess_on_half_step();

  double k_ = 1.0;
  double t_ = 0.0;
  double lo_ = kNoLower;
  double hi_ = kNoUpper;
  double y_ = 0.0;
  double u_prev_ = 0.0;
};

/// Lead-lag (1 + sTn)/(1 + sTd), unity DC gain for any Tn, Td. Realised as
/// y = (Tn/Td) u + (1 - Tn/Td) z with z = Lag(K=1, T=Td)(u); Tn = 0 (a
/// PSS/E "TA/TB = 0" record) degenerates cleanly to the plain lag 1/(1+sTd)
/// with no special case needed. Td == 0 with Tn == 0 too (both time
/// constants omitted, e.g. IEEEST's second lead-lag when T3 = T4 = 0)
/// bypasses the block entirely (y = u), the PSS/E convention for a wholly
/// omitted stage. Td == 0 with Tn != 0 ("pure lead", (1+sTn) applied
/// directly) is a real PSS/E record but is not implemented: it is not
/// realisable from a single Lag the way every other case here is (it needs
/// a differentiator, not a filter), and no case in the shipped data uses
/// it; throws `dommel::NetlistError` naming Tn rather than silently
/// dropping it. Also throws for Td < 0 (unstable).
class LeadLag {
 public:
  LeadLag() = default;
  LeadLag(double tn, double td);

  void initialise(double u0);
  /// One step; `mean_excess` as Lag::step's, handed to the lag.
  double step(double u, double h, Rule rule, double mean_excess = 0.0) {
    if (bypass_) {
      return u;
    }
    const double z = lag_.step(u, h, rule, mean_excess);
    const double ratio = tn_ / td_;
    return (ratio * u) + ((1.0 - ratio) * z);
  }
  /// The output's direct share of the input, Tn / Td (1 when bypassed): an
  /// input's mean excess reaches the output scaled by it, since the lag
  /// state is smooth.
  [[nodiscard]] double feedthrough() const {
    return bypass_ ? 1.0 : tn_ / td_;
  }

 private:
  double tn_ = 0.0;
  double td_ = 0.0;
  bool bypass_ = true;
  Lag lag_;
};

/// General second-order section (1 + b1 s + b2 s^2)/(1 + a1 s + a2 s^2),
/// unity DC gain for any coefficients (both polynomials have constant term
/// 1). Used for IEEEST's input filter, once per denominator factor
/// ((A1,A2,A5,A6) and (A3,A4,0,0)).
///
/// a2 > 0: a proper 2-state realisation (x1 = z, x2 = z', with
/// z = 1/(1+a1 s+a2 s^2) applied to u) discretised by solving the 2x2
/// bilinear system (I - (h/2) A) x1 = rhs each step (same (h/2) matrix for
/// both rules; only rhs differs, matching the emt companion-model pattern
/// of an unchanged conductance and a rule-dependent history).
/// a2 == 0 with b2 == 0 (the s^2 numerator term also omitted, e.g.
/// IEEEST's second filter stage when A3 = A4 = 0, numerator omitted
/// entirely) falls back to the lead-lag (1+b1 s)/(1+a1 s), itself subject
/// to LeadLag's own validation on a1 vs b1. a2 == 0 with b2 != 0 is
/// improper (a degree-2 numerator over a degree-1 denominator) and throws
/// `dommel::NetlistError` naming b2/A6 rather than silently dropping it.
/// Also throws for a1 < 0 or a2 < 0 (unstable).
class SecondOrderFilter {
 public:
  SecondOrderFilter() = default;
  SecondOrderFilter(double a1, double a2, double b1, double b2);

  void initialise(double u0);
  double step(double u, double h, Rule rule);

 private:
  bool reduced_ = true;
  double a1_ = 0.0;
  double a2_ = 0.0;
  double d0_ = 0.0;  // feedthrough b2/a2
  double c0_ = 1.0;  // output coefficient on x1
  double c1_ = 0.0;  // output coefficient on x2
  double x1_ = 0.0;
  double x2_ = 0.0;
  double u_prev_ = 0.0;
  LeadLag reduced_block_;
};

/// Washout KS sT5/(1+sT6): zero DC gain, realised as
/// y = KS T5 (u - z)/T6 with z = Lag(K=1, T=T6)(u). T6 == 0 is degenerate
/// (undefined by PSS/E convention for this block family) and returns 0.
/// Throws `dommel::NetlistError` for T6 < 0 (unstable).
class Washout {
 public:
  Washout() = default;
  Washout(double ks, double t5, double t6);

  void initialise(double u0);
  double step(double u, double h, Rule rule);

 private:
  double ks_ = 0.0;
  double t5_ = 0.0;
  double t6_ = 0.0;
  Lag lag_;
};

/// The poles of a denominator c2 s^2 + c1 s + 1 as time constants 1 / |s|
/// [s] (both roots for c2 above kZeroTime, the one of c1 s + 1 for c2 at or
/// below it, none when c1 is too), as SecondOrderFilter and LeadLag use
/// their denominators: the stiff-block bound reads them.
struct DenominatorPoles {
  std::array<double, 2> t_s{};
  std::size_t count = 0;
};
[[nodiscard]] DenominatorPoles denominator_poles(double c1, double c2);

}  // namespace dommel::control
