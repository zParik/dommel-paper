#pragma once

// Primitives of the WECC generic inverter models (REGC_A, REEC_B, REPC_A)
// and the PLL, as pure functions from a block's state and input to its
// next state.
// Unlike src/control/blocks.hpp, whose blocks take the network step h and
// halve it on a CDA half step, these take the step they integrate over and
// the method, and return a new state instead of mutating one: the RMS
// solver calls them at its own step and inside its Newton
// iteration. The step and output functions allocate nothing; the require_*
// checks allocate only when they throw. Time constants at or below
// control::kZeroTime (control/zero_time.hpp) are zero: the block is
// algebraic.

#include "dommel/control/params.hpp"

#include "control/zero_time.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <span>
#include <string_view>

namespace dommel::control::wecc {

using control::kZeroTime;

/// Trapezoidal (the engine's default) or backward Euler (a CDA half step).
enum class Method : std::uint8_t { Trapezoidal, BackwardEuler };

/// A closed interval; the defaults are unbounded.
struct Limits {
  double lo = kNoLower;
  double hi = kNoUpper;
};

[[nodiscard]] inline double clamp(double x, const Limits& l) {
  return std::clamp(x, l.lo, l.hi);
}

/// The change a rate limit `rate` [1/s] allows over dt_s: each bound times
/// dt_s, an unbounded side unbounded at every dt_s. At the zero-length step
/// of a right-limit refresh (dt_s = 0)
/// an infinite bound times 0 would be NaN, where the bound is none.
[[nodiscard]] inline Limits step_limits(const Limits& rate, double dt_s) {
  return {.lo = std::isinf(rate.lo) ? rate.lo : rate.lo * dt_s,
          .hi = std::isinf(rate.hi) ? rate.hi : rate.hi * dt_s};
}

/// `step`, a rate limit's change bounds over one step (step_limits), or
/// `Error` when either is NaN: a rate is a parameter, never NaN, so a NaN
/// bound is an infinite rate times a step of zero length outside
/// step_limits, which std::clamp would take silently.
[[noreturn]] void throw_nan_step_bounds();
[[nodiscard]] inline Limits require_step_bounds(Limits step) {
  if (std::isnan(step.lo) || std::isnan(step.hi)) [[unlikely]] {
    throw_nan_step_bounds();
  }
  return step;
}

/// Whether `x` lies on a bound of `l`, so the limit binds; an unbounded
/// side (an infinite default) never does. A value the free dynamics put
/// exactly on a bound counts as limited too.
[[nodiscard]] inline bool on_bound(double x, const Limits& l) {
  return x <= l.lo || x >= l.hi;
}

/// Whether a clamp to `l` changes the free value `x`: the limit binds.
[[nodiscard]] inline bool binds(double x, const Limits& l) {
  return x < l.lo || x > l.hi;
}

/// T y' = K u - y, its output (its state) non-windup limited to `out`
/// and its rate dy/dt to `rate` [1/s].
struct LagSpec {
  double k = 1.0;
  double t_s = 0.0;
  Limits out{};
  Limits rate{};
};

/// A lag's output and the input of its last step (the trapezoidal history).
struct LagState {
  double y = 0.0;
  double u_prev = 0.0;
  bool limited = false;  // an output or rate limit held the step that made y; a freeze does not
};

/// The steady state for input u0: y = K u0 (limits are the caller's check).
[[nodiscard]] inline LagState lag_steady(double u0, double k = 1.0) {
  return {.y = k * u0, .u_prev = u0};
}

// GCC 16 keeps lag_step_into out of line in REPC_A's translation unit by
// its own inlining heuristics (three calls per REPC_A step); forcing it
// inline saves about 30k instructions and 1 % of the cycles of a WECC
// 240-bus step.
#if defined(__GNUC__) || defined(__clang__)
#define DOMMEL_WECC_ALWAYS_INLINE [[gnu::always_inline]]
#else
#define DOMMEL_WECC_ALWAYS_INLINE
#endif

/// One step of dt_s written into
/// `out` field by field; `frozen`
/// holds y. `out` may be `x`. Inline in this header, and writing into the
/// caller's state rather than returning a LagState: GCC built the returned
/// struct on the stack and copied it with 16-byte loads of two 8-byte
/// stores, a store-forwarding stall on every block of the inverter chain.
DOMMEL_WECC_ALWAYS_INLINE inline void lag_step_into(LagState& out, const LagState& x, double u,
                                                    const LagSpec& s, bool frozen, double dt_s,
                                                    Method m) {
  const double y0 = x.y;
  const double u_prev = x.u_prev;
  if (frozen) {
    out.y = y0;
    out.u_prev = u;
    out.limited = false;
    return;
  }
  double y = s.k * u;
  if (s.t_s > kZeroTime) {
    const double free_rate = ((s.k * u) - y0) / s.t_s;
    if ((y0 >= s.out.hi && free_rate > 0.0) || (y0 <= s.out.lo && free_rate < 0.0)) {
      out.y = clamp(y0, s.out);  // held at the bound, which may have moved (LVPL)
      out.u_prev = u;
      out.limited = true;
      return;
    }
    if (m == Method::Trapezoidal) {
      const double a = dt_s / (2.0 * s.t_s);  // trapezoidal
      y = ((y0 * (1.0 - a)) + (s.k * a * (u_prev + u))) / (1.0 + a);
    } else {
      const double b = s.t_s / dt_s;  // backward Euler
      y = ((b * y0) + (s.k * u)) / (b + 1.0);
    }
  }
  const Limits step = require_step_bounds(step_limits(s.rate, dt_s));
  const double dy = clamp(y - y0, step);  // rate limit
  out.y = clamp(y0 + dy, s.out);
  out.u_prev = u;
  out.limited = binds(y - y0, step) || binds(y0 + dy, s.out);
}

/// One step of dt_s; `frozen`
/// holds y.
[[nodiscard]] inline LagState lag_step(const LagState& x, double u, const LagSpec& s, bool frozen,
                                       double dt_s, Method m) {
  LagState next;
  lag_step_into(next, x, u, s, frozen, dt_s, m);
  return next;
}

/// Kp e + x with x' = Ki e, state and output limited to `out`.
struct PiSpec {
  double kp = 0.0;
  double ki = 0.0;
  Limits out{};
};

struct PiState {
  double x = 0.0;
  double e_prev = 0.0;
};

/// What stops the integrator this step besides its own limits: a freeze
/// (REEC_B voltage dip, REPC_A Vfrz) or the REEC_B s2/s3 link.
struct PiGate {
  bool frozen = false;
  bool no_increase = false;
  bool no_decrease = false;
};

[[nodiscard]] inline double pi_output(const PiState& s, double e, const PiSpec& p) {
  return clamp((p.kp * e) + s.x, p.out);
}
/// Whether `p`'s limits act on the PI at state `s` with input `e`: the
/// output's free value Kp e + x clamped, or x on a bound.
[[nodiscard]] inline bool pi_limited(const PiState& s, double e, const PiSpec& p) {
  return binds((p.kp * e) + s.x, p.out) || on_bound(s.x, p.out);
}
[[nodiscard]] inline PiState pi_step(const PiState& s, double e, const PiSpec& p, PiGate gate,
                                     double dt_s, Method m) {
  PiState next{.x = s.x, .e_prev = e};
  const double rate = p.ki * e;
  const bool up_blocked = gate.no_increase || s.x >= p.out.hi;
  const bool down_blocked = gate.no_decrease || s.x <= p.out.lo;
  if (gate.frozen || (rate > 0.0 && up_blocked) || (rate < 0.0 && down_blocked)) {
    return next;
  }
  const double dx = m == Method::Trapezoidal ? 0.5 * dt_s * p.ki * (s.e_prev + e) : dt_s * rate;
  next.x = clamp(s.x + dx, p.out);
  return next;
}

/// `s` with its state clamped into `out` and its input history kept.
/// REEC_D composes pi_step(clamp_state(s,
/// p.out), ...), the WECC memo's non-windup form for limits that move; inside
/// the limits it is the identity, so it differs from the plain PI step alone
/// only for a state left outside limits that moved.
[[nodiscard]] inline PiState clamp_state(const PiState& s, const Limits& out) {
  return {.x = clamp(s.x, out), .e_prev = s.e_prev};
}

/// The table's value at `x`, its end values held
/// outside [v_1, v_m]. Precondition: `c` passed require_vdl.
[[nodiscard]] double vdl_value(const VdlCurve& c, double x);

/// The refusal for a bad table: `NetlistError` "<model>: <name> <reason>"
/// naming the point, unless 2 <= size <= kVdlMaxPoints, every coordinate is finite, v
/// strictly increases, and (with `nonnegative_current`) every i >= 0.
void require_vdl(const VdlCurve& c, bool nonnegative_current, std::string_view model,
                 std::string_view name);

/// The deadline of a duration `t_s` >= 0 started on the solve that ends at
/// `start_s`, start_s + n(T) H with n the count rule
/// on the run's step of record `h_s`. `Error`
/// from the count rule when t_s or h_s is not admissible.
[[nodiscard]] double deadline(double start_s, double t_s, double h_s);

/// Whether the solve ending at `t_s` reaches `deadline_s`: t_s >=
/// deadline_s, or within the engines' off-grid tolerance of it
/// (src/emt/grid_time.hpp), so a deadline is never missed by rounding.
[[nodiscard]] bool reached(double t_s, double deadline_s, double h_s);

/// 0 on [d1, d2] (d1 <= 0 <= d2), else the excess past the nearer edge.
[[nodiscard]] inline double deadband(double x, double d1, double d2) {
  if (x > d2) {
    return x - d2;
  }
  return x < d1 ? x - d1 : 0.0;
}

/// y moves toward u at a rate inside `rate` [1/s].
[[nodiscard]] double ramp_step(double y, double u, const Limits& rate, double dt_s);

/// (1 + s tn)/(1 + s td) as (tn/td) u + (1 - tn/td) z, z a unity lag of td
/// held in `z`; td = 0 (with tn = 0)
/// bypasses. Precondition of `leadlag_output` and `leadlag_step`: td >
/// kZeroTime or tn == 0; the model constructor that takes the parameters
/// refuses the improper td = 0, tn != 0 (this primitive would return u).
struct LeadLagSpec {
  double tn = 0.0;
  double td = 0.0;
};
[[nodiscard]] inline double leadlag_output(const LagState& z, double u, const LeadLagSpec& p) {
  if (p.td <= kZeroTime) {
    return u;
  }
  const double r = p.tn / p.td;
  return (r * u) + ((1.0 - r) * z.y);
}
inline void leadlag_step_into(LagState& out, const LagState& z, double u, const LeadLagSpec& p,
                              double dt_s, Method m) {
  if (p.td <= kZeroTime) {
    out.y = u;
    out.u_prev = u;
    out.limited = false;
    return;
  }
  lag_step_into(out, z, u, LagSpec{.k = 1.0, .t_s = p.td}, false, dt_s, m);
}
[[nodiscard]] inline LagState leadlag_step(const LagState& z, double u, const LeadLagSpec& p,
                                           double dt_s, Method m) {
  LagState next;
  leadlag_step_into(next, z, u, p, dt_s, m);
  return next;
}

/// How far an initial value may sit outside a limit [pu] and still count as
/// on it. A choice by Dommel, not a documented value: the chain from the
/// power-flow phasors to the initial commands is a few tens of floating-point
/// operations on magnitudes of order 1, so its rounding is of order 1e-15,
/// three orders below.
inline constexpr double kLimitTolPu = 1e-12;

/// The limits of a range and their names, for the message of `require_within`.
struct NamedRange {
  double lo = 0.0;
  double hi = 0.0;
  std::string_view lo_name;
  std::string_view hi_name;
};

/// Initial-state check: `SolverError` "<model>: <what> is <v>, outside
/// [<lo_name>, <hi_name>] = [<lo>, <hi>]" unless lo - kLimitTolPu <= v <= hi +
/// kLimitTolPu (NaN fails).
void require_within(double v, const NamedRange& r, std::string_view model, std::string_view what);

/// Parameter checks of the model constructors: `NetlistError`
/// "<model>: <name> must be >= 0, got <v>" and the like.
void require_finite(double v, std::string_view model, std::string_view name);
void require_nonnegative(double v, std::string_view model, std::string_view name);
void require_positive(double v, std::string_view model, std::string_view name);
void require_below(double lo, double hi, std::string_view model, std::string_view lo_name,
                   std::string_view hi_name);
void require_deadband(double d1, double d2, std::string_view model, std::string_view d1_name,
                      std::string_view d2_name);

/// A parameter's value and the name its refusal carries.
struct NamedValue {
  double value = 0.0;
  std::string_view name;
};

/// `require_finite` on every entry of `fields`, in order: the models list
/// the parameters whose other checks would let an infinity through.
void require_all_finite(std::span<const NamedValue> fields, std::string_view model);

}  // namespace dommel::control::wecc
