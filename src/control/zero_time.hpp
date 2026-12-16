#pragma once

namespace dommel::control {

/// Time constants and coefficients at or below this are treated as exactly
/// zero: a record's intentionally-zero field (e.g. T4 = 0) rather than a
/// rounding artefact. Chosen, not derived: the smallest nonzero T* in the
/// IEEE 9-bus dynamics data is 0.02 s and so is the smallest nonzero time
/// constant in the WECC test parameters, so 1e-9 is seven orders below any
/// value the data carries.
inline constexpr double kZeroTime = 1e-9;

/// Whether the time constant `t_s` is algebraic: at or below kZeroTime, so the
/// block passes its input with no state between (false for NaN).
[[nodiscard]] constexpr bool is_algebraic(double t_s) noexcept {
  return t_s <= kZeroTime;
}

}  // namespace dommel::control
