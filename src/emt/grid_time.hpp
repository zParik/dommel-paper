#pragma once

// The grid-time rule both engines share: how many steps a run of length
// t_end takes at step dt, which step an event time snaps to, how far past
// the last step events are still collected, and when a requested event time
// counts as off grid (and so appears in Simulator::snapped_events()). The
// EMT engine (src/emt/simulator.cpp, src/emt/circuit.cpp) uses these
// functions and the RMS engine (src/rms/) uses them too, so an
// RMS-against-EMT difference is never a difference in step count or event
// timing.

#include "dommel/emt/snapped_event.hpp"
#include "dommel/errors.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <string>
#include <vector>

namespace dommel::emt::detail {

/// Tolerance on t_end/dt before the ceiling is taken, in steps. A t_end that
/// is a whole multiple N of dt in decimal (6.0 s at 50e-6 s, 8e-3 s at 1e-6 s)
/// need not divide exactly in binary: the two decimals are each rounded to
/// a double (relative error at most u = 2^-53) and the quotient is rounded
/// once more, so fl(t_end)/fl(dt) can sit up to 3u relative, 1.5 to 3 ulp,
/// above N (measured one ulp: 8e-3 / 1e-6 = 8000.0000000000009), and a plain
/// ceiling would add a step. 3 ulp of the quotient is below 1e-9 for N below
/// 2^21 (ulp 2^-32 there), and one ulp is below it up to 2^23, so subtracting
/// 1e-9 absorbs that rounding for every shipped case; a t_end past a grid time
/// by more than 1e-9 dt gets the extra step. Known limit (pre-existing, the
/// EMT engine's expression since its first release): from N = 2^23 on, 1e-9 is
/// below half an ulp of the quotient, the subtraction rounds away and a
/// decimal multiple whose quotient lands above N would get N + 1 steps. No
/// shipped case does: 5000 / 50e-6 = 1e8 exactly.
/// A rule that rounds to the nearest
/// integer when |N dt - t_end| is within the tolerance would remove the limit;
/// it is a behaviour change and not made here.
inline constexpr double kStepCountToleranceSteps = 1e-9;

/// Off-grid tolerance relative to the step size: |te - k h| <= 1e-9 h is on
/// grid whatever te's magnitude, so decimal step sizes (50e-6) that are not
/// representable never report their own grid times as snapped.
inline constexpr double kOffGridToleranceOfStep = 1e-9;

/// Off-grid tolerance relative to te's own precision: at large te (many
/// steps) the product k h carries rounding of a few ulp(te), so a bound of
/// 4 ulp(te) keeps the report free of false positives at any step count.
inline constexpr double kOffGridToleranceUlps = 4.0;

/// Steps of a run of length `t_end` at step `dt` (both validated by
/// validate_step_options): ceil(t_end/dt - kStepCountToleranceSteps). A
/// t_end that is not a multiple of dt rounds up, so the recorded window
/// always covers [0, t_end].
[[nodiscard]] inline std::size_t step_count(double t_end, double dt) {
  return static_cast<std::size_t>(std::ceil(t_end / dt - kStepCountToleranceSteps));
}

/// The step options every engine accepts: dt positive and finite, t_end
/// finite and at least one step. NetlistError otherwise, naming the value.
inline void validate_step_options(double dt, double t_end) {
  if (!std::isfinite(dt) || dt <= 0.0) {
    throw NetlistError("options: dt must be positive and finite, got " + std::to_string(dt));
  }
  if (!std::isfinite(t_end) || t_end < dt) {
    throw NetlistError("options: t_end must be finite and >= dt, got t_end = " +
                       std::to_string(t_end) + ", dt = " + std::to_string(dt));
  }
}

/// Latest event time considered for a run of `n_steps` steps of `h`: half a
/// step past the last grid time, so an event that rounds down onto step
/// n_steps is never missed when t_end is not a multiple of h.
[[nodiscard]] inline double event_window(double h, std::size_t n_steps) {
  return static_cast<double>(n_steps) * h + h / 2.0;
}

/// Grid step an event at time `te` >= 0 snaps to: round(te/h).
[[nodiscard]] inline std::size_t snap_step(double te, double h) {
  return static_cast<std::size_t>(std::llround(te / h));
}

/// One ulp of `x` (x >= 0): the gap to the next representable double,
/// scaling with the magnitude of `x` itself rather than a fixed epsilon.
[[nodiscard]] inline double ulp(double x) {
  return std::nextafter(x, std::numeric_limits<double>::infinity()) - x;
}

/// The grid time of step `k`: k h, the one expression every report of a
/// snapped event and every off-grid test uses.
[[nodiscard]] inline double grid_time(std::size_t k, double h) {
  return static_cast<double>(k) * h;
}

/// Whether an event requested at `te` >= 0 lies more than
/// max(kOffGridToleranceOfStep h, kOffGridToleranceUlps ulp(te)) from the
/// grid time snap_step(te, h) h it is moved to. Relative to the step size and
/// to te's own representable precision, so the report stays free of false
/// positives from floating-point rounding of k h at both small and large
/// step counts.
[[nodiscard]] inline bool is_off_grid(double te, double h) {
  const double grid = grid_time(snap_step(te, h), h);
  const double tolerance = std::max(kOffGridToleranceOfStep * h, kOffGridToleranceUlps * ulp(te));
  return std::abs(te - grid) > tolerance;
}

/// Step ratios at or above 2^52 are refused before they are rounded to a
/// step count. Below it every double ratio rounds to its nearest integer
/// exactly; the window's index arithmetic needs M
/// below 2^53, and the transducers' byte bound refuses far smaller ratios anyway.
inline constexpr double kMaxWholeMultiple = 4503599627370496.0;  // 2^52

/// The rule "H is an integer multiple M >= 1 of dt", the one a paired run's
/// perturbations (cyber::make_grid), the transducers, the monitors and the
/// relays (protection::common_stride) and the one-cycle transducers' period
/// (protection::samples_per_cycle) all read: both steps positive, H on the
/// dt grid by is_off_grid's rule, H / dt below kMaxWholeMultiple and M =
/// snap_step(H, dt) at least 1. M when they hold, else empty; the caller
/// names the steps in its refusal.
[[nodiscard]] inline std::optional<std::size_t> whole_multiple(double h, double dt) {
  if (!(h > 0.0) || !(dt > 0.0) || !(h / dt < kMaxWholeMultiple) || is_off_grid(h, dt)) {
    return std::nullopt;
  }
  const std::size_t m = snap_step(h, dt);
  if (m == 0) {
    return std::nullopt;
  }
  return m;
}

/// The rule "t_end lies on the H grid": a run of `n_steps` steps of dt with
/// H = M dt (`m`, from whole_multiple) ends on a step of H when n_steps =
/// M n_H, n_H = step_count(t_end, H), so both fidelities of a paired run,
/// and the monitors' grid, read the same last sample. n_H when it holds,
/// else empty.
[[nodiscard]] inline std::optional<std::size_t> steps_on_grid(std::size_t n_steps, std::size_t m,
                                                              double t_end, double h) {
  const std::size_t n_h = step_count(t_end, h);
  if (n_steps != m * n_h) {
    return std::nullopt;
  }
  return n_h;
}

/// Appends to `out` the report of an event of `element` requested at `te`
/// when it lies inside event_window, snaps to a step of the run and is off
/// the grid: the one rule behind both engines' Simulator::snapped_events(),
/// so a request is reported, or not, the same way at either fidelity.
inline void report_snapped(const std::string& element, double te, double h, std::size_t n_steps,
                           std::vector<SnappedEvent>& out) {
  if (te > event_window(h, n_steps)) {
    return;
  }
  const std::size_t k = snap_step(te, h);
  if (k <= n_steps && is_off_grid(te, h)) {
    out.push_back(SnappedEvent{.element = element, .requested = te, .grid = grid_time(k, h)});
  }
}

/// Sorts `values` and drops the duplicates: the form every collection of
/// event steps (and of event times, src/emt/waveform.cpp) takes, so a step
/// reached by several events is one event step.
template <class T>
void sorted_unique(std::vector<T>& values) {
  std::ranges::sort(values);
  const auto dup = std::ranges::unique(values);
  values.erase(dup.begin(), dup.end());
}

}  // namespace dommel::emt::detail
