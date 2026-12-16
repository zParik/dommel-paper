#pragma once

#include <cstdint>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

namespace dommel {

/// Constant value.
struct Dc {
  double value;
};

/// 0 for t < t0, amplitude for t >= t0.
struct Step {
  double amplitude;
  double t0;
};

/// amplitude * sin(2*pi*freq_hz*t + phase_rad) + offset.
struct Sine {
  double amplitude;
  double freq_hz;
  double phase_rad = 0.0;
  double offset = 0.0;
};

/// 0 for t < t0, slope*(t - t0) for t >= t0.
struct Ramp {
  double slope;
  double t0;
};

/// Piecewise-linear source: (t, value) points, t nondecreasing. A time that
/// appears twice encodes a vertical (instantaneous) jump. Holds the first
/// value before the first point and the last value after the last point.
struct Pwl {
  std::vector<std::pair<double, double>> points;
};

using Waveform = std::variant<Dc, Step, Sine, Ramp, Pwl>;

/// Value of `w` at time `t`, right-continuous: the value at t+.
[[nodiscard]] double evaluate(const Waveform& w, double t);

/// What a source waveform is taken to have done before the run starts at
/// t = 0.
enum class BeforeStart : std::uint8_t {
  /// Zero for t < 0: the run starts from the zero state (the default).
  Zero,
  /// Followed its own formula for t < 0 too: the run starts from a steady
  /// state (set by initial phasors) that already contains the source. The
  /// formula for t < 0 is the same expression as for t >= 0: a Dc keeps its
  /// value, a Step with t0 < 0 is already at its amplitude (t0 >= 0: still
  /// 0), a Sine runs its sinusoid, a Ramp with t0 < 0 is already rising
  /// (t0 >= 0: still 0), a PWL interpolates / holds its points.
  Formula,
};

/// Left limit of `w` at `t`: the value at t-. For t <= 0 it depends on
/// `before`: 0 under BeforeStart::Zero (zero initial state), the formula's
/// own left limit under BeforeStart::Formula. Equals evaluate() wherever `w`
/// is continuous; at a jump (Step at t0, PWL vertical pair, and under Zero a
/// nonzero value at t = 0) it is the pre-jump value.
[[nodiscard]] double evaluate_left(const Waveform& w, double t,
                                   BeforeStart before = BeforeStart::Zero);

/// Jump times of `w` in [0, t_end], sorted and unique: t = 0 whenever
/// evaluate(w, 0) != evaluate_left(w, 0, before) -- under BeforeStart::Zero
/// that is whenever evaluate(w, 0) != 0; under BeforeStart::Formula only a
/// Step with t0 == 0 or a PWL vertical pair at 0 (a waveform continuous at 0
/// is no event) -- plus a Step's t0 > 0 and every PWL vertical pair at t > 0.
/// A PWL's first point is not a jump (its value is held before it); slope
/// changes are not jumps.
[[nodiscard]] std::vector<double> discontinuities(const Waveform& w, double t_end,
                                                  BeforeStart before = BeforeStart::Zero);

/// Throws `NetlistError` if `w` is malformed: any non-finite parameter
/// (NaN or infinity in any field or PWL point), or a PWL with no points,
/// decreasing times or a time repeated more than twice. `owner` names the
/// element the waveform belongs to, for the error message.
void validate(const Waveform& w, std::string_view owner);

}  // namespace dommel
