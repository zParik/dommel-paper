#pragma once

// An angle's continuation from one sample to the next with the same bytes
// on every platform: only subtraction, division,
// multiplication and nearbyint, each exact or correctly rounded under the
// default rounding mode. Shared by the EMT and RMS inverter stores' vang
// probe (src/devices/wecc_ibr.cpp, src/rms/wecc_ibr_rms.cpp).

#include <cmath>
#include <numbers>

namespace dommel::util {

/// `raw_rad` moved by the whole number of turns that brings it within pi
/// of `prev_rad`, the angle's previous sample: an angle given modulo 2 pi
/// (an atan2) made continuous, as long as it moves by less than pi between
/// samples. Exactly `raw_rad` when it already lies within pi of `prev_rad`
/// (to the rounding of the quotient at the half-turn boundary).
[[nodiscard]] inline double unwrapped(double prev_rad, double raw_rad) {
  constexpr double kTurnRad = 2.0 * std::numbers::pi;
  const double turns = std::nearbyint((raw_rad - prev_rad) / kTurnRad);
  return turns == 0.0 ? raw_rad : raw_rad - (turns * kTurnRad);
}

}  // namespace dommel::util
