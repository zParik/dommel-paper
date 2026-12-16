#pragma once

#include <cstdint>
#include <string_view>

namespace dommel::emt {

/// The companions' step. Off: every
/// inductive and capacitive companion of a step of size D is built at D.
/// Exact: at (2 / w0) tan(w0 D / 2), w0 the steady-state frequency, so each
/// is exact at w0 at every step size the run takes, the run's h and each
/// refinement window's h / r. Needs set_steady_state() or
/// set_initial_phasors().
enum class Prewarp : std::uint8_t { Off, Exact };

/// The name a case file and the command line give `p`: "off" or "exact".
[[nodiscard]] constexpr std::string_view prewarp_name(Prewarp p) {
  return p == Prewarp::Off ? "off" : "exact";
}

}  // namespace dommel::emt
