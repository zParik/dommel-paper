#pragma once

#include <cstdint>
#include <string_view>

namespace dommel::emt {

/// The damped step a network event step takes under Options::cda.
/// FourStage: the CDA pair and two more
/// backward-Euler h/2 solves at t_{k+1} on the same matrix, a stiffly
/// accurate SDIRK of order 2 with R(z) = (1 - z) / (1 - z/2)^4.
/// CdaPair: the two backward-Euler half steps alone (Marti and Lin 1989),
/// first order in a lossless mode; kept for comparison.
enum class EventStep : std::uint8_t { FourStage, CdaPair };

/// The name a case file and the command line give `e`: "four_stage" or
/// "cda_pair".
[[nodiscard]] constexpr std::string_view event_step_name(EventStep e) {
  return e == EventStep::FourStage ? "four_stage" : "cda_pair";
}

}  // namespace dommel::emt
