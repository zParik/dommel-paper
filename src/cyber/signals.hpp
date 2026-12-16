#pragma once

// Which side taps each cyber::Signal, and the one count of the signals that
// every table over them is checked against. The switch below names every enumerator and has no
// default, so -Wswitch, an error under -Werror, refuses an enumerator added to Signal until it is
// placed here; kSignalCount is derived from the same switch over every value the underlying type
// can hold, so naming a new enumerator here changes the count and every table sized or checked
// against it must follow (src/cyber/target.hpp, src/cyber/params.cpp,
// src/io/perturbation_toml.cpp).

#include "dommel/cyber/params.hpp"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <type_traits>

namespace dommel::cyber {

/// The side whose taps hold a signal: the WECC inverter's chain, a GENROU
/// machine's controls or the GFL-AVG inverter's controller.
enum class TapSide : std::uint8_t { Chain, Machine, Gfl };

/// The side that taps `s`, or empty for a value no enumerator names.
[[nodiscard]] constexpr std::optional<TapSide> tap_side(Signal s) {
  // #lizard forgives: one case label per enumerator is the point of this
  // switch (its complexity is the enumerator count; it is the check).
  switch (s) {
    case Signal::Vt:
    case Signal::P:
    case Signal::Q:
    case Signal::Freq:
    case Signal::Pref:
    case Signal::Qext:
    case Signal::Ipcmd:
    case Signal::Iqcmd:
    case Signal::PlantPref:
    case Signal::Qref:
      return TapSide::Chain;
    case Signal::VtExc:
    case Signal::Efd:
    case Signal::Vref:
    case Signal::GovPref:
      return TapSide::Machine;
    case Signal::GflVdc:
    case Signal::GflIp:
    case Signal::GflIq:
    case Signal::GflVd:
    case Signal::GflVq:
    case Signal::GflP:
    case Signal::GflQ:
    case Signal::GflVm:
    case Signal::GflPllVq:
    case Signal::GflIpcmd:
    case Signal::GflIqcmd:
    case Signal::GflMd:
    case Signal::GflMq:
    case Signal::GflPref:
    case Signal::GflQref:
    case Signal::GflVdcRef:
      return TapSide::Gfl;
  }
  return std::nullopt;
}

/// The number of values of Signal's underlying type that tap_side names:
/// every one of them, not up to an assumed last enumerator.
[[nodiscard]] constexpr std::size_t count_signals() {
  using U = std::underlying_type_t<Signal>;
  std::size_t n = 0;
  for (std::size_t v = 0; v <= std::numeric_limits<U>::max(); ++v) {
    n += tap_side(static_cast<Signal>(v)).has_value() ? std::size_t{1} : std::size_t{0};
  }
  return n;
}

/// The count of Signal's enumerators, which the tables over them use.
inline constexpr std::size_t kSignalCount = count_signals();

/// Whether the named values are 0 to kSignalCount - 1, so a table indexed
/// by a signal's value holds every one of them and nothing else.
[[nodiscard]] constexpr bool signals_are_contiguous() {
  for (std::size_t v = 0; v < kSignalCount; ++v) {
    if (!tap_side(static_cast<Signal>(v))) {
      return false;
    }
  }
  return true;
}
static_assert(signals_are_contiguous(), "cyber::Signal's enumerators must be 0 to the count - 1");

}  // namespace dommel::cyber
