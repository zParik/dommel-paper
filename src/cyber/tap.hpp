#pragma once

// A tap: what one injector does to one signal for one solve.
// The device chains both engines step
// (devices::WeccChain, devices::GenrouControls) take a span of taps, one per
// signal point, and apply each with apply(); an empty span is no tap at all.
// The banks write the taps before each solve from the solve's target index
// and the accepted history (cyber/injector.hpp), so every evaluation of one
// solve's map sees the same tap.

#include "dommel/errors.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <string>

namespace dommel::cyber {

/// The value a tap gives the signal x for one solve: None returns x
/// itself with no arithmetic, Add x + value, Replace value, Blend
/// weight x + value (the replay's (1 - lambda) x + lambda x_rep with both
/// factors fixed before the solve).
struct Tap {
  enum class Mode : std::uint8_t { None, Add, Replace, Blend };
  Mode mode = Mode::None;
  double value = 0.0;
  double weight = 0.0;
};

[[nodiscard]] inline double apply(const Tap& t, double x) {
  switch (t.mode) {
    case Tap::Mode::None:
      return x;
    case Tap::Mode::Add:
      return x + t.value;
    case Tap::Mode::Replace:
      return t.value;
    case Tap::Mode::Blend:
      return (t.weight * x) + t.value;
  }
  throw Error("cyber::apply: unreachable Tap::Mode value");
}

/// The tapped value of signal `index` in a device's tap span: x itself for an
/// empty span (the device carries no injector), else apply() of its tap.
/// Per-step code; the span's size is checked once per step by the device.
[[nodiscard]] inline double tapped(std::span<const Tap> taps, std::size_t index, double x) {
  // NOLINTNEXTLINE(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
  return taps.empty() ? x : apply(taps[index], x);
}

/// The offset a reference tap adds to the reference a block's step reads
/// (a set-point or a ramp on a reference is an Add, the stored
/// reference stays as it is): 0 for an empty span or a None tap. `Error` for
/// any other mode, which the device checks refuse on a reference
/// (cyber::check_on_inverter, check_on_machine).
[[nodiscard]] inline double reference_offset(std::span<const Tap> taps, std::size_t index) {
  if (taps.empty()) {
    return 0.0;
  }
  // NOLINTNEXTLINE(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
  const Tap& t = taps[index];
  switch (t.mode) {
    case Tap::Mode::None:
      return 0.0;
    case Tap::Mode::Add:
      return t.value;
    case Tap::Mode::Replace:
    case Tap::Mode::Blend:
      break;
  }
  throw Error(
      "cyber::reference_offset: a reference tap adds an offset (a set-point or a ramp); a delay "
      "or a replay of a reference is refused");
}

/// The machine control signals in a GENROU
/// machine's tap span (devices::GenrouControls::step), in cyber::Signal's order
/// of them.
enum class MachineSignal : std::uint8_t { VtExc, Efd, Vref, GovPref };
inline constexpr std::size_t kMachineSignals = static_cast<std::size_t>(MachineSignal::GovPref) + 1;

/// `Error` naming `device` unless `taps` is empty or holds one tap per
/// signal point (`points` of them): a short span would read past its end.
inline void require_tap_span(std::span<const Tap> taps, std::size_t points, const char* device) {
  if (!taps.empty() && taps.size() != points) {
    throw Error(std::string(device) + ": a tap span holds one tap per signal point (" +
                std::to_string(points) + ") or none, got " + std::to_string(taps.size()));
  }
}

}  // namespace dommel::cyber
