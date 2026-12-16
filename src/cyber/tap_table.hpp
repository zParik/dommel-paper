#pragma once

// The taps of one device store: per device one
// tap per signal point, and whether any of them is installed. Each store
// that takes signal injectors (GENROU and the WECC inverter, at either
// fidelity) holds one table; prepare() sizes it and hands the bank a pointer
// to each installed tap (install), and each step reads a device's span
// (of), empty for a device without an injector so its chain does no tap
// arithmetic at all.

#include "cyber/tap.hpp"

#include <array>
#include <cstddef>
#include <span>
#include <vector>

namespace dommel::cyber {

template <std::size_t Points>
class TapTable {
 public:
  /// prepare(): `devices` devices, every tap None and none installed.
  /// Allocates.
  void clear(std::size_t devices) {
    taps_.assign(devices, {});
    tapped_.assign(devices, 0);
  }

  /// The tap of signal point `point` of device `d`, marked installed, at an
  /// address stable until the next clear(). prepare() only;
  /// std::out_of_range for a device or a point outside the table.
  [[nodiscard]] Tap* install(std::size_t d, std::size_t point) {
    tapped_.at(d) = 1;
    return &taps_.at(d).at(point);
  }

  /// Whether device `d` has an injector's tap installed. Unchecked, as of().
  [[nodiscard]] bool tapped(std::size_t d) const {
    // NOLINTNEXTLINE(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
    return tapped_[d] != 0;
  }
  /// Device `d`'s taps for one step: one per signal point once an injector
  /// is installed on it, else empty. Per-step code, unchecked: `d` is below
  /// the devices of the last clear().
  [[nodiscard]] std::span<const Tap> of(std::size_t d) const {
    // NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
    return tapped_[d] != 0 ? std::span<const Tap>(taps_[d]) : std::span<const Tap>{};
    // NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
  }

 private:
  std::vector<std::array<Tap, Points>> taps_;
  std::vector<char> tapped_;  // per device: a tap is installed, step with taps_
};

}  // namespace dommel::cyber
