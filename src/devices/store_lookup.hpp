#pragma once

// What the device stores (genrou.cpp, zip_load.cpp, wecc_ibr.cpp) share to
// read their records and answer probes: the SI factors of the records'
// engineering units, the lookup of a device by name, and the binding of a
// probe kind to the double that holds its value; and the lookup of one
// store kind among a simulator's stores. Allocation-free.

#include "emt/device.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <iterator>
#include <memory>
#include <optional>
#include <ranges>
#include <span>
#include <string_view>

namespace dommel::devices {

inline constexpr double kVPerKv = 1e3;    // records give voltages in kV
inline constexpr double kVaPerMva = 1e6;  // records give powers in MVA

/// Index of the first record in `records` whose `name` is `name`.
template <class Records>
[[nodiscard]] std::optional<std::size_t> index_by_name(const Records& records,
                                                       std::string_view name) {
  const auto it = std::ranges::find_if(records, [&](const auto& r) { return r.name == name; });
  if (it == std::ranges::end(records)) {
    return std::nullopt;
  }
  return static_cast<std::size_t>(std::ranges::distance(std::ranges::begin(records), it));
}

/// The first store of kind `Store` among `stores` (a simulator's, emt::
/// detail::SimulatorRtAccess::device_stores), or null when none is.
template <class Store>
[[nodiscard]] Store* store_of_kind(
    std::span<const std::unique_ptr<emt::detail::DeviceStore>> stores) {
  for (const auto& s : stores) {
    if (auto* store = dynamic_cast<Store*>(s.get())) {
      return store;
    }
  }
  return nullptr;
}

/// Whether `kind` is one of a store's probe kinds.
template <std::size_t N>
[[nodiscard]] bool has_kind(const std::array<std::string_view, N>& kinds, std::string_view kind) {
  return std::ranges::find(kinds, kind) != kinds.end();
}

/// Points `target` at values[k] for the k with kinds[k] == kind and returns
/// true; returns false if `kind` is none of `kinds`.
template <std::size_t N>
bool bind_probe(const std::array<std::string_view, N>& kinds,
                const std::array<const double*, N>& values, std::string_view kind,
                emt::detail::ProbeTarget& target) {
  const auto it = std::ranges::find(kinds, kind);
  if (it == kinds.end()) {
    return false;
  }
  target.value = values.at(static_cast<std::size_t>(it - kinds.begin()));
  return true;
}

}  // namespace dommel::devices
