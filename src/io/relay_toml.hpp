#pragma once

// One [[relay]] table of a grid case (protection::RelayParams),
// read by the grid case reader
// (grid_case_toml.cpp). Internal.

#include "dommel/protection/params.hpp"

#include <toml++/toml.hpp>

#include <optional>
#include <string>
#include <string_view>

namespace dommel::io::detail {

/// The record of the [[relay]] table `t` with its origin, the table's
/// "<file>:<line>". Strict keys: device and kind ("generator" | "inverter")
/// and bus (required); breaker_time_s; under_pu, under_s, over_pu, over_s,
/// f_under_hz, f_under_s, f_over_hz, f_over_s; rocof_max_hz_per_s and
/// rocof_signal ("f_meas" | "f_bus") and clearance_s (with "f_bus"; an
/// inverter's); curve_kappa (a generator's). Then protection::validate.
/// NetlistError "<file>:<line>: <reason>" at the key for a type, and with
/// the record's origin for a rule.
[[nodiscard]] protection::RelayParams read_relay(const toml::table& t,
                                                 std::string_view source_name);

/// The generator "<bus>_<id>" names: its bus and id. `NetlistError`
/// through protection::refuse(p) for a name of another form.
struct GeneratorName {
  int bus = 0;
  std::string id;
};
[[nodiscard]] GeneratorName generator_of(const protection::RelayParams& p);
/// The bus and id of a "<bus>_<id>" device name, nullopt for another form.
[[nodiscard]] std::optional<GeneratorName> generator_named(std::string_view device);

}  // namespace dommel::io::detail
