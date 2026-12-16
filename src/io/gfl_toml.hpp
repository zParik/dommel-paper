#pragma once

// One [[ibr_gfl]] table of a dynamics file (grid::GflDynamics),
// read by the dynamics reader (grid_case_toml.cpp).
// Internal.

#include "dommel/grid/dynamics.hpp"

#include <toml++/toml.hpp>

#include <string_view>

namespace dommel::io::detail {

/// The record of the [[ibr_gfl]] table `t` with its origin, the table's
/// "<file>:<line>". Strict keys:
/// bus, id, optional mbase, and the tables filter, converter,
/// dc, current, limiter, outer, optional ride_through, and pll. A key of
/// the wrong type, an unknown or missing key, and a grid-side inductor
/// (`Xg` in the filter table) are NetlistErrors "<file>:<line>:
/// <reason>" at the key; then control::check_gfl_params with the record's
/// GflDynamics::who().
[[nodiscard]] grid::GflDynamics read_gfl(const toml::table& t, std::string_view source_name);

/// The `pll` table of an [[ibr]] or [[ibr_gfl]] record: Kp, Ki.
[[nodiscard]] control::PllParams read_pll(const toml::table& t, std::string_view source_name);

}  // namespace dommel::io::detail
