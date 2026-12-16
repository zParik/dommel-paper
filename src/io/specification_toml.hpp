#pragma once

// One [[specification]] table of a grid case (stl::Params),
// read by
// the grid case reader (grid_case_toml.cpp). Internal.

#include "dommel/grid/dynamics.hpp"
#include "dommel/stl/params.hpp"

#include <toml++/toml.hpp>

#include <optional>
#include <string_view>

namespace dommel::io::detail {

/// The record of the [[specification]] table `t` with its origin, the
/// table's "<file>:<line>". Strict keys: name and template (required);
/// t_a_s, t_b_s, machines, inverters, buses (every template); f_lo_hz,
/// f_hi_hz (frequency_band); rocof_max_hz_per_s, t_r_s, clearance_s (rocof;
/// clearance_s on a rocof record with buses only); under_pu,
/// under_s, over_pu, over_s (envelope); resolution (rocof, envelope);
/// signal, zeta_min, f_m_hz, t_w_s, eps_hz, eps_pu, t_ref_s (damping); a
/// key of another template is refused
/// by stl::validate, naming its template. A vt_fund damping record without
/// `buses` takes every [[ibr]] record's bus of `dynamics` (in file order,
/// each once). Then stl::validate. NetlistError "<file>:<line>: <reason>"
/// at the key for a type, at the table for a rule.
[[nodiscard]] stl::Params read_specification(const toml::table& t, std::string_view source_name,
                                             const std::optional<grid::Dynamics>& dynamics);

}  // namespace dommel::io::detail
