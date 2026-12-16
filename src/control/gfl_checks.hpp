#pragma once

// The parameter rules of one GFL-AVG inverter.
// The dynamics reader runs check_gfl_params
// when it reads an [[ibr_gfl]] record and the case reader runs
// check_gfl_delay when it knows the EMT step, so one copy of each rule and
// each message exists. Each refusal is a NetlistError that begins with
// `who`, the caller's "<file>:<line>: ibr_gfl at bus <b> id '<id>'", then
// names the field by its record key, its value and the rule.

#include "dommel/control/params.hpp"

#include <string_view>

namespace dommel::control {

/// Every rule that needs only the record: the filter, the converter's
/// clamps, the DC side, the current loop, the limiter, the outer loops, the
/// ride-through block and the PLL, in that order.
void check_gfl_params(const GflParams& p, std::string_view who);

/// The same rules for a changed parameter set of a parameter change,
/// except k_ff <= 1: an attack may
/// leave the record's [0, 1].
void check_gfl_changed(const GflParams& p, std::string_view who);

/// T_d >= dt_s, the EMT step, exactly (no tolerance, as the Bergeron line's
/// tau >= dt).
void check_gfl_delay(const GflParams& p, double dt_s, std::string_view who);

/// With a chopper, its discharge time constant T_dc r_ch at or above
/// half the step `dt_s` the chain steps the DC link at (h at EMT, h_R at
/// RMS), where the trapezoid's discrete pole (1 - g) / (1 + g), g = dt_s /
/// (2 T_dc r_ch), stops alternating. Nothing without a chopper.
void check_gfl_chopper_step(const GflParams& p, double dt_s, std::string_view who);

/// In DC mode "power", Vuv at or above the
/// control-loss bound |V_conv0| / M_max of the start's operating point
/// (|V_conv0| [pu] the converter voltage at rest, u = 1). Below it the
/// modulator saturates before the trip can act. The store runs it at the
/// start, where V_conv0 is known; NetlistError beginning with `who`, naming
/// the bound, otherwise.
void check_dc_trip_bound(const GflParams& p, double v_conv0_pu, std::string_view who);

}  // namespace dommel::control
