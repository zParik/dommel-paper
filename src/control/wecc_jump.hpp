#pragma once

// Which jumps of a WECC inverter's signals and fields reach its network
// injection at the same instant:
// a jump at t_k^+ that meets no state on some path to REGC_A's output
// currents moves the injection at t_k^+, a network event; one that meets a
// state on every path does not. Derived from the blocks' structure under
// the record's own parameters: a lag passes a jump of its input only when
// it is algebraic (T at or below kZeroTime), a PI only through a nonzero
// proportional gain, a lead-lag only through a nonzero numerator, a rate
// limit only on an unbounded side, and a bound (a clamp, a non-windup
// limit) passes a jump of itself, since it acts on the output even over a
// step of zero length.

#include "dommel/control/params.hpp"

#include "control/wecc_liveness.hpp"

#include <string_view>

namespace dommel::control {

/// Whether a jump of the tap at chain signal `s` reaches the injection of
/// an inverter with record `p` without a state.
[[nodiscard]] bool signal_jumps_injection(ChainSignal s, const WeccIbrParams& p);

/// Whether a parameter change of field `name` (a member path of
/// wecc_fields()) reaches the injection without a state. `Error` naming
/// the field when it is not one of wecc_fields().
[[nodiscard]] bool field_jumps_injection(std::string_view name, const WeccIbrParams& p);

}  // namespace dommel::control
