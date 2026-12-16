#pragma once

// The parameter checks of one WECC inverter that no single block can make,
// because each needs more than one block's record: the lag-free chains
// (REGC_A's Tg against REEC_B's and REPC_A's time constants and gains), REPC_A's
// line-drop compensation behind the measurement lag, the lag's domain and its
// lower bound at REGC_A's Tfltr.
// The Netlist runs them when the record is added and devices::WeccChain
// when it is constructed, so one copy of each rule and each message exists.

#include "dommel/control/params.hpp"

#include <string_view>

namespace dommel::control {

/// Throws `NetlistError` naming the inverter `name` and the rule, in this
/// order: a measurement lag `tvm_s` that is not finite or is negative;
/// a chain from the terminal measurements to the current commands without a
/// lag; REPC_A VcompFlag = 1 with a measurement lag; a
/// measurement lag below REGC_A's Tfltr. A time constant at or below
/// kZeroTime counts as 0. The blocks' own parameter checks are their
/// constructors'.
void check_wecc_chain(const WeccIbrParams& p, std::string_view name);

/// The explicit loop of REGC_A's low-voltage active current gain
/// through the terminal is stable on its single axis only when its gain
/// kappa stays below 1.
inline constexpr double kLvacmLoopGainMax = 1.0;

/// kappa = Imax b c / (Lvpnt1 - Lvpnt0), with b = h/(2T) the bound on
/// the one-step feedthrough of the lag the gain reads at every step at
/// or below h (T = tvm_s with a measurement lag, else REGC_A's Tfltr), `c_pu`
/// the terminal's step-scale impedance in pu of the inverter base and `h_s` the
/// run's step. `p` passed the blocks' own checks (Lvpnt0 < Lvpnt1, Imax > 0,
/// T above kZeroTime).
[[nodiscard]] double lvacm_loop_gain(const WeccIbrParams& p, double c_pu, double h_s);

/// Throws `NetlistError` naming the inverter `name`, Lvpnt1 - Lvpnt0, c,
/// kappa and the bound when lvacm_loop_gain(p, c_pu, h_s) is at or above
/// kLvacmLoopGainMax.
void check_lvacm_loop(const WeccIbrParams& p, std::string_view name, double c_pu, double h_s);

}  // namespace dommel::control
