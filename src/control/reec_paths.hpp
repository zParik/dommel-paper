#pragma once

// The reactive and active paths that REEC_B and REEC_D share:
// Qsel and Qlim, the Q PI, Vsel, the voltage PI, the Iq lag, the Pref ramp,
// Pord and the free active current. The two models differ in what the
// voltage PI reads and where the dip is tested, so both come in as
// arguments: REEC_B passes Vt_filt and its dip on the unfiltered Vt, REEC_D
// the Tr1 lag of the compensated voltage and its dip on Vt_filt. Pure
// functions of the state at the step's start `s`, writing the next state `n`;
// `n.dip`, `n.vt_filt` and `n.pe_filt` are the caller's, set before the call.

#include "dommel/control/params.hpp"

#include "control/reec_b.hpp"
#include "control/wecc_blocks.hpp"

#include <cstdint>
#include <string_view>

namespace dommel::control::reec {

/// The voltage floor of the Iq and Ip divisions, EPRI 3002006525 Fig. D-2.
inline constexpr double kVtFloorPu = 0.01;

/// The non-windup form of the two PIs: the form of REEC_B alone, or
/// REEC_D's state clamp ahead of it.
enum class PiForm : std::uint8_t { B4, ClampFirst };

/// What the voltage PI reads, the limits it works in, the PI form
/// and the Vref1 of REEC_D, which REEC_B has not (0).
struct VoltageLoop {
  double feedback_pu = 0.0;  // REEC_B: Vt_filt; REEC_D: s7
  wecc::Limits iq{};         // [Iqmin, Iqmax] of this step's current limit
  PiForm form = PiForm::B4;
  double vref1_pu = 0.0;
};

/// Vsel of REEC_D with VFlag = 0: Qlim + Vref1; at Vref1 = 0 Qlim itself, so
/// REEC_B's Vsel keeps its sign of zero.
[[nodiscard]] inline double with_vref1(double qlim_pu, double vref1_pu) {
  return vref1_pu == 0.0 ? qlim_pu : qlim_pu + vref1_pu;
}

/// The Q PI's specification: Kqp, Kqi, limits [Vmin, Vmax].
[[nodiscard]] wecc::PiSpec q_pi_spec(const ReecBParams& p);

/// The reactive path: Qsel, then with QFlag = 1 the Q PI, Vsel and the voltage
/// PI, or with QFlag = 0 the Iq lag.
/// Its output (the voltage PI's output or the Iq lag) is taken
/// before Iqinj is added. `vden_pu` is max(Vt_filt, kVtFloorPu). Updates n.q_pi,
/// n.v_pi, n.iq_lag and ORs into n.limited.
[[nodiscard]] double reactive_path(const ReecBParams& p, const ReecB::State& s, ReecB::State& n,
                                   const ReecB::Inputs& in, double vden_pu, const VoltageLoop& v,
                                   double dt_s, wecc::Method m);

/// The active path: the ramp and Pord, frozen while n.dip, and the free active
/// current Pord / vden_pu. Sets
/// n.limited from the ramp (the first limit of the step) and ORs Pord's.
[[nodiscard]] double active_path(const ReecBParams& p, const ReecB::State& s, ReecB::State& n,
                                 double pref_pu, double vden_pu, double dt_s, wecc::Method m);

/// The Kqv arm: clamp(Kqv db(Vref0 - Vt_filt; dbd1, dbd2), Iqll, Iqhl).
[[nodiscard]] double injection(const ReecBParams& p, double vt_filt_pu, double vref0_pu);

/// The current left beside `other_pu`: sqrt(max(Imax^2 - other^2, 0)).
[[nodiscard]] double headroom(const ReecBParams& p, double other_pu);

/// The rest state with PfFlag = 1: s1 = P0 and tan(pfaref) = Qlim0 / P0.
/// `SolverError` "<model>: PFFLAG = 1 with P0 = 0 and Q0 != 0 ..." when the
/// power factor is undefined. Nothing with PfFlag = 0.
void initialise_power_factor(const ReecBParams& p, ReecB::State& s, double p0_pu, double qlim0_pu,
                             std::string_view model);

/// A lag holds its state through a dip only if it is a state: a zero time
/// constant is algebraic (this holds for Tpord too).
[[nodiscard]] inline bool holds_in_dip(bool dip, double t_s) {
  return dip && t_s > kZeroTime;
}

}  // namespace dommel::control::reec
