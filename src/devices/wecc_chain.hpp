#pragma once

// The block chain of one WECC generic inverter: REGC_A, REEC_B or REEC_D,
// an optional REPC_A and the terminal-voltage
// measurement lag
// (the step without the PLL,
// the initial values). The EMT device (wecc_ibr.hpp) steps it on the
// PLL's frame and frequency. The RMS inverter steps the same object on the
// terminal angle, so the blocks exist
// once. A value
// type: initialise() and step() return the next state and allocate nothing.
//
// Inputs are what one step measures at the terminal, in pu of the inverter
// base: Vt, the voltage phasor in the frame (v_d + j v_q; the RMS passes
// Vt + j0), the command-based P and Q, and the frequency REPC_A
// takes (the PLL's in EMT, the filtered bus frequency in RMS). With a
// measurement lag REPC_A receives Vt_m + j0 whatever the frame's phasor is
// (a magnitude transducer gives no phasor), and REGC_A's current limits
// read Vt_m instead of its Tfltr state.
//
// Signal taps: step() takes one tap per
// signal point of control::ChainSignal, or none. The measurement taps (Vt
// before the measurement lag, P, Q, the frequency) act on the step's inputs,
// the command taps on REEC_B's Pref and Qext inputs and on REEC_B's commands
// as REGC_A receives them, the reference taps on REPC_A's Plant_pref and
// Qref (and, without REPC_A, on REEC_B's held Pref and Qext) as the step
// reads them, never on the stored references. State::x keeps every signal
// before its tap: the inj_x probe and the samples a delay or a replay reads.

#include "dommel/control/params.hpp"
#include "dommel/cyber/params.hpp"

#include "control/pll.hpp"
#include "control/reec_b.hpp"
#include "control/reec_d.hpp"
#include "control/regc_a.hpp"
#include "control/repc_a.hpp"
#include "control/wecc_blocks.hpp"
#include "control/wecc_liveness.hpp"
#include "cyber/bank.hpp"
#include "cyber/tap.hpp"
#include "devices/alternate_list.hpp"

#include <array>
#include <complex>
#include <cstddef>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::devices {

/// The inverter's probe kinds (wecc_ibr.hpp's header comment, "Probes"), in
/// the order the stores of both fidelities bind them
/// (the RMS inverter answers the same names). Here, below both stores,
/// so the RMS inverter does not include the EMT store's header for it.
inline constexpr auto kWeccIbrProbeKinds = std::to_array<std::string_view>(
    {"pe",       "qe",        "pe_cmd",     "qe_cmd",     "vterm",    "ip",
     "iq",       "ipcmd",     "iqcmd",      "freq",       "pref",     "qext",
     "ip_lag",   "iq_lag",    "vterm_filt", "vterm_meas", "vd",       "vq",
     "pll_x",    "pll_kp",    "vang",       "ilim",       "reec_lim", "regc_lim",
     "repc_lim", "pll_delta", "reec_dip",   "reec_blk",   "reec_hold"});

/// The frequency every inverter starts from [pu of rated]: the PLL locked
/// (control::Pll::frequency at dw = 0), at both fidelities since the RMS
/// inverter steps it. REPC_A initialises at it, and it is the
/// frequency tap's sample 0.
inline constexpr double kRatedFreqPu = 1.0;

class WeccChain {
 public:
  struct State {
    control::wecc::LagState vmeas;  // Vt_m
    control::RepcA::State repc;
    control::ReecB::State reec;
    control::ReecD::Extra reec_d;  // REEC_D's own state; unused with REEC_B
    control::RegcA::State regc;
    control::RegcA::Output out;  // REGC_A's output after the last step [pu]
    double pref_hold_pu = 0.0;   // REEC_B's references without REPC_A
    double qext_hold_pu = 0.0;
    double pref_pu = 0.0;  // the references REEC_B took on the last step
    double qext_pu = 0.0;
    // The signals of the last step before their taps, by control::ChainSignal
    // (at rest after initialise()); Plant_pref and Qref are REPC_A's stored
    // references, 0 without REPC_A.
    std::array<double, control::kChainSignals> x{};
  };
  struct Inputs {
    double vt_pu = 0.0;
    std::complex<double> v_pu;  // v_d + j v_q, what REPC_A sees without a lag
    double p_pu = 0.0;
    double q_pu = 0.0;
    double freq_pu = 1.0;
    // Ip - j Iq, the injected current in the same frame: REEC_D's terminal
    // current It.
    std::complex<double> i_pu;
  };

  /// Constructs the blocks of `p` for the inverter `name`. `NetlistError`
  /// naming the inverter: control::check_wecc_chain's refusals (a chain from
  /// the terminal measurements to the current commands without a lag;
  /// REPC_A VcompFlag = 1 with a measurement lag; a measurement lag
  /// below REGC_A's Tfltr), then the models' own parameter refusals.
  WeccChain(const control::WeccIbrParams& p, std::string_view name);

  /// Every block at rest at terminal voltage vt0_pu with REGC_A outputting
  /// `out0`, so P0 = Vt0 Ip0 and Q0 = Vt0 Iq0.
  /// `SolverError` naming the inverter when a block has no such state.
  [[nodiscard]] State initialise(double vt0_pu, control::RegcA::Output out0) const;

  /// The step without the PLL over dt_s, ending at `at` (the solve's end time and
  /// the run's step of record, which REEC_D's deadlines count in):
  /// the measurement lag, REPC_A, REEC_B or REEC_D,
  /// REGC_A in that order on the step's end measurements, then the current limits.
  /// `taps`: empty, or one per control::ChainSignal (`Error` otherwise),
  /// applied where the header comment says.
  [[nodiscard]] State step(const State& s, const Inputs& in, control::ReecD::Clock at, double dt_s,
                           control::wecc::Method m, std::span<const cyber::Tap> taps = {}) const;

  /// Whether the electrical controls are REEC_D.
  [[nodiscard]] bool has_reec_d() const {
    return reec_d_.has_value();
  }

  /// `Error` naming the inverter when the chain has a plant controller
  /// (Pref is REPC_A's; set its Plant_pref instead): set_pref_hold()'s own
  /// refusal, for a caller that orders it ahead of checks of its own.
  void require_no_plant_controller() const;
  /// `Error` "<inverter>: <what>: the inverter has no REPC_A" when the chain
  /// has none: set_plant_pref()'s and set_qref()'s own refusal, for a caller
  /// that orders it ahead of checks of its own.
  void require_plant_controller(std::string_view what) const;
  /// Without REPC_A: REEC_B's held Pref from the next step. `Error` as
  /// require_no_plant_controller().
  void set_pref_hold(State& s, double p_pu) const;
  /// With REPC_A: its Plant_pref (P) or Qref (Q) from the next step, a
  /// persistent change (a windowed set-point perturbation is a reference
  /// tap). `Error` as
  /// require_plant_controller().
  void set_plant_pref(State& s, double p_pu) const;
  void set_qref(State& s, double q_pu) const;

  /// The trapezoidal step's
  /// Jacobian at `rest` with inputs `in` over h_s, by central differences
  /// over every double of the state (`state_doubles` of them, in the order of
  /// for_each_double) and every input (vt, v_d, v_q, P, Q, freq, i_re, i_im):
  /// a[i * n + j] = d next_i / d state_j, b[i * 8 + k] = d next_i / d in_k,
  /// and the rows of the output's Ip and Iq. When a change moves a limit,
  /// band or mode flag of the step away from the rest's, the rest lies on an
  /// edge and has no derivative: `rest_on_edge` names the
  /// first such flag and `edge_detail` the change that moved it, and a and b
  /// hold the mean of the two one-sided slopes, which no certificate may use.
  /// The terminal decides what to do with it (it labels the
  /// loop not certified and runs the passive cover).
  struct StepJacobian {
    std::size_t n = 0;
    std::vector<double> a;
    std::vector<double> b;
    std::size_t ip_row = 0;
    std::size_t iq_row = 0;
    std::string rest_on_edge;  // empty when the rest lies inside every limit and band
    std::string edge_detail;
  };
  [[nodiscard]] StepJacobian step_jacobian(const State& rest, const Inputs& in, double h_s) const;

 private:
  /// REPC_A's step on the tapped measurements and references; the next
  /// state keeps the stored references.
  void step_plant_controller(control::RepcA::State& n, const State& s, const Inputs& in,
                             double vt_pu, double p_pu, double q_pu,
                             std::span<const cyber::Tap> taps, double dt_s,
                             control::wecc::Method m) const;

  control::RegcA regc_;
  control::ReecB reec_;
  std::optional<control::ReecD> reec_d_;  // present: REEC_D steps instead of reec_
  std::optional<control::RepcA> repc_;
  control::wecc::LagSpec vmeas_;  // the measurement lag, bypassed at tvm_s = 0
  bool lagged_ = false;
  std::string name_;
};

/// The inputs the EMT pre-step steps the chain on
/// (and for i_pu): `last` held on
/// a CDA half step (`half_step`, the network event makes the inputs jump)
/// and on the first solve after the rest (`dt_last_s` = 0, one committed
/// input); otherwise every component extrapolated as in_n-1 + rho (in_n-1 -
/// in_n-2) from `older` = in_n-2 and `last` = in_n-1, rho = dt_s / dt_last_s.
[[nodiscard]] WeccChain::Inputs pre_step_inputs(const WeccChain::Inputs& older,
                                                const WeccChain::Inputs& last, double dt_last_s,
                                                double dt_s, bool half_step);

/// The limiter flags of a chain state as probe values, 1 when the limit
/// bound on the step that made the state and 0 otherwise, one definition
/// for the stores of both fidelities: ilim REEC_B's converter current limit;
/// reec_lim another REEC_B limit; regc_lim a REGC_A rate or LVPL
/// limit on s0 or s1, or the Iolim floor on iq; repc_lim a REPC_A limit
/// (0 without REPC_A). The PLL has no limiter (control/pll.cpp). The
/// electrical controls' switch states:
/// reec_dip the voltage_dip flag (REEC_B's on Vt, REEC_D's on Vt_filt);
/// reec_blk REEC_D's block machine away from Free, so both current limits
/// are 0; reec_hold an Iq or Ip hold of REEC_D active.
/// With REEC_B reec_blk and reec_hold stay 0.
struct LimitFlags {
  double ilim = 0.0;
  double reec = 0.0;
  double regc = 0.0;
  double repc = 0.0;
  double dip = 0.0;
  double blk = 0.0;
  double hold = 0.0;
};
[[nodiscard]] inline LimitFlags limit_flags(const WeccChain::State& s) {
  const auto flag = [](bool b) { return b ? 1.0 : 0.0; };
  return {.ilim = flag(s.reec.ilim),
          .reec = flag(s.reec.limited),
          .regc = flag(s.regc.limited() || s.out.iq_floored),
          .repc = flag(s.repc.limited),
          .dip = flag(s.reec.dip),
          .blk = flag(s.reec_d.block != control::ReecD::Block::Free),
          .hold = flag(s.reec_d.iq_hold.active || s.reec_d.ip_hold.active)};
}

/// The alternate chains of a WECC inverter store's parameter changes,
/// for the inverter stores of both
/// fidelities: the list (devices::AlternateList) of chains, with the bytes
/// and the binding of one change.
class AlternateChains : public AlternateList<WeccChain> {
 public:
  /// The bytes one parameter change of inverter `inverter` adds through
  /// bind(): its chain, its PLL and the chain's copy of the name.
  [[nodiscard]] static std::size_t bytes(std::string_view inverter);
  /// The binding of parameter change `p` on inverter `m`, whose record is
  /// `ibr` and whose name is `inverter`: the changed field's
  /// base value, which inj_x reports, and with `install` the alternate chain
  /// of the changed record (cyber::changed_params), listed under `m` by
  /// add(), with its switch. `p` passed the inverter's checks
  /// (cyber::check_on_inverter), so its field exists; `Error` naming the
  /// inverter, the perturbation and its path when it does not.
  [[nodiscard]] cyber::Binding bind(std::size_t m, const control::WeccIbrParams& ibr,
                                    std::string_view inverter, const cyber::Params& p,
                                    bool install);
};

/// `Error` naming device `name` and `what` (a set point's getter or setter)
/// unless its store is initialised (`initialised`): prepare() sets `holder`
/// at its initial steady state, so a value read before it is not the run's
/// and a value set before it would be lost.
void require_initialised(std::string_view name, std::string_view what, std::string_view holder,
                         bool initialised);

/// The checks a store makes on a set point for device `name` (an inverter
/// after its chain's own checks, or the RMS machine), in this order:
/// require_initialised, then the value is finite. `Error` naming the
/// device, `what` (the setter) and the value.
void require_set_point(std::string_view name, std::string_view what, double v_pu,
                       std::string_view holder, bool initialised);

/// `Error` "<what>: no inverter <m> (the store has <count>)" unless m < count.
void require_inverter_index(std::size_t m, std::size_t count, std::string_view what);

}  // namespace dommel::devices
