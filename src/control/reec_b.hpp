#pragma once

// REEC_B, the electrical controls of the WECC generic inverter model
// (EPRI 3002006525 Fig. D-2):
// voltage and power filters, the Kqv injection (always on, WECC 2020 white
// paper p. 7), the Q/V regulators or the Iq lag selected by PfFlag, VFlag
// and QFlag, the Pref ramp and Pord lag, and the converter current limit
// with P or Q priority. Blocks on a path the flags disconnect are not
// stepped. Pure: step() returns the next state.
// Quantities in pu of the inverter's MVA base.

#include "dommel/control/params.hpp"

#include "control/wecc_blocks.hpp"

namespace dommel::control {

class ReecB {
 public:
  /// Measured terminal voltage Vt, active and reactive power Pe, Qgen and
  /// the references Pref, Qext from REPC_A or held constant.
  struct Inputs {
    double vt_pu = 0.0;
    double pe_pu = 0.0;
    double qgen_pu = 0.0;
    double pref_pu = 0.0;
    double qext_pu = 0.0;
  };
  struct Commands {
    double ipcmd_pu = 0.0;
    double iqcmd_pu = 0.0;
  };
  struct State {
    wecc::LagState vt_filt;     // s0
    wecc::LagState pe_filt;     // s1, PfFlag = 1 only
    wecc::PiState q_pi;         // s2, QFlag = VFlag = 1 only
    wecc::PiState v_pi;         // s3, QFlag = 1 only
    wecc::LagState iq_lag;      // s4, QFlag = 0 only
    wecc::LagState pord;        // s5
    double pref_ramp_pu = 0.0;  // s6
    double vref0_pu = 0.0;      // the voltage reference
    double tan_pfaref = 0.0;    // tan(pfaref), PfFlag = 1 only; dimensionless
    bool dip = false;           // voltage dip at this state's time
    Commands cmd;               // the commands this state outputs
    bool ilim = false;          // the converter current limit bound on the last step
    bool limited = false;       // another limit bound on the last step
  };
  /// The state at rest and the references that hold it there.
  struct Init {
    State state;
    double pref0_pu = 0.0;
    double qext0_pu = 0.0;
  };

  /// Throws `NetlistError` naming the parameter: any parameter not finite;
  /// Trv, Tp, Tiq, Tpord < 0; Imax <= 0; Qmin >= Qmax, Vmin >= Vmax, Pmin >=
  /// Pmax, Iqll >= Iqhl, Vdip >= Vup; dbd1 > 0 or dbd2 < 0; dPmin > 0 or
  /// dPmax < 0; QFlag = 1 with Kvp = Kvi = 0, or with VFlag = 1 and
  /// Kqp = Kqi = 0. A zero Trv is accepted: the device store refuses it
  /// together with a zero REGC_A Tg.
  explicit ReecB(const ReecBParams& p);

  /// The rest state from the terminal voltage, P0, Q0 and REGC_A's commands at
  /// rest.
  /// Throws `SolverError` naming the violated limit.
  [[nodiscard]] Init initialise(double vt0_pu, double p0_pu, double q0_pu, Commands cmd0) const;

  /// One step of dt_s with the inputs of the step's end;
  /// State::ilim is set
  /// when the current-limit clamp changed a command, State::limited when
  /// another clamp, ramp rate or limited lag or PI acted.
  [[nodiscard]] State step(const State& s, const Inputs& in, double dt_s, wecc::Method m) const;
  /// step() written into `n` field by field; `n` must not be `s`. A
  /// returned State was built on the stack and copied by 16-byte loads of
  /// its 8-byte stores, a store-forwarding stall.
  void step_into(State& n, const State& s, const Inputs& in, double dt_s, wecc::Method m) const;

 private:
  [[nodiscard]] bool in_dip(double vt_pu) const;
  [[nodiscard]] double iq_limit(double ipcmd_pu) const;
  [[nodiscard]] double reactive_path(const State& s, State& n, const Inputs& in, double vden_pu,
                                     double iqmax_pu, double dt_s, wecc::Method m) const;
  void check_current_limit(Commands cmd0) const;
  [[nodiscard]] double initialise_reactive(State& s, double vt0_pu, double q0_pu, double path0_pu,
                                           double vden_pu) const;

  ReecBParams p_;
};

}  // namespace dommel::control
