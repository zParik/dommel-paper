#pragma once

// REPC_A, the plant controller of the WECC generic inverter model, on the
// inverter's own terminal
// (EPRI 3002006525 Fig. 3-5): the voltage (with droop or line-drop
// compensation) or reactive power loop to Qext, and the active power loop
// with frequency droop to Pref. Pure: step() returns the next state. All
// quantities in pu of the inverter's MVA base; frequency in pu of rated.

#include "dommel/control/params.hpp"

#include "control/wecc_blocks.hpp"

#include <complex>

namespace dommel::control {

class RepcA {
 public:
  /// Terminal voltage and current phasors in the PLL frame (v = vd + j vq,
  /// i = Ip - j Iq), the terminal's P and Q, and the measured frequency.
  struct Inputs {
    std::complex<double> v_pu;
    std::complex<double> i_pu;
    double p_pu = 0.0;
    double q_pu = 0.0;
    double freq_pu = 1.0;
  };
  struct Outputs {
    double pref_pu = 0.0;
    double qext_pu = 0.0;
  };
  struct State {
    wecc::LagState vc_filt;  // s0, RefFlag = 1
    wecc::LagState q_filt;   // s1, RefFlag = 0
    wecc::PiState q_pi;      // s2
    wecc::LagState q_lead;   // s3, the lead-lag's lag
    wecc::LagState p_filt;   // s4, Fflag = 1
    wecc::PiState p_pi;      // s5, Fflag = 1
    wecc::LagState p_lag;    // s6, Fflag = 1
    double vref_pu = 0.0;
    double qref_pu = 0.0;
    double plant_pref_pu = 0.0;
    double freq_ref_pu = 1.0;
    Outputs out;
    bool limited = false;  // a clamp or PI limit bound on the last step
  };

  /// Throws `NetlistError` naming the parameter: any parameter not finite;
  /// Tfltr, Tft, Tfv, Tp, Tlag, Vfrz, Ddn, Dup < 0; Tft > 0 with Tfv = 0 (an
  /// improper lead has no realisable state); emin >= emax, Qmin >= Qmax,
  /// femin >= femax, Pmin >= Pmax; dbd1 > 0 or dbd2 < 0, fdbd1 > 0 or
  /// fdbd2 < 0; Kp = Ki = 0; Fflag with Kpg = Kig = 0.
  explicit RepcA(const RepcAParams& p);

  /// The initial state from the initial
  /// measurements and REEC_B's Pref0, Qext0. Throws
  /// `SolverError` naming the limit when Qext0 is outside [Qmin, Qmax], zero
  /// is outside [emin, emax], or, with Fflag, Pref0 is outside [Pmin, Pmax]
  /// or zero is outside [femin, femax].
  [[nodiscard]] State initialise(const Inputs& in0, Outputs out0) const;

  /// One step over dt_s with the measurements of the step's end.
  [[nodiscard]] State step(const State& s, const Inputs& in, double dt_s, wecc::Method m) const;
  /// step() written into `n` field by field; `n` may be `s`, because each
  /// block reads its old state before it writes the new one. A returned
  /// State was built on the stack and copied by 16-byte loads of its 8-byte
  /// stores, a store-forwarding stall.
  void step_into(State& n, const State& s, const Inputs& in, double dt_s, wecc::Method m) const;

 private:
  [[nodiscard]] double compensated_voltage(const Inputs& in) const;
  [[nodiscard]] double reactive(const State& s, State& n, const Inputs& in, double dt_s,
                                wecc::Method m) const;
  [[nodiscard]] double active(const State& s, State& n, const Inputs& in, double dt_s,
                              wecc::Method m) const;
  void initialise_active(State& s, const Inputs& in0, Outputs out0) const;

  RepcAParams p_;
};

}  // namespace dommel::control
