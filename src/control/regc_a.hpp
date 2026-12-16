#pragma once

// REGC_A, the generator/converter interface of the WECC generic inverter
// models (EPRI 3002006525 Fig.
// D-4): lags of the current commands with LVPL, rrpwr and the recovery rate
// limits on Iq, the low-voltage active current gain and the
// non-iterative high-voltage reactive current limit (interpretation).
// Both act on a filtered voltage, never on the raw terminal voltage:
// the Tfltr state s2, or the measured voltage the caller passes when the
// inverter has a measurement lag. Pure: step() returns the next state.
// Currents in pu of the inverter's MVA base; Iq is positive when the inverter
// injects reactive power.

#include "dommel/control/params.hpp"

#include "control/wecc_blocks.hpp"

namespace dommel::control {

class RegcA {
 public:
  struct State {
    wecc::LagState iq;     // s0
    wecc::LagState ip;     // s1
    wecc::LagState v;      // s2, the filtered voltage of LVPL and the limits
    double q0_sign = 0.0;  // sign of the initial reactive output
    /// Whether a rate limit or LVPL held s0 or s1 on the last step.
    [[nodiscard]] bool limited() const {
      return iq.limited || ip.limited;
    }
  };
  /// The injected currents.
  struct Output {
    double ip = 0.0;
    double iq = 0.0;
    bool iq_floored = false;  // iq on the Iolim floor
  };

  /// Throws `NetlistError` naming the parameter: Tfltr, Lvpnt1, Iolim, Iqrmax,
  /// Iqrmin, or with Lvplsw Zerox or Brkpt not finite; Tg < 0; Tfltr at or
  /// below kZeroTime (an algebraic voltage state restores the raw form of the
  /// current limits); Rrpwr <= 0; with Lvplsw, Zerox >= Brkpt or Lvpl1 <= 0;
  /// Lvpnt0 < 0 or >= Lvpnt1; Volim <= 0; Khv < 0; Iolim > 0; Accel outside
  /// (0, 1].
  explicit RegcA(const RegcAParams& p);

  /// The state at rest that outputs
  /// `out0` at terminal voltage vt0_pu.
  /// Throws `SolverError` when there is none: Vt0 <= Lvpnt0 with a nonzero
  /// active current, an active state above LVPL(Vt0), or a reactive output
  /// at or below Iolim where the clamp would act.
  [[nodiscard]] State initialise(double vt0_pu, Output out0) const;

  /// The lags and rate limits over dt
  /// with the commands and the terminal voltage of the
  /// step's end; State::limited() when a limit held s0 or s1.
  [[nodiscard]] State step(const State& s, double ipcmd_pu, double iqcmd_pu, double vt_pu,
                           double dt_s, wecc::Method m) const;
  /// step() written into `n` field by field; `n` may be `s`. A returned
  /// State was built on the stack and copied by 16-byte loads of its 8-byte
  /// stores, a store-forwarding stall.
  void step_into(State& n, const State& s, double ipcmd_pu, double iqcmd_pu, double vt_pu,
                 double dt_s, wecc::Method m) const;

  /// The current limits on the state's filtered voltage s.v.y.
  [[nodiscard]] Output output(const State& s) const;
  /// The current limits on the voltage v_pu: the measured voltage Vt_m of an
  /// inverter with a measurement lag.
  [[nodiscard]] Output output(const State& s, double v_pu) const;
  /// output(s, v_pu) written into `o` field by field: a returned Output was
  /// copied by a 16-byte load of the callee's 8-byte stores.
  void output_into(Output& o, const State& s, double v_pu) const;

  /// The LVPL limit on s1 at filtered
  /// voltage v_pu (+infinity above Brkpt).
  /// It is the curve whatever Lvplsw is; the caller applies Lvplsw.
  [[nodiscard]] double lvpl(double v_pu) const;
  /// The low-voltage active current gain at the filtered voltage v_pu.
  [[nodiscard]] double lvacm_gain(double v_pu) const;

 private:
  [[nodiscard]] double hv_reduction_pu(double v_pu) const;
  [[nodiscard]] wecc::LagSpec iq_spec(double q0_sign) const;
  [[nodiscard]] wecc::LagSpec ip_spec(double v_pu) const;

  RegcAParams p_;
};

}  // namespace dommel::control
