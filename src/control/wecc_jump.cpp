#include "control/wecc_jump.hpp"

#include "dommel/errors.hpp"

#include "control/zero_time.hpp"

#include <cmath>
#include <string>

// Each predicate below is one block of src/control/regc_a.cpp, reec_b.cpp and
// repc_a.cpp: whether a jump at its input (or of its own field) reaches the
// injection with no state between.
// Composition follows the signal flow: REPC_A, then REEC_B, then
// REGC_A, then the network.

namespace dommel::control {

namespace {

// REGC_A: the output stage reads the Ip and Iq lag states; a
// jump of the commands passes the lags only when Tg is algebraic.
bool commands_reach(const WeccIbrParams& p) {
  return is_algebraic(p.regc.tg);
}

// REEC_B's Pord lag after the Pref ramp: the ramp passes a
// jump only on an unbounded side (wecc::step_limits), the lag only when Tpord
// is algebraic.
bool reec_pref_reaches(const WeccIbrParams& p) {
  const bool ramp_passes = std::isinf(p.reec.dpmax) || std::isinf(p.reec.dpmin);
  return ramp_passes && is_algebraic(p.reec.tpord) && commands_reach(p);
}

// REEC_B's voltage path: the Q PI (with VFlag) and the V PI pass
// a jump only through their proportional gains.
bool voltage_path_passes(const WeccIbrParams& p) {
  const bool q_pi = !p.reec.vflag || p.reec.kqp != 0.0;
  return q_pi && p.reec.kvp != 0.0;
}

// From Qlim (after its clamp) to Iqcmd: the Tiq lag with
// QFlag = 0, the voltage path with QFlag = 1.
bool reec_qlim_reaches(const WeccIbrParams& p) {
  const bool passes = p.reec.qflag ? voltage_path_passes(p) : is_algebraic(p.reec.tiq);
  return passes && commands_reach(p);
}

// REEC_B's Qext input: it is selected only without PfFlag.
bool reec_qext_reaches(const WeccIbrParams& p) {
  return !p.reec.pfflag && reec_qlim_reaches(p);
}

// REPC_A's P path: the PI passes through Kpg, the Tlag lag
// only when algebraic; into REEC_B's Pref.
bool repc_p_pi_reaches(const WeccIbrParams& p) {
  return p.repc && p.repc->fflag && p.repc->kpg != 0.0 && is_algebraic(p.repc->tlag) &&
         reec_pref_reaches(p);
}

// REPC_A's Q path: the PI passes through Kp, the lead-lag
// through a nonzero Tft or an algebraic Tfv; into REEC_B's Qext.
bool repc_q_leadlag_reaches(const WeccIbrParams& p) {
  return p.repc && (p.repc->tft != 0.0 || is_algebraic(p.repc->tfv)) && reec_qext_reaches(p);
}
bool repc_q_pi_reaches(const WeccIbrParams& p) {
  return p.repc && p.repc->kp != 0.0 && repc_q_leadlag_reaches(p);
}

// The measured terminal voltage: the measurement lag, else REEC_B's Trv
// lag into the Kqv injection and the current division; REGC_A reads
// only its Tfltr state or Vt_m, both states (Tfltr > 0 is enforced).
bool vt_reaches(const WeccIbrParams& p) {
  return is_algebraic(p.tvm_s) && is_algebraic(p.reec.trv) && commands_reach(p);
}

// The command-based P: REPC_A's Tp filter, and REEC_B's Pe filter
// with PfFlag.
bool p_reaches(const WeccIbrParams& p) {
  const bool repc = p.repc && is_algebraic(p.repc->tp) && repc_p_pi_reaches(p);
  const bool reec = p.reec.pfflag && is_algebraic(p.reec.tp) && reec_qlim_reaches(p);
  return repc || reec;
}

// The command-based Q and the frequency reach REPC_A's errors through its
// Tfltr filter (Q) or the droop (frequency, a gain).
bool q_reaches(const WeccIbrParams& p) {
  return p.repc && is_algebraic(p.repc->tfltr) && repc_q_pi_reaches(p);
}
bool freq_reaches(const WeccIbrParams& p) {
  return p.repc && (p.repc->ddn != 0.0 || p.repc->dup != 0.0) && repc_p_pi_reaches(p);
}

}  // namespace

bool signal_jumps_injection(ChainSignal s, const WeccIbrParams& p) {
  switch (s) {
    case ChainSignal::Vt:
      return vt_reaches(p);
    case ChainSignal::P:
      return p_reaches(p);
    case ChainSignal::Q:
      return q_reaches(p);
    case ChainSignal::Freq:
      return freq_reaches(p);
    case ChainSignal::Pref:
      return reec_pref_reaches(p);
    case ChainSignal::Qext:
      return reec_qext_reaches(p);
    case ChainSignal::Ipcmd:
    case ChainSignal::Iqcmd:
      return commands_reach(p);
    case ChainSignal::PlantPref:  // without REPC_A, REEC_B's held Pref
      return p.repc ? repc_p_pi_reaches(p) : reec_pref_reaches(p);
    case ChainSignal::Qref:  // without REPC_A, REEC_B's held Qext
      return p.repc ? repc_q_pi_reaches(p) : reec_qext_reaches(p);
  }
  throw Error("control::signal_jumps_injection: unreachable ChainSignal value");
}

namespace {

// A field acts on its block's output at dt = 0 when it is a gain on an
// algebraic path, a clamp or a non-windup bound, or a lead-lag's ratio; a
// time constant of a lag, an integral gain, a rate limit, a threshold that
// freezes an integrator, and a measurement lag's constant do not.
bool regc_field(std::string_view f, const WeccIbrParams& p) {
  // The output stage on the lag states.
  if (f == "lvpnt0" || f == "lvpnt1" || f == "khv" || f == "volim" || f == "iolim") {
    return true;
  }
  // LVPL is the Ip lag's non-windup bound, which clamps its state.
  if (f == "lvpl1" || f == "brkpt" || f == "zerox") {
    return p.regc.lvplsw;
  }
  return false;  // tg, tfltr (lags), rrpwr, iqrmax, iqrmin (rates), accel (unused)
}

bool reec_field(std::string_view f, const WeccIbrParams& p) {
  // The injected current, algebraic in the filtered voltage.
  // imax limits both commands; pmax and pmin bound the Pord lag.
  if (f == "kqv" || f == "vref0" || f == "dbd1" || f == "dbd2" || f == "iqhl" || f == "iqll" ||
      f == "imax" || f == "pmax" || f == "pmin") {
    return commands_reach(p);
  }
  if (f == "qmax" || f == "qmin") {  // the clamp of Qsel
    return reec_qlim_reaches(p);
  }
  if (f == "vmax" || f == "vmin") {  // the clamp of Vsel before the V PI
    return p.reec.qflag && p.reec.kvp != 0.0 && commands_reach(p);
  }
  if (f == "kqp") {  // the Q PI's proportional gain
    return p.reec.qflag && p.reec.vflag && p.reec.kvp != 0.0 && commands_reach(p);
  }
  if (f == "kvp") {  // the V PI's proportional gain
    return p.reec.qflag && commands_reach(p);
  }
  return false;  // trv, tp, tiq, tpord (lags), kqi, kvi (integrators), dpmax, dpmin (rates), vdip,
                 // vup (freeze)
}

bool repc_field(std::string_view f, const WeccIbrParams& p) {
  if (f == "kpg" || f == "pmax" || f == "pmin") {  // the P PI's gain and clamp
    return p.repc->fflag && is_algebraic(p.repc->tlag) && reec_pref_reaches(p);
  }
  // Without Fflag Pref holds, so no other P-path field reaches.
  if (f == "femax" || f == "femin" || f == "fdbd1" || f == "fdbd2" || f == "ddn" || f == "dup") {
    return repc_p_pi_reaches(p);  // before the P PI
  }
  if (f == "kp" || f == "qmax" || f == "qmin") {  // the Q PI's gain and clamp
    return repc_q_leadlag_reaches(p);
  }
  if (f == "tft") {  // the lead-lag's feedthrough Tft / Tfv
    return !is_algebraic(p.repc->tfv) && reec_qext_reaches(p);
  }
  if (f == "tfv") {
    return p.repc->tft != 0.0 && reec_qext_reaches(p);
  }
  if (f == "emax" || f == "emin" || f == "dbd1" || f == "dbd2" || f == "kc" || f == "rc" ||
      f == "xc") {
    return repc_q_pi_reaches(p);  // before the Q PI
  }
  return false;  // tfltr, tp, tlag (lags), ki, kig (integrators), vfrz (freeze)
}

}  // namespace

bool field_jumps_injection(std::string_view name, const WeccIbrParams& p) {
  if (find_wecc_field(name) == nullptr) {
    throw Error("control::field_jumps_injection: '" + std::string(name) +
                "' is no field of a WECC inverter (control::wecc_fields())");
  }
  if (name.starts_with("regc.")) {
    return regc_field(name.substr(5), p);
  }
  if (name.starts_with("reec.")) {
    return reec_field(name.substr(5), p);
  }
  if (name.starts_with("reec_d.")) {
    // Every REEC_D field acts on the current commands, which REGC_A's Tg lag
    // holds: a REEC_D record with Tg at or below kZeroTime is refused,
    // so this is false for every record built.
    return p.reec_d.has_value() && commands_reach(p);
  }
  if (name.starts_with("repc.")) {
    return p.repc && repc_field(name.substr(5), p);
  }
  return false;  // pll.kp, pll.ki (the PLL's angle, a state), tvm_s (a lag)
}

}  // namespace dommel::control
