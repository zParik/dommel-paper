#include "control/wecc_checks.hpp"

#include "dommel/control/params.hpp"
#include "dommel/errors.hpp"

#include "control/zero_time.hpp"
#include "util/finite_checks.hpp"

#include <cmath>
#include <format>
#include <optional>
#include <string>
#include <string_view>

namespace dommel::control {

namespace {

// Chains from the terminal measurements (v, P, Q and the frequency) to
// REEC_B's current commands. REGC_A's Tg lags close every one of them; with
// Tg at or below kZeroTime a chain is lag-free when each block on it is
// algebraic: a lag at or below kZeroTime, a PI with a nonzero proportional
// gain, a lead-lag with feedthrough (Tfv = 0, a bypass, or Tft > 0), the Pref
// ramp inside its rate limits.

/// A lag-free source of REEC_B's reactive reference Qlim: the Pe filter
/// with PfFlag, else REPC_A's reactive loop through Qext.
std::optional<std::string_view> lag_free_q_reference(const WeccIbrParams& p) {
  if (p.reec.pfflag) {
    return is_algebraic(p.reec.tp)
               ? std::optional<std::string_view>("REEC_B PfFlag = 1 with Tp = 0")
               : std::nullopt;
  }
  const auto& c = p.repc;
  if (c && is_algebraic(c->tfltr) && c->kp != 0.0 &&
      (is_algebraic(c->tfv) || !is_algebraic(c->tft))) {
    return "REPC_A Tfltr = 0 with Kp nonzero and Tfv = 0 or Tft > 0";
  }
  return std::nullopt;
}

/// A lag-free path from Qlim to Iqcmd: the Iq lag, or the voltage PI
/// fed by Qlim directly (VFlag = 0).
std::optional<std::string_view> lag_free_q_path(const ReecBParams& r) {
  if (!r.qflag) {
    return is_algebraic(r.tiq) ? std::optional<std::string_view>("REEC_B QFlag = 0 with Tiq = 0")
                               : std::nullopt;
  }
  if (!r.vflag && r.kvp != 0.0) {
    return "REEC_B QFlag = 1, VFlag = 0 with Kvp nonzero";
  }
  return std::nullopt;
}

/// REPC_A's active power loop into Ipcmd through Pord,
/// from the measured P or from the frequency of the droop.
std::optional<std::string_view> lag_free_p_loop(const WeccIbrParams& p) {
  const auto& c = p.repc;
  if (!c || !c->fflag || c->kpg == 0.0 || !is_algebraic(c->tlag) || !is_algebraic(p.reec.tpord)) {
    return std::nullopt;
  }
  if (is_algebraic(c->tp)) {
    return "REPC_A Fflag = 1 with Kpg nonzero, Tp = 0, Tlag = 0 and REEC_B Tpord = 0";
  }
  if (c->ddn != 0.0 || c->dup != 0.0) {
    return "REPC_A Fflag = 1 with Kpg nonzero, Ddn or Dup nonzero, Tlag = 0 and REEC_B Tpord = 0";
  }
  return std::nullopt;
}

/// The first lag-free chain of `p`, if any.
std::optional<std::string> lag_free_chain(const WeccIbrParams& p) {
  if (!is_algebraic(p.regc.tg)) {
    return std::nullopt;
  }
  if (is_algebraic(p.reec.trv)) {
    return "REEC_B Trv = 0 (Vf, the divisor of Ipcmd = Pord/Vf)";
  }
  if (p.reec.qflag && p.reec.vflag && p.reec.kqp != 0.0 && p.reec.kvp != 0.0) {
    return "REEC_B QFlag = VFlag = 1 with Kqp and Kvp nonzero (Qgen through both PIs)";
  }
  const auto source = lag_free_q_reference(p);
  const auto path = lag_free_q_path(p.reec);
  if (source && path) {
    return std::string(*source) + " into " + std::string(*path);
  }
  if (const auto loop = lag_free_p_loop(p)) {
    return std::string(*loop);
  }
  return std::nullopt;
}

void refuse_lag_free_chain(const WeccIbrParams& p, std::string_view name) {
  if (const auto chain = lag_free_chain(p)) {
    // Every REEC_B command reaches the network through REGC_A's lags; with
    // Tg = 0 a chain of algebraic blocks is a lag-free loop through the network.
    throw NetlistError(std::format(
        "{}: REGC_A Tg = 0 and {}: the chain from the terminal measurements to the current "
        "commands has no lag, which is refused (a time "
        "constant at or below {} s counts as 0)",
        name, *chain, kZeroTime));
  }
}

/// REPC_A's line-drop compensation |v - (Rc + jXc) i| needs the voltage
/// phasor, and the measurement lag passes a magnitude.
void refuse_compensation_behind_the_lag(const WeccIbrParams& p, std::string_view name) {
  if (p.repc && p.repc->vcompflag) {
    throw NetlistError(std::format(
        "{}: tvm_s = {} with REPC_A VcompFlag = 1: the line-drop compensation needs the "
        "terminal voltage phasor, and the transducer measures its magnitude",
        name, p.tvm_s));
  }
}

/// With the lag, the current limits read Vt_m, and every lag of
/// at least Tfltr keeps stable each terminal the Tfltr form keeps stable
/// (derived at G_n = 0, checked numerically at G_n = 0.5 for X_th in {0.0586,
/// 0.2, 0.5} pu with R_th = 0). This
/// is the amended form of the raw-voltage reading.
/// The netlist does not know X_th, so the bound is the
/// network-independent one.
void refuse_lag_below_tfltr(const WeccIbrParams& p, std::string_view name) {
  if (p.tvm_s < p.regc.tfltr) {
    throw NetlistError(std::format(
        "{}: tvm_s = {} below REGC_A Tfltr = {}: with a measurement lag the low-voltage gain "
        "and the high-voltage clamp read the measured voltage, whose lag must be at least "
        "Tfltr to keep the interface stable wherever the Tfltr form is",
        name, p.tvm_s, p.regc.tfltr));
  }
}

/// The lag's time constant is a parameter like a block's. The chain
/// reads it as "lagged when above kZeroTime", under which NaN and a negative
/// value both pass for "no lag", so the domain check comes first and here,
/// where the Netlist and devices::WeccChain both meet it.
void refuse_bad_measurement_lag(const WeccIbrParams& p, std::string_view name) {
  if (!util::is_nonnegative_finite(p.tvm_s)) {
    throw NetlistError(std::format("{}: tvm_s must be finite and nonnegative", name));
  }
}

/// The records REEC_D's first build refuses.
/// Its switches (blocking, the holds, Iqfrz) jump the commands, which
/// a REGC_A Tg at or below kZeroTime would pass to the injection at a step
/// that is not an event; with QFlag = 1 and Tr1 at or below kZeroTime the
/// voltage PI's Kvp reaches the commands through Tg alone, a path the damper
/// certificate has not been shown to neglect. With Tg > 0 every lag-free
/// chain is moot, so no REEC_D form of the lag-free-chain refusal is needed.
void refuse_reec_d_forms(const WeccIbrParams& p, std::string_view name) {
  if (!p.reec_d) {
    return;
  }
  if (is_algebraic(p.regc.tg)) {
    throw NetlistError(std::format(
        "{}: REEC_D with REGC_A Tg = {} s: REEC_D's blocking and hold switches jump the current "
        "commands, and a Tg at or below {} s passes the jump to the injection at a step that is "
        "not an event",
        name, p.regc.tg, kZeroTime));
  }
  if (p.reec.qflag && is_algebraic(p.reec_d->tr1)) {
    // The damper certificate
    // has not been shown to neglect this path.
    throw NetlistError(std::format(
        "{}: REEC_D QFlag = 1 with Tr1 = {} s: the voltage PI then reaches the commands through "
        "REGC_A's Tg alone, which the damper certificate has not been shown to "
        "neglect",
        name, p.reec_d->tr1));
  }
}

/// The same refusal for REEC_D: |Vt - (rc + j Xc) It| needs the voltage
/// phasor.
void refuse_reec_d_compensation_behind_the_lag(const WeccIbrParams& p, std::string_view name) {
  if (p.reec_d && p.reec_d->vcmpflag && (p.reec_d->rc != 0.0 || p.reec_d->xc != 0.0)) {
    throw NetlistError(std::format(
        "{}: tvm_s = {} with REEC_D Vcmpflag = 1 and Rc or Xc nonzero: the compensation needs "
        "the terminal voltage phasor, and the transducer measures its magnitude",
        name, p.tvm_s));
  }
}

}  // namespace

void check_wecc_chain(const WeccIbrParams& p, std::string_view name) {
  refuse_bad_measurement_lag(p, name);
  refuse_reec_d_forms(p, name);
  refuse_lag_free_chain(p, name);
  if (is_algebraic(p.tvm_s)) {
    return;  // no transducer, so nothing sits behind it
  }
  refuse_compensation_behind_the_lag(p, name);
  refuse_reec_d_compensation_behind_the_lag(p, name);
  refuse_lag_below_tfltr(p, name);
}

double lvacm_loop_gain(const WeccIbrParams& p, double c_pu, double h_s) {
  // The low-voltage gain reads Vt_m behind the measurement lag when there
  // is one, else the Tfltr state s2. b = h/(2T) bounds the lag's
  // one-step feedthrough (h'/2)/(T + h'/2) at every step h' <= h, the CDA half
  // step's included, and with c h = R_th h + 2 L_th it bounds the continuous
  // loop's g L_th/T as well.
  const double t_s = is_algebraic(p.tvm_s) ? p.regc.tfltr : p.tvm_s;
  const double b = h_s / (2.0 * t_s);
  return p.reec.imax * b * c_pu / (p.regc.lvpnt1 - p.regc.lvpnt0);
}

void check_lvacm_loop(const WeccIbrParams& p, std::string_view name, double c_pu, double h_s) {
  const double kappa = lvacm_loop_gain(p, c_pu, h_s);
  if (!(kappa < kLvacmLoopGainMax)) {
    const double gap_pu = p.regc.lvpnt1 - p.regc.lvpnt0;
    throw NetlistError(std::format(
        "{}: REGC_A Lvpnt1 - Lvpnt0 = {} pu closes the low-voltage active current loop through "
        "the terminal (c = {} pu at h = {} s) with gain kappa = Imax c h / (2 T (Lvpnt1 - "
        "Lvpnt0)) = {}, at or above {}; below it the loop's step-scale condition holds at "
        "every step at or below h and in the continuous model"
        "; kappa falls below {} for Lvpnt1 - "
        "Lvpnt0 above {} pu",
        name, gap_pu, c_pu, h_s, kappa, kLvacmLoopGainMax, kLvacmLoopGainMax,
        gap_pu * kappa / kLvacmLoopGainMax));
  }
}

}  // namespace dommel::control
