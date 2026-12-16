#include "control/repc_a.hpp"

#include "dommel/errors.hpp"

#include "util/magnitude.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <format>
#include <string_view>

namespace dommel::control {

namespace {

constexpr std::string_view kModel = "REPC_A";
/// Freq_ref in pu of rated frequency: 1.0 pu, from the parameter table of the
/// WECC second-generation wind turbine models report.
constexpr double kFreqRefPu = 1.0;

void check_time_constants(const RepcAParams& p) {
  wecc::require_nonnegative(p.tfltr, kModel, "Tfltr");
  wecc::require_nonnegative(p.tft, kModel, "Tft");
  wecc::require_nonnegative(p.tfv, kModel, "Tfv");
  wecc::require_nonnegative(p.tp, kModel, "Tp");
  wecc::require_nonnegative(p.tlag, kModel, "Tlag");
  if (p.tfv <= kZeroTime && p.tft > kZeroTime) {
    throw NetlistError(
        std::format("{}: Tft = {} with Tfv = 0 is an improper lead "
                    "(1 + s Tft)/(1 + s Tfv), which has no realisable state",
                    kModel, p.tft));
  }
}

/// The parameters whose other checks (below, deadband, sign) let an infinity
/// through; the nonnegative checks already refuse non-finite values.
void check_finite(const RepcAParams& p) {
  const wecc::NamedValue fields[] = {
      {p.kp, "Kp"},       {p.ki, "Ki"},       {p.rc, "Rc"},       {p.xc, "Xc"},
      {p.kc, "Kc"},       {p.emax, "emax"},   {p.emin, "emin"},   {p.dbd1, "dbd1"},
      {p.dbd2, "dbd2"},   {p.qmax, "Qmax"},   {p.qmin, "Qmin"},   {p.kpg, "Kpg"},
      {p.kig, "Kig"},     {p.fdbd1, "fdbd1"}, {p.fdbd2, "fdbd2"}, {p.femax, "femax"},
      {p.femin, "femin"}, {p.pmax, "Pmax"},   {p.pmin, "Pmin"},
  };
  wecc::require_all_finite(fields, kModel);
}

void check_gains(const RepcAParams& p) {
  if (p.kp == 0.0 && p.ki == 0.0) {
    throw NetlistError(std::format("{}: Kp and Ki are both 0", kModel));
  }
  if (p.fflag && p.kpg == 0.0 && p.kig == 0.0) {
    throw NetlistError(std::format("{}: Kpg and Kig are both 0 with Fflag = 1", kModel));
  }
}

wecc::LagSpec unity_lag(double t_s) {
  return {.k = 1.0, .t_s = t_s};
}

}  // namespace

RepcA::RepcA(const RepcAParams& p) : p_(p) {
  check_time_constants(p);
  wecc::require_nonnegative(p.vfrz, kModel, "Vfrz");
  wecc::require_nonnegative(p.ddn, kModel, "Ddn");
  wecc::require_nonnegative(p.dup, kModel, "Dup");
  check_finite(p);
  wecc::require_below(p.emin, p.emax, kModel, "emin", "emax");
  wecc::require_below(p.qmin, p.qmax, kModel, "Qmin", "Qmax");
  wecc::require_below(p.femin, p.femax, kModel, "femin", "femax");
  wecc::require_below(p.pmin, p.pmax, kModel, "Pmin", "Pmax");
  wecc::require_deadband(p.dbd1, p.dbd2, kModel, "dbd1", "dbd2");
  wecc::require_deadband(p.fdbd1, p.fdbd2, kModel, "fdbd1", "fdbd2");
  check_gains(p);
}

// Magnitudes by util::magnitude and the compensation product written out in
// real arithmetic: the same bytes on every platform.
// With Rc or Xc nonzero the compensated voltage is
// not Vt, so it keeps its own magnitude.
double RepcA::compensated_voltage(const Inputs& in) const {
  if (p_.vcompflag) {
    const double i_re = in.i_pu.real();
    const double i_im = in.i_pu.imag();
    const std::complex<double> drop_pu{(p_.rc * i_re) - (p_.xc * i_im),
                                       (p_.rc * i_im) + (p_.xc * i_re)};
    return util::magnitude(in.v_pu - drop_pu);  // compensated voltage
  }
  return util::magnitude(in.v_pu) + (p_.kc * in.q_pu);
}

double RepcA::reactive(const State& s, State& n, const Inputs& in, double dt_s,
                       wecc::Method m) const {
  double err_pu = 0.0;
  if (p_.refflag) {
    wecc::lag_step_into(n.vc_filt, s.vc_filt, compensated_voltage(in), unity_lag(p_.tfltr), false,
                        dt_s,
                        m);  // voltage filter
    err_pu = s.vref_pu - n.vc_filt.y;
  } else {
    // The Q filter.
    wecc::lag_step_into(n.q_filt, s.q_filt, in.q_pu, unity_lag(p_.tfltr), false, dt_s, m);
    err_pu = s.qref_pu - n.q_filt.y;
  }
  const double e_free_pu = wecc::deadband(err_pu, p_.dbd1, p_.dbd2);
  const double e_pu = std::clamp(e_free_pu, p_.emin, p_.emax);  // error clamp
  const wecc::PiSpec spec{.kp = p_.kp, .ki = p_.ki, .out = {.lo = p_.qmin, .hi = p_.qmax}};
  const wecc::PiGate frozen{.frozen = util::magnitude(in.v_pu) < p_.vfrz};
  n.q_pi = wecc::pi_step(s.q_pi, e_pu, spec, frozen, dt_s, m);  // Q PI
  n.limited = n.limited || wecc::binds(e_free_pu, {.lo = p_.emin, .hi = p_.emax}) ||
              wecc::pi_limited(n.q_pi, e_pu, spec);
  const double u_pu = wecc::pi_output(n.q_pi, e_pu, spec);
  const wecc::LeadLagSpec lead{.tn = p_.tft, .td = p_.tfv};
  wecc::leadlag_step_into(n.q_lead, s.q_lead, u_pu, lead, dt_s, m);  // lead-lag
  return wecc::leadlag_output(n.q_lead, u_pu, lead);
}

double RepcA::active(const State& s, State& n, const Inputs& in, double dt_s,
                     wecc::Method m) const {
  // The P filter.
  wecc::lag_step_into(n.p_filt, s.p_filt, in.p_pu, unity_lag(p_.tp), false, dt_s, m);
  // The frequency error.
  const double fe_pu = wecc::deadband(s.freq_ref_pu - in.freq_pu, p_.fdbd1, p_.fdbd2);
  const double droop_pu = std::min(p_.ddn * fe_pu, 0.0) + std::max(p_.dup * fe_pu, 0.0);
  const double ep_free_pu = s.plant_pref_pu - n.p_filt.y + droop_pu;
  const double ep_pu = std::clamp(ep_free_pu, p_.femin, p_.femax);  // error clamp
  const wecc::PiSpec spec{.kp = p_.kpg, .ki = p_.kig, .out = {.lo = p_.pmin, .hi = p_.pmax}};
  n.p_pi = wecc::pi_step(s.p_pi, ep_pu, spec, {}, dt_s, m);  // P PI
  n.limited = n.limited || wecc::binds(ep_free_pu, {.lo = p_.femin, .hi = p_.femax}) ||
              wecc::pi_limited(n.p_pi, ep_pu, spec);
  wecc::lag_step_into(n.p_lag, s.p_lag, wecc::pi_output(n.p_pi, ep_pu, spec), unity_lag(p_.tlag),
                      false, dt_s, m);  // output lag
  return n.p_lag.y;
}

RepcA::State RepcA::step(const State& s, const Inputs& in, double dt_s, wecc::Method m) const {
  State n;
  step_into(n, s, in, dt_s, m);
  return n;
}

void RepcA::step_into(State& n, const State& s, const Inputs& in, double dt_s,
                      wecc::Method m) const {
  if (&n != &s) {
    n = s;
  }
  n.limited = false;
  n.out.qext_pu = reactive(s, n, in, dt_s, m);
  if (p_.fflag) {
    n.out.pref_pu = active(s, n, in, dt_s, m);  // otherwise Pref holds
  }
}

void RepcA::initialise_active(State& s, const Inputs& in0, Outputs out0) const {
  wecc::require_within(out0.pref_pu, {p_.pmin, p_.pmax, "Pmin", "Pmax"}, kModel, "initial Pref");
  wecc::require_within(0.0, {p_.femin, p_.femax, "femin", "femax"}, kModel,
                       "the zero active power error");
  // The frequency error must give a zero droop at the start: the measured frequency lies in
  // [Freq_ref - fdbd2, Freq_ref - fdbd1], else no zero-derivative start exists.
  wecc::require_within(
      in0.freq_pu,
      {kFreqRefPu - p_.fdbd2, kFreqRefPu - p_.fdbd1, "Freq_ref - fdbd2", "Freq_ref - fdbd1"},
      kModel, "initial frequency");
  s.plant_pref_pu = in0.p_pu;
  s.p_filt = wecc::lag_steady(in0.p_pu);
  s.p_pi = {.x = out0.pref_pu, .e_prev = 0.0};
  s.p_lag = wecc::lag_steady(out0.pref_pu);
}

RepcA::State RepcA::initialise(const Inputs& in0, Outputs out0) const {
  wecc::require_within(out0.qext_pu, {p_.qmin, p_.qmax, "Qmin", "Qmax"}, kModel, "initial Qext");
  wecc::require_within(0.0, {p_.emin, p_.emax, "emin", "emax"}, kModel, "the zero Q/V error");
  State s;
  const double vc0_pu = compensated_voltage(in0);
  s.vref_pu = vc0_pu;  // Vref starts at the compensated voltage, where the error is zero
  s.vc_filt = wecc::lag_steady(vc0_pu);
  s.qref_pu = in0.q_pu;
  s.q_filt = wecc::lag_steady(in0.q_pu);
  s.q_pi = {.x = out0.qext_pu, .e_prev = 0.0};
  s.q_lead = wecc::lag_steady(out0.qext_pu);
  s.freq_ref_pu = kFreqRefPu;
  s.out = out0;
  if (p_.fflag) {
    initialise_active(s, in0, out0);
  }
  return s;
}

}  // namespace dommel::control
