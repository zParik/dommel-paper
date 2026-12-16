#include "control/reec_paths.hpp"

#include "dommel/errors.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <string_view>

namespace dommel::control::reec {

namespace {

/// QFlag = 1: the Q PI (VFlag = 1), Vsel and the voltage PI.
double voltage_path(const ReecBParams& p, const ReecB::State& s, ReecB::State& n,
                    const ReecB::Inputs& in, double qlim_pu, const VoltageLoop& v, double dt_s,
                    wecc::Method m) {
  const wecc::PiSpec vs{.kp = p.kvp, .ki = p.kvi, .out = v.iq};
  const bool clamp_first = v.form == PiForm::ClampFirst;
  // REEC_D clamps the PI state into this solve's limits first.
  const wecc::PiState v_pi = clamp_first ? wecc::clamp_state(s.v_pi, vs.out) : s.v_pi;
  // The outward-push gate uses the previous step's sign of s3's input.
  const double push_pu_per_s = p.kvi * v_pi.e_prev;
  const wecc::PiGate link{.frozen = n.dip,
                          .no_increase = v_pi.x >= vs.out.hi && push_pu_per_s > 0.0,
                          .no_decrease = v_pi.x <= vs.out.lo && push_pu_per_s < 0.0};
  double vsel_pu = with_vref1(qlim_pu, v.vref1_pu);
  if (p.vflag) {
    const double e2_pu = qlim_pu - in.qgen_pu;
    const wecc::PiState q_pi =
        clamp_first ? wecc::clamp_state(s.q_pi, q_pi_spec(p).out) : s.q_pi;  // non-windup
    n.q_pi = wecc::pi_step(q_pi, e2_pu, q_pi_spec(p), link, dt_s, m);        // Q PI
    vsel_pu = wecc::pi_output(n.q_pi, e2_pu, q_pi_spec(p));
    n.limited = n.limited || wecc::pi_limited(n.q_pi, e2_pu, q_pi_spec(p));
  }
  n.limited = n.limited || wecc::binds(vsel_pu, {.lo = p.vmin, .hi = p.vmax});
  vsel_pu = std::clamp(vsel_pu, p.vmin, p.vmax);  // Vsel limits
  const double e3_pu = vsel_pu - v.feedback_pu;
  n.v_pi = wecc::pi_step(v_pi, e3_pu, vs, {.frozen = n.dip}, dt_s, m);  // voltage PI
  n.limited = n.limited || wecc::pi_limited(n.v_pi, e3_pu, vs);
  return wecc::pi_output(n.v_pi, e3_pu, vs);
}

}  // namespace

wecc::PiSpec q_pi_spec(const ReecBParams& p) {
  return {.kp = p.kqp, .ki = p.kqi, .out = {.lo = p.vmin, .hi = p.vmax}};
}

double reactive_path(const ReecBParams& p, const ReecB::State& s, ReecB::State& n,
                     const ReecB::Inputs& in, double vden_pu, const VoltageLoop& v, double dt_s,
                     wecc::Method m) {
  const double qsel_pu = p.pfflag ? n.pe_filt.y * s.tan_pfaref : in.qext_pu;  // Qsel
  const double qlim_pu = std::clamp(qsel_pu, p.qmin, p.qmax);
  n.limited = n.limited || wecc::binds(qsel_pu, {.lo = p.qmin, .hi = p.qmax});
  if (p.qflag) {
    return voltage_path(p, s, n, in, qlim_pu, v, dt_s, m);
  }
  wecc::lag_step_into(n.iq_lag, s.iq_lag, qlim_pu / vden_pu, wecc::LagSpec{.k = 1.0, .t_s = p.tiq},
                      holds_in_dip(n.dip, p.tiq), dt_s, m);  // Iq lag
  return n.iq_lag.y;
}

double active_path(const ReecBParams& p, const ReecB::State& s, ReecB::State& n, double pref_pu,
                   double vden_pu, double dt_s, wecc::Method m) {
  const wecc::Limits ramp{.lo = p.dpmin, .hi = p.dpmax};
  n.limited = wecc::binds(pref_pu - s.pref_ramp_pu,
                          wecc::require_step_bounds(wecc::step_limits(ramp, dt_s)));
  n.pref_ramp_pu = wecc::ramp_step(s.pref_ramp_pu, pref_pu, ramp, dt_s);  // Pref ramp
  const wecc::LagSpec pord{.k = 1.0, .t_s = p.tpord, .out = {.lo = p.pmin, .hi = p.pmax}};
  wecc::lag_step_into(n.pord, s.pord, n.pref_ramp_pu, pord, holds_in_dip(n.dip, p.tpord), dt_s,
                      m);  // Pord lag
  n.limited = n.limited || n.pord.limited;
  return n.pord.y / vden_pu;
}

double injection(const ReecBParams& p, double vt_filt_pu, double vref0_pu) {
  return std::clamp(p.kqv * wecc::deadband(vref0_pu - vt_filt_pu, p.dbd1, p.dbd2), p.iqll, p.iqhl);
}

double headroom(const ReecBParams& p, double other_pu) {
  return std::sqrt(std::max((p.imax * p.imax) - (other_pu * other_pu), 0.0));
}

void initialise_power_factor(const ReecBParams& p, ReecB::State& s, double p0_pu, double qlim0_pu,
                             std::string_view model) {
  if (!p.pfflag) {
    return;
  }
  if (p0_pu == 0.0 && qlim0_pu != 0.0) {
    throw SolverError(
        std::format("{}: PFFLAG = 1 with P0 = 0 and Q0 != 0 (power factor undefined)", model));
  }
  s.pe_filt = wecc::lag_steady(p0_pu);
  s.tan_pfaref = p0_pu == 0.0 ? 0.0 : qlim0_pu / p0_pu;
}

}  // namespace dommel::control::reec
