#include "control/regc_a.hpp"

#include "dommel/errors.hpp"

#include <algorithm>
#include <format>
#include <string_view>

namespace dommel::control {

namespace {

constexpr std::string_view kModel = "REGC_A";

/// The parameters whose other checks (below, sign, threshold) let an
/// infinity through; nonnegative and positive checks already refuse
/// non-finite values. LVPL's breakpoints are checked only with Lvplsw = 1.
void check_finite(const RegcAParams& p) {
  const wecc::NamedValue fields[] = {
      {p.tfltr, "Tfltr"},   {p.lvpnt1, "Lvpnt1"}, {p.iolim, "Iolim"},
      {p.iqrmax, "Iqrmax"}, {p.iqrmin, "Iqrmin"},
  };
  wecc::require_all_finite(fields, kModel);
}

void check_filter(const RegcAParams& p) {
  if (!(p.tfltr > kZeroTime)) {
    throw NetlistError(std::format(
        "{}: Tfltr must exceed {} s, got {}: an algebraic voltage state restores the raw "
        "form of the low-voltage active current gain and the high-voltage clamp, whose loop "
        "through the network is unstable at every inductive terminal",
        kModel, kZeroTime, p.tfltr));
  }
}

void check_lvpl(const RegcAParams& p) {
  if (p.lvplsw) {
    const wecc::NamedValue breakpoints[] = {{p.zerox, "Zerox"}, {p.brkpt, "Brkpt"}};
    wecc::require_all_finite(breakpoints, kModel);
    wecc::require_below(p.zerox, p.brkpt, kModel, "Zerox", "Brkpt");
    wecc::require_positive(p.lvpl1, kModel, "Lvpl1");
  }
}

void check_signs(const RegcAParams& p) {
  if (!(p.iolim <= 0.0)) {
    throw NetlistError(std::format("{}: Iolim must be <= 0, got {}", kModel, p.iolim));
  }
  if (!(p.accel > 0.0 && p.accel <= 1.0)) {
    throw NetlistError(std::format("{}: Accel must lie in (0, 1], got {}", kModel, p.accel));
  }
}

double sign_of(double x) {
  if (x > 0.0) {
    return 1.0;
  }
  return x < 0.0 ? -1.0 : 0.0;
}

}  // namespace

RegcA::RegcA(const RegcAParams& p) : p_(p) {
  wecc::require_nonnegative(p.tg, kModel, "Tg");
  check_finite(p);
  check_filter(p);
  wecc::require_positive(p.rrpwr, kModel, "Rrpwr");
  check_lvpl(p);
  wecc::require_nonnegative(p.lvpnt0, kModel, "Lvpnt0");
  wecc::require_below(p.lvpnt0, p.lvpnt1, kModel, "Lvpnt0", "Lvpnt1");
  wecc::require_positive(p.volim, kModel, "Volim");
  wecc::require_nonnegative(p.khv, kModel, "Khv");
  check_signs(p);
}

double RegcA::lvpl(double v_pu) const {
  if (v_pu <= p_.zerox) {
    return 0.0;
  }
  if (v_pu > p_.brkpt) {
    return kNoUpper;
  }
  return p_.lvpl1 * (v_pu - p_.zerox) / (p_.brkpt - p_.zerox);
}

double RegcA::lvacm_gain(double v_pu) const {
  return std::clamp((v_pu - p_.lvpnt0) / (p_.lvpnt1 - p_.lvpnt0), 0.0, 1.0);
}

double RegcA::hv_reduction_pu(double v_pu) const {
  return p_.khv * std::max(v_pu - p_.volim, 0.0);
}

// The recovery rate limit, chosen by the sign of the initial Q, taken in the direction of
// the reactive power injected.
wecc::LagSpec RegcA::iq_spec(double q0_sign) const {
  wecc::LagSpec s{.k = 1.0, .t_s = p_.tg};
  if (q0_sign > 0.0 && p_.iqrmax > 0.0) {
    s.rate.hi = p_.iqrmax;
  }
  if (q0_sign < 0.0 && p_.iqrmin < 0.0) {
    s.rate.lo = p_.iqrmin;
  }
  return s;
}

// rrpwr as the upper rate, LVPL(s2) as the non-windup upper limit.
wecc::LagSpec RegcA::ip_spec(double v_pu) const {
  return {.k = 1.0,
          .t_s = p_.tg,
          .out = {.lo = kNoLower, .hi = p_.lvplsw ? lvpl(v_pu) : kNoUpper},
          .rate = {.lo = kNoLower, .hi = p_.rrpwr}};
}

RegcA::State RegcA::initialise(double vt0_pu, Output out0) const {
  const double gain = lvacm_gain(vt0_pu);
  if (gain <= 0.0 && out0.ip != 0.0) {
    throw SolverError(std::format(
        "{}: initial terminal voltage {} pu is at or below Lvpnt0 {} with a nonzero active "
        "current {} pu",
        kModel, vt0_pu, p_.lvpnt0, out0.ip));
  }
  const double ip_pu = gain > 0.0 ? out0.ip / gain : 0.0;
  if (p_.lvplsw && ip_pu > lvpl(vt0_pu)) {
    throw SolverError(std::format("{}: initial active current {} pu is above LVPL({}) = {}", kModel,
                                  ip_pu, vt0_pu, lvpl(vt0_pu)));
  }
  const double hv_pu = hv_reduction_pu(vt0_pu);
  if (out0.iq < p_.iolim || (out0.iq == p_.iolim && hv_pu > 0.0)) {
    throw SolverError(std::format(
        "{}: initial reactive current {} pu is at or below Iolim {} (state undetermined)", kModel,
        out0.iq, p_.iolim));
  }
  return {.iq = wecc::lag_steady(out0.iq + hv_pu),
          .ip = wecc::lag_steady(ip_pu),
          .v = wecc::lag_steady(vt0_pu),
          .q0_sign = sign_of(out0.iq)};
}

RegcA::State RegcA::step(const State& s, double ipcmd_pu, double iqcmd_pu, double vt_pu,
                         double dt_s, wecc::Method m) const {
  State n;
  step_into(n, s, ipcmd_pu, iqcmd_pu, vt_pu, dt_s, m);
  return n;
}

void RegcA::step_into(State& n, const State& s, double ipcmd_pu, double iqcmd_pu, double vt_pu,
                      double dt_s, wecc::Method m) const {
  if (&n != &s) {
    n = s;
  }
  wecc::lag_step_into(n.v, s.v, vt_pu, wecc::LagSpec{.k = 1.0, .t_s = p_.tfltr}, false, dt_s, m);
  wecc::lag_step_into(n.iq, s.iq, iqcmd_pu, iq_spec(s.q0_sign), false, dt_s, m);
  wecc::lag_step_into(n.ip, s.ip, ipcmd_pu, ip_spec(n.v.y), false, dt_s, m);
}

RegcA::Output RegcA::output(const State& s) const {
  return output(s, s.v.y);
}

RegcA::Output RegcA::output(const State& s, double v_pu) const {
  Output o;
  output_into(o, s, v_pu);
  return o;
}

void RegcA::output_into(Output& o, const State& s, double v_pu) const {
  const double iq_free_pu = s.iq.y - hv_reduction_pu(v_pu);
  o.ip = lvacm_gain(v_pu) * s.ip.y;
  o.iq = std::max(iq_free_pu, p_.iolim);
  o.iq_floored = iq_free_pu <= p_.iolim;
}

}  // namespace dommel::control
