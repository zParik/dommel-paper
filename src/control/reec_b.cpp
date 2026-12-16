#include "control/reec_b.hpp"

#include "dommel/errors.hpp"

#include "control/reec_paths.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <string_view>

namespace dommel::control {

namespace {

constexpr std::string_view kModel = "REEC_B";
using reec::kVtFloorPu;

/// The parameters whose other checks (below, deadband, sign) let an infinity
/// through; nonnegative and positive checks already refuse non-finite values.
void check_finite(const ReecBParams& p) {
  const wecc::NamedValue fields[] = {
      {p.vdip, "Vdip"}, {p.vup, "Vup"},     {p.dbd1, "dbd1"},   {p.dbd2, "dbd2"}, {p.kqv, "Kqv"},
      {p.iqhl, "Iqhl"}, {p.iqll, "Iqll"},   {p.vref0, "Vref0"}, {p.qmax, "Qmax"}, {p.qmin, "Qmin"},
      {p.vmax, "Vmax"}, {p.vmin, "Vmin"},   {p.kqp, "Kqp"},     {p.kqi, "Kqi"},   {p.kvp, "Kvp"},
      {p.kvi, "Kvi"},   {p.dpmax, "dPmax"}, {p.dpmin, "dPmin"}, {p.pmax, "Pmax"}, {p.pmin, "Pmin"},
  };
  wecc::require_all_finite(fields, kModel);
}

void check_gains(const ReecBParams& p) {
  if (p.qflag && p.kvp == 0.0 && p.kvi == 0.0) {
    throw NetlistError(std::format("{}: Kvp and Kvi are both 0 with QFLAG = 1", kModel));
  }
  if (p.qflag && p.vflag && p.kqp == 0.0 && p.kqi == 0.0) {
    throw NetlistError(std::format("{}: Kqp and Kqi are both 0 with QFLAG = VFLAG = 1", kModel));
  }
}

}  // namespace

ReecB::ReecB(const ReecBParams& p) : p_(p) {
  wecc::require_nonnegative(p.trv, kModel, "Trv");
  wecc::require_nonnegative(p.tp, kModel, "Tp");
  wecc::require_nonnegative(p.tiq, kModel, "Tiq");
  wecc::require_nonnegative(p.tpord, kModel, "Tpord");
  wecc::require_positive(p.imax, kModel, "Imax");
  check_finite(p);
  wecc::require_below(p.qmin, p.qmax, kModel, "Qmin", "Qmax");
  wecc::require_below(p.vmin, p.vmax, kModel, "Vmin", "Vmax");
  wecc::require_below(p.pmin, p.pmax, kModel, "Pmin", "Pmax");
  wecc::require_below(p.iqll, p.iqhl, kModel, "Iqll", "Iqhl");
  wecc::require_below(p.vdip, p.vup, kModel, "Vdip", "Vup");
  wecc::require_deadband(p.dbd1, p.dbd2, kModel, "dbd1", "dbd2");
  wecc::require_deadband(p.dpmin, p.dpmax, kModel, "dPmin", "dPmax");
  check_gains(p);
}

bool ReecB::in_dip(double vt_pu) const {
  return vt_pu < p_.vdip || vt_pu > p_.vup;
}  // the voltage-dip test

double ReecB::iq_limit(double ipcmd_pu) const {
  return p_.pqflag ? reec::headroom(p_, ipcmd_pu) : p_.imax;  // the converter current limit
}

double ReecB::reactive_path(const State& s, State& n, const Inputs& in, double vden_pu,
                            double iqmax_pu, double dt_s, wecc::Method m) const {
  // The voltage PI reads Vt_filt and works in [-Iqmax, Iqmax].
  return reec::reactive_path(p_, s, n, in, vden_pu,
                             {.feedback_pu = n.vt_filt.y, .iq = {.lo = -iqmax_pu, .hi = iqmax_pu}},
                             dt_s, m);
}

ReecB::State ReecB::step(const State& s, const Inputs& in, double dt_s, wecc::Method m) const {
  State n;
  step_into(n, s, in, dt_s, m);
  return n;
}

void ReecB::step_into(State& n, const State& s, const Inputs& in, double dt_s,
                      wecc::Method m) const {
  n = s;
  n.dip = in_dip(in.vt_pu);
  wecc::lag_step_into(n.vt_filt, s.vt_filt, in.vt_pu, wecc::LagSpec{.k = 1.0, .t_s = p_.trv}, false,
                      dt_s, m);  // terminal-voltage filter
  if (p_.pfflag) {
    wecc::lag_step_into(n.pe_filt, s.pe_filt, in.pe_pu, wecc::LagSpec{.k = 1.0, .t_s = p_.tp},
                        false, dt_s, m);  // active-power filter
  }
  const double vden_pu = std::max(n.vt_filt.y, kVtFloorPu);
  const double ip_free_pu = reec::active_path(p_, s, n, in.pref_pu, vden_pu, dt_s, m);
  const double iqinj_pu = reec::injection(p_, n.vt_filt.y, s.vref0_pu);  // Kqv injection
  n.limited = n.limited || wecc::on_bound(iqinj_pu, {.lo = p_.iqll, .hi = p_.iqhl});
  if (p_.pqflag) {  // P priority
    n.cmd.ipcmd_pu = std::clamp(ip_free_pu, 0.0, p_.imax);
    const double iqmax_pu = iq_limit(n.cmd.ipcmd_pu);
    const double iq_free_pu = reactive_path(s, n, in, vden_pu, iqmax_pu, dt_s, m) + iqinj_pu;
    n.cmd.iqcmd_pu = std::clamp(iq_free_pu, -iqmax_pu, iqmax_pu);
    n.ilim = wecc::binds(ip_free_pu, {.lo = 0.0, .hi = p_.imax}) ||
             wecc::binds(iq_free_pu, {.lo = -iqmax_pu, .hi = iqmax_pu});
  } else {  // Q priority
    const double iq_free_pu = reactive_path(s, n, in, vden_pu, p_.imax, dt_s, m) + iqinj_pu;
    n.cmd.iqcmd_pu = std::clamp(iq_free_pu, -p_.imax, p_.imax);
    const double ipmax_pu = reec::headroom(p_, n.cmd.iqcmd_pu);
    n.cmd.ipcmd_pu = std::clamp(ip_free_pu, 0.0, ipmax_pu);
    n.ilim = wecc::binds(iq_free_pu, {.lo = -p_.imax, .hi = p_.imax}) ||
             wecc::binds(ip_free_pu, {.lo = 0.0, .hi = ipmax_pu});
  }
}

void ReecB::check_current_limit(Commands c) const {
  if (c.ipcmd_pu < -wecc::kLimitTolPu) {  // Ipmin = 0 within the tolerance
    throw SolverError(std::format(
        "{}: initial active current {} pu is below Ipmin = 0 (the model only generates)", kModel,
        c.ipcmd_pu));
  }
  const double iq_limit_pu = iq_limit(c.ipcmd_pu);
  const double ip_limit_pu = p_.pqflag ? p_.imax : reec::headroom(p_, c.iqcmd_pu);
  const bool q_ok = std::abs(c.iqcmd_pu) <= iq_limit_pu + wecc::kLimitTolPu;
  const bool p_ok = c.ipcmd_pu <= ip_limit_pu + wecc::kLimitTolPu;
  if (!q_ok || !p_ok) {
    throw SolverError(std::format(
        "{}: initial current (Ip, Iq) = ({}, {}) pu is outside the converter limit Imax = {}",
        kModel, c.ipcmd_pu, c.iqcmd_pu, p_.imax));
  }
}

double ReecB::initialise_reactive(State& s, double vt0_pu, double q0_pu, double path0_pu,
                                  double vden_pu) const {
  if (!p_.qflag) {
    s.iq_lag = wecc::lag_steady(path0_pu);
    return path0_pu * vden_pu;
  }
  const double iqmax_pu = iq_limit(s.cmd.ipcmd_pu);
  wecc::require_within(path0_pu, {-iqmax_pu, iqmax_pu, "-Iqmax", "Iqmax"}, kModel,
                       "initial voltage-regulator output");
  wecc::require_within(vt0_pu, {p_.vmin, p_.vmax, "Vmin", "Vmax"}, kModel,
                       "initial terminal voltage");
  s.v_pi = {.x = path0_pu, .e_prev = 0.0};
  if (!p_.vflag) {
    return vt0_pu;  // Qext carries the voltage reference
  }
  s.q_pi = {.x = vt0_pu, .e_prev = 0.0};
  return q0_pu;
}

ReecB::Init ReecB::initialise(double vt0_pu, double p0_pu, double q0_pu, Commands cmd0) const {
  check_current_limit(cmd0);
  Init out;
  State& s = out.state;
  s.vt_filt = wecc::lag_steady(vt0_pu);
  s.vref0_pu = p_.vref0 != 0.0 ? p_.vref0 : vt0_pu;  // the voltage reference
  s.dip = in_dip(vt0_pu);
  s.cmd = cmd0;
  const double vden_pu = std::max(vt0_pu, kVtFloorPu);
  const double pord0_pu = cmd0.ipcmd_pu * vden_pu;
  wecc::require_within(pord0_pu, {p_.pmin, p_.pmax, "Pmin", "Pmax"}, kModel, "initial Pord");
  s.pord = wecc::lag_steady(pord0_pu);
  s.pref_ramp_pu = pord0_pu;
  out.pref0_pu = pord0_pu;
  const double qlim0_pu = initialise_reactive(
      s, vt0_pu, q0_pu, cmd0.iqcmd_pu - reec::injection(p_, vt0_pu, s.vref0_pu), vden_pu);
  wecc::require_within(qlim0_pu, {p_.qmin, p_.qmax, "Qmin", "Qmax"}, kModel, "initial Q reference");
  reec::initialise_power_factor(p_, s, p0_pu, qlim0_pu, kModel);
  out.qext0_pu = qlim0_pu;
  return out;
}

}  // namespace dommel::control
