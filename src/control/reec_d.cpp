#include "control/reec_d.hpp"

#include "dommel/errors.hpp"

#include "control/reec_paths.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <format>
#include <string>
#include <string_view>

namespace dommel::control {

namespace {

constexpr std::string_view kModel = "REEC_D";
using reec::kVtFloorPu;

/// The longest hold or delay accepted for Thld (either sign), Thld2 and
/// Tblk_delay [s]. 1e6 s (11.6 days) exceeds any run either engine is used
/// for, and with it the count n(T) = T / H of a deadline timer stays
/// below the 2^52 at which stl::duration_samples stops (its exact range) for
/// every step H above 1e6 / 2^52 = 2.2e-10 s.
constexpr double kMaxHoldS = 1e6;

void require_hold(double t_s, std::string_view name) {
  if (!(std::abs(t_s) <= kMaxHoldS)) {
    throw NetlistError(
        std::format("{}: {} = {} s exceeds the longest hold accepted, {} s in "
                    "magnitude",
                    kModel, name, t_s, kMaxHoldS));
  }
}

/// The parameters whose other checks let an infinity through.
void check_added(const ReecDParams& d) {
  const wecc::NamedValue fields[] = {
      {d.rc, "Rc"},     {d.xc, "Xc"},       {d.kc, "Kc"},
      {d.ke, "Ke"},     {d.vref1, "Vref1"}, {d.iqfrz, "Iqfrz"},
      {d.thld, "Thld"}, {d.vblkl, "Vblkl"}, {d.vblkh, "Vblkh"},
  };
  wecc::require_all_finite(fields, kModel);
  wecc::require_nonnegative(d.tr1, kModel, "Tr1");
  wecc::require_nonnegative(d.thld2, kModel, "Thld2");
  wecc::require_nonnegative(d.tblk_delay, kModel, "Tblkdelay");
  require_hold(d.thld, "Thld");
  require_hold(d.thld2, "Thld2");
  require_hold(d.tblk_delay, "Tblkdelay");
  if (!(d.ke >= 0.0 && d.ke <= 1.0)) {  // WECC memo Rev27b p. 9
    throw NetlistError(std::format("{}: Ke must lie in [0, 1], got {}", kModel, d.ke));
  }
  wecc::require_below(d.vblkl, d.vblkh, kModel, "Vblkl", "Vblkh");
  if (d.vdlq) {
    wecc::require_vdl(*d.vdlq, false, kModel, "VDLq");
  }
  if (d.vdlp) {
    wecc::require_vdl(*d.vdlp, true, kModel, "VDLp");  // the ip values are >= 0 (p. 9)
  }
}

/// `b` after REEC_B's own checks of the shared parameters, its refusal
/// named as REEC_D's.
const ReecBParams& checked_shared(const ReecBParams& b) {
  try {
    (void)ReecB(b);
  } catch (const NetlistError& e) {
    throw NetlistError(std::format("{}: shared parameters: {}", kModel, e.what()));
  }
  return b;
}

/// Iqmin = Iqmax when Iqmax < 0, else -Iqmax.
wecc::Limits iq_limits(double iqmax_pu) {
  return {.lo = iqmax_pu < 0.0 ? iqmax_pu : -iqmax_pu, .hi = iqmax_pu};
}

/// A hold that reaches its deadline on this solve ends.
void expire(ReecD::Hold& h, ReecD::Clock at) {
  if (h.active && wecc::reached(at.t_s, h.deadline_s, at.h_s)) {
    h.active = false;
  }
}

}  // namespace

ReecD::ReecD(const ReecBParams& b, const ReecDParams& d) : b_(checked_shared(b)), d_(d) {
  check_added(d);
}

double ReecD::compensated(const Inputs& in) const {
  if (!d_.vcmpflag) {
    return in.base.vt_pu + (d_.kc * in.base.qgen_pu);  // compensated voltage, Vcmpflag = 0
  }
  // Compensated voltage for Vcmpflag = 1: |Vt - (rc + j Xc) It|, written out so
  // that only +, -, * and the correctly rounded sqrt run (no hypot, no complex helper).
  const double re = in.v_pu.real() - ((d_.rc * in.i_pu.real()) - (d_.xc * in.i_pu.imag()));
  const double im = in.v_pu.imag() - ((d_.rc * in.i_pu.imag()) + (d_.xc * in.i_pu.real()));
  return std::sqrt((re * re) + (im * im));
}

bool ReecD::in_dip(double vt_filt_pu) const {
  return vt_filt_pu < b_.vdip || vt_filt_pu > b_.vup;  // voltage dip
}

bool ReecD::in_block_band(double vt_filt_pu) const {
  // The band is inclusive at both edges.
  return vt_filt_pu <= d_.vblkl || vt_filt_pu >= d_.vblkh;
}

double ReecD::iq_bound(double vt_filt_pu, double cap_pu) const {
  // An absent table is no bound.
  return d_.vdlq ? std::min(wecc::vdl_value(*d_.vdlq, vt_filt_pu), cap_pu) : cap_pu;
}

double ReecD::ip_bound(double vt_filt_pu, double cap_pu) const {
  return d_.vdlp ? std::min(wecc::vdl_value(*d_.vdlp, vt_filt_pu), cap_pu) : cap_pu;
}

void ReecD::step_machines(const State& s, State& n, Clock at) const {
  Extra& x = n.extra;
  const double s0 = n.reec.vt_filt.y;
  if (in_block_band(s0)) {  // block machine, from any state
    x.block = Block::Blocked;
  } else if (x.block == Block::Blocked) {
    x.block = Block::Releasing;
    x.release_s = wecc::deadline(at.t_s, d_.tblk_delay, at.h_s);
  }
  if (x.block == Block::Releasing && wecc::reached(at.t_s, x.release_s, at.h_s)) {
    x.block = Block::Free;  // Tblk_delay = 0 frees on the re-entry solve
  }
  if (!s.reec.dip && n.reec.dip) {  // a rising edge cancels the holds
    x.iq_hold.active = false;
    x.ip_hold.active = false;
  }
  if (s.reec.dip && !n.reec.dip) {  // the falling edge
    if (d_.thld != 0.0) {
      // A negative Thld lasts |Thld| seconds.
      x.iq_hold = {.active = true,
                   .value_pu = d_.thld > 0.0 ? s.extra.iqcmd_bl_pu : d_.iqfrz,
                   .deadline_s = wecc::deadline(at.t_s, std::abs(d_.thld), at.h_s)};
    }
    if (d_.thld2 > 0.0) {
      x.ip_hold = {.active = true,
                   .value_pu = s.reec.cmd.ipcmd_pu,
                   .ipmax_pu = s.extra.ipmax_pu,
                   .deadline_s = wecc::deadline(at.t_s, d_.thld2, at.h_s)};
    }
  }
  expire(x.iq_hold, at);
  expire(x.ip_hold, at);
}

double ReecD::reactive(const State& s, State& n, const Inputs& in, double vden_pu, wecc::Limits iq,
                       double dt_s, wecc::Method m) const {
  // The voltage PI reads s7 and works in this solve's [Iqmin, Iqmax],
  // in the memo's non-windup form.
  return reec::reactive_path(b_, s.reec, n.reec, in.base, vden_pu,
                             {.feedback_pu = n.extra.vcomp.y,
                              .iq = iq,
                              .form = reec::PiForm::ClampFirst,
                              .vref1_pu = d_.vref1},
                             dt_s, m);
}

wecc::Limits ReecD::ip_limits(const Extra& x, double vt_filt_pu, double cap_pu) const {
  // A held Ip keeps the limit it had when the hold started.
  double ipmax_pu = x.ip_hold.active ? x.ip_hold.ipmax_pu : ip_bound(vt_filt_pu, cap_pu);
  if (x.block != Block::Free) {
    ipmax_pu = 0.0;  // blocking wins over a hold
  }
  return {.lo = -(d_.ke * ipmax_pu), .hi = ipmax_pu};
}

wecc::Limits ReecD::iq_limits_at(const Extra& x, double vt_filt_pu, double cap_pu) const {
  if (x.block != Block::Free) {
    return {.lo = 0.0, .hi = 0.0};  // blocking zeroes both limits
  }
  return iq_limits(iq_bound(vt_filt_pu, cap_pu));
}

void ReecD::step_commands(const State& s, State& n, const Inputs& in, double ip_free_pu,
                          double iqinj_pu, double vden_pu, double dt_s, wecc::Method m) const {
  ReecB::State& r = n.reec;
  Extra& x = n.extra;
  const double s0 = r.vt_filt.y;
  const double ip_in_pu = x.ip_hold.active ? x.ip_hold.value_pu : ip_free_pu;  // held Ip
  wecc::Limits ip{};
  wecc::Limits iq{};
  if (b_.pqflag) {  // P priority: Ipcmd first
    ip = ip_limits(x, s0, b_.imax);
    r.cmd.ipcmd_pu = wecc::clamp(ip_in_pu, ip);
    iq = iq_limits_at(x, s0, reec::headroom(b_, r.cmd.ipcmd_pu));
  } else {  // Q priority: Iqcmd first
    iq = iq_limits_at(x, s0, b_.imax);
  }
  // The voltage path plus the injection.
  x.iqcmd_bl_pu = reactive(s, n, in, vden_pu, iq, dt_s, m) + iqinj_pu;
  const double iq_in_pu = x.iq_hold.active ? x.iq_hold.value_pu : x.iqcmd_bl_pu;  // held Iq
  r.cmd.iqcmd_pu = wecc::clamp(iq_in_pu, iq);
  if (!b_.pqflag) {
    ip = ip_limits(x, s0, reec::headroom(b_, r.cmd.iqcmd_pu));
    r.cmd.ipcmd_pu = wecc::clamp(ip_in_pu, ip);
  }
  x.ipmax_pu = ip.hi;
  r.ilim = wecc::binds(iq_in_pu, iq) || wecc::binds(ip_in_pu, ip);
}

ReecD::State ReecD::step(const State& s, const Inputs& in, Clock at, double dt_s,
                         wecc::Method m) const {
  State n = s;
  ReecB::State& r = n.reec;
  // The voltage filter.
  wecc::lag_step_into(r.vt_filt, s.reec.vt_filt, in.base.vt_pu,
                      wecc::LagSpec{.k = 1.0, .t_s = b_.trv}, false, dt_s, m);
  r.dip = in_dip(r.vt_filt.y);
  step_machines(s, n, at);
  if (b_.qflag) {  // s7 feeds the voltage PI only
    wecc::lag_step_into(n.extra.vcomp, s.extra.vcomp, compensated(in),
                        wecc::LagSpec{.k = 1.0, .t_s = d_.tr1}, false, dt_s, m);
  }
  if (b_.pfflag) {
    // The power filter.
    wecc::lag_step_into(r.pe_filt, s.reec.pe_filt, in.base.pe_pu,
                        wecc::LagSpec{.k = 1.0, .t_s = b_.tp}, false, dt_s, m);
  }
  const double vden_pu = std::max(r.vt_filt.y, kVtFloorPu);
  const double ip_free_pu = reec::active_path(b_, s.reec, r, in.base.pref_pu, vden_pu, dt_s, m);
  // The Kqv injection.
  const double iqinj_pu = reec::injection(b_, r.vt_filt.y, s.reec.vref0_pu);
  r.limited = r.limited || wecc::on_bound(iqinj_pu, {.lo = b_.iqll, .hi = b_.iqhl});
  step_commands(s, n, in, ip_free_pu, iqinj_pu, vden_pu, dt_s, m);
  return n;
}

ReecD::Limits4 ReecD::limits_at(double vt0_pu, ReecB::Commands c) const {
  const Extra free{};
  wecc::Limits ip{};
  wecc::Limits iq{};
  if (b_.pqflag) {
    ip = ip_limits(free, vt0_pu, b_.imax);
    iq = iq_limits_at(free, vt0_pu, reec::headroom(b_, c.ipcmd_pu));
  } else {
    iq = iq_limits_at(free, vt0_pu, b_.imax);
    ip = ip_limits(free, vt0_pu, reec::headroom(b_, c.iqcmd_pu));
  }
  wecc::require_within(c.iqcmd_pu, {iq.lo, iq.hi, "Iqmin", "Iqmax"}, kModel,
                       "initial reactive current command");
  wecc::require_within(c.ipcmd_pu, {ip.lo, ip.hi, "Ipmin", "Ipmax"}, kModel,
                       "initial active current command");
  return {.iqmin = iq.lo, .iqmax = iq.hi, .ipmin = ip.lo, .ipmax = ip.hi};
}

double ReecD::initialise_reactive(State& s, double vc0_pu, double q0_pu, double path0_pu,
                                  double vden_pu, const Limits4& l) const {
  ReecB::State& r = s.reec;
  if (!b_.qflag) {
    r.iq_lag = wecc::lag_steady(path0_pu);
    return path0_pu * vden_pu;
  }
  wecc::require_within(path0_pu, {l.iqmin, l.iqmax, "Iqmin", "Iqmax"}, kModel,
                       "initial voltage-regulator output");
  wecc::require_within(vc0_pu, {b_.vmin, b_.vmax, "Vmin", "Vmax"}, kModel,
                       "initial compensated voltage");
  r.v_pi = {.x = path0_pu, .e_prev = 0.0};
  if (!b_.vflag) {
    return d_.vref1 == 0.0 ? vc0_pu : vc0_pu - d_.vref1;  // Vsel0 = Qlim0 + Vref1 = Vc0
  }
  r.q_pi = {.x = vc0_pu, .e_prev = 0.0};
  return q0_pu;
}

ReecD::Init ReecD::initialise(double vt0_pu, double p0_pu, double q0_pu, ReecB::Commands cmd0,
                              std::complex<double> i0_pu) const {
  if (in_block_band(vt0_pu)) {
    throw SolverError(std::format(
        "{}: initial terminal voltage {} pu is in the blocking band (Vt_filt <= Vblkl = {} or "
        ">= Vblkh = {}), where Ip = Iq = 0 contradicts the initial power",
        kModel, vt0_pu, d_.vblkl, d_.vblkh));
  }
  const Limits4 l = limits_at(vt0_pu, cmd0);
  Init out;
  ReecB::State& r = out.state.reec;
  r.vt_filt = wecc::lag_steady(vt0_pu);
  r.vref0_pu = b_.vref0 != 0.0 ? b_.vref0 : vt0_pu;  // the voltage reference
  r.dip = in_dip(vt0_pu);
  r.cmd = cmd0;
  const double vden_pu = std::max(vt0_pu, kVtFloorPu);
  const double pord0_pu = cmd0.ipcmd_pu * vden_pu;
  wecc::require_within(pord0_pu, {b_.pmin, b_.pmax, "Pmin", "Pmax"}, kModel, "initial Pord");
  r.pord = wecc::lag_steady(pord0_pu);
  r.pref_ramp_pu = pord0_pu;
  out.pref0_pu = pord0_pu;
  const double vc0_pu = compensated(
      {.base = {.vt_pu = vt0_pu, .qgen_pu = q0_pu}, .v_pu = {vt0_pu, 0.0}, .i_pu = i0_pu});
  out.state.extra.vcomp = wecc::lag_steady(vc0_pu);
  const double path0_pu = cmd0.iqcmd_pu - reec::injection(b_, vt0_pu, r.vref0_pu);
  const double qlim0_pu = initialise_reactive(out.state, vc0_pu, q0_pu, path0_pu, vden_pu, l);
  wecc::require_within(qlim0_pu, {b_.qmin, b_.qmax, "Qmin", "Qmax"}, kModel,
                       "initial Q reference");
  reec::initialise_power_factor(b_, r, p0_pu, qlim0_pu, kModel);
  out.state.extra.iqcmd_bl_pu = cmd0.iqcmd_pu;
  out.state.extra.ipmax_pu = l.ipmax;
  out.qext0_pu = qlim0_pu;
  return out;
}

}  // namespace dommel::control
