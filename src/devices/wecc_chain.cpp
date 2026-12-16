#include "devices/wecc_chain.hpp"

#include "dommel/control/params.hpp"
#include "dommel/errors.hpp"

#include "control/pll.hpp"
#include "control/reec_b.hpp"
#include "control/reec_d.hpp"
#include "control/regc_a.hpp"
#include "control/repc_a.hpp"
#include "control/wecc_blocks.hpp"
#include "control/wecc_checks.hpp"
#include "control/wecc_liveness.hpp"
#include "control/zero_time.hpp"
#include "cyber/bank.hpp"
#include "cyber/tap.hpp"
#include "cyber/target.hpp"
#include "devices/damper_certificate.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <format>
#include <functional>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::devices {

namespace {

using cd = std::complex<double>;
using Sig = control::ChainSignal;

constexpr std::size_t index(Sig s) {
  return static_cast<std::size_t>(s);
}

/// A model constructed from its parameters, its `NetlistError` prefixed with
/// the inverter's name.
template <class Model, class Params>
Model named_model(const Params& p, std::string_view name) {
  try {
    return Model(p);
  } catch (const NetlistError& e) {
    throw NetlistError(std::string(name) + ": " + e.what());
  }
}

std::optional<control::RepcA> plant_controller(const control::WeccIbrParams& p,
                                               std::string_view name) {
  if (!p.repc) {
    return std::nullopt;
  }
  return named_model<control::RepcA>(*p.repc, name);
}

std::optional<control::ReecD> electrical_controls_d(const control::WeccIbrParams& p,
                                                    std::string_view name) {
  if (!p.reec_d) {
    return std::nullopt;
  }
  try {
    return control::ReecD(p.reec, *p.reec_d);
  } catch (const NetlistError& e) {
    throw NetlistError(std::string(name) + ": " + e.what());
  }
}

/// `p` after the chain-level refusals (control::check_wecc_chain: a chain with
/// no voltage lag, the measurement lag's rules), which come
/// before the models' own parameter checks as the EMT store ordered them.
const control::WeccIbrParams& checked_chain(const control::WeccIbrParams& p,
                                            std::string_view name) {
  control::check_wecc_chain(p, name);
  return p;
}

/// The terminal phasor that REEC_D's
/// compensation reads without a transducer, given the tapped Vt
/// `vt_tapped_pu`. It is in.v_pu scaled by vt_tapped / in.vt_pu, so its
/// magnitude is the tapped Vt wherever |v| = Vt, and it is in.v_pu itself
/// when the tap leaves Vt unchanged. At Vt = 0 the phasor has no angle to
/// keep: when the compensation reads only a magnitude (Vcmpflag = 0, or rc =
/// Xc = 0) the tapped Vt on the d axis is exact; otherwise |Vt - (rc + j Xc)
/// It| depends on the missing angle and the step throws `SolverError`.
cd tapped_phasor(const WeccChain::Inputs& in, double vt_tapped_pu, const control::ReecDParams& d,
                 std::string_view name) {
  if (vt_tapped_pu == in.vt_pu) {
    return in.v_pu;
  }
  if (in.vt_pu != 0.0) {
    return in.v_pu * (vt_tapped_pu / in.vt_pu);
  }
  if (!d.vcmpflag || (d.rc == 0.0 && d.xc == 0.0)) {
    return {vt_tapped_pu, 0.0};
  }
  throw SolverError(std::format(
      "{}: REEC_D Vcmpflag = 1 with rc or Xc nonzero and no measurement lag: the vt tap moves "
      "Vt = 0 to {} pu, and the compensated voltage |Vt - (rc + j Xc) It| needs an angle that "
      "a zero phasor does not have",
      name, vt_tapped_pu));
}

}  // namespace

WeccChain::WeccChain(const control::WeccIbrParams& p, std::string_view name)
    : regc_(named_model<control::RegcA>(checked_chain(p, name).regc, name)),
      reec_(named_model<control::ReecB>(p.reec, name)),
      reec_d_(electrical_controls_d(p, name)),
      repc_(plant_controller(p, name)),
      vmeas_{.k = 1.0, .t_s = p.tvm_s},
      lagged_(p.tvm_s > control::kZeroTime),
      name_(name) {}

WeccChain::State WeccChain::initialise(double vt0_pu, control::RegcA::Output out0) const {
  State st;
  const double p0_pu = vt0_pu * out0.ip;  // initial P at the rest current
  const double q0_pu = vt0_pu * out0.iq;
  st.vmeas = control::wecc::lag_steady(vt0_pu);  // the measurement lag starts at rest
  try {
    // REGC_A starts at rest: its voltage state is Vt0.
    st.regc = regc_.initialise(vt0_pu, out0);
    const control::ReecB::Commands cmd0{.ipcmd_pu = st.regc.ip.y, .iqcmd_pu = st.regc.iq.y};
    control::ReecB::Init reec;
    if (reec_d_) {  // initialisation of the REEC_D variant
      const control::ReecD::Init d =
          reec_d_->initialise(vt0_pu, p0_pu, q0_pu, cmd0, {out0.ip, -out0.iq});
      reec = {.state = d.state.reec, .pref0_pu = d.pref0_pu, .qext0_pu = d.qext0_pu};
      st.reec_d = d.state.extra;
    } else {
      reec = reec_.initialise(vt0_pu, p0_pu, q0_pu, cmd0);  // REEC_B at rest
    }
    st.reec = reec.state;
    st.pref_hold_pu = reec.pref0_pu;
    st.qext_hold_pu = reec.qext0_pu;
    if (repc_) {
      st.repc = repc_->initialise({.v_pu = {vt0_pu, 0.0},
                                   .i_pu = {out0.ip, -out0.iq},
                                   .p_pu = p0_pu,
                                   .q_pu = q0_pu,
                                   .freq_pu = kRatedFreqPu},
                                  // REPC_A at rest.
                                  {.pref_pu = reec.pref0_pu, .qext_pu = reec.qext0_pu});
    }
  } catch (const SolverError& e) {
    throw SolverError(name_ + ": " + e.what());
  }
  st.out = regc_.output(st.regc);
  st.pref_pu = st.pref_hold_pu;
  st.qext_pu = st.qext_hold_pu;
  st.x = {vt0_pu,
          p0_pu,
          q0_pu,
          kRatedFreqPu,
          st.pref_hold_pu,
          st.qext_hold_pu,
          st.reec.cmd.ipcmd_pu,
          st.reec.cmd.iqcmd_pu,
          st.repc.plant_pref_pu,
          st.repc.qref_pu};
  return st;
}

void WeccChain::step_plant_controller(control::RepcA::State& n, const State& s, const Inputs& in,
                                      double vt_pu, double p_pu, double q_pu,
                                      std::span<const cyber::Tap> taps, double dt_s,
                                      control::wecc::Method m) const {
  // The tapped references go into `n` itself, stepped in place: a copy
  // of a freshly written local would stall store forwarding.
  n = s.repc;
  n.plant_pref_pu = cyber::tapped(taps, index(Sig::PlantPref), s.repc.plant_pref_pu);
  n.qref_pu = cyber::tapped(taps, index(Sig::Qref), s.repc.qref_pu);
  // With the lag REPC_A takes the measured magnitude in the frame
  // (VcompFlag = 1 is refused by the constructor); without it the phasor.
  repc_->step_into(n, n,
                   {.v_pu = lagged_ ? cd{vt_pu, 0.0} : in.v_pu,
                    .i_pu = {s.out.ip, -s.out.iq},
                    .p_pu = p_pu,
                    .q_pu = q_pu,
                    .freq_pu = cyber::tapped(taps, index(Sig::Freq), in.freq_pu)},
                   dt_s, m);
  n.plant_pref_pu = s.repc.plant_pref_pu;
  n.qref_pu = s.repc.qref_pu;
}

WeccChain::State WeccChain::step(const State& s, const Inputs& in, control::ReecD::Clock at,
                                 double dt_s, control::wecc::Method m,
                                 std::span<const cyber::Tap> taps) const {
  cyber::require_tap_span(taps, control::kChainSignals, "devices::WeccChain::step");
  const auto tap = [taps](Sig sig, double x) { return cyber::tapped(taps, index(sig), x); };
  State n = s;
  n.x[index(Sig::Vt)] = in.vt_pu;
  n.x[index(Sig::P)] = in.p_pu;
  n.x[index(Sig::Q)] = in.q_pu;
  n.x[index(Sig::Freq)] = in.freq_pu;
  n.x[index(Sig::PlantPref)] = s.repc.plant_pref_pu;
  n.x[index(Sig::Qref)] = s.repc.qref_pu;
  const double vt_in_pu = tap(Sig::Vt, in.vt_pu);
  const double p_pu = tap(Sig::P, in.p_pu);
  const double q_pu = tap(Sig::Q, in.q_pu);
  // Without the lag Vt_m is Vt itself; lag_step's algebraic branch
  // would return y + (Vt - y), which can differ from Vt in the last bit.
  if (lagged_) {
    control::wecc::lag_step_into(n.vmeas, s.vmeas, vt_in_pu, vmeas_, false, dt_s, m);
  } else {
    n.vmeas = control::wecc::lag_steady(vt_in_pu);
  }
  const double vt_pu = n.vmeas.y;  // the blocks' Vt
  double pref_pu = s.pref_hold_pu;
  double qext_pu = s.qext_hold_pu;
  if (repc_) {
    step_plant_controller(n.repc, s, in, vt_pu, p_pu, q_pu, taps, dt_s, m);
    pref_pu = n.repc.out.pref_pu;
    qext_pu = n.repc.out.qext_pu;
  }
  n.x[index(Sig::Pref)] = pref_pu;
  n.x[index(Sig::Qext)] = qext_pu;
  const control::ReecB::Inputs reec_in{.vt_pu = vt_pu,
                                       .pe_pu = p_pu,
                                       .qgen_pu = q_pu,
                                       .pref_pu = tap(Sig::Pref, pref_pu),
                                       .qext_pu = tap(Sig::Qext, qext_pu)};
  if (reec_d_) {
    // behind the transducer the compensation sees the measured
    // magnitude (Vcmpflag = 1 with Rc or Xc nonzero is refused there);
    // without it, the phasor that carries the Vt tap.
    const cd v_pu = lagged_ ? cd{vt_pu, 0.0} : tapped_phasor(in, vt_in_pu, reec_d_->added(), name_);
    const control::ReecD::State d =
        reec_d_->step({.reec = s.reec, .extra = s.reec_d},
                      {.base = reec_in, .v_pu = v_pu, .i_pu = in.i_pu}, at, dt_s, m);
    n.reec = d.reec;
    n.reec_d = d.extra;
  } else {
    reec_.step_into(n.reec, s.reec, reec_in, dt_s, m);
  }
  n.x[index(Sig::Ipcmd)] = n.reec.cmd.ipcmd_pu;
  n.x[index(Sig::Iqcmd)] = n.reec.cmd.iqcmd_pu;
  regc_.step_into(n.regc, s.regc, tap(Sig::Ipcmd, n.reec.cmd.ipcmd_pu),
                  tap(Sig::Iqcmd, n.reec.cmd.iqcmd_pu), vt_pu, dt_s, m);
  // With the measurement lag, the current limits read Vt_m, else the Tfltr
  // state.
  regc_.output_into(n.out, n.regc, lagged_ ? vt_pu : n.regc.v.y);
  n.pref_pu = reec_in.pref_pu;
  n.qext_pu = reec_in.qext_pu;
  return n;
}

void WeccChain::require_no_plant_controller() const {
  if (repc_) {
    throw Error(name_ +
                ": set_pref_hold(): the inverter has a REPC_A, whose Plant_pref sets Pref "
                "(set_plant_pref())");
  }
}

void WeccChain::require_plant_controller(std::string_view what) const {
  if (!repc_) {
    throw Error(name_ + ": " + std::string(what) + ": the inverter has no REPC_A");
  }
}

void WeccChain::set_pref_hold(State& s, double p_pu) const {
  require_no_plant_controller();
  s.pref_hold_pu = p_pu;
}

void WeccChain::set_plant_pref(State& s, double p_pu) const {
  require_plant_controller("set_plant_pref()");
  s.repc.plant_pref_pu = p_pu;
}

void WeccChain::set_qref(State& s, double q_pu) const {
  require_plant_controller("set_qref()");
  s.repc.qref_pu = q_pu;
}

std::size_t AlternateChains::bytes(std::string_view inverter) {
  return sizeof(WeccChain) + sizeof(control::Pll) + inverter.size();
}

cyber::Binding AlternateChains::bind(std::size_t m, const control::WeccIbrParams& ibr,
                                     std::string_view inverter, const cyber::Params& p,
                                     bool install) {
  const control::WeccField* f = p.parameter ? control::find_wecc_field(*p.parameter) : nullptr;
  if (f == nullptr) {
    throw Error(std::format(
        "{}: perturbation '{}' names no field of the inverter (parameter {}); "
        "cyber::check_on_inverter refuses such a record before bind()",
        inverter, p.name, p.parameter ? "'" + *p.parameter + "'" : std::string("none")));
  }
  const double base = control::field_value(*f, ibr);
  if (!install) {
    return {.base = base};
  }
  const control::WeccIbrParams changed = cyber::changed_params(ibr, p);
  const Switch s =
      add(m, WeccChain(changed, inverter), control::named_pll(changed.pll, changed.f_hz, inverter),
          changed.f_hz, ibr.pll);
  return {.alternate = s.on, .weight = p.rise_s ? s.weight : nullptr, .base = base};
}

void require_initialised(std::string_view name, std::string_view what, std::string_view holder,
                         bool initialised) {
  if (!initialised) {
    throw Error(
        std::format("{}: {}: call it after prepare(), which sets {} at its initial steady state",
                    name, what, holder));
  }
}

void require_set_point(std::string_view name, std::string_view what, double v_pu,
                       std::string_view holder, bool initialised) {
  require_initialised(name, what, holder, initialised);
  if (!std::isfinite(v_pu)) {
    throw Error(std::format("{}: {}: the set point must be finite, got {}", name, what, v_pu));
  }
}

void require_inverter_index(std::size_t m, std::size_t count, std::string_view what) {
  if (m >= count) {
    throw Error(std::string(what) + ": no inverter " + std::to_string(m) + " (the store has " +
                std::to_string(count) + ")");
  }
}

namespace {

void for_lag(control::wecc::LagState& s, const std::function<void(double&)>& f) {
  f(s.y);
  f(s.u_prev);
}

void for_pi(control::wecc::PiState& s, const std::function<void(double&)>& f) {
  f(s.x);
  f(s.e_prev);
}

void for_hold(control::ReecD::Hold& h, const std::function<void(double&)>& f) {
  f(h.value_pu);
  f(h.ipmax_pu);
  f(h.deadline_s);
}

/// Every double of a chain state, in a fixed order.
/// The flags (limited, dip, ilim, the
/// hold's active, the block) are left out: they are not differentiable, and
/// at a rest inside every limit and band a small change leaves them as they
/// are. step_jacobian checks that premise with flags_of.
void for_each_double(WeccChain::State& s, const std::function<void(double&)>& f) {
  for_lag(s.vmeas, f);
  control::RepcA::State& r = s.repc;
  for_lag(r.vc_filt, f);
  for_lag(r.q_filt, f);
  for_pi(r.q_pi, f);
  for_lag(r.q_lead, f);
  for_lag(r.p_filt, f);
  for_pi(r.p_pi, f);
  for_lag(r.p_lag, f);
  for (double* x :
       {&r.vref_pu, &r.qref_pu, &r.plant_pref_pu, &r.freq_ref_pu, &r.out.pref_pu, &r.out.qext_pu}) {
    f(*x);
  }
  control::ReecB::State& e = s.reec;
  for_lag(e.vt_filt, f);
  for_lag(e.pe_filt, f);
  for_pi(e.q_pi, f);
  for_pi(e.v_pi, f);
  for_lag(e.iq_lag, f);
  for_lag(e.pord, f);
  for (double* x :
       {&e.pref_ramp_pu, &e.vref0_pu, &e.tan_pfaref, &e.cmd.ipcmd_pu, &e.cmd.iqcmd_pu}) {
    f(*x);
  }
  control::ReecD::Extra& d = s.reec_d;
  for_lag(d.vcomp, f);
  for_hold(d.iq_hold, f);
  for_hold(d.ip_hold, f);
  for (double* x : {&d.release_s, &d.iqcmd_bl_pu, &d.ipmax_pu}) {
    f(*x);
  }
  for_lag(s.regc.iq, f);
  for_lag(s.regc.ip, f);
  for_lag(s.regc.v, f);
  for (double* x : {&s.regc.q0_sign, &s.out.ip, &s.out.iq, &s.pref_hold_pu, &s.qext_hold_pu,
                    &s.pref_pu, &s.qext_pu}) {
    f(*x);
  }
  for (double& x : s.x) {
    f(x);
  }
}

/// The flags for_each_double leaves out, one a limit, band or mode of the
/// chain's blocks, named as flags_of reads them.
constexpr auto kFlagNames = std::to_array<std::string_view>({"vmeas.limited",
                                                             "repc.vc_filt.limited",
                                                             "repc.q_filt.limited",
                                                             "repc.q_lead.limited",
                                                             "repc.p_filt.limited",
                                                             "repc.p_lag.limited",
                                                             "repc.limited",
                                                             "reec.vt_filt.limited",
                                                             "reec.pe_filt.limited",
                                                             "reec.iq_lag.limited",
                                                             "reec.pord.limited",
                                                             "reec.dip",
                                                             "reec.ilim",
                                                             "reec.limited",
                                                             "reec_d.vcomp.limited",
                                                             "reec_d.iq_hold.active",
                                                             "reec_d.ip_hold.active",
                                                             "reec_d.block",
                                                             "regc.iq.limited",
                                                             "regc.ip.limited",
                                                             "regc.v.limited",
                                                             "out.iq_floored"});
using Flags = std::array<int, kFlagNames.size()>;

Flags flags_of(const WeccChain::State& s) {
  const control::RepcA::State& r = s.repc;
  const control::ReecB::State& e = s.reec;
  const control::ReecD::Extra& d = s.reec_d;
  return {s.vmeas.limited,
          r.vc_filt.limited,
          r.q_filt.limited,
          r.q_lead.limited,
          r.p_filt.limited,
          r.p_lag.limited,
          r.limited,
          e.vt_filt.limited,
          e.pe_filt.limited,
          e.iq_lag.limited,
          e.pord.limited,
          e.dip,
          e.ilim,
          e.limited,
          d.vcomp.limited,
          d.iq_hold.active,
          d.ip_hold.active,
          static_cast<int>(d.block),
          s.regc.iq.limited,
          s.regc.ip.limited,
          s.regc.v.limited,
          s.out.iq_floored};
}

/// The premise of the linearisation:
/// the steps from rest + dx and rest - dx keep every
/// flag of the step from the rest. A rest on a limit or band edge breaks it,
/// and the central difference there is the mean of two one-sided slopes, not
/// a derivative, so a certificate built on that A or B would be wrong. The
/// first flag a change moves is recorded in `j`, for the terminal to label;
/// later ones leave it as it is.
void note_moved_flags(const Flags& at_rest, const WeccChain::State& moved_step,
                      std::string_view column, WeccChain::StepJacobian& j) {
  if (!j.rest_on_edge.empty()) {
    return;
  }
  const Flags f = flags_of(moved_step);
  for (std::size_t i = 0; i < f.size(); ++i) {
    if (f.at(i) != at_rest.at(i)) {
      j.rest_on_edge = std::string(kFlagNames.at(i));
      j.edge_detail = std::format("a change of {} moves the flag {} from {} to {}", column,
                                  kFlagNames.at(i), at_rest.at(i), f.at(i));
      return;
    }
  }
}

std::vector<double> flattened(WeccChain::State s) {
  std::vector<double> out;
  for_each_double(s, [&](double& x) { out.push_back(x); });
  return out;
}

/// The input k of kChainInputs, changed by dx.
WeccChain::Inputs moved(WeccChain::Inputs in, std::size_t k, double dx) {
  switch (k) {
    case 0:
      in.vt_pu += dx;
      break;
    case 1:
      in.v_pu += std::complex<double>{dx, 0.0};
      break;
    case 2:
      in.v_pu += std::complex<double>{0.0, dx};
      break;
    case 3:
      in.p_pu += dx;
      break;
    case 4:
      in.q_pu += dx;
      break;
    case 5:
      in.freq_pu += dx;
      break;
    case 6:
      in.i_pu += std::complex<double>{dx, 0.0};
      break;
    default:
      in.i_pu += std::complex<double>{0.0, dx};
      break;
  }
  return in;
}

/// The central difference's relative step. Its error is the
/// truncation, of order step^2, and the rounding, of order u / step; a step
/// near u^(1/3) = 6e-6 balances them, and 1e-6 keeps the truncation at 1e-12
/// of the curvature with the rounding near 1e-10.
constexpr double kJacobianStep = 1e-6;
constexpr std::size_t kInputs = kChainInputs;

}  // namespace

WeccChain::StepJacobian WeccChain::step_jacobian(const State& rest, const Inputs& in,
                                                 double h_s) const {
  const control::wecc::Method trap = control::wecc::Method::Trapezoidal;
  const control::ReecD::Clock at{.t_s = 0.0, .h_s = h_s};
  StepJacobian j;
  const std::vector<double> x0 = flattened(rest);
  j.n = x0.size();
  j.a.assign(j.n * j.n, 0.0);
  j.b.assign(j.n * kInputs, 0.0);
  const Flags at_rest = flags_of(step(rest, in, at, h_s, trap));
  const auto column = [&](const State& plus, const Inputs& in_plus, const State& minus,
                          const Inputs& in_minus, double dx, std::vector<double>& m,
                          std::size_t stride, std::size_t col, std::string_view what) {
    const State step_up = step(plus, in_plus, at, h_s, trap);
    const State step_down = step(minus, in_minus, at, h_s, trap);
    note_moved_flags(at_rest, step_up, what, j);
    note_moved_flags(at_rest, step_down, what, j);
    const std::vector<double> up = flattened(step_up);
    const std::vector<double> down = flattened(step_down);
    for (std::size_t i = 0; i < j.n; ++i) {
      m[(i * stride) + col] = (up[i] - down[i]) / (2.0 * dx);
    }
  };
  for (std::size_t c = 0; c < j.n; ++c) {
    const double dx = kJacobianStep * std::max(1.0, std::abs(x0[c]));
    State plus = rest;
    State minus = rest;
    std::size_t i = 0;
    for_each_double(plus, [&](double& x) { x += i++ == c ? dx : 0.0; });
    i = 0;
    for_each_double(minus, [&](double& x) { x -= i++ == c ? dx : 0.0; });
    column(plus, in, minus, in, dx, j.a, j.n, c, std::format("the state's double {}", c));
  }
  const std::array<double, kInputs> u0{in.vt_pu, in.v_pu.real(), in.v_pu.imag(), in.p_pu,
                                       in.q_pu,  in.freq_pu,     in.i_pu.real(), in.i_pu.imag()};
  constexpr auto kInputNames = std::to_array<std::string_view>(
      {"vt_pu", "Re v_pu", "Im v_pu", "p_pu", "q_pu", "freq_pu", "Re i_pu", "Im i_pu"});
  static_assert(kInputNames.size() == kInputs);
  for (std::size_t k = 0; k < kInputs; ++k) {
    const double dx = kJacobianStep * std::max(1.0, std::abs(u0.at(k)));
    column(rest, moved(in, k, dx), rest, moved(in, k, -dx), dx, j.b, kInputs, k,
           std::format("the input {}", kInputNames.at(k)));
  }
  // The output's rows: out.ip and out.iq, after the state's other doubles.
  State probe = rest;
  std::size_t i = 0;
  for_each_double(probe, [&](double& x) {
    j.ip_row = &x == &probe.out.ip ? i : j.ip_row;
    j.iq_row = &x == &probe.out.iq ? i : j.iq_row;
    ++i;
  });
  return j;
}

WeccChain::Inputs pre_step_inputs(const WeccChain::Inputs& older, const WeccChain::Inputs& last,
                                  double dt_last_s, double dt_s, bool half_step) {
  if (half_step || !(dt_last_s > 0.0)) {
    return last;
  }
  const double rho = dt_s / dt_last_s;
  const auto ahead = [rho](double x0, double x1) { return x1 + (rho * (x1 - x0)); };
  return {.vt_pu = ahead(older.vt_pu, last.vt_pu),
          .v_pu = {ahead(older.v_pu.real(), last.v_pu.real()),
                   ahead(older.v_pu.imag(), last.v_pu.imag())},
          .p_pu = ahead(older.p_pu, last.p_pu),
          .q_pu = ahead(older.q_pu, last.q_pu),
          .freq_pu = ahead(older.freq_pu, last.freq_pu),
          .i_pu = {ahead(older.i_pu.real(), last.i_pu.real()),
                   ahead(older.i_pu.imag(), last.i_pu.imag())}};
}

}  // namespace dommel::devices
