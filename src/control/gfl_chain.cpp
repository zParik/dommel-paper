#include "control/gfl_chain.hpp"

#include "dommel/control/params.hpp"
#include "dommel/errors.hpp"

#include "control/gfl_liveness.hpp"
#include "control/wecc_blocks.hpp"
#include "cyber/tap.hpp"
#include "protection/element.hpp"
#include "stl/specification.hpp"
#include "util/arctangent.hpp"
#include "util/elementary.hpp"
#include "util/finite_checks.hpp"
#include "util/magnitude.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <span>
#include <string>
#include <string_view>
#include <variant>

namespace dommel::control {

namespace {

using wecc::Method;

/// sqrt(max(limit^2 - other^2, 0)): the room the magnitude limit leaves the
/// other axis (as REEC_B's).
double headroom(double limit, double other) {
  return std::sqrt(std::max((limit * limit) - (other * other), 0.0));
}

/// An axis's limits for its outer PI: the per-axis bounds,
/// each absent side I_max's.
wecc::Limits axis_bounds(double lo, double hi, double imax) {
  return {.lo = std::isinf(lo) ? -imax : lo, .hi = std::isinf(hi) ? imax : hi};
}

wecc::LagState lag(const wecc::LagState& x, double u, double t_s, double h_s) {
  return wecc::lag_step(x, u, wecc::LagSpec{.k = 1.0, .t_s = t_s}, false, h_s, Method::Trapezoidal);
}

[[noreturn]] void refuse_rest(std::string_view who, const std::string& rule) {
  throw SolverError(std::string(who) + ": the operating point " + rule);
}

/// The signals before their taps at the rest `s` of point `r`:
/// sample 0 of a delay's or a replay's history. The PLL's v_q is the
/// frame's imaginary part of v0, 0 up to the start's rounding.
std::array<double, kGflSignals> rest_signals(const GflChainState& s, const GflRest& r) {
  std::array<double, kGflSignals> x{};
  const auto set = [&x](GflSignal g, double v) { x.at(gfl_index(g)) = v; };
  set(GflSignal::Vdc, 1.0);
  set(GflSignal::Ip, r.i0.real());
  set(GflSignal::Iq, -r.i0.imag());
  set(GflSignal::Vd, r.v0.real());
  set(GflSignal::Vq, r.v0.imag());
  set(GflSignal::P, s.p_m.y);
  set(GflSignal::Q, s.q_m.y);
  set(GflSignal::Vm, util::magnitude(r.v0));
  set(GflSignal::PllVq, r.v0.imag());
  set(GflSignal::Ipcmd, s.ip_prev);
  set(GflSignal::Iqcmd, s.iq_prev);
  set(GflSignal::Md, r.v_cmd0.real());
  set(GflSignal::Mq, r.v_cmd0.imag());
  set(GflSignal::Pref, s.p_ref);
  set(GflSignal::Qref, s.q_ref);
  set(GflSignal::VdcRef, s.vdc_ref);
  return x;
}

}  // namespace

ClampedIndex clamp_magnitude(Phasor m, double limit) {
  const double mag = util::magnitude(m);
  if (mag > limit) {
    return {.m = m * (limit / mag), .bound = true};
  }
  return {.m = m, .bound = false};
}

CurrentCommands limit_currents(const GflLimiterParams& l, double ip_free, double iq_free,
                               GflPriority priority) {
  const double ip_a = std::clamp(ip_free, l.id_min, l.id_max);
  const double iq_a = std::clamp(iq_free, l.iq_min, l.iq_max);
  CurrentCommands c;
  if (priority == GflPriority::P) {
    c.ip = std::clamp(ip_a, -l.imax, l.imax);
    const double r = headroom(l.imax, c.ip);
    c.iq = std::clamp(iq_a, -r, r);
  } else {
    c.iq = std::clamp(iq_a, -l.imax, l.imax);
    const double r = headroom(l.imax, c.iq);
    c.ip = std::clamp(ip_a, -r, r);
  }
  c.bound = c.ip != ip_free || c.iq != iq_free;
  return c;
}

// ---------------------------------------------------------------------------
// The inner loop
// ---------------------------------------------------------------------------

GflInnerLoop::GflInnerLoop(const GflCurrentParams& p, double m_set, double h_s)
    : p_(p), m_set_(m_set), h_s_(h_s) {}

Phasor GflInnerLoop::command(Phasor e, Phasor x, Phasor ff, Phasor i) const {
  // v_cmd = Kpc e + x + k_ff v_ff + j Xh i, j Xh i written out so
  // that no library complex multiplication rule enters.
  const Phasor decoupling{-p_.xh * i.imag(), p_.xh * i.real()};
  return (((p_.kpc * e) + x) + (p_.kff * ff)) + decoupling;
}

GflInnerLoop::State GflInnerLoop::at_rest(Phasor i0, Phasor v0, Phasor v_cmd0) const {
  const Phasor decoupling{-p_.xh * i0.imag(), p_.xh * i0.real()};
  const Phasor x = v_cmd0 - (p_.kff * v0) - decoupling;
  return {.im_d = wecc::lag_steady(i0.real()),
          .im_q = wecc::lag_steady(i0.imag()),
          .ff_d = wecc::lag_steady(v0.real()),
          .ff_q = wecc::lag_steady(v0.imag()),
          .x_d = {.x = x.real(), .e_prev = 0.0},
          .x_q = {.x = x.imag(), .e_prev = 0.0}};
}

GflInnerLoop::Output GflInnerLoop::step(State& s, Phasor i_ref, Phasor i, Phasor v, double sqrt_um,
                                        bool physical_bound) const {
  s.im_d = lag(s.im_d, i.real(), p_.tim_s, h_s_);
  s.im_q = lag(s.im_q, i.imag(), p_.tim_s, h_s_);
  s.ff_d = lag(s.ff_d, v.real(), p_.tff_s, h_s_);
  s.ff_q = lag(s.ff_q, v.imag(), p_.tff_s, h_s_);
  const Phasor ff{s.ff_d.y, s.ff_q.y};
  const Phasor e = i_ref - Phasor{s.im_d.y, s.im_q.y};
  const wecc::PiSpec pi{.kp = p_.kpc, .ki = p_.kic};
  const wecc::PiState xd = wecc::pi_step(s.x_d, e.real(), pi, {}, h_s_, Method::Trapezoidal);
  const wecc::PiState xq = wecc::pi_step(s.x_q, e.imag(), pi, {}, h_s_, Method::Trapezoidal);
  ClampedIndex m = clamp_magnitude(command(e, {xd.x, xq.x}, ff, i) / sqrt_um, m_set_);
  const bool mset_bound = m.bound;
  const bool held = physical_bound || mset_bound;
  if (held) {  // conditional integration: x(n) = x(n-1)
    const wecc::PiGate frozen{.frozen = true};
    s.x_d = wecc::pi_step(s.x_d, e.real(), pi, frozen, h_s_, Method::Trapezoidal);
    s.x_q = wecc::pi_step(s.x_q, e.imag(), pi, frozen, h_s_, Method::Trapezoidal);
    m = clamp_magnitude(command(e, {s.x_d.x, s.x_q.x}, ff, i) / sqrt_um, m_set_);
  } else {
    s.x_d = xd;
    s.x_q = xq;
  }
  return {.m = m.m, .mset_bound = mset_bound, .held = held};
}

// ---------------------------------------------------------------------------
// The chain
// ---------------------------------------------------------------------------

GflChain::GflChain(const GflParams& p, double h_s)
    : p_(p),
      h_s_(h_s),
      d_bounds_(axis_bounds(p.limiter.id_min, p.limiter.id_max, p.limiter.imax)),
      q_bounds_(axis_bounds(p.limiter.iq_min, p.limiter.iq_max, p.limiter.imax)),
      inner_(p.current, p.converter.m_set, h_s) {
  if (!util::is_positive_finite(h_s)) {
    throw Error(std::format("GflChain: the step must be positive and finite, got {}", h_s));
  }
  if (p_.ride_through) {
    release_samples_ = protection::element_samples(p_.ride_through->thold_s, h_s);
  }
  if (p_.dc.power) {
    dc_uv_samples_ = protection::element_samples(p_.dc.power->tuv_s, h_s);
  }
  if (const auto* pf = std::get_if<GflPowerFactorLoop>(&p_.outer.q)) {
    // tan by sin / cos, here and nowhere per step.
    tan_min_ = util::sine(pf->amin_rad) / util::cosine(pf->amin_rad);
    tan_max_ = util::sine(pf->amax_rad) / util::cosine(pf->amax_rad);
  }
}

double GflChain::predicted_sqrt_u(const GflChainState& s) const {
  if (!p_.dc.power) {
    return 1.0;
  }
  const double u_hat = (2.0 * s.u) - s.u_prev;
  if (!(u_hat > 0.0)) {
    throw SolverError(
        std::format("GflChain: the extrapolated DC energy 2 u(n) - u(n-1) = {} is "
                    "not positive: the DC voltage collapses within a step",
                    u_hat));
  }
  return std::sqrt(u_hat);
}

void GflChain::step_dc(GflChainState& s, double p_conv) const {
  if (!p_.dc.power) {
    return;  // mode "ideal": u = 1 held
  }
  const double dp = (p_.dc.power->eta * s.p_av) - p_conv;  // p_dc = eta P_av
  const double k = h_s_ / (2.0 * p_.dc.power->tdc_s);
  s.u_prev = s.u;
  if (s.chopper_on) {
    // The trapezoid with the held switch's s u / r_ch at both ends,
    // solved for u_{n+1} in closed form; e_ch gains the trapezoid of its power.
    const double r = p_.dc.power->chopper->r_pu;
    const double g = k / r;
    s.u = ((s.u_prev * (1.0 - g)) + (k * (dp + s.dp_prev))) / (1.0 + g);
    s.e_ch += (h_s_ / (2.0 * r)) * (s.u_prev + s.u);
  } else {
    s.u += k * (dp + s.dp_prev);  // DC-link trapezoid
  }
  s.dp_prev = dp;
  if (!(s.u > 0.0)) {
    throw SolverError(
        std::format("GflChain: the DC link's u = (v_dc / V_dc0)^2 is {}, not "
                    "positive: the DC voltage collapsed before the DC undervoltage trip acted",
                    s.u));
  }
}

void GflChain::step_chopper(GflChainState& s, double sqrt_um) const {
  if (!p_.dc.power || !p_.dc.power->chopper) {
    return;
  }
  // The comparator reads the DC voltage sensor that the undervoltage trip reads too;
  // between the levels the switch keeps its state.
  const GflChopper& c = *p_.dc.power->chopper;
  if (sqrt_um >= c.von_pu) {
    s.chopper_on = true;
  } else if (sqrt_um <= c.voff_pu) {
    s.chopper_on = false;
  }
}

void GflChain::step_ride_through(GflChainState& s, double vm) const {
  if (!p_.ride_through) {
    return;
  }
  const GflRideThroughParams& r = *p_.ride_through;
  // The release element runs on this chain's V_rt2 and T_hold.
  if (s.release->pickup() != r.vrt2_pu || s.release->samples() != release_samples_) {
    s.release->retune(r.vrt2_pu, release_samples_);
  }
  if (s.mode != RideThroughMode::Dip && vm < r.vrt1_pu) {  // entry, instantaneous
    s.mode = RideThroughMode::Dip;
    s.v_pre = s.vm_prev;
    s.iq_pre = s.iq_prev;
    s.release->reset_timer();
  }
  if (s.mode == RideThroughMode::Dip && s.release->sample(vm)) {
    s.mode = RideThroughMode::Recover;
  }
}

double GflChain::d_free(GflChainState& s, bool frozen, double sqrt_um,
                        std::span<const cyber::Tap> taps) const {
  double e = 0.0;
  wecc::PiSpec spec{.out = d_bounds_};
  if (const auto* v = std::get_if<GflDcVoltageLoop>(&p_.outer.d)) {
    s.vdc_m = lag(s.vdc_m, sqrt_um, v->tv_s, h_s_);
    e = s.vdc_m.y - (s.vdc_ref + cyber::reference_offset(taps, gfl_index(GflSignal::VdcRef)));
    spec.kp = v->kpv;
    spec.ki = v->kiv;
  } else {
    const auto& p = std::get<GflPowerLoop>(p_.outer.d);
    e = (s.p_ref + cyber::reference_offset(taps, gfl_index(GflSignal::Pref))) - s.p_m.y;
    spec.kp = p.kpp;
    spec.ki = p.kip;
  }
  s.outer_bound.d = wecc::pi_limited(s.pi_d, e, spec);
  s.pi_d = wecc::pi_step(s.pi_d, e, spec, {.frozen = frozen}, h_s_, Method::Trapezoidal);
  return wecc::pi_output(s.pi_d, e, spec);
}

double GflChain::q_free(GflChainState& s, bool frozen, std::span<const cyber::Tap> taps) const {
  const bool pf = std::holds_alternative<GflPowerFactorLoop>(p_.outer.q);
  // A* clamped to [A_min, A_max] as tan A* to [tan A_min, tan A_max].
  s.outer_bound.tan = pf && (s.tan_a < tan_min_ || s.tan_a > tan_max_);
  const double q_star = pf ? s.p_m.y * std::clamp(s.tan_a, tan_min_, tan_max_)
                           : s.q_ref + cyber::reference_offset(taps, gfl_index(GflSignal::Qref));
  const double e = q_star - s.q_m.y;
  const wecc::PiSpec spec{.kp = p_.outer.kpq, .ki = p_.outer.kiq, .out = q_bounds_};
  s.outer_bound.q = wecc::pi_limited(s.pi_q, e, spec);
  s.pi_q = wecc::pi_step(s.pi_q, e, spec, {.frozen = frozen}, h_s_, Method::Trapezoidal);
  return wecc::pi_output(s.pi_q, e, spec);
}

CurrentCommands GflChain::outer(GflChainState& s, Seen seen,
                                std::span<const cyber::Tap> taps) const {
  const bool dip = s.mode == RideThroughMode::Dip;
  double ip = d_free(s, dip, seen.sqrt_um, taps);
  double iq = q_free(s, dip, taps);
  if (dip) {  // Iq* from the latched pre-dip point, Q priority
    const double iq_dip = s.iq_pre + (p_.ride_through->krt * (s.v_pre - seen.vm));
    s.outer_bound.q = wecc::binds(iq_dip, q_bounds_);  // the dip's own clamp replaces the PI's
    iq = wecc::clamp(iq_dip, q_bounds_);
  } else if (s.mode == RideThroughMode::Recover) {
    // The step that can reach Ip_free takes it exactly and ends
    // the recover state (y + (u - y) may miss u by a rounding, which would
    // keep the block in recover for ever).
    const double room = p_.ride_through->dip_max_per_s * h_s_;
    if (std::abs(ip - s.ip_prev) <= room) {
      s.mode = RideThroughMode::Normal;
    } else {
      ip = s.ip_prev + std::copysign(room, ip - s.ip_prev);
    }
  }
  const CurrentCommands c =
      limit_currents(p_.limiter, ip, iq, dip ? GflPriority::Q : p_.limiter.priority);
  s.ip_prev = c.ip;
  s.iq_prev = c.iq;
  return c;
}

void GflChain::measure(GflChainState& s, const GflChainInputs& in,
                       std::span<const cyber::Tap> taps) const {
  const double p = (in.v.real() * in.it.real()) + (in.v.imag() * in.it.imag());
  const double q = (in.v.imag() * in.it.real()) - (in.v.real() * in.it.imag());
  s.x.at(gfl_index(GflSignal::P)) = p;
  s.x.at(gfl_index(GflSignal::Q)) = q;
  s.p_m = lag(s.p_m, cyber::tapped(taps, gfl_index(GflSignal::P), p), p_.outer.tp_s, h_s_);
  s.q_m = lag(s.q_m, cyber::tapped(taps, gfl_index(GflSignal::Q), q), p_.outer.tq_s, h_s_);
}

namespace {

/// Signal `g`'s value `x` before its tap into s.x, and the value after it.
double tapped_at(GflChainState& s, std::span<const cyber::Tap> taps, GflSignal g, double x) {
  s.x.at(gfl_index(g)) = x;
  return cyber::tapped(taps, gfl_index(g), x);
}

void hold_references(GflChainState& s) {
  s.x.at(gfl_index(GflSignal::Pref)) = s.p_ref;
  s.x.at(gfl_index(GflSignal::Qref)) = s.q_ref;
  s.x.at(gfl_index(GflSignal::VdcRef)) = s.vdc_ref;
}

}  // namespace

GflSlowOutput GflChain::step_slow(GflChainState& s, const GflChainInputs& in,
                                  std::span<const cyber::Tap> taps) const {
  measure(s, in, taps);
  const double vm = tapped_at(s, taps, GflSignal::Vm, util::magnitude(in.v));
  step_dc(s, in.p_conv);
  const Seen seen{.vm = vm, .sqrt_um = tapped_at(s, taps, GflSignal::Vdc, std::sqrt(s.u))};
  // The protection reads the DC voltage sensor the controller reads.
  const bool dc_trip = p_.dc.power && s.dc_uv->sample(seen.sqrt_um);
  step_chopper(s, seen.sqrt_um);
  step_ride_through(s, vm);
  const RideThroughMode mode = s.mode;
  const CurrentCommands c = outer(s, seen, taps);
  s.vm_prev = vm;
  const Phasor i_ref{tapped_at(s, taps, GflSignal::Ipcmd, c.ip),
                     -tapped_at(s, taps, GflSignal::Iqcmd, c.iq)};
  return {.i_ref = i_ref, .c = c, .mode = mode, .dc_trip = dc_trip, .vdc_m = seen.sqrt_um};
}

GflChainOutput GflChain::step(GflChainState& s, const GflChainInputs& in,
                              std::span<const cyber::Tap> taps) const {
  cyber::require_tap_span(taps, kGflSignals, "GflChain");
  const GflSlowOutput slow = step_slow(s, in, taps);
  const Phasor i{tapped_at(s, taps, GflSignal::Ip, in.i.real()),
                 -tapped_at(s, taps, GflSignal::Iq, -in.i.imag())};
  const Phasor v{tapped_at(s, taps, GflSignal::Vd, in.v.real()),
                 tapped_at(s, taps, GflSignal::Vq, in.v.imag())};
  const GflInnerLoop::Output o =
      inner_.step(s.inner, slow.i_ref, i, v, slow.vdc_m, in.physical_bound);
  const Phasor m{tapped_at(s, taps, GflSignal::Md, o.m.real()),
                 tapped_at(s, taps, GflSignal::Mq, o.m.imag())};
  hold_references(s);
  return {.m = m,
          .i_ref = slow.c,
          .inner = o,
          .mode = slow.mode,
          .dc_trip = slow.dc_trip,
          .vdc_m = slow.vdc_m};
}

GflSlowOutput GflChain::step_qss(GflChainState& s, const GflChainInputs& in,
                                 std::span<const cyber::Tap> taps) const {
  cyber::require_tap_span(taps, kGflSignals, "GflChain");
  const GflSlowOutput slow = step_slow(s, in, taps);
  hold_references(s);
  return slow;
}

// ---------------------------------------------------------------------------
// The start
// ---------------------------------------------------------------------------

void GflChain::check_rest(const GflRest& r, std::string_view who) const {
  const double m0 = util::magnitude(r.v_cmd0);
  if (m0 > p_.converter.m_set || m0 > p_.converter.m_max) {
    refuse_rest(who, std::format("needs |m| = {} at u = 1, above Mset = {} or Mmax = {}", m0,
                                 p_.converter.m_set, p_.converter.m_max));
  }
  const double ip0 = r.i0.real();
  const double iq0 = -r.i0.imag();
  const CurrentCommands c = limit_currents(p_.limiter, ip0, iq0, p_.limiter.priority);
  if (c.bound) {
    refuse_rest(who, std::format("needs Ip = {}, Iq = {}, which the limiter (Imax = {} and the "
                                 "per-axis bounds) would change",
                                 ip0, iq0, p_.limiter.imax));
  }
  if (p_.ride_through && util::magnitude(r.v0) < p_.ride_through->vrt1_pu) {
    refuse_rest(who, std::format("has |v| = {} below Vrt1 = {}: the start would be a dip",
                                 util::magnitude(r.v0), p_.ride_through->vrt1_pu));
  }
}

GflChainState GflChain::at_rest(const GflRest& r, std::string_view who) const {
  check_rest(r, who);
  GflChainState s;
  const double p0 = (r.v0.real() * r.it0.real()) + (r.v0.imag() * r.it0.imag());
  const double q0 = (r.v0.imag() * r.it0.real()) - (r.v0.real() * r.it0.imag());
  if (const auto* pf = std::get_if<GflPowerFactorLoop>(&p_.outer.q)) {
    const double a0 = util::full_angle(q0, p0);
    if (!(p0 > 0.0) || a0 < pf->amin_rad || a0 > pf->amax_rad) {
      refuse_rest(who, std::format("has P = {}, Q = {}: mode \"pf\" needs P > 0 and its angle "
                                   "{} rad in [Amin, Amax] = [{}, {}]",
                                   p0, q0, a0, pf->amin_rad, pf->amax_rad));
    }
    s.tan_a = q0 / p0;
  }
  s.inner = inner_.at_rest(r.i0, r.v0, r.v_cmd0);
  s.p_m = wecc::lag_steady(p0);
  s.q_m = wecc::lag_steady(q0);
  s.vdc_m = wecc::lag_steady(1.0);
  s.pi_d = {.x = r.i0.real(), .e_prev = 0.0};
  s.pi_q = {.x = -r.i0.imag(), .e_prev = 0.0};
  s.p_ref = p0;
  s.q_ref = q0;
  s.vm_prev = util::magnitude(r.v0);
  s.ip_prev = r.i0.real();
  s.iq_prev = -r.i0.imag();
  if (p_.ride_through) {
    s.release.emplace(stl::Direction::Above, p_.ride_through->vrt2_pu, release_samples_);
  }
  if (p_.dc.power) {
    // The source's available power that holds the link at rest.
    s.p_av = r.p_conv0 / p_.dc.power->eta;
    s.dc_uv.emplace(stl::Direction::Below, p_.dc.power->vuv_pu, dc_uv_samples_);
  }
  s.x = rest_signals(s, r);
  return s;
}

}  // namespace dommel::control
