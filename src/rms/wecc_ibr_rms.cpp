#include "rms/wecc_ibr_rms.hpp"

#include "dommel/errors.hpp"

#include "build/case_topology.hpp"
#include "cyber/target.hpp"
#include "emt/grid_time.hpp"
#include "rms/driving_point.hpp"
#include "util/angle.hpp"
#include "util/arctangent.hpp"
#include "util/elementary.hpp"
#include "util/index.hpp"
#include "util/magnitude.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <format>
#include <numbers>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::rms::detail {

namespace {

using cd = std::complex<double>;

/// e^{j delta}: the frame unit of a PLL angle, one sine and one cosine (the
/// class of libm call that the step path accepts).
cd frame_unit(double delta_rad) {
  return {util::cosine(delta_rad), util::sine(delta_rad)};
}

/// The injected current and the probe values of `s`, stepped by `pll`, at
/// terminal magnitude `vt_pu` with the measurement `v_dq` on the frame of
/// angle `frame_rad`, unit = e^{j frame}. S = V conj(I) = v_dq (Ip_out + j
/// Iq_out): V conj(unit) is v_dq, and I = (Ip_out - j Iq_out) unit. The
/// terminal angle arg V = frame + arg v_dq, unwrapped against the previous
/// accepted state's `prev_vang_rad` (0 at initialisation; the EMT store's
/// vang).
void finish_state(WeccIbrRmsState& s, const WeccIbrRmsConstants& k, const control::Pll& pll,
                  double vt_pu, cd v_dq, double frame_rad, double prev_vang_rad) {
  const devices::WeccChain::State& ch = s.chain;
  const cd unit = frame_unit(frame_rad);
  s.unit = unit;
  s.v_dq_pu = v_dq;
  s.i_pu = util::multiply(cd{ch.out.ip, -ch.out.iq}, unit);
  s.vt_pu = vt_pu;
  s.pe_pu = ((v_dq.real() * ch.out.ip) - (v_dq.imag() * ch.out.iq)) * k.base_ratio;
  s.qe_pu = ((v_dq.real() * ch.out.iq) + (v_dq.imag() * ch.out.ip)) * k.base_ratio;
  s.freq_pu = control::Pll::frequency(s.pll);
  s.ip_pu = ch.out.ip;
  s.iq_pu = ch.out.iq;
  s.ipcmd_pu = ch.reec.cmd.ipcmd_pu;
  s.iqcmd_pu = ch.reec.cmd.iqcmd_pu;
  s.ip_lag_pu = ch.regc.ip.y;
  s.iq_lag_pu = ch.regc.iq.y;
  s.vterm_filt_pu = ch.regc.v.y;
  s.vterm_meas_pu = ch.vmeas.y;
  s.vd_pu = v_dq.real();
  s.vq_pu = v_dq.imag();
  s.pll_x_pu = s.pll.pi.x;
  s.pll_kp = pll.params().kp;
  s.vang_rad =
      util::unwrapped(prev_vang_rad, frame_rad + util::full_angle(v_dq.imag(), v_dq.real()));
  s.limits = devices::limit_flags(ch);
}

/// g' = 1 + k v_d >= 1 - k |V| for every angle, so with k |V|
/// < 1 g is increasing and has one root, continuous in V. At k |V| >= 1 g
/// can have several roots, two of them with g' > 0 (on the slip test's
/// input three, at delta_1 - c = -2.392, -1.999 and +1.458 rad, with g' =
/// 0.450, -0.424 and 2.974): no choice among them is principled, so the
/// solve refuses to make one, with a SolverError naming the inverter. Such
/// a voltage lies above 1 / k > V_eff,cap, outside what prepare() checked.
void require_one_root(const control::Pll::EndAngle& e, double vt_pu, std::string_view name) {
  if (!(e.k_rad_per_pu * vt_pu < 1.0)) {
    // A terminal voltage above the V_eff,cap
    // checked at prepare().
    throw SolverError(std::format(
        "{}: the PLL's end-of-step angle gain k = {} rad/pu times |V| = {} pu is {}, not below 1, "
        "so the end-of-step angle may have several roots",
        name, e.k_rad_per_pu, vt_pu, e.k_rad_per_pu * vt_pu));
  }
}

/// The root `r`, accepted when the slope g' = 1 + k v_d there is
/// positive. After require_one_root it is (derived), but for rounding
/// within a few ulps of k |V| = 1: the invariant asserted, a SolverError
/// naming the inverter. A non-finite state ends in the guard instead.
EndAngleRoot check_locked(EndAngleRoot r, double slope, std::string_view name) {
  if (!(slope > 0.0)) {
    throw SolverError(std::format(
        "{}: the PLL's frame folds: 1 + k v_d = {} at the end-of-step angle {} rad, not positive",
        name, slope, r.delta_rad));
  }
  return r;
}

}  // namespace

WeccIbrRmsConstants wecc_ibr_rms_constants(const control::WeccIbrParams& p, double sys_base_mva,
                                           std::string_view name) {
  return {.base_ratio = p.mbase_mva / sys_base_mva, .name = std::string(name)};
}

namespace {

/// The largest command magnitude per axis, Imax,
/// or with REEC_D a VDLq point below -Imax (Iqmin = Iqmax < 0 lets |Iqcmd|
/// reach it; positive points are capped by the min with Imax).
double command_bound_pu(const control::WeccIbrParams& p) {
  double bound_pu = p.reec.imax;
  if (p.reec_d && p.reec_d->vdlq) {
    const control::VdlCurve& c = *p.reec_d->vdlq;
    for (std::size_t k = 0; k < c.size; ++k) {
      bound_pu = std::max(bound_pu, -c.points.at(k)[1]);
    }
  }
  return bound_pu;
}

}  // namespace

double pll_v_eff_cap_pu(const control::WeccIbrParams& p, double z_th_pu) {
  return p.regc.volim +
         (z_th_pu * std::numbers::sqrt2 * std::max(command_bound_pu(p), -p.regc.iolim));
}

EndAngleRoot pll_end_angle(const control::Pll& pll, const control::Pll::State& s, cd v_pu,
                           double dt_s, control::wecc::Method m, std::string_view name) {
  const control::Pll::EndAngle e = pll.end_angle(s, dt_s, m);
  const double vt_pu = util::magnitude(v_pu);
  require_one_root(e, vt_pu, name);
  const double reach_rad = e.k_rad_per_pu * vt_pu;
  double lo = e.c_rad - reach_rad;
  double hi = e.c_rad + reach_rad;
  double delta = std::clamp(pll.predicted_delta(s, dt_s), lo, hi);
  for (int it = 0; it < kMaxPllAngleIterations; ++it) {
    const double cs = util::cosine(delta);
    const double sn = util::sine(delta);
    const double g = delta - e.c_rad - (e.k_rad_per_pu * ((v_pu.imag() * cs) - (v_pu.real() * sn)));
    const double slope = 1.0 + (e.k_rad_per_pu * ((v_pu.real() * cs) + (v_pu.imag() * sn)));
    if (g == 0.0) {
      return check_locked({.delta_rad = delta, .last_step_rad = 0.0}, slope, name);
    }
    (g < 0.0 ? lo : hi) = delta;
    if (slope > 0.0) {
      // A step below the tolerance is accepted before the bracket test: at
      // the root it can round onto the iterate, which the test would read
      // as leaving the open bracket.
      const double next = delta - (g / slope);
      if (std::abs(next - delta) <= kPllAngleTolRad) {
        return check_locked({.delta_rad = next, .last_step_rad = next - delta}, slope, name);
      }
      if (next > lo && next < hi) {
        delta = next;
        continue;
      }
    }
    delta = 0.5 * (lo + hi);
    if (hi - lo <= kPllAngleTolRad) {
      return check_locked({.delta_rad = delta, .last_step_rad = hi - lo}, slope, name);
    }
  }
  throw SolverError(
      std::format("{}: the PLL's end-of-step angle "
                  "did not converge in {} steps",
                  name, kMaxPllAngleIterations));
}

WeccIbrRmsState wecc_ibr_rms_initial_state(const devices::WeccChain& chain, const control::Pll& pll,
                                           const WeccIbrRmsConstants& k, cd v_pu, cd s_pu_sys,
                                           std::string_view name) {
  const double vt0_pu = util::magnitude(v_pu);
  if (vt0_pu == 0.0) {
    throw SolverError(std::string(name) +
                      ": zero power-flow terminal voltage (the terminal angle is undefined)");
  }
  // The system-base power on the device base.
  const cd s_b_pu = s_pu_sys / k.base_ratio;
  // Ip_out0 = P0 / Vt0, Iq_out0 = Q0 / Vt0 on S_b.
  const control::RegcA::Output out0{.ip = s_b_pu.real() / vt0_pu, .iq = s_b_pu.imag() / vt0_pu};
  WeccIbrRmsState st{
      .chain = chain.initialise(vt0_pu, out0),
      .chain_in = {},
      // The PLL starts on the terminal angle.
      .pll = pll.initialise(util::full_angle(v_pu.imag(), v_pu.real())),
      .i_pu = {}};
  const cd unit = frame_unit(st.pll.delta_rad);
  finish_state(st, k, pll, vt0_pu, util::multiply(v_pu, std::conj(unit)), st.pll.delta_rad, 0.0);
  // At rest the previous command is this one: the controls' P and Q are the
  // injected power's P and Q.
  st.pe_cmd_pu = st.pe_pu;
  st.qe_cmd_pu = st.qe_pu;
  st.chain_in = {.vt_pu = vt0_pu,
                 .v_pu = util::multiply(v_pu, std::conj(unit)),
                 .p_pu = vt0_pu * out0.ip,
                 .q_pu = vt0_pu * out0.iq,
                 .freq_pu = control::Pll::frequency(st.pll),
                 .i_pu = {out0.ip, -out0.iq}};
  return st;
}

WeccIbrRmsState wecc_ibr_rms_step(const devices::WeccChain& chain, const control::Pll& pll,
                                  const WeccIbrRmsConstants& k, const WeccIbrRmsState& s, cd v_pu,
                                  control::ReecD::Clock at, double dt_s, control::wecc::Method m,
                                  std::span<const cyber::Tap> taps) {
  // The end-of-step PLL angle.
  const EndAngleRoot root = pll_end_angle(pll, s.pll, v_pu, dt_s, m, k.name);
  const cd unit = frame_unit(root.delta_rad);
  // The terminal voltage in the PLL frame.
  const cd v_dq = util::multiply(v_pu, std::conj(unit));
  const double vt_pu = util::magnitude(v_pu);
  // The P and Q the controls see, on the PLL frame with the previous
  // accepted command.
  const control::RegcA::Output& prev = s.chain.out;
  const double p_seen_pu = (v_dq.real() * prev.ip) - (v_dq.imag() * prev.iq);
  const double q_seen_pu = (v_dq.real() * prev.iq) + (v_dq.imag() * prev.ip);
  WeccIbrRmsState n{
      .chain = {}, .chain_in = {}, .pll = pll.step(s.pll, v_dq.imag(), dt_s, m), .i_pu = {}};
  n.chain_in = {.vt_pu = vt_pu,
                .v_pu = v_dq,
                .p_pu = p_seen_pu,
                .q_pu = q_seen_pu,
                .freq_pu = control::Pll::frequency(n.pll),
                .i_pu = {prev.ip, -prev.iq}};  // the command P and Q are formed from
  n.chain = chain.step(s.chain, n.chain_in, at, dt_s, m, taps);
  finish_state(n, k, pll, vt_pu, v_dq, root.delta_rad, s.vang_rad);
  n.angle_step_rad = root.last_step_rad;
  n.pe_cmd_pu = p_seen_pu * k.base_ratio;
  n.qe_cmd_pu = q_seen_pu * k.base_ratio;
  return n;
}

WeccIbrRmsRecord wecc_ibr_rms_record(const grid::Case& c, const pf::Solution& sol,
                                     const grid::IbrDynamics& rec, std::size_t gi, int slot,
                                     std::optional<double> trip_time_s) {
  const grid::Generator& gen = c.generators.at(gi);
  const grid::Bus& bus = c.buses.at(c.bus_index(gen.bus));
  return {.name = build::detail::generator_name(gen.bus, gen.id),
          .slot = slot,
          .params = build::detail::wecc_ibr_params(rec, gen, bus, c.f_hz),
          .s_pf_pu_sys = {sol.p_gen.at(gi), sol.q_gen.at(gi)},
          .sys_base_mva = c.base_mva,
          .trip_time_s = trip_time_s};
}

WeccIbrRmsStore::WeccIbrRmsStore(std::vector<WeccIbrRmsRecord> records) {
  const std::size_t n = records.size();
  names_.reserve(n);
  slots_.reserve(n);
  chains_.reserve(n);
  plls_.reserve(n);
  constants_.reserve(n);
  s_pf_pu_sys_.reserve(n);
  params_.reserve(n);
  trip_time_s_.reserve(n);
  for (WeccIbrRmsRecord& r : records) {
    trip_time_s_.push_back(r.trip_time_s);
    chains_.emplace_back(r.params, r.name);
    plls_.push_back(control::named_pll(r.params.pll, r.params.f_hz, r.name));
    constants_.push_back(wecc_ibr_rms_constants(r.params, r.sys_base_mva, r.name));
    names_.push_back(std::move(r.name));
    slots_.push_back(r.slot);
    params_.push_back(std::move(r.params));
    s_pf_pu_sys_.push_back(r.s_pf_pu_sys);
  }
  v_eff_cap_pu_.assign(n, 0.0);
  states_.resize(n, WeccIbrRmsState{});
  candidates_.resize(n, WeccIbrRmsState{});
  candidate_i_sys_pu_.assign(n, cd{});
  trips_.clear(n);
  tripped_.assign(n, 0);
  removed_i_sys_pu_.assign(n, cd{});
  taps_.clear(n);
  alt_.clear(n);
}

// The arrays are sized once in the constructor and indexed together.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

void WeccIbrRmsStore::initialise(std::span<const cd> v_pu) {
  initialised_ = false;
  std::ranges::fill(tripped_, std::uint8_t{0});
  any_reec_d_ =
      std::ranges::any_of(chains_, [](const devices::WeccChain& c) { return c.has_reec_d(); });
  half_steps_ = 0;
  candidate_half_steps_ = 0;
  for (std::size_t d = 0; d < size(); ++d) {
    states_[d] = wecc_ibr_rms_initial_state(chains_[d], plls_[d], constants_[d],
                                            v_pu[util::uz(slots_[d])], s_pf_pu_sys_[d], names_[d]);
    candidates_[d] = states_[d];
    candidate_i_sys_pu_[d] = states_[d].i_pu * constants_[d].base_ratio;
  }
  initialised_ = true;
}

void WeccIbrRmsStore::check_step(double dt_s, DrivingPointImpedance& z_th) {
  checked_dt_s_ = dt_s;
  for (std::size_t d = 0; d < size(); ++d) {
    // Z on the inverter's base: the same voltage base, S_b / S_sys times
    // the system-base value.
    const double z_pu = util::magnitude(z_th.at(slots_[d])) * constants_[d].base_ratio;
    v_eff_cap_pu_[d] = pll_v_eff_cap_pu(params_[d], z_pu);
    if (std::optional<std::string> why = outside_region(d, params_[d])) {
      throw NetlistError(
          std::format("{}: {} (|Z_th| = {} pu on the inverter's base)", names_[d], *why, z_pu));
    }
  }
}

std::optional<std::string> WeccIbrRmsStore::outside_region(std::size_t d,
                                                           const control::WeccIbrParams& p) const {
  const double k = control::Pll(p.pll, p.f_hz)
                       .end_angle({}, checked_dt_s_, control::wecc::Method::Trapezoidal)
                       .k_rad_per_pu;
  const double cap_pu = v_eff_cap_pu_[d];
  if (k * cap_pu < 1.0) {
    return std::nullopt;
  }
  return std::format(
      "PLL Kp = {}, Ki = {}: at the RMS step dt = {} s the end-of-step angle's gain k = {} rad/pu "
      "times V_eff,cap = {} pu is {}, not below 1, so the PLL's frame could fold",
      p.pll.kp, p.pll.ki, checked_dt_s_, k, cap_pu, k * cap_pu);
}

const devices::WeccChain& WeccIbrRmsStore::chain_now(std::size_t d) const {
  return alt_.now(d, chains_[d], names_[d]);
}

control::Pll WeccIbrRmsStore::pll_now(std::size_t d) const {
  return alt_.pll_now(d, plls_[d], names_[d]);
}

void WeccIbrRmsStore::step_candidates(std::span<const cd> v_pu, double dt_s,
                                      control::wecc::Method m, std::span<cd> i_pu) {
  const control::ReecD::Clock at = clock_after(dt_s);
  candidate_half_steps_ = any_reec_d_ ? half_steps_of(dt_s) : 0;
  for (std::size_t d = 0; d < size(); ++d) {
    if (tripped_[d] != 0) {
      candidates_[d] = states_[d];  // frozen: holds and injects nothing
      candidate_i_sys_pu_[d] = cd{};
      continue;
    }
    const auto slot = util::uz(slots_[d]);
    candidates_[d] = wecc_ibr_rms_step(chain_now(d), pll_now(d), constants_[d], states_[d],
                                       v_pu[slot], at, dt_s, m, taps_.of(d));
    // The injection on the system base.
    candidate_i_sys_pu_[d] = candidates_[d].i_pu * constants_[d].base_ratio;
    i_pu[slot] += candidate_i_sys_pu_[d];
  }
}

void WeccIbrRmsStore::jacobian_blocks(std::span<const cd> v_pu, double dt_s,
                                      control::wecc::Method m, std::span<Block2x2> blocks) const {
  for (std::size_t d = 0; d < size(); ++d) {
    if (tripped_[d] != 0) {
      blocks[d] = {.drr = 0.0, .dri = 0.0, .dir = 0.0, .dii = 0.0};
      continue;
    }
    const WeccIbrRmsConstants& k = constants_[d];
    const devices::WeccChain& chain = chain_now(d);
    const control::Pll& pll = pll_now(d);
    const std::span<const cyber::Tap> taps = taps_.of(d);
    const control::ReecD::Clock at = clock_after(dt_s);
    const auto injection_at = [&](cd v) {
      return wecc_ibr_rms_step(chain, pll, k, states_[d], v, at, dt_s, m, taps).i_pu * k.base_ratio;
    };
    blocks[d] =
        forward_difference_block(injection_at, v_pu[util::uz(slots_[d])], candidate_i_sys_pu_[d]);
  }
}

bool WeccIbrRmsStore::partial_blocks(std::span<const cd> /*v_pu*/, double dt_s,
                                     control::wecc::Method m, std::span<Block2x2> blocks) const {
  for (std::size_t d = 0; d < size(); ++d) {
    if (tripped_[d] != 0) {
      blocks[d] = {.drr = 0.0, .dri = 0.0, .dir = 0.0, .dii = 0.0};
      continue;
    }
    const WeccIbrRmsState& c = candidates_[d];
    const double k = pll_now(d).end_angle(c.pll, dt_s, m).k_rad_per_pu;
    const double g = k / (1.0 + (k * c.v_dq_pu.real()));  // > 0: pll_end_angle's check
    const cd i = candidate_i_sys_pu_[d];
    const cd w = c.unit;
    blocks[d] = {.drr = i.imag() * w.imag() * g,
                 .dri = -i.imag() * w.real() * g,
                 .dir = -i.real() * w.imag() * g,
                 .dii = i.real() * w.real() * g};
  }
  return true;
}

void WeccIbrRmsStore::add_map_noise(std::span<double> noise_pu) const {
  for (std::size_t d = 0; d < size(); ++d) {
    noise_pu[util::uz(slots_[d])] +=
        util::magnitude(candidate_i_sys_pu_[d]) * std::abs(candidates_[d].angle_step_rad);
  }
}

void WeccIbrRmsStore::frame_units(std::span<const cd> /*v_pu*/, std::span<cd> units) const {
  for (std::size_t d = 0; d < size(); ++d) {
    // A tripped inverter's block is zero, so its frame is immaterial.
    units[d] = tripped_[d] != 0 ? cd{1.0, 0.0} : candidates_[d].unit;
  }
}

control::ReecD::Clock WeccIbrRmsStore::clock_after(double dt_s) const {
  if (!any_reec_d_) {
    return {};
  }
  const double half_s = 0.5 * checked_dt_s_;
  return {.t_s = emt::detail::grid_time(half_steps_ + half_steps_of(dt_s), half_s),
          .h_s = checked_dt_s_};
}

std::size_t WeccIbrRmsStore::half_steps_of(double dt_s) const {
  if (dt_s == checked_dt_s_ && dt_s > 0.0) {
    return 2;
  }
  if (dt_s == 0.5 * checked_dt_s_ && dt_s > 0.0) {
    return 1;
  }
  if (dt_s == 0.0) {
    return 0;
  }
  throw Error(std::format(
      "WECC inverters (RMS): a step of {} s is neither the checked step {} s nor its half; "
      "REEC_D's deadlines count on that grid",
      dt_s, checked_dt_s_));
}

void WeccIbrRmsStore::accept() {
  half_steps_ += candidate_half_steps_;
  candidate_half_steps_ = 0;
  for (std::size_t d = 0; d < size(); ++d) {
    states_[d] = candidates_[d];
  }
}

bool WeccIbrRmsStore::breakpoint_reaches_network(const cyber::Params& p) const {
  const std::optional<std::size_t> d = index_of(p.device);
  return d && cyber::reaches_network(p, params_.at(*d));
}

void WeccIbrRmsStore::refresh_right_limit() {
  for (std::size_t d = 0; d < size(); ++d) {
    if (tripped_[d] != 0 || (!taps_.tapped(d) && !alt_.any(d))) {
      continue;
    }
    WeccIbrRmsState& s = states_[d];
    s.pll = pll_now(d).step(s.pll, s.pll.pi.e_prev, 0.0, control::wecc::Method::Trapezoidal);
    s.chain_in.freq_pu = control::Pll::frequency(s.pll);
    s.chain = chain_now(d).step(s.chain, s.chain_in, clock_after(0.0), 0.0,
                                control::wecc::Method::Trapezoidal, taps_.of(d));
    candidates_[d] = s;
  }
}

void WeccIbrRmsStore::on_event(std::size_t step) {
  for (std::size_t d = 0; d < size(); ++d) {
    if (!trips_.due(d, step) || tripped_[d] != 0) {
      continue;
    }
    WeccIbrRmsState& s = states_[d];
    removed_i_sys_pu_[d] = s.i_pu * constants_[d].base_ratio;  // as step_candidates forms it
    tripped_[d] = 1;
    ++service_changes_;
    s.i_pu = cd{};
    s.pe_pu = 0.0;
    s.qe_pu = 0.0;
    s.pe_cmd_pu = 0.0;
    s.qe_cmd_pu = 0.0;
    candidates_[d] = s;
    candidate_i_sys_pu_[d] = cd{};
  }
}

void WeccIbrRmsStore::removed_injections(std::size_t step, std::span<cd> i_pu) const {
  for (std::size_t d = 0; d < size(); ++d) {
    if (trips_.due(d, step)) {
      i_pu[util::uz(slots_[d])] += removed_i_sys_pu_[d];
    }
  }
}

std::vector<std::size_t> WeccIbrRmsStore::event_steps(double dt_s, std::size_t n_steps) {
  return trips_.snap(size(), [&](std::size_t d) { return trip_time_s_[d]; }, dt_s, n_steps);
}

void WeccIbrRmsStore::trip_at(std::size_t d, std::size_t k) {
  trips_.set(d, k, names_.at(d));
}

bool WeccIbrRmsStore::probe(std::string_view kind, std::string_view name, const double*& target) {
  const std::optional<std::size_t> d = index_of(name);
  if (!d) {
    return false;
  }
  const WeccIbrRmsState& st = states_[*d];
  return bind_rms_probe(
      devices::kWeccIbrProbeKinds,
      {&st.pe_pu,         &st.qe_pu,         &st.pe_cmd_pu,   &st.qe_cmd_pu,   &st.vt_pu,
       &st.ip_pu,         &st.iq_pu,         &st.ipcmd_pu,    &st.iqcmd_pu,    &st.freq_pu,
       &st.chain.pref_pu, &st.chain.qext_pu, &st.ip_lag_pu,   &st.iq_lag_pu,   &st.vterm_filt_pu,
       &st.vterm_meas_pu, &st.vd_pu,         &st.vq_pu,       &st.pll_x_pu,    &st.pll_kp,
       &st.vang_rad,      &st.limits.ilim,   &st.limits.reec, &st.limits.regc, &st.limits.repc,
       &st.pll.delta_rad, &st.limits.dip,    &st.limits.blk,  &st.limits.hold},
      kind, target);
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

std::optional<std::size_t> WeccIbrRmsStore::index_of(std::string_view name) const {
  return index_of_name(names_, name);
}

std::optional<std::size_t> WeccIbrRmsStore::injector_bytes(const cyber::Params& p,
                                                           const cyber::Grid& g) const {
  const std::optional<std::size_t> d = index_of(p.device);
  if (!d) {
    return std::nullopt;
  }
  if (!initialised_) {
    throw Error("perturbation '" + p.name + "': WeccIbrRmsStore needs inverter '" + p.device +
                "' initialised (prepare() binds injectors after initialise())");
  }
  // Liveness may read the initial state, the sign of REGC_A's Iq.
  cyber::check_on_inverter(p, params_.at(*d), {.iq0_pu = states_.at(*d).chain.out.iq}, g);
  if (p.cls == cyber::Class::Parameter) {
    if (checked_dt_s_ <= 0.0) {
      throw Error("perturbation '" + p.name +
                  "': WeccIbrRmsStore needs check_step's V_eff,cap of '" + p.device +
                  "' (prepare() checks the step before it binds injectors)");
    }
    if (std::optional<std::string> why =
            outside_region(*d, cyber::changed_params(params_.at(*d), p))) {
      throw NetlistError(std::format("perturbation '{}' on {}: {}", p.name, names_.at(*d), *why));
    }
  }
  return p.cls == cyber::Class::Parameter ? devices::AlternateChains::bytes(names_.at(*d)) : 0;
}

cyber::Binding WeccIbrRmsStore::bind_injector(const cyber::Params& p, bool install) {
  const std::optional<std::size_t> d = index_of(p.device);
  if (!d || !initialised_) {
    throw Error("perturbation '" + p.name + "': WeccIbrRmsStore::bind_injector needs inverter '" +
                p.device + "' initialised (call injector_bytes first)");
  }
  if (p.cls == cyber::Class::Parameter) {
    return alt_.bind(*d, params_.at(*d), names_.at(*d), p, install);
  }
  const auto i = static_cast<std::size_t>(cyber::chain_signal(p.signal.value()).value());
  return {.tap = install ? taps_.install(*d, i) : nullptr, .x = &states_.at(*d).chain.x.at(i)};
}

void WeccIbrRmsStore::clear_injectors() {
  taps_.clear(size());
  alt_.clear(size());
}

void WeccIbrRmsStore::require_set_point(std::size_t m, std::string_view what, double v_pu,
                                        std::string_view holder) const {
  devices::require_set_point(names_.at(m), what, v_pu, holder, initialised_);
}

void WeccIbrRmsStore::set_plant_pref(std::size_t m, double p_pu) {
  devices::require_inverter_index(m, size(), "set_plant_pref()");
  chains_.at(m).require_plant_controller("set_plant_pref()");
  require_set_point(m, "set_plant_pref()", p_pu, "REPC_A");
  chains_.at(m).set_plant_pref(states_.at(m).chain, p_pu);
}

void WeccIbrRmsStore::set_qref(std::size_t m, double q_pu) {
  devices::require_inverter_index(m, size(), "set_qref()");
  chains_.at(m).require_plant_controller("set_qref()");
  require_set_point(m, "set_qref()", q_pu, "REPC_A");
  chains_.at(m).set_qref(states_.at(m).chain, q_pu);
}

void WeccIbrRmsStore::set_pref_hold(std::size_t m, double p_pu) {
  devices::require_inverter_index(m, size(), "set_pref_hold()");
  chains_.at(m).require_no_plant_controller();  // in set_plant_pref()'s place of the REPC_A check
  require_set_point(m, "set_pref_hold()", p_pu, "the held Pref");
  chains_.at(m).set_pref_hold(states_.at(m).chain, p_pu);
}

}  // namespace dommel::rms::detail
