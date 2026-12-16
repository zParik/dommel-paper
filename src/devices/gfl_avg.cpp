#include "devices/gfl_avg.hpp"

#include "dommel/errors.hpp"
#include "dommel/netlist.hpp"

#include "control/gfl_chain.hpp"
#include "control/gfl_checks.hpp"
#include "control/gfl_liveness.hpp"
#include "control/pll.hpp"
#include "cyber/target.hpp"
#include "devices/store_lookup.hpp"
#include "devices/three_phase_math.hpp"
#include "devices/wecc_chain.hpp"
#include "emt/circuit.hpp"
#include "emt/delay_ring.hpp"
#include "emt/device.hpp"
#include "emt/grid_time.hpp"
#include "util/arctangent.hpp"
#include "util/elementary.hpp"
#include "util/magnitude.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <format>
#include <memory>
#include <numbers>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

namespace dommel::devices {

namespace {

using Phasor = std::complex<double>;
using emt::detail::Rule;
using three_phase::kHalfSqrt3;
using three_phase::Vec3;

// Per-step code indexes three-element arrays with operator[] (fixed size 3),
// as the engine's own kernels do.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access,cppcoreguidelines-pro-bounds-constant-array-index)

/// The amplitude-invariant space vector (2/3)(x_a + a x_b + a^2 x_c) of
/// three phase values, divided by `base` (a = e^{j 2 pi / 3}). It
/// drops the zero sequence, so it is the projection on the plane the
/// three-wire device lives on.
Phasor space_vector(const Vec3& x, double base) {
  const double re = (2.0 / 3.0) * (x[0] - (0.5 * (x[1] + x[2])));
  const double im = (2.0 / 3.0) * (kHalfSqrt3 * (x[1] - x[2]));
  return {re / base, im / base};
}

/// The phase values base Re(x e^{-j 2 pi k / 3}), k = 0, 1, 2, of space
/// vector x: the inverse of space_vector on the plane.
Vec3 phase_values(Phasor x, double base) {
  return {base * x.real(), base * ((-0.5 * x.real()) + (kHalfSqrt3 * x.imag())),
          base * ((-0.5 * x.real()) - (kHalfSqrt3 * x.imag()))};
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access,cppcoreguidelines-pro-bounds-constant-array-index)

/// Re(v conj(i)) [pu]: the real power of the voltage `v` and current `i`
/// space vectors.
double real_power_pu(const Phasor& v, const Phasor& i) {
  return (v * std::conj(i)).real();
}

/// The chain's message without its "GflChain: " prefix, for a message that
/// names the inverter instead.
std::string without_chain_prefix(std::string_view what) {
  constexpr std::string_view kPrefix = "GflChain: ";
  if (what.starts_with(kPrefix)) {
    what.remove_prefix(kPrefix.size());
  }
  return std::string(what);
}

}  // namespace

GflAvgStore::GflAvgStore(std::vector<GflAvg> gfls, double h_s,
                         std::span<const RelayedDevice> relayed)
    : gfls_(std::move(gfls)), h_s_(h_s) {
  c_.reserve(gfls_.size());
  ctl_.reserve(gfls_.size());
  pll_.reserve(gfls_.size());
  ring_.reserve(gfls_.size());
  for (const GflAvg& g : gfls_) {
    // The parameter table's checks, repeated for a record built in code.
    control::check_gfl_delay(g.p, h_s, g.name);
    control::check_gfl_chopper_step(g.p, h_s, g.name);
    c_.push_back(constants_of(g, h_s));
    ctl_.push_back({.chain = control::GflChain(g.p, h_s), .q_steps = g.p.converter.td_s / h_s});
    pll_.push_back(control::named_pll(g.p.pll, g.rating.f_hz, g.name));
    // ceil(T_d / h) + 2 slots, as a line's (line.cpp fill_line_store).
    const auto cap = static_cast<std::size_t>(std::ceil(ctl_.back().q_steps)) + 2;
    ring_.push_back({.a = std::vector<double>(cap, 0.0), .b = std::vector<double>(cap, 0.0)});
    const bool relayed_here =
        std::ranges::any_of(relayed, [&g](const RelayedDevice& r) { return r.device == g.name; });
    breaker_.push_back(relayed_here ? char{1} : char{0});
  }
  m_s0_.assign(gfls_.size(), Phasor{});
  taps_.clear(gfls_.size());
  alt_.clear(gfls_.size());
  s_.assign(gfls_.size(), State{});
  i_pf_a_.assign(gfls_.size(), Phasor{});
  trips_.clear(gfls_.size());
}

GflAvgStore::Constants GflAvgStore::constants_of(const GflAvg& g, double h_s) {
  const control::GflFilterParams& f = g.p.filter;
  const double vpk_v = std::sqrt(2.0 / 3.0) * g.rating.vbase_kv * kVPerKv;
  const double s_b_va = g.rating.mbase_mva * kVaPerMva;
  const double wb_rad_s = 2.0 * std::numbers::pi * g.rating.f_hz;
  const double ls = f.xf / wb_rad_s;
  const double cs = f.bf / wb_rad_s;
  return {.vpk_v = vpk_v,
          .ipk_a = 2.0 * s_b_va / (3.0 * vpk_v),
          .s_b_va = s_b_va,
          .s_sys_va = g.sys_base_mva * kVaPerMva,
          .wb_rad_s = wb_rad_s,
          .ls = ls,
          .cs = cs,
          .g_l = 1.0 / ((2.0 * ls / h_s) + f.rf),
          .g_c = 1.0 / (f.rd + (h_s / (2.0 * cs))),
          .k_l = (2.0 * ls / h_s) - f.rf,
          .two_l_h = 2.0 * ls / h_s,
          .k_c = h_s / (2.0 * cs)};
}

void GflAvgStore::collect_pattern(emt::detail::PatternBuilder& pb) {
  for (const GflAvg& g : gfls_) {
    pb.add_block(g.nodes);
  }
}

void GflAvgStore::stamp(emt::detail::Circuit& c) {
  if (c.h != h_s_) {
    throw Error(std::format("GflAvgStore: built for the step {} s, stamped for {} s", h_s_, c.h));
  }
  for (std::size_t m = 0; m < gfls_.size(); ++m) {
    const Constants& k = c_[m];
    // (g_L + g_C)(I - 1 1^T / 3), from pu to siemens by i_pk / v_pk.
    const double g_s = (k.g_l + k.g_c) * k.ipk_a / k.vpk_v;
    const auto& nd = gfls_[m].nodes;
    for (std::size_t j = 0; j < nd.size(); ++j) {
      for (std::size_t l = 0; l < nd.size(); ++l) {
        emt::detail::add_value(c.values, emt::detail::find_slot(c.pattern, nd.at(j), nd.at(l)),
                               g_s * three_phase::plane_factor(j, l));
      }
    }
  }
}

void GflAvgStore::connect_dc_paths(emt::detail::NodeUnionFind& uf) const {
  // The stamp joins the three phases among themselves and none to ground
  // (it has no zero sequence), so each phase still needs a path through the
  // network.
  for (const GflAvg& g : gfls_) {
    uf.unite(g.nodes[0], g.nodes[1]);
    uf.unite(g.nodes[1], g.nodes[2]);
  }
}

void GflAvgStore::phasor_stamp(emt::detail::PhasorSystem& sys) {
  for (std::size_t m = 0; m < gfls_.size(); ++m) {
    const GflAvg& g = gfls_[m];
    three_phase::check_rated_frequency(g.name, "inverter", g.rating.f_hz, sys.frequency_hz);
    three_phase::require_pf_voltage(g.name, g.v_init_pu.has_value(), "add_gfl_avg");
    // At rest the device delivers I1 whatever its terminal voltage: a current
    // source, no admittance (see the header comment).
    i_pf_a_[m] = three_phase::power_flow_current_a(g.s_init_pu_sys * c_[m].s_sys_va,
                                                   *g.v_init_pu * c_[m].vpk_v);
    for (std::size_t j = 0; j < g.nodes.size(); ++j) {
      sys.inject(g.nodes.at(j), i_pf_a_[m] * three_phase::phase_rotation(j));
    }
  }
  stamped_ = true;
}

GflAvgStore::Phasor GflAvgStore::network_current(std::size_t m, Phasor v1_v,
                                                 bool from_steady_state) const {
  return three_phase::inverter_network_current_a(gfls_[m].name, v1_v, from_steady_state, i_pf_a_[m],
                                                 gfls_[m].s_init_pu_sys * c_[m].s_sys_va);
}

void GflAvgStore::initialise(const emt::detail::Circuit& /*c*/, const emt::detail::NodePhasors& p) {
  const bool from_steady_state = stamped_;
  stamped_ = false;
  initialised_ = false;
  for (std::size_t m = 0; m < gfls_.size(); ++m) {
    const GflAvg& g = gfls_[m];
    three_phase::require_initial_state(g.name, p.v.empty());
    three_phase::check_rated_frequency(g.name, "inverter", g.rating.f_hz, p.frequency_hz);
    const std::array<Phasor, 3> v = three_phase::gather_phasors(p.v, g.nodes);
    initialise_one(m, network_current(m, three_phase::positive_sequence(v), from_steady_state), v,
                   p);
  }
  initialised_ = true;
}

void GflAvgStore::initialise_one(std::size_t m, Phasor i_net_a, const std::array<Phasor, 3>& v_v,
                                 const emt::detail::NodePhasors& p) {
  const Constants& k = c_[m];
  const control::GflParams& par = gfls_[m].p;
  State& st = s_[m];
  st = State{};
  // The start at the trapezoid's frequency s = j w_t, w_t = (2/h) tan(w h / 2).
  const double w_t = (2.0 / h_s_) * p.tan_half;
  const Phasor z_cap{0.0, -1.0 / (w_t * k.cs)};
  const Phasor v1 = three_phase::positive_sequence(v_v) / k.vpk_v;
  const Phasor i1 = i_net_a / k.ipk_a;
  const Phasor i_c = util::divide(v1, par.filter.rd + z_cap);
  const Phasor i = i1 + i_c;
  const Phasor v_conv = v1 + (Phasor{par.filter.rf, w_t * k.ls} * i);
  // The DC undervoltage setting must lie below the control-loss bound at rest.
  control::check_dc_trip_bound(par, util::magnitude(v_conv), gfls_[m].name);
  omega_h_ = p.omega * h_s_;
  const Phasor m_s0 = util::divide(v_conv, emt::detail::delay_phasor(ctl_[m].q_steps, omega_h_));
  m_s0_[m] = m_s0;
  const double delta0 = util::full_angle(v1.imag(), v1.real());
  const Phasor back{util::cosine(delta0), -util::sine(delta0)};  // e^{-j theta} at t = 0
  st.chain = ctl_[m].chain.at_rest({.v0 = v1 * back,
                                    .i0 = i * back,
                                    .it0 = i1 * back,
                                    .v_cmd0 = m_s0 * back,
                                    .p_conv0 = real_power_pu(v_conv, i)},
                                   gfls_[m].name);
  st.pll = pll_[m].initialise(delta0);
  st.b = {.i = i, .i_c = i_c, .v_cap = i_c * z_cap, .v_f = v1, .v_conv = v_conv};
  prefill_ring(m);
  set_pending(m, 0.0, Rule::Initial);
  st.vd_pu = (v1 * back).real();
  st.vq_pu = (v1 * back).imag();
  st.ip_pu = (i * back).real();
  st.iq_pu = -(i * back).imag();
  st.ipcmd_pu = st.ip_pu;
  st.iqcmd_pu = st.iq_pu;
  st.pconv_pu = real_power_pu(v_conv, i);
  st.md_pu = (m_s0 * back).real();
  st.mq_pu = (m_s0 * back).imag();
  Vec3 v0_v{};
  for (std::size_t j = 0; j < v0_v.size(); ++j) {
    v0_v.at(j) = v_v.at(j).real();
  }
  set_network_probes(m, v0_v);
}

void GflAvgStore::prefill_ring(std::size_t m) {
  // The past of the 60 Hz index, sample j = m_s0 z^j for j = 0, -1,
  // ..., as init_lines fills a line's ring.
  Ring& r = ring_[m];
  const std::size_t cap = r.a.size();
  for (std::size_t j = 0; j < cap; ++j) {
    const auto step = -static_cast<std::ptrdiff_t>(j);
    const Phasor x = m_s0_[m] * util::polar(1.0, omega_h_ * static_cast<double>(step));
    const std::size_t slot = emt::detail::ring_slot(cap, step);
    r.a.at(slot) = x.real();
    r.b.at(slot) = x.imag();
  }
}

void GflAvgStore::set_pending(std::size_t m, double t_s, Rule rule) {
  const Constants& k = c_[m];
  State& st = s_[m];
  const Branches& b = st.b;
  if (rule == Rule::Initial) {
    // The row-0 solve repeats the stored state: J = i - i_C + (g_L + g_C) v_f.
    st.pend = {.v_conv = b.v_conv,
               .eta_l = b.i - (k.g_l * (b.v_conv - b.v_f)),
               .eta_c = b.i_c - (k.g_c * b.v_f),
               .physical_bound = false};
    return;
  }
  // The index at t - T_d, at the grid step's own position on a grid
  // solve (as a line reads, line.cpp load_line_rhs); T_d is the controller's
  // that steps now, the record's or a parameter change's.
  const GflController& now = alt_.now(m, ctl_[m], gfls_[m].name);
  const double pos = emt::detail::is_off_grid(t_s, h_s_)
                         ? (t_s / h_s_) - now.q_steps
                         : static_cast<double>(emt::detail::snap_step(t_s, h_s_)) - now.q_steps;
  const Ring& r = ring_[m];
  const control::ClampedIndex m_d = control::clamp_magnitude(
      {emt::detail::delayed(r.a, pos), emt::detail::delayed(r.b, pos)}, gfls_[m].p.converter.m_max);
  double sqrt_u = 1.0;
  try {
    sqrt_u = now.chain.predicted_sqrt_u(st.chain);
  } catch (const SolverError& e) {
    rethrow_named(m, t_s, e);
  }
  st.pend.v_conv = m_d.m * sqrt_u;
  st.pend.physical_bound = m_d.bound;
  if (rule == Rule::Trapezoidal) {
    st.pend.eta_l = k.g_l * ((b.v_conv - b.v_f) + (k.k_l * b.i));
    st.pend.eta_c = -k.g_c * (b.v_cap + (k.k_c * b.i_c));
  } else {
    set_half_step_histories(m);
  }
}

void GflAvgStore::set_half_step_histories(std::size_t m) {
  // Backward Euler over h/2, the same g_L and g_C.
  const Constants& k = c_[m];
  State& st = s_[m];
  st.pend.eta_l = k.g_l * (k.two_l_h * st.b.i);
  st.pend.eta_c = -k.g_c * st.b.v_cap;
}

void GflAvgStore::inject_pending(std::size_t m, std::span<double> rhs) const {
  const Pending& pd = s_[m].pend;
  const Phasor j = (c_[m].g_l * pd.v_conv) + pd.eta_l - pd.eta_c;
  const Vec3 j_a = phase_values(j, c_[m].ipk_a);
  for (std::size_t k = 0; k < j_a.size(); ++k) {
    emt::detail::inject(rhs, gfls_[m].nodes.at(k), j_a.at(k));
  }
}

void GflAvgStore::inject(std::span<double> rhs, double t, Rule rule) {
  for (std::size_t m = 0; m < gfls_.size(); ++m) {
    if (s_[m].tripped) {
      continue;  // no source; the stamp stays behind the open breaker
    }
    set_pending(m, t, rule);
    inject_pending(m, rhs);
  }
}

void GflAvgStore::step_branches(std::size_t m, Phasor v_f, Rule rule) {
  const Constants& k = c_[m];
  State& st = s_[m];
  Branches& b = st.b;
  b.i = (k.g_l * (st.pend.v_conv - v_f)) + st.pend.eta_l;
  const Phasor i_c = (k.g_c * v_f) + st.pend.eta_c;
  b.v_cap += rule == Rule::Trapezoidal ? k.k_c * (i_c + b.i_c) : k.k_c * i_c;
  b.i_c = i_c;
  b.v_f = v_f;
  b.v_conv = st.pend.v_conv;
}

void GflAvgStore::require_frame_range(double t_end_s) const {
  for (std::size_t m = 0; m < gfls_.size(); ++m) {
    util::require_angle_range(gfls_[m].name, "PLL frame angle", c_[m].wb_rad_s, t_end_s,
                              three_phase::kPllOffsetBoundRad);
  }
}

void GflAvgStore::step_controller(std::size_t m, double t_s) {
  const Constants& k = c_[m];
  State& st = s_[m];
  const Branches& b = st.b;
  const GflController& now = alt_.now(m, ctl_[m], gfls_[m].name);
  const control::Pll pll = alt_.pll_now(m, pll_[m], gfls_[m].name);
  const std::span<const cyber::Tap> taps = taps_.of(m);
  // The frame of solve n is the PLL's predicted angle.
  const double theta = (k.wb_rad_s * t_s) + pll.predicted_delta(st.pll, h_s_);
  util::check_angle(gfls_[m].name, "PLL frame angle w_b t + delta", theta, k.wb_rad_s, t_s);
  const Phasor fwd{util::cosine(theta), util::sine(theta)};
  const Phasor back = std::conj(fwd);
  const Phasor v_dq = b.v_f * back;
  const Phasor i_dq = b.i * back;
  const double p_conv = real_power_pu(b.v_conv, b.i);
  control::GflChainOutput o;
  try {
    o = now.chain.step(st.chain,
                       {.i = i_dq,
                        .v = v_dq,
                        .it = (b.i - b.i_c) * back,
                        .p_conv = p_conv,
                        .physical_bound = st.pend.physical_bound},
                       taps);
  } catch (const SolverError& e) {
    rethrow_named(m, t_s, e);
  }
  st.chain.x.at(control::gfl_index(control::GflSignal::PllVq)) = v_dq.imag();
  st.pll = pll.step(st.pll,
                    cyber::tapped(taps, control::gfl_index(control::GflSignal::PllVq), v_dq.imag()),
                    h_s_, control::wecc::Method::Trapezoidal);
  if (o.dc_trip) {
    ask_trip(m, t_s, o.vdc_m);
  }
  const Phasor m_s = o.m * fwd;
  Ring& r = ring_[m];
  const std::size_t slot = emt::detail::ring_slot(
      r.a.size(), static_cast<std::ptrdiff_t>(emt::detail::snap_step(t_s, h_s_)));
  r.a.at(slot) = m_s.real();
  r.b.at(slot) = m_s.imag();
  st.vd_pu = v_dq.real();
  st.vq_pu = v_dq.imag();
  st.ip_pu = i_dq.real();
  st.iq_pu = -i_dq.imag();
  st.ipcmd_pu = o.i_ref.ip;
  st.iqcmd_pu = o.i_ref.iq;
  st.freq_pu = control::Pll::frequency(st.pll);
  st.vdc_pu = std::sqrt(st.chain.u);
  st.pconv_pu = p_conv;
  st.md_pu = o.m.real();
  st.mq_pu = o.m.imag();
  st.rt_mode = static_cast<double>(static_cast<int>(o.mode));
  set_flags(m, o);
}

void GflAvgStore::set_flags(std::size_t m, const control::GflChainOutput& o) {
  State& st = s_[m];
  const auto flag = [](bool on) { return on ? 1.0 : 0.0; };
  const control::GflChainState& ch = st.chain;
  // The ride-through state is the one the step ran in (o.mode, rt_mode's), so
  // a recover state that the outer control leaves within its first step still
  // shows as a switch.
  st.flags = {flag(o.i_ref.bound),
              flag(ch.outer_bound.d),
              flag(ch.outer_bound.q),
              flag(ch.outer_bound.tan),
              flag(o.mode == control::RideThroughMode::Dip),
              flag(o.mode == control::RideThroughMode::Recover),
              flag(o.inner.mset_bound),
              flag(st.pend.physical_bound),
              flag(ch.chopper_on),
              flag(o.dc_trip || st.trip_asked)};
}

void GflAvgStore::set_network_probes(std::size_t m, const Vec3& v_v) {
  const Constants& k = c_[m];
  State& st = s_[m];
  const Vec3 i_t_a = phase_values(st.b.i - st.b.i_c, k.ipk_a);
  const three_phase::InstantPower del = three_phase::instantaneous_pq(v_v, i_t_a, k.s_sys_va);
  st.pe_pu = del.p;
  st.qe_pu = del.q;
  st.vterm_pu = util::magnitude(st.b.v_f);
}

void GflAvgStore::update(std::span<const double> x, double t, Rule rule) {
  for (std::size_t m = 0; m < gfls_.size(); ++m) {
    if (s_[m].tripped) {
      continue;  // frozen
    }
    const Vec3 v_v = three_phase::gather_terminal_v(x, gfls_[m].nodes, gfls_[m].name, t);
    step_branches(m, space_vector(v_v, c_[m].vpk_v), rule);
    if (!emt::detail::is_off_grid(t, h_s_)) {
      step_controller(m, t);  // a grid solve: the sampled controller's step
    }
    set_network_probes(m, v_v);
  }
}

void GflAvgStore::save_stage(std::size_t slot) {
  for (State& st : s_) {
    st.i_stage.at(slot) = st.b.i;
    st.v_cap_stage.at(slot) = st.b.v_cap;
  }
}

void GflAvgStore::restage(const emt::detail::StageWeights& w) {
  for (State& st : s_) {
    if (!st.tripped) {
      st.b.i = emt::detail::stage_start(st.i_stage, w);
      st.b.v_cap = emt::detail::stage_start(st.v_cap_stage, w);
    }
  }
}

void GflAvgStore::inject_restage(std::span<double> rhs, double /*t*/) {
  for (std::size_t m = 0; m < gfls_.size(); ++m) {
    if (s_[m].tripped) {
      continue;
    }
    // The stage's start's histories; v_conv and its bound are the pair's
    // second solve's.
    set_half_step_histories(m);
    inject_pending(m, rhs);
  }
}

void GflAvgStore::update_restage(std::span<const double> x, double t) {
  for (std::size_t m = 0; m < gfls_.size(); ++m) {
    if (s_[m].tripped) {
      continue;
    }
    const Vec3 v_v = three_phase::gather_terminal_v(x, gfls_[m].nodes, gfls_[m].name, t);
    step_branches(m, space_vector(v_v, c_[m].vpk_v), Rule::BackwardEulerHalf);
    set_network_probes(m, v_v);
  }
}

void GflAvgStore::rethrow_named(std::size_t m, double t_s, const SolverError& e) const {
  throw SolverError(
      std::format("{}: at t = {} s, {}", gfls_[m].name, t_s, without_chain_prefix(e.what())));
}

std::vector<std::size_t> GflAvgStore::event_steps(double h, std::size_t n_steps) {
  return trips_.snap(gfls_.size(), [&](std::size_t m) { return gfls_[m].trip_time; }, h, n_steps);
}

void GflAvgStore::on_event(std::size_t step) {
  for (std::size_t m = 0; m < gfls_.size(); ++m) {
    State& st = s_[m];
    if (trips_.due(m, step) && !st.tripped) {
      st.tripped = true;
      st.pe_pu = 0.0;
      st.qe_pu = 0.0;
    }
  }
}

void GflAvgStore::trip_at(std::size_t m, std::size_t k) {
  trips_.set(m, k, gfls_.at(m).name);
}

bool GflAvgStore::probe(std::string_view kind, std::string_view name,
                        emt::detail::ProbeTarget& target) {
  const std::optional<std::size_t> m = index_of(name);
  if (!m) {
    return false;
  }
  const State& st = s_[*m];
  return bind_probe(kGflAvgProbeKinds,
                    {&st.pe_pu, &st.qe_pu, &st.vterm_pu, &st.ip_pu, &st.iq_pu, &st.ipcmd_pu,
                     &st.iqcmd_pu, &st.freq_pu, &st.pll.delta_rad, &st.vd_pu, &st.vq_pu, &st.vdc_pu,
                     &st.pconv_pu, &st.md_pu, &st.mq_pu, &st.rt_mode, &st.dc_trip},
                    kind, target) ||
         bind_probe(emt::detail::kGflTraceFlagKinds,
                    {&st.flags[0], &st.flags[1], &st.flags[2], &st.flags[3], &st.flags[4],
                     &st.flags[5], &st.flags[6], &st.flags[7], &st.flags[8], &st.flags[9]},
                    kind, target);
}

std::optional<std::string> GflAvgStore::loop_refusal(emt::detail::LoopUse use) const {
  switch (use) {
    case emt::detail::LoopUse::Stamp:
      // Its own
      // certificate runs in report mode only.
      return "GFL-AVG inverter '" + gfls_.front().name +
             "' has no loop model at z, so it cannot share a network with a WECC "
             "inverter's explicit damper, whose certificate needs one";
    case emt::detail::LoopUse::States:
      return "refine = \"auto\": GFL-AVG inverter '" + gfls_.front().name +
             "' has no loop model, and its converter delay ring is sized for the run's "
             "step h only, so its network cannot be sized";
    case emt::detail::LoopUse::Poles:
      break;
  }
  return DeviceStore::loop_refusal(use);
}

bool GflAvgStore::has_probe_kind(std::string_view kind) const {
  return has_kind(kGflAvgProbeKinds, kind) || has_kind(emt::detail::kGflTraceFlagKinds, kind);
}

std::optional<std::size_t> GflAvgStore::index_of(std::string_view name) const {
  return index_by_name(gfls_, name);
}

void GflAvgStore::require_set_point(std::size_t m, std::string_view what, double v_pu) const {
  require_inverter_index(m, gfls_.size(), what);
  devices::require_set_point(gfls_[m].name, what, v_pu, "the chain's rest", initialised_);
}

void GflAvgStore::set_p_ref(std::size_t m, double p_pu) {
  require_set_point(m, "set_p_ref()", p_pu);
  if (!std::holds_alternative<control::GflPowerLoop>(gfls_[m].p.outer.d)) {
    throw Error(gfls_[m].name +
                ": set_p_ref(): the d axis is not in mode \"p\", so P_ref cannot act");
  }
  s_[m].chain.p_ref = p_pu;
}

void GflAvgStore::set_q_ref(std::size_t m, double q_pu) {
  require_set_point(m, "set_q_ref()", q_pu);
  if (!std::holds_alternative<control::GflReactivePowerLoop>(gfls_[m].p.outer.q)) {
    throw Error(gfls_[m].name +
                ": set_q_ref(): the q axis is not in mode \"q\", so Q_ref cannot act");
  }
  s_[m].chain.q_ref = q_pu;
}

void GflAvgStore::set_available_power(std::size_t m, double p_pu) {
  require_set_point(m, "set_available_power()", p_pu);
  if (!gfls_[m].p.dc.power) {
    throw Error(gfls_[m].name +
                ": set_available_power(): the DC side is \"ideal\", so P_av cannot act");
  }
  s_[m].chain.p_av = p_pu;
}

void GflAvgStore::ask_trip(std::size_t m, double t_s, double vdc_m_pu) {
  State& st = s_[m];
  if (st.trip_asked) {
    return;  // the element keeps completing its count until the trip acts
  }
  if (breaker_[m] == 0) {
    throw SolverError(std::format(
        "{}: at t = {} s, the DC undervoltage trip decided (measured v_dc = {} pu below Vuv = {} "
        "pu for "
        "Tuv = {} s), and the inverter has no breaker to open: register it as a relayed device "
        "(a [[relay]] table) so that its trip acts",
        gfls_[m].name, t_s, vdc_m_pu, gfls_[m].p.dc.power->vuv_pu, gfls_[m].p.dc.power->tuv_s));
  }
  st.trip_asked = true;
  st.trip_vdc_pu = vdc_m_pu;
  st.dc_trip = 1.0;
}

std::optional<emt::detail::InternalTrip> GflAvgStore::internal_trip(std::size_t d) const {
  const State& st = s_.at(d);
  if (!st.trip_asked || st.tripped) {
    return std::nullopt;
  }
  return emt::detail::InternalTrip{.element = "dc_uv", .value = st.trip_vdc_pu};
}

void GflAvgStore::grow_ring(std::size_t m, double q_steps) {
  Ring& r = ring_[m];
  const auto cap = static_cast<std::size_t>(std::ceil(q_steps)) + 2;
  if (cap <= r.a.size()) {
    return;
  }
  r.a.assign(cap, 0.0);
  r.b.assign(cap, 0.0);
  prefill_ring(m);
}

std::size_t GflAvgStore::injector_target(const cyber::Params& p) const {
  const std::optional<std::size_t> m = index_of(p.device);
  if (!m || !initialised_) {
    throw Error("perturbation '" + p.name + "': GflAvgStore::bind_injector needs inverter '" +
                p.device + "' initialised (prepare() binds injectors after initialise())");
  }
  return *m;
}

std::optional<std::size_t> GflAvgStore::injector_bytes(const cyber::Params& p,
                                                       const cyber::Grid& g) const {
  const std::optional<std::size_t> m = index_of(p.device);
  if (!m) {
    return std::nullopt;
  }
  const GflAvg& gfl = gfls_[*m];
  cyber::check_on_gfl(p, gfl.p, h_s_, g, {.step_s = h_s_, .steps_fast_loop = true});
  if (p.cls != cyber::Class::Parameter) {
    return 0;
  }
  const double q = cyber::changed_gfl_params(gfl.p, p).converter.td_s / h_s_;
  const auto slots = static_cast<std::size_t>(std::ceil(q)) + 2;
  return GflAlternates::bytes(gfl.name, slots > ring_[*m].a.size() ? slots : 0);
}

cyber::Binding GflAvgStore::bind_injector(const cyber::Params& p, bool install) {
  const std::size_t m = injector_target(p);
  const GflAvg& gfl = gfls_[m];
  if (p.cls == cyber::Class::Parameter) {
    const cyber::Binding b = alt_.bind(m, gfl.p, gfl.name, gfl.rating.f_hz, h_s_, p, install);
    if (install) {
      grow_ring(m, cyber::changed_gfl_params(gfl.p, p).converter.td_s / h_s_);
    }
    return b;
  }
  const std::size_t i = control::gfl_index(cyber::gfl_signal(p.signal.value()).value());
  return {.tap = install ? taps_.install(m, i) : nullptr, .x = &s_[m].chain.x.at(i)};
}

void GflAvgStore::clear_injectors() {
  taps_.clear(gfls_.size());
  alt_.clear(gfls_.size());
}

std::size_t GflAlternates::bytes(std::string_view inverter, std::size_t ring_slots) {
  return sizeof(GflController) + sizeof(control::Pll) + inverter.size() +
         (2 * ring_slots * sizeof(double));
}

cyber::Binding GflAlternates::bind(std::size_t m, const control::GflParams& gfl,
                                   std::string_view inverter, double f_hz, double h_s,
                                   const cyber::Params& p, bool install) {
  const control::GflField* f = p.parameter ? control::find_gfl_field(*p.parameter) : nullptr;
  if (f == nullptr) {
    throw Error(std::format(
        "{}: perturbation '{}' names no controller setting of the inverter (parameter {}); "
        "cyber::check_on_gfl refuses such a record before bind()",
        inverter, p.name, p.parameter ? "'" + *p.parameter + "'" : std::string("none")));
  }
  const double base = control::gfl_field_value(*f, gfl);
  if (!install) {
    return {.base = base};
  }
  const control::GflParams changed = cyber::changed_gfl_params(gfl, p);
  const Switch s =
      add(m, {.chain = control::GflChain(changed, h_s), .q_steps = changed.converter.td_s / h_s},
          control::named_pll(changed.pll, f_hz, inverter), f_hz, gfl.pll);
  return {.alternate = s.on, .weight = p.rise_s ? s.weight : nullptr, .base = base};
}

std::unique_ptr<emt::detail::DeviceStore> make_gfl_avg_store(const Netlist& net, double h_s) {
  if (net.gfl_avgs().empty()) {
    return nullptr;
  }
  return std::make_unique<GflAvgStore>(net.gfl_avgs(), h_s, net.relayed_devices());
}

}  // namespace dommel::devices
