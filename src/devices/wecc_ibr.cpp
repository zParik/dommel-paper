#include "devices/wecc_ibr.hpp"

#include "dommel/errors.hpp"
#include "dommel/netlist.hpp"

#include "control/pll.hpp"
#include "control/wecc_checks.hpp"
#include "cyber/bank.hpp"
#include "cyber/target.hpp"
#include "devices/store_lookup.hpp"
#include "devices/three_phase_math.hpp"
#include "devices/wecc_chain.hpp"
#include "emt/circuit.hpp"
#include "emt/device.hpp"
#include "emt/grid_time.hpp"
#include "emt/loop_network.hpp"
#include "util/angle.hpp"
#include "util/arctangent.hpp"
#include "util/elementary.hpp"
#include "util/finite_checks.hpp"
#include "util/magnitude.hpp"
#include "util/wall_clock.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <format>
#include <limits>
#include <memory>
#include <numbers>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::devices {

namespace {

using cd = std::complex<double>;
using emt::detail::Rule;
using three_phase::Vec3;

using three_phase::power_flow_current_a;

// Per-step code indexes three-element arrays with operator[] (fixed size 3,
// loop bounds 0..2), as the engine's own kernels do.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access,cppcoreguidelines-pro-bounds-constant-array-index)

using Mat2 = std::array<std::array<double, 2>, 2>;

/// An orthonormal basis of the zero-sequence-free plane of three phase
/// quantities, U = [u1 u2], U U^T = I - 1 1^T / 3.
constexpr std::array<Vec3, 2> kPlane = {
    Vec3{1.0 / std::numbers::sqrt2, -1.0 / std::numbers::sqrt2, 0.0},
    Vec3{1.0 / (std::numbers::sqrt2 * std::numbers::sqrt3),
         1.0 / (std::numbers::sqrt2 * std::numbers::sqrt3),
         -2.0 / (std::numbers::sqrt2 * std::numbers::sqrt3)}};

/// U^T Z U of the 3 x 3 block `z` (z[l][j]: the voltage at phase node l for
/// a unit current into phase node j).
Mat2 plane_block(const std::array<Vec3, 3>& z) {
  Mat2 w{};
  for (std::size_t a = 0; a < 2; ++a) {
    for (std::size_t b = 0; b < 2; ++b) {
      for (std::size_t l = 0; l < 3; ++l) {
        for (std::size_t j = 0; j < 3; ++j) {
          w[a][b] += kPlane[a][l] * z[l][j] * kPlane[b][j];
        }
      }
    }
  }
  return w;
}

/// The larger eigenvalue [ohm] of the symmetric part of the plane's
/// impedance W.
double step_scale_impedance_ohm(const Mat2& w) {
  const double mean = (w[0][0] + w[1][1]) / 2.0;
  const double half_gap = (w[0][0] - w[1][1]) / 2.0;
  const double off = (w[0][1] + w[1][0]) / 2.0;
  return mean + std::sqrt((half_gap * half_gap) + (off * off));
}

/// The largest singular value of `a`: the square root of the larger
/// eigenvalue of a^T a, (f + sqrt(f^2 - 4 det^2)) / 2 with f the sum of the
/// squared entries and det the determinant of a.
double spectral_norm(const Mat2& a) {
  const double f =
      (a[0][0] * a[0][0]) + (a[0][1] * a[0][1]) + (a[1][0] * a[1][0]) + (a[1][1] * a[1][1]);
  const double det = (a[0][0] * a[1][1]) - (a[0][1] * a[1][0]);
  return std::sqrt(0.5 * (f + std::sqrt(std::max(0.0, (f * f) - (4.0 * det * det)))));
}

/// The voltage step [pu] of
/// the central differences that measure J_F at the rest. The chain is
/// linear between its limiters and flags, so the step only has to stay off
/// them (REEC_B's Vdip is 0.85 to 0.9 pu on the committed records, whose
/// rests are near 1 pu) and above rounding: J_F of 1e-9 (three 20 ms lags)
/// moves the output by 1e-12, four decades above the output's rounding.
constexpr double kFeedthroughStepPu = 1e-3;

/// The blocks' method on a solve of `rule`.
control::wecc::Method method_of(Rule rule) {
  return rule == Rule::BackwardEulerHalf ? control::wecc::Method::BackwardEuler
                                         : control::wecc::Method::Trapezoidal;
}

bool share_a_node(const WeccIbr& a, const WeccIbr& b) {
  return std::ranges::any_of(a.nodes,
                             [&](int x) { return std::ranges::find(b.nodes, x) != b.nodes.end(); });
}

/// Each inverter's
/// lead, the first inverter on its terminal (itself when it is alone).
/// NetlistError for two inverters that share some but not all phase nodes
/// (or the same nodes in another order), or one terminal with different PLL
/// gains (the node's certificate sums one PLL path).
std::vector<std::size_t> terminal_leads(const std::vector<WeccIbr>& ibrs) {
  std::vector<std::size_t> lead(ibrs.size());
  for (std::size_t b = 0; b < ibrs.size(); ++b) {
    lead[b] = b;
    for (std::size_t a = 0; a < b; ++a) {
      if (!share_a_node(ibrs[a], ibrs[b])) {
        continue;
      }
      const std::string both = ibrs[a].name + " and " + ibrs[b].name;
      if (ibrs[a].nodes != ibrs[b].nodes) {
        throw NetlistError(
            both +
            " share phase nodes but not one terminal (some but not all of the nodes, "
            "or the same nodes in another phase order)");
      }
      const control::PllParams& pa = ibrs[a].p.pll;
      const control::PllParams& pb = ibrs[b].p.pll;
      if (pa.kp != pb.kp || pa.ki != pb.ki) {
        throw NetlistError(both +
                           " share a terminal with different PLL gains: the node's certificate "
                           "sums one PLL path");
      }
      lead[b] = lead[a];
      break;
    }
  }
  return lead;
}

}  // namespace

WeccIbrStore::WeccIbrStore(std::vector<WeccIbr> ibrs)
    : ibrs_(std::move(ibrs)), lead_(terminal_leads(ibrs_)) {
  units_.assign(ibrs_.size(), {});
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    units_[lead_[m]].push_back(m);
  }
  c_.reserve(ibrs_.size());
  chain_.reserve(ibrs_.size());
  pll_.reserve(ibrs_.size());
  for (const WeccIbr& g : ibrs_) {
    c_.push_back(constants_of(g));
    chain_.emplace_back(g.p, g.name);
    pll_.push_back(control::named_pll(g.p.pll, g.p.f_hz, g.name));
  }
  s_.assign(ibrs_.size(), State{});
  damper_g_s_.assign(ibrs_.size(), 0.0);
  window_g_s_.assign(ibrs_.size(), 0.0);
  on_cover_.assign(ibrs_.size(), 0);
  sampled_g_s_.assign(ibrs_.size(), 0.0);
  sampled_cover_.assign(ibrs_.size(), 0);
  pending_g_s_.assign(ibrs_.size(), std::numeric_limits<double>::quiet_NaN());
  pending_cover_.assign(ibrs_.size(), 0);
  remeasured_here_.assign(ibrs_.size(), 0);
  c_ohm_.assign(ibrs_.size(), 0.0);
  cover_.assign(ibrs_.size(), PassiveCover{});
  cover_drawn_a_.assign(ibrs_.size(), Vec3{});
  cover_comp_pu_.assign(ibrs_.size(), cd{});
  cover_comp_now_pu_.assign(ibrs_.size(), cd{});
  comp_live_.assign(ibrs_.size(), 1);
  held_from_rest_.assign(ibrs_.size(), 0);
  trip_w_.assign(ibrs_.size(), {});
  trip_m_.assign(ibrs_.size(), {});
  trip_ready_.assign(ibrs_.size(), 0);
  scheduled_trip_.assign(ibrs_.size(), TripSteps::kNoTrip);
  i_pf_a_.assign(ibrs_.size(), cd{});
  feedthrough_.assign(ibrs_.size(), 0.0);
  trips_.clear(ibrs_.size());
  taps_.clear(ibrs_.size());
  alt_.clear(ibrs_.size());
}

WeccIbrStore::Constants WeccIbrStore::constants_of(const WeccIbr& g) {
  const double vpk_v = std::sqrt(2.0 / 3.0) * g.p.vbase_kv * kVPerKv;
  const double s_b_va = g.p.mbase_mva * kVaPerMva;
  const double ipk_a = 2.0 * s_b_va / (3.0 * vpk_v);
  return {.vpk_v = vpk_v,
          .ipk_a = ipk_a,
          .s_b_va = s_b_va,
          .s_sys_va = g.sys_base_mva * kVaPerMva,
          .wb_rad_s = 2.0 * std::numbers::pi * g.p.f_hz};
}

void WeccIbrStore::collect_pattern(emt::detail::PatternBuilder& pb) {
  // The inverter is a current injection with no stamp (k = 0); only
  // a terminal on the passive cover stamps the cover's tap a_0.
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if (on_cover_[m] == 0) {
      continue;
    }
    pb.add_block(ibrs_[m].nodes);
  }
}

void WeccIbrStore::set_step(double h_s) {
  h_s_ = h_s;
  if (!initialised_) {
    return;
  }
  // Inside a refine window the cover's
  // explicit taps run on the window's samples, so its rated draw is the one
  // at w_b h / r; the held compensation takes that admittance.
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if (on_cover_[m] != 0) {
      cover_comp_now_pu_[m] = h_s == h_run_s_ ? cover_comp_pu_[m] : cover_comp_at(m, h_s);
      s_[m].cover_comp_u = util::multiply(cover_comp_now_pu_[m], s_[m].cover_fv);
    }
  }
}

void WeccIbrStore::step_changed(double from_h_s) {
  for (State& st : s_) {
    st.lead_from_s = from_h_s;
    st.solves_since_pair = 0;
  }
}

void WeccIbrStore::stamp(emt::detail::Circuit& c) {
  h_s_ = c.h;
  cover_stamp_values(c);
}

void WeccIbrStore::connect_dc_paths(emt::detail::NodeUnionFind& /*uf*/) const {
  // No path: a current injection joins no nodes, so each phase node needs
  // its own path through the network.
}

void WeccIbrStore::connect_nyquist_paths(emt::detail::NodeUnionFind& uf) const {
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if (m < loop_g_s_.size() && in_loop(m) && loop_g_s_[m] > 0.0) {
      uf.unite(ibrs_[m].nodes[0], ibrs_[m].nodes[1]);
      uf.unite(ibrs_[m].nodes[1], ibrs_[m].nodes[2]);
    }
  }
}

void WeccIbrStore::phasor_stamp(emt::detail::PhasorSystem& sys) {
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    const WeccIbr& g = ibrs_[m];
    const Constants& k = c_[m];
    three_phase::check_rated_frequency(g.name, "inverter", g.p.f_hz, sys.frequency_hz);
    three_phase::require_pf_voltage(g.name, g.v_init_pu.has_value(), "add_wecc_ibr");
    // I1, the power-flow current at the power-flow voltage.
    i_pf_a_[m] = power_flow_current_a(g.s_init_pu_sys * k.s_sys_va, *g.v_init_pu * k.vpk_v);
    // The damper's admittance on the
    // zero-sequence-free plane, so the steady state is the discrete system's.
    // On the cover the injection carries the damper's rated draw, so
    // the terminal is a pure injection of I1 and nothing is stamped.
    const cd y_d = rated_damper_admittance_s(m, sys.tan_half);
    for (std::size_t j = 0; j < 3; ++j) {
      for (std::size_t l = 0; l < 3 && on_cover_[m] == 0; ++l) {
        sys.add(g.nodes[j], g.nodes[l], y_d * three_phase::plane_factor(j, l));
      }
      sys.inject(g.nodes[j], i_pf_a_[m] * three_phase::phase_rotation(j));
    }
  }
  stamped_ = true;
}

cd WeccIbrStore::network_current(std::size_t m, cd v1_v, bool from_steady_state) const {
  // from_steady_state is the current set_steady_state() injected.
  return three_phase::inverter_network_current_a(ibrs_[m].name, v1_v, from_steady_state, i_pf_a_[m],
                                                 ibrs_[m].s_init_pu_sys * c_[m].s_sys_va);
}

cd WeccIbrStore::rated_damper_admittance_s(std::size_t m, double tan_half) const {
  const cd y_e = NyquistDamper::admittance_per_siemens(tan_half);
  // A terminal on the cover adds Y_p.
  return on_cover_[m] != 0 ? damper_g_s_[m] * (y_e + cover_admittance(tan_half))
                           : damper_g_s_[m] * y_e;
}

cd WeccIbrStore::cover_comp(std::size_t m, double tan_half) const {
  return comp_scale_ * rated_damper_admittance_s(m, tan_half) * (c_[m].vpk_v / c_[m].ipk_a);
}

cd WeccIbrStore::cover_comp_at(std::size_t m, double h_s) const {
  return cover_comp(m, util::tangent(0.5 * c_[m].wb_rad_s * h_s));
}

cd WeccIbrStore::with_cover_comp(std::size_t m, cd cmd) const {
  return on_cover_[m] != 0 ? cmd + s_[m].cover_comp_u : cmd;
}

void WeccIbrStore::initialise(const emt::detail::Circuit& c, const emt::detail::NodePhasors& p) {
  damper_unit_s_ = c.h / static_cast<double>(kDamperStepUnits);
  h_run_s_ = c.h;
  const bool from_steady_state = stamped_;
  stamped_ = false;
  initialised_ = false;
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    const WeccIbr& g = ibrs_[m];
    three_phase::require_initial_state(g.name, p.v.empty());
    three_phase::check_rated_frequency(g.name, "inverter", g.p.f_hz, p.frequency_hz);
    const std::array<cd, 3> v = three_phase::gather_phasors(p.v, g.nodes);
    const cd v1_v = three_phase::positive_sequence(v);
    // On the cover the injection adds
    // the damper's rated draw at the measured voltage beside the command, so
    // the chain starts from, and regulates, the delivered current.
    cover_comp_pu_[m] = on_cover_[m] != 0 ? cover_comp(m, p.tan_half) : cd{};
    cover_comp_now_pu_[m] = cover_comp_pu_[m];
    initialise_one(m, network_current(m, v1_v, from_steady_state), v, p.tan_half);
  }
  initialised_ = true;
}

void WeccIbrStore::initialise_one(std::size_t m, cd i_net_a, const std::array<cd, 3>& v_v,
                                  double tan_half) {
  Vec3 v0_v{};
  for (std::size_t j = 0; j < 3; ++j) {
    v0_v[j] = v_v[j].real();
  }
  const cd v1_v = three_phase::positive_sequence(v_v);
  const Constants& k = c_[m];
  State& st = s_[m];
  st = State{};
  const double v1_mag_v = util::magnitude(v1_v);
  const double vt0_pu = v1_mag_v / k.vpk_v;  // rest voltage in pu of the peak base
  // i_dq0 = I_net e^{-j delta0} / i_pk with e^{-j delta0} = conj(V1)/|V1|.
  const cd i_dq0 = i_net_a * std::conj(v1_v) / (v1_mag_v * k.ipk_a);
  const control::RegcA::Output out0{.ip = i_dq0.real(), .iq = -i_dq0.imag()};
  // The PLL starts on the rest angle.
  st.pll = pll_[m].initialise(util::full_angle(v1_v.imag(), v1_v.real()));
  st.dw_prev_pu = st.pll.dw_pu;
  st.chain = chain_[m].initialise(vt0_pu, out0);  // the chain at rest
  st.pll_kp = pll_[m].params().kp;
  st.damper.rest(v_v, tan_half);
  if (on_cover_[m] != 0) {
    cover_[m].rest(v_v, tan_half);
  }
  // The rest's measured voltage is vt0 on the d axis at f = 1.
  st.cover_fv = vt0_pu;
  st.cover_comp_u = util::multiply(cover_comp_now_pu_[m], st.cover_fv);
  // The rest's samples, then the injection of the row-0 solve.
  st.injection.rest(with_cover_comp(m, {st.chain.out.ip, -st.chain.out.iq}),
                    set_angle(m, 0.0, 0.0));
  set_damper_currents(m, Rule::Initial);
  set_injection(m, 0.0, 0.0, Rule::Initial);
  const Measured rest{.vd_pu = vt0_pu,
                      .vq_pu = 0.0,
                      .vt_pu = vt0_pu,
                      .p_cmd_pu = vt0_pu * out0.ip,
                      .q_cmd_pu = vt0_pu * out0.iq,
                      .ip_pu = out0.ip,
                      .iq_pu = out0.iq};
  set_probes(m, v0_v, rest);
  // The rest's inputs, which a right-limit refresh at step 0 steps on
  // and the first pre-step holds.
  st.chain_in = chain_inputs(rest, control::Pll::frequency(st.pll));
  st.chain_in_prev = st.chain_in;
  feedthrough_[m] = feedthrough_at_rest(m, rest);
}

double WeccIbrStore::feedthrough_at_rest(std::size_t m, const Measured& rest) const {
  if (!(h_s_ > 0.0)) {
    throw Error(ibrs_[m].name +
                ": the inverter's feedthrough needs the run's step, set by stamp()");
  }
  const State& st = s_[m];
  const control::RegcA::Output& i0 = st.chain.out;
  const control::wecc::Method trap = control::wecc::Method::Trapezoidal;
  Mat2 j{};
  for (std::size_t axis = 0; axis < 2; ++axis) {
    std::array<control::RegcA::Output, 2> out{};
    for (std::size_t side = 0; side < 2; ++side) {
      const double dv_pu = side == 0 ? kFeedthroughStepPu : -kFeedthroughStepPu;
      const double vd_pu = rest.vd_pu + (axis == 0 ? dv_pu : 0.0);
      const double vq_pu = rest.vq_pu + (axis == 1 ? dv_pu : 0.0);
      const double freq_pu = control::Pll::frequency(pll_[m].step(st.pll, vq_pu, h_s_, trap));
      const WeccChain::Inputs in = chain_inputs(measured_from(vd_pu, vq_pu, i0.ip, i0.iq), freq_pu);
      out[side] = chain_[m].step(st.chain, in, {.t_s = 0.0, .h_s = h_s_}, h_s_, trap).out;
    }
    j[0][axis] = (out[0].ip - out[1].ip) / (2.0 * kFeedthroughStepPu);
    j[1][axis] = (out[0].iq - out[1].iq) / (2.0 * kFeedthroughStepPu);
  }
  return spectral_norm(j);
}

void WeccIbrStore::require_frame_range(double t_end_s) const {
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    util::require_angle_range(ibrs_[m].name, "PLL frame angle", c_[m].wb_rad_s, t_end_s,
                              three_phase::kPllOffsetBoundRad);
  }
}

cd WeccIbrStore::set_angle(std::size_t m, double t_s, double dt_s) {
  State& st = s_[m];
  st.frame_rad = alt_.pll_now(m, pll_[m], ibrs_[m].name).predicted_delta(st.pll, dt_s);
  const double theta_rad = (c_[m].wb_rad_s * t_s) + st.frame_rad;
  util::check_angle(ibrs_[m].name, "PLL frame angle w_b t + delta", theta_rad, c_[m].wb_rad_s, t_s);
  const util::SinCos sc = util::sincos(theta_rad);
  st.cos_t = sc.cos;
  st.sin_t = sc.sin;
  return {st.cos_t, st.sin_t};
}

void WeccIbrStore::set_injection(std::size_t m, double t_s, double dt_s, Rule rule) {
  const bool half_step = rule == Rule::BackwardEulerHalf;
  const Constants& k = c_[m];
  State& st = s_[m];
  cd turn = set_angle(m, t_s, dt_s);
  if (!half_step && rule != Rule::Initial) {
    // The mean centres the frame
    // half a step back, so the sample's frame leads the measurement's by
    // kFrameLead of a step at the mean of the last two PLL frequencies (the
    // mean keeps the lead's gain at z = -1 at zero; a half step has no
    // mean).
    const double dw_mean_pu = 0.5 * (st.pll.dw_pu + st.dw_prev_pu);
    const double lead_rad =
        taper_.lead_rad(st.solves_since_pair + 1, st.lead_from_s, dt_s, k.wb_rad_s, dw_mean_pu);
    const util::SinCos lead = util::sincos(lead_rad);
    turn = util::multiply(turn, cd{lead.cos, lead.sin});
  }
  // The command at this solve's time;
  // the row-0 solve injects the rest's.
  const control::RegcA::Output out =
      rule == Rule::Initial ? st.chain.out : pre_step(m, t_s, dt_s, rule);
  st.out_injected = out;
  // i_dq = Ip - j Iq; the sample the network receives,
  // with the cover's compensation beside the command.
  const cd u = st.injection.sample(with_cover_comp(m, {out.ip, -out.iq}), turn, k.wb_rad_s * dt_s,
                                   half_step);
  const three_phase::PhaseAngles ph = three_phase::phase_angles(u.real(), u.imag());
  const Vec3& d = st.damper_a;
  for (std::size_t j = 0; j < 3; ++j) {
    st.i_inj_a[j] = (k.ipk_a * ph.cos[j]) + d[j];  // Re{u e^{-j 2 pi j / 3}}
  }
  if (on_cover_[m] != 0) {
    for (std::size_t j = 0; j < 3; ++j) {
      st.i_inj_a[j] -= cover_drawn_a_[m][j];
    }
  }
}

void WeccIbrStore::set_damper_currents(std::size_t m, Rule rule) {
  State& st = s_[m];
  // No damper on a half step; the row-0
  // solve injects the rest's own value.
  st.damper_a = st.damper.current_for_solve(gain_in_force_s(m), rule == Rule::BackwardEulerHalf,
                                            rule == Rule::Initial);
  if (on_cover_[m] != 0) {
    // The cover's explicit taps draw their
    // current at every solve, half steps included.
    cover_drawn_a_[m] = cover_[m].explicit_current_a(damper_g_s_[m], rule == Rule::Initial);
  }
}

template <class Work>
void WeccIbrStore::damper_work(Work&& work) {
  if (!time_damper_) {
    std::forward<Work>(work)();
    return;
  }
  const double t0_s = util::monotonic_seconds();
  std::forward<Work>(work)();
  damper_step_wall_s_ += util::monotonic_seconds() - t0_s;
}

void WeccIbrStore::time_damper() {
  time_damper_ = true;
  damper_step_wall_s_ = 0.0;
}

double WeccIbrStore::damper_step_wall_s() const {
  return damper_step_wall_s_;
}

control::RegcA::Output WeccIbrStore::pre_step(std::size_t m, double t_s, double dt_s,
                                              Rule rule) const {
  const State& st = s_[m];
  const WeccChain::Inputs in = pre_step_inputs(st.chain_in_prev, st.chain_in, st.dt_in_s, dt_s,
                                               rule == Rule::BackwardEulerHalf);
  return chain_step(m, st.chain, in, t_s, dt_s, method_of(rule)).out;
}

WeccChain::State WeccIbrStore::chain_step(std::size_t m, const WeccChain::State& from,
                                          const WeccChain::Inputs& in, double t_s, double dt_s,
                                          control::wecc::Method method) const {
  return alt_.now(m, chain_[m], ibrs_[m].name)
      .step(from, in, {.t_s = t_s, .h_s = h_s_}, dt_s, method, taps_.of(m));
}

void WeccIbrStore::inject(std::span<double> rhs, double t, Rule rule) {
  damper_work([&] {
    for (std::size_t m = 0; m < ibrs_.size(); ++m) {
      if (!s_[m].tripped) {
        set_damper_currents(m, rule);
      }
    }
  });
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if (s_[m].tripped) {
      continue;  // injects nothing
    }
    // The row-0 solve repeats the rest with dt = 0.
    set_injection(m, t, rule == Rule::Initial ? 0.0 : t - s_[m].t_last_s, rule);
    inject_current(m, rhs);
  }
}

void WeccIbrStore::inject_current(std::size_t m, std::span<double> rhs) const {
  for (std::size_t j = 0; j < 3; ++j) {
    emt::detail::inject(rhs, ibrs_[m].nodes[j], s_[m].i_inj_a[j]);
  }
}

WeccIbrStore::Measured WeccIbrStore::measured_at(std::size_t m, const Vec3& v_v, double ip_pu,
                                                 double iq_pu) const {
  const State& st = s_[m];
  const three_phase::PhaseAngles ang = three_phase::phase_angles(st.cos_t, st.sin_t);
  const double scale = 2.0 / 3.0 / c_[m].vpk_v;
  double vd_pu = 0.0;
  double vq_pu = 0.0;
  for (std::size_t j = 0; j < 3; ++j) {
    vd_pu += ang.cos[j] * v_v[j];
    vq_pu -= ang.sin[j] * v_v[j];
  }
  vd_pu *= scale;  // the d and q projections of the phase voltages
  vq_pu *= scale;
  return measured_from(vd_pu, vq_pu, ip_pu, iq_pu);
}

WeccIbrStore::Measured WeccIbrStore::measure(std::size_t m, const Vec3& v_v) const {
  const State& st = s_[m];
  // P and Q of the command the
  // network received at this solve, the injected space vector in the
  // solve's frame (Ip - j Iq = u e^{-j theta}), not the chain's output of
  // the previous solve.
  const std::complex<double> u = st.injection.pending();
  double ip = (u.real() * st.cos_t) + (u.imag() * st.sin_t);
  double iq = (u.real() * st.sin_t) - (u.imag() * st.cos_t);
  if (on_cover_[m] != 0) {
    // The chain measures its own command, the injection less the
    // compensation, which is the delivered current at the rated frequency.
    ip -= st.cover_comp_u.real();
    iq += st.cover_comp_u.imag();
  }
  return measured_at(m, v_v, ip, iq);
}

WeccIbrStore::Measured WeccIbrStore::measured_from(double vd_pu, double vq_pu, double ip_pu,
                                                   double iq_pu) {
  return {.vd_pu = vd_pu,
          .vq_pu = vq_pu,
          .vt_pu = std::sqrt((vd_pu * vd_pu) + (vq_pu * vq_pu)),
          .p_cmd_pu = (vd_pu * ip_pu) - (vq_pu * iq_pu),  // the command's power
          .q_cmd_pu = (vd_pu * iq_pu) + (vq_pu * ip_pu),
          .ip_pu = ip_pu,
          .iq_pu = iq_pu};
}

void WeccIbrStore::step_controls(std::size_t m, const Measured& meas, double t_s, double dt_s,
                                 control::wecc::Method method) {
  State& st = s_[m];
  // The step: PLL, then the chain; a parameter change's PLL in its window.
  st.dw_prev_pu = st.pll.dw_pu;
  step_pll(m, meas.vq_pu, dt_s, method);
  st.chain_in = chain_inputs(meas, control::Pll::frequency(st.pll));
  step_chain(m, t_s, dt_s, method);
}

WeccChain::Inputs WeccIbrStore::chain_inputs(const Measured& meas, double freq_pu) {
  return {.vt_pu = meas.vt_pu,
          .v_pu = {meas.vd_pu, meas.vq_pu},
          .p_pu = meas.p_cmd_pu,
          .q_pu = meas.q_cmd_pu,
          .freq_pu = freq_pu,
          .i_pu = {meas.ip_pu, -meas.iq_pu}};  // Ip - j Iq
}

void WeccIbrStore::step_pll(std::size_t m, double vq_pu, double dt_s,
                            control::wecc::Method method) {
  State& st = s_[m];
  const control::Pll pll = alt_.pll_now(m, pll_[m], ibrs_[m].name);
  st.pll = pll.step(st.pll, vq_pu, dt_s, method);
  st.pll_kp = pll.params().kp;
}

void WeccIbrStore::step_chain(std::size_t m, double t_s, double dt_s,
                              control::wecc::Method method) {
  State& st = s_[m];
  st.chain = chain_step(m, st.chain, st.chain_in, t_s, dt_s, method);
}

bool WeccIbrStore::breakpoint_reaches_network(const cyber::Params& p) const {
  const std::optional<std::size_t> m = index_of(p.device);
  return m && cyber::reaches_network(p, ibrs_[*m].p);
}

void WeccIbrStore::refresh_right_limit() {
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    State& st = s_[m];
    if (st.tripped || (!taps_.tapped(m) && !alt_.any(m))) {
      continue;
    }
    step_pll(m, st.pll.pi.e_prev, 0.0, control::wecc::Method::Trapezoidal);
    st.chain_in.freq_pu = control::Pll::frequency(st.pll);
    step_chain(m, st.t_last_s, 0.0, control::wecc::Method::Trapezoidal);  // at the event's time
  }
}

void WeccIbrStore::set_power_probes(std::size_t m, const Vec3& v_v) {
  const Constants& k = c_[m];
  State& st = s_[m];
  // The delivered current: the injection less, on the cover, the current
  // its stamped tap a_0 G_d draws from the terminal through the matrix.
  // The explicit taps are in
  // i_inj; without the stamped tap the meter would read about +a_0 G_d v,
  // since the taps sum to zero.
  Vec3 i_del_a = st.i_inj_a;
  if (on_cover_[m] != 0) {
    const Vec3 tap_a = three_phase::plane_scaled(v_v, kCoverTapsA.front() * damper_g_s_[m]);
    for (std::size_t j = 0; j < 3; ++j) {
      i_del_a[j] -= tap_a[j];
    }
  }
  const three_phase::InstantPower del = three_phase::instantaneous_pq(v_v, i_del_a, k.s_sys_va);
  st.pe_pu = del.p;
  st.qe_pu = del.q;
}

void WeccIbrStore::set_terminal_probes(std::size_t m, const Vec3& v_v, const Measured& meas) {
  const Constants& k = c_[m];
  State& st = s_[m];
  set_power_probes(m, v_v);
  st.pe_cmd_pu = meas.p_cmd_pu * k.s_b_va / k.s_sys_va;
  st.qe_cmd_pu = meas.q_cmd_pu * k.s_b_va / k.s_sys_va;
  st.vang_rad =
      util::unwrapped(st.vang_rad, st.frame_rad + util::full_angle(meas.vq_pu, meas.vd_pu));
}

void WeccIbrStore::set_probes(std::size_t m, const Vec3& v_v, const Measured& meas) {
  State& st = s_[m];
  set_terminal_probes(m, v_v, meas);
  // The chain's and the PLL's measured inputs (vterm, vd, vq: the lags and
  // the PLL integrate them).
  st.vt_pu = meas.vt_pu;
  st.vd_pu = meas.vd_pu;
  st.vq_pu = meas.vq_pu;
  st.freq_pu = control::Pll::frequency(st.pll);
  st.pll_x_pu = st.pll.pi.x;
  const WeccChain::State& ch = st.chain;
  st.ip_pu = ch.out.ip;
  st.iq_pu = ch.out.iq;
  st.ipcmd_pu = ch.reec.cmd.ipcmd_pu;
  st.iqcmd_pu = ch.reec.cmd.iqcmd_pu;
  st.ip_lag_pu = ch.regc.ip.y;
  st.iq_lag_pu = ch.regc.iq.y;
  st.vterm_filt_pu = ch.regc.v.y;
  st.vterm_meas_pu = ch.vmeas.y;
  st.limits = limit_flags(ch);
}

void WeccIbrStore::inject_restage(std::span<double> rhs, double /*t*/) {
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if (!s_[m].tripped) {
      inject_current(m, rhs);
    }
  }
}

void WeccIbrStore::update_restage(std::span<const double> x, double t) {
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    const State& st = s_[m];
    if (!st.tripped) {
      // The command the pair's second solve injected and measured, at the
      // re-solve's terminal voltage in that solve's frame.
      const Vec3 v_v = three_phase::gather_terminal_v(x, ibrs_[m].nodes, ibrs_[m].name, t);
      set_terminal_probes(m, v_v, measured_at(m, v_v, st.ip_meas_pu, st.iq_meas_pu));
    }
  }
}

void WeccIbrStore::update(std::span<const double> x, double t, Rule rule) {
  const control::wecc::Method method = method_of(rule);
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    State& st = s_[m];
    if (st.tripped) {
      continue;  // frozen
    }
    const Vec3 v_v = three_phase::gather_terminal_v(x, ibrs_[m].nodes, ibrs_[m].name, t);
    st.v_solved_v = v_v;
    const Measured meas = measure(m, v_v);
    st.ip_meas_pu = meas.ip_pu;
    st.iq_meas_pu = meas.iq_pu;
    const double dt_s = t - st.t_last_s;
    st.chain_in_prev = st.chain_in;
    step_controls(m, meas, t, dt_s, method);
    st.dt_in_s = dt_s;
    set_probes(m, v_v, meas);
    st.injection.commit(rule == Rule::BackwardEulerHalf);
    if (rule == Rule::BackwardEulerHalf) {
      st.solves_since_pair = 0;
      st.lead_from_s = 0.0;      // the taper restarts from no lead
    } else if (st.solves_since_pair < kFrameLeadTaper) {
      ++st.solves_since_pair;
    } else {
      st.lead_from_s = 0.0;  // the taper is through
    }
    st.t_last_s = t;
  }
  damper_work([&] {
    for (std::size_t m = 0; m < ibrs_.size(); ++m) {
      if (!s_[m].tripped) {
        damper_after_solve(m, t, rule);
      }
    }
  });
}

void WeccIbrStore::damper_after_solve(std::size_t m, double t, Rule rule) {
  State& st = s_[m];
  if (on_cover_[m] != 0) {
    cover_after_solve(m, st.v_solved_v, rule);
    // The next solve compensates the draw at this solve's voltage
    // and the PLL's frequency (the draw is j w C_eq to O((w h)^2)), at
    // the run's step and while the certificate holds it;
    // else it stays held. st.vd_pu
    // and st.vq_pu are this solve's measurement (set_probes).
    if (comp_live_[m] != 0 && h_s_ == h_run_s_) {
      st.cover_fv = control::Pll::frequency(st.pll) * cd{st.vd_pu, st.vq_pu};
    }
    st.cover_comp_u = util::multiply(cover_comp_now_pu_[m], st.cover_fv);
  }
  if (rule == Rule::BackwardEulerHalf) {
    st.damper.restart();
  } else {
    // The solve's instant in whole units; exact for the binary
    // fractions of h a window's solves fall on.
    st.damper.push(st.v_solved_v, std::llround(t / damper_unit_s_));
  }
}

void WeccIbrStore::after_event(std::size_t /*k*/,
                               const std::function<void(std::span<double>)>& solve) {
  // A holds g U U^T, g = a_0 G_d; the
  // network without it is (A - g U U^T)^-1 = A^-1 + W M U^T A^-1 with
  // W = A^-1 U and M = (I/g - U^T W)^-1 (Woodbury), set again on each
  // event step's matrix.
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if (on_cover_[m] == 0 || !s_[m].tripped) {
      continue;
    }
    // Two removals of taps at
    // one node do not compose.
    for (const std::size_t k : units_[lead_[m]]) {
      if (k != m && s_[k].tripped) {
        throw SolverError(std::format(
            "{} and {} on one terminal are both tripped on the passive cover: the passive-cover "
            "correction removes one tap",
            ibrs_[k].name, ibrs_[m].name));
      }
    }
    const auto& nd = ibrs_[m].nodes;
    const std::size_t n = solve_buffer_.size();
    std::array<double, 4> g{};  // U^T W, row-major
    for (std::size_t c = 0; c < 2; ++c) {
      std::ranges::fill(solve_buffer_, 0.0);
      for (std::size_t j = 0; j < 3; ++j) {
        solve_buffer_[static_cast<std::size_t>(nd[j])] = kPlane[c][j];
      }
      solve(solve_buffer_);
      std::ranges::copy(solve_buffer_, trip_w_[m].begin() + static_cast<long>(c * n));
      for (std::size_t a = 0; a < 2; ++a) {
        for (std::size_t j = 0; j < 3; ++j) {
          g[(a * 2) + c] += kPlane[a][j] * solve_buffer_[static_cast<std::size_t>(nd[j])];
        }
      }
    }
    const double inv_g = 1.0 / (kCoverTapsA.front() * damper_g_s_[m]);
    const double c00 = inv_g - g[0];
    const double c01 = -g[1];
    const double c10 = -g[2];
    const double c11 = inv_g - g[3];
    const double det = (c00 * c11) - (c01 * c10);
    trip_m_[m] = {c11 / det, -c01 / det, -c10 / det, c00 / det};
    trip_ready_[m] = 1;
  }
}

void WeccIbrStore::correct_solution(std::span<double> x) const {
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if (trip_ready_[m] == 0) {
      continue;
    }
    const auto& nd = ibrs_[m].nodes;
    std::array<double, 2> y{};
    for (std::size_t a = 0; a < 2; ++a) {
      for (std::size_t j = 0; j < 3; ++j) {
        y[a] += kPlane[a][j] * x[static_cast<std::size_t>(nd[j])];
      }
    }
    const std::array<double, 4>& mm = trip_m_[m];
    const double z0 = (mm[0] * y[0]) + (mm[1] * y[1]);
    const double z1 = (mm[2] * y[0]) + (mm[3] * y[1]);
    const std::size_t n = x.size();
    const std::vector<double>& w = trip_w_[m];
    for (std::size_t i = 0; i < n; ++i) {
      x[i] += (w[i] * z0) + (w[n + i] * z1);
    }
  }
}

std::vector<std::size_t> WeccIbrStore::event_steps(double h, std::size_t n_steps) {
  std::vector<std::size_t> steps =
      trips_.snap(ibrs_.size(), [&](std::size_t m) { return ibrs_[m].trip_time; }, h, n_steps);
  scheduled_trip_.assign(ibrs_.size(), TripSteps::kNoTrip);
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    scheduled_trip_[m] = *trips_.step(m);
  }
  return steps;
}

void WeccIbrStore::on_event(std::size_t step) {
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    State& st = s_[m];
    if (trips_.due(m, step) && !st.tripped) {
      // Trip: no injection from here on, frozen states.
      st.tripped = true;
      st.i_inj_a = {};
      st.pe_pu = 0.0;
      st.qe_pu = 0.0;
      st.pe_cmd_pu = 0.0;
      st.qe_cmd_pu = 0.0;
    }
  }
}

void WeccIbrStore::trip_at(std::size_t m, std::size_t k) {
  trips_.set(m, k, ibrs_.at(m).name);
}

bool WeccIbrStore::probe(std::string_view kind, std::string_view name,
                         emt::detail::ProbeTarget& target) {
  const std::optional<std::size_t> m = index_of(name);
  if (!m) {
    return false;
  }
  const State& st = s_[*m];
  return bind_probe(
      kWeccIbrProbeKinds,
      {&st.pe_pu,         &st.qe_pu,         &st.pe_cmd_pu,   &st.qe_cmd_pu,   &st.vt_pu,
       &st.ip_pu,         &st.iq_pu,         &st.ipcmd_pu,    &st.iqcmd_pu,    &st.freq_pu,
       &st.chain.pref_pu, &st.chain.qext_pu, &st.ip_lag_pu,   &st.iq_lag_pu,   &st.vterm_filt_pu,
       &st.vterm_meas_pu, &st.vd_pu,         &st.vq_pu,       &st.pll_x_pu,    &st.pll_kp,
       &st.vang_rad,      &st.limits.ilim,   &st.limits.reec, &st.limits.regc, &st.limits.repc,
       &st.pll.delta_rad, &st.limits.dip,    &st.limits.blk,  &st.limits.hold},
      kind, target);
}

double WeccIbrStore::c_ohm_from(const std::function<void(std::span<double>)>& solve,
                                std::span<double> b, std::size_t m) const {
  // The terminal's c from the present factorisation, through `b` (no
  // allocation), on
  // the network without a tripped cover's stamp,
  // as every solve of the run sees it.
  const auto& nd = ibrs_[m].nodes;
  std::array<Vec3, 3> z{};  // z[l][j]: phase node l's voltage per unit current into j
  for (std::size_t j = 0; j < 3; ++j) {
    std::ranges::fill(b, 0.0);
    b[static_cast<std::size_t>(nd[j])] = 1.0;
    solve(b);
    correct_solution(b);
    for (std::size_t l = 0; l < 3; ++l) {
      z[l][j] = b[static_cast<std::size_t>(nd[l])];
    }
  }
  return step_scale_impedance_ohm(plane_block(z));
}

std::vector<InterfaceReport> WeccIbrStore::measure_interfaces(
    const std::function<void(std::span<double>)>& solve, std::size_t n) {
  std::vector<InterfaceReport> out;
  solve_buffer_.assign(n, 0.0);
  trip_ready_.assign(ibrs_.size(), 0);  // a new factorisation: no correction yet
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    const double c_ohm = c_ohm_from(solve, solve_buffer_, m);
    if (!std::isfinite(c_ohm)) {
      throw SolverError(
          std::format("{}: the terminal's step-scale impedance is not finite", ibrs_[m].name));
    }
    if (on_cover_[m] == 0) {
      damper_g_s_[m] = gain_for(c_ohm) / units_on_terminal(m);  // one gain per unit
      c_ohm_[m] = c_ohm;
    }
    // A terminal on the cover keeps the gain and the c of the pass that
    // moved it there (its stamped tap is in this c).
    out.push_back({.device = ibrs_[m].name,
                   .c_pu = c_pu(m),
                   .damper = !(damper_g_s_[m] > 0.0) ? "none"
                             : on_cover_[m] != 0     ? "cover"
                                                     : "explicit"});
  }
  interfaces_measured_ = true;
  loop_g_s_ = damper_g_s_;
  window_g_s_.assign(ibrs_.size(), 0.0);
  in_window_ = false;
  trip_w_.assign(ibrs_.size(), {});
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if (on_cover_[m] != 0) {
      trip_w_[m].assign(2 * n, 0.0);
    }
  }
  trip_m_.assign(ibrs_.size(), {});
  trip_ready_.assign(ibrs_.size(), 0);
  return out;
}

double WeccIbrStore::c_pu(std::size_t m) const {
  return c_ohm_[m] * c_[m].ipk_a / c_[m].vpk_v;
}

void WeccIbrStore::check_lvacm_loop(std::size_t m, const control::WeccIbrParams& p) const {
  control::check_lvacm_loop(p, ibrs_[m].name, c_pu(m), h_s_);
}

void WeccIbrStore::check_shared_lvacm_loops() const {
  // The node's loop gain is
  // the sum of its inverters', each at c in pu of its own base.
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if (units_[m].size() < 2) {
      continue;
    }
    double kappa = 0.0;
    for (const std::size_t k : units_[m]) {
      kappa += control::lvacm_loop_gain(ibrs_[k].p, c_pu(k), h_s_);
    }
    if (!(kappa < control::kLvacmLoopGainMax)) {
      throw NetlistError(std::format(
          "{} and the other inverters on its terminal close the low-voltage active current loop "
          "through it with the summed gain kappa = {}, at or above {}",
          ibrs_[m].name, kappa, control::kLvacmLoopGainMax));
    }
  }
}

void WeccIbrStore::set_damper_gain_scale(double scale) {
  if (interfaces_measured_) {
    throw Error("set_damper_gain_scale: prepare() has set the damper's gain; call it before");
  }
  if (!util::is_nonnegative_finite(scale)) {
    throw Error(
        std::format("set_damper_gain_scale: the scale {} is not finite and non-negative", scale));
  }
  damper_scale_ = scale;
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access,cppcoreguidelines-pro-bounds-constant-array-index)

bool WeccIbrStore::has_probe_kind(std::string_view kind) const {
  return has_kind(kWeccIbrProbeKinds, kind);
}

std::optional<std::size_t> WeccIbrStore::index_of(std::string_view name) const {
  return index_by_name(ibrs_, name);
}

std::size_t WeccIbrStore::injector_target(const cyber::Params& p) const {
  const std::optional<std::size_t> m = index_of(p.device);
  if (!m || !initialised_) {
    throw Error("perturbation '" + p.name + "': WeccIbrStore::bind_injector needs inverter '" +
                p.device + "' initialised (prepare() binds injectors after initialise())");
  }
  return *m;
}

std::optional<std::size_t> WeccIbrStore::injector_bytes(const cyber::Params& p,
                                                        const cyber::Grid& g) const {
  const std::optional<std::size_t> m = index_of(p.device);
  if (!m) {
    return std::nullopt;
  }
  // Liveness may read the initial state, the sign of REGC_A's Iq.
  cyber::check_on_inverter(p, ibrs_[*m].p, {.iq0_pu = s_[*m].chain.out.iq}, g);
  return p.cls == cyber::Class::Parameter ? AlternateChains::bytes(ibrs_[*m].name) : 0;
}

cyber::Binding WeccIbrStore::bind_injector(const cyber::Params& p, bool install) {
  const std::size_t m = injector_target(p);
  if (p.cls == cyber::Class::Parameter) {
    cyber::Binding b = alt_.bind(m, ibrs_[m].p, ibrs_[m].name, p, install);
    if (install) {
      // After bind(), whose WeccChain has run the blocks' own checks on
      // the changed record (the gain needs Lvpnt0 < Lvpnt1).
      check_lvacm_loop(m, cyber::changed_params(ibrs_[m].p, p));
    }
    return b;
  }
  const auto i = static_cast<std::size_t>(cyber::chain_signal(p.signal.value()).value());
  return {.tap = install ? taps_.install(m, i) : nullptr, .x = &s_[m].chain.x.at(i)};
}

void WeccIbrStore::clear_injectors() {
  taps_.clear(ibrs_.size());
  alt_.clear(ibrs_.size());
}

void WeccIbrStore::check_reference_setter(std::size_t m, std::string_view what, double v_pu,
                                          std::string_view holder, bool plant_controller) const {
  require_inverter_index(m, ibrs_.size(), what);
  if (plant_controller) {
    chain_.at(m).require_plant_controller(what);
  } else {
    chain_.at(m).require_no_plant_controller();  // in set_plant_pref()'s place of the REPC_A check
  }
  devices::require_set_point(ibrs_.at(m).name, what, v_pu, holder, initialised_);
}

void WeccIbrStore::set_plant_pref(std::size_t m, double p_pu) {
  check_reference_setter(m, "set_plant_pref()", p_pu, "REPC_A", true);
  chain_.at(m).set_plant_pref(s_.at(m).chain, p_pu);
}

void WeccIbrStore::set_qref(std::size_t m, double q_pu) {
  check_reference_setter(m, "set_qref()", q_pu, "REPC_A", true);
  chain_.at(m).set_qref(s_.at(m).chain, q_pu);
}

void WeccIbrStore::set_pref_hold(std::size_t m, double p_pu) {
  check_reference_setter(m, "set_pref_hold()", p_pu, "the held Pref", false);
  chain_.at(m).set_pref_hold(s_.at(m).chain, p_pu);
}

std::unique_ptr<emt::detail::DeviceStore> make_wecc_ibr_store(const Netlist& net) {
  if (net.wecc_ibrs().empty()) {
    return nullptr;
  }
  return std::make_unique<WeccIbrStore>(net.wecc_ibrs());
}

}  // namespace dommel::devices
