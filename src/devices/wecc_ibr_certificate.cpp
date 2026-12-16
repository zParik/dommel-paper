// The WECC inverter store's damper certificate and passive cover:
// The store's loop stamps, the certificate at prepare() on the
// initial and the scheduled topologies, the re-measured gains at scheduled
// events, the certificate at a run-time topology, and the cover's stamp and
// state.

#include "dommel/errors.hpp"

#include "devices/wecc_ibr.hpp"
#include "emt/loop_network.hpp"
#include "util/elementary.hpp"
#include "util/finite_checks.hpp"
#include "util/magnitude.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <format>
#include <limits>
#include <numbers>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::devices {

using cd = std::complex<double>;
using emt::detail::Rule;
using three_phase::Vec3;

namespace {

/// Why a covered loop is not accepted.
std::string_view cover_failure_reason(const CertificateVerdict& v, bool comp_follows) {
  // On a balanced terminal another terminal's unbalance leaves
  // p unproven, and only U - U_0 = N(D) - N(D_0) is read.
  const bool elsewhere = !v.unbalanced && v.unbalanced_terminals > 0;
  if (v.unresolved || (v.poles_unresolved && !elsewhere)) {
    return "a count behind the cover's verdict is not proven";
  }
  if (elsewhere ? v.unstable > v.unstable_without
                : v.unstable_without == 0 || v.unstable > v.unstable_without) {
    return "the cover is passive, but the loop the PLL closes through it has unstable zeros that "
           "the network and the PLL without any damper do not have";
  }
  // What is left of CoverVerdict::kNotProven: U <= U_0 with the
  // compensation following, which only the test seam CompSeam::kKeep leaves.
  if (elsewhere && comp_follows) {
    return "another terminal's unbalance leaves the loop unproven and the cover's compensation, "
           "an active path, follows the terminal";
  }
  return comp_follows ? "the loop is unstable at rest and the cover's compensation, an active "
                        "path, follows the terminal"
                      : "the cover's loop is not proven stable";
}

/// The 3 x 3 stamp y (I - J / 3) on the plane at the phase nodes.
void add_plane(emt::detail::LoopStamp& s, const std::array<int, 3>& nd, cd y) {
  for (std::size_t j = 0; j < 3; ++j) {
    for (std::size_t l = 0; l < 3; ++l) {
      s.add(nd.at(j), nd.at(l), y * three_phase::plane_factor(j, l));
    }
  }
}

}  // namespace

cd WeccIbrStore::cover_admittance(double tan_half) {
  return PassiveCover::admittance_at_delay(three_phase::back_turn(tan_half));
}

void WeccIbrStore::collect_loop_pattern(emt::detail::PatternBuilder& pb) const {
  for (const WeccIbr& g : ibrs_) {
    pb.add_block(g.nodes);
  }
}

void WeccIbrStore::loop_stamp(emt::detail::LoopStamp& s) const {
  // Each untripped inverter's damper, and the cover where it runs.
  const cd w = s.w();
  const cd y_e = NyquistDamper::admittance_at_delay(w);
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if (!in_loop(m) || !(loop_g_s_[m] > 0.0)) {
      continue;
    }
    const cd y = on_cover_[m] != 0 ? y_e + PassiveCover::admittance_at_delay(w) : y_e;
    add_plane(s, ibrs_[m].nodes, loop_g_s_[m] * y);
  }
}

std::vector<std::array<int, 3>> WeccIbrStore::certified_terminals() const {
  // One loop terminal per
  // node, its lead's.
  std::vector<std::array<int, 3>> out;
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if (is_damped_lead(m)) {
      out.push_back(ibrs_[m].nodes);
    }
  }
  return out;
}

std::size_t WeccIbrStore::units_in_loop(std::size_t m) const {
  return static_cast<std::size_t>(
      std::ranges::count_if(units_[m], [&](std::size_t k) { return in_loop(k); }));
}

double WeccIbrStore::node_gain_s(std::size_t m, bool in_force) const {
  if (units_[m].size() == 1) {
    return in_force ? damper_g_s_[m] : loop_g_s_[m];  // a lone inverter, bit for bit
  }
  double g = 0.0;
  for (const std::size_t k : units_[m]) {
    if (in_loop(k)) {
      g += in_force ? damper_g_s_[k] : loop_g_s_[k];
    }
  }
  return g;
}

void WeccIbrStore::split_node_gain(std::size_t m, double g_s, bool in_force) {
  const auto n = static_cast<double>(units_in_loop(m));
  for (const std::size_t k : units_[m]) {
    if (in_loop(k)) {
      loop_g_s_[k] = g_s / n;
      if (in_force) {
        damper_g_s_[k] = loop_g_s_[k];
      }
    }
  }
}

void WeccIbrStore::fan_out_node_gains(std::span<double> g_s) const {
  for (std::size_t k = 0; k < ibrs_.size(); ++k) {
    if (lead_[k] != k && on_cover_[k] == 0 && damper_g_s_[k] > 0.0) {
      g_s[k] = g_s[lead_[k]];
    }
  }
}

PllLoop WeccIbrStore::node_pll_loop(std::size_t m, double h_s) const {
  if (units_[m].size() == 1) {
    return pll_loop(m, h_s);
  }
  // sum_k i_pk,k E_0,k on the first running unit's i_pk.
  const auto first = std::ranges::find_if(units_[m], [&](std::size_t k) { return in_loop(k); });
  if (first == units_[m].end()) {
    throw Error(
        std::format("{}: no inverter of its terminal is in the loop, so the node has no PLL path",
                    ibrs_[m].name));
  }
  PllLoop p = pll_loop(*first, h_s);
  p.e0_pu = {};
  p.comp_pu = {};
  for (const std::size_t k : units_[m]) {
    if (in_loop(k)) {
      const PllLoop pk = pll_loop(k, h_s);
      p.e0_pu += (c_[k].ipk_a / p.ipk_a) * pk.e0_pu;
      p.comp_pu += (c_[k].ipk_a / p.ipk_a) * pk.comp_pu;  // summed as E_0 is
    }
  }
  return p;
}

PllLoop WeccIbrStore::pll_loop(std::size_t m, double h_s) const {
  // The PLL path, linearised at the rest that initialise() set.
  const State& st = s_[m];
  const auto& p = pll_[m].params();
  const bool follows = comp_live_[m] != 0 && h_s == h_run_s_;
  return {.kp = p.kp,
          .ki = p.ki,
          .wb_rad_s = c_[m].wb_rad_s,
          .h_s = h_s,
          .vt0_pu = st.vt_pu,
          .ipk_a = c_[m].ipk_a,
          .vpk_v = c_[m].vpk_v,
          // A held compensation is a
          // constant that turns with the frame, part of E_0; one that
          // follows the terminal (at the run's step only) is its own path.
          .e0_pu = std::complex<double>{st.chain.out.ip, -st.chain.out.iq} +
                   (on_cover_[m] != 0 && !follows ? st.cover_comp_u : std::complex<double>{}),
          .comp_pu = on_cover_[m] != 0 && follows ? cover_comp_pu_[m] : std::complex<double>{}};
}

PllLoop WeccIbrStore::certified_pll_loop(std::size_t m, double h_s) const {
  PllLoop p = node_pll_loop(m, h_s);
  const auto set =
      std::ranges::find_if(chain_sets_, [h_s](const ChainSet& c) { return c.h_s == h_s; });
  if (set == chain_sets_.end()) {
    throw Error(
        std::format("{}: no linearised chain at the step {} s; the certificate's loop needs it",
                    ibrs_[m].name, h_s));
  }
  p.chains = set->by_lead.at(m);
  p.chains_in_loop = 0;
  for (std::size_t i = 0; i < units_[m].size(); ++i) {
    p.chains_in_loop |= in_loop(units_[m][i]) ? (std::uint64_t{1} << i) : 0U;
  }
  return p;
}

void WeccIbrStore::ensure_chain_set(double h_s) {
  if (std::ranges::any_of(chain_sets_, [h_s](const ChainSet& c) { return c.h_s == h_s; })) {
    return;
  }
  ChainSet set{.h_s = h_s, .by_lead = std::vector<std::vector<ChainLoop>>(ibrs_.size())};
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if (!is_damped_lead(m)) {
      continue;
    }
    if (units_[m].size() > 64) {
      throw Error(ibrs_[m].name +
                  ": more than 64 inverters on one terminal; the certificate's chain mask holds "
                  "64");
    }
    for (const std::size_t k : units_[m]) {
      set.by_lead[m].push_back(chain_loop_of(k, h_s));
    }
  }
  chain_sets_.push_back(std::move(set));
}

std::string_view WeccIbrStore::rest_edge_of(std::size_t lead) const {
  for (const ChainSet& set : chain_sets_) {
    for (const ChainLoop& c : set.by_lead.at(lead)) {
      if (!c.rest_on_edge.empty()) {
        return c.rest_on_edge;
      }
    }
  }
  return {};
}

ChainLoop WeccIbrStore::chain_loop_of(std::size_t m, double h_s) const {
  // The rest's step Jacobian;
  // states the inputs reach (through B, then A) and the command reads
  // (through A_E, then A) are kept, the others stay at the rest.
  const State& st = s_[m];
  const WeccChain::StepJacobian j = chain_[m].step_jacobian(st.chain, st.chain_in, h_s);
  if (!j.rest_on_edge.empty()) {
    // No derivative, so no matrices; the terminal runs on the
    // cover, labelled, and no count reads this chain.
    ChainLoop edge;
    edge.rest_on_edge = j.rest_on_edge;
    return edge;
  }
  const std::size_t n = j.n;
  std::vector<char> reached(n, 0);
  std::vector<char> read(n, 0);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t k = 0; k < kChainInputs; ++k) {
      reached[i] = reached[i] != 0 || j.b[(i * kChainInputs) + k] != 0.0 ? 1 : 0;
    }
    read[i] = j.a[(j.ip_row * n) + i] != 0.0 || j.a[(j.iq_row * n) + i] != 0.0 ? 1 : 0;
  }
  for (std::size_t sweep = 0; sweep < n; ++sweep) {  // bounded: each sweep adds a state or stops
    bool grew = false;
    for (std::size_t i = 0; i < n; ++i) {
      for (std::size_t c = 0; c < n; ++c) {
        if (j.a[(i * n) + c] == 0.0) {
          continue;
        }
        if (reached[c] != 0 && reached[i] == 0) {
          reached[i] = 1;
          grew = true;
        }
        if (read[i] != 0 && read[c] == 0) {
          read[c] = 1;
          grew = true;
        }
      }
    }
    if (!grew) {
      break;
    }
  }
  std::vector<std::size_t> keep;
  for (std::size_t i = 0; i < n; ++i) {
    if (reached[i] != 0 && read[i] != 0) {
      keep.push_back(i);
    }
  }
  if (keep.size() > kMaxChainStates) {
    throw Error(
        std::format("{}: the linearised chain keeps {} states, more than the certificate's {}",
                    ibrs_[m].name, keep.size(), kMaxChainStates));
  }
  ChainLoop c;
  c.n = keep.size();
  c.a.assign(c.n * c.n, 0.0);
  c.b.assign(c.n * kChainInputs, 0.0);
  c.a_e.assign(2 * c.n, 0.0);
  c.b_e.assign(2 * kChainInputs, 0.0);
  const std::array<std::size_t, 2> out_rows{j.ip_row, j.iq_row};
  for (std::size_t r = 0; r < c.n; ++r) {
    for (std::size_t q = 0; q < c.n; ++q) {
      c.a[(r * c.n) + q] = j.a[(keep[r] * n) + keep[q]];
    }
    for (std::size_t k = 0; k < kChainInputs; ++k) {
      c.b[(r * kChainInputs) + k] = j.b[(keep[r] * kChainInputs) + k];
    }
  }
  for (std::size_t r = 0; r < 2; ++r) {
    for (std::size_t q = 0; q < c.n; ++q) {
      c.a_e[(r * c.n) + q] = j.a[(out_rows.at(r) * n) + keep[q]];
    }
    for (std::size_t k = 0; k < kChainInputs; ++k) {
      c.b_e[(r * kChainInputs) + k] = j.b[(out_rows.at(r) * kChainInputs) + k];
    }
  }
  c.e0_cmd = {st.chain.out.ip, -st.chain.out.iq};
  c.e0_inj = c.e0_cmd + (on_cover_[m] != 0 ? st.cover_comp_u : cd{});
  c.vt0_pu = st.vt_pu;
  c.ipk_a = c_[m].ipk_a;
  c.vpk_v = c_[m].vpk_v;
  c.modes = chain_stiff_bus_modes(c, c_[m].wb_rad_s * h_s);
  return c;
}

double WeccIbrStore::gain_for(double c_ohm) const {
  // G_d = 16 beta* / c. A terminal held
  // by ideal sources has c = 0 (to rounding) and no free mode to damp,
  // so no damper.
  return c_ohm > 0.0 ? damper_scale_ * 16.0 * kNyquistDamperBeta / c_ohm : 0.0;
}

double WeccIbrStore::damped_gain_s(std::size_t m, double c_ohm) const {
  // A passive network's Re Z_1(w = 0) is positive, so a damped
  // terminal whose c is not finite and positive is a defect, not "no damper".
  if (!util::is_positive_finite(c_ohm)) {
    throw SolverError(
        std::format("{}: a damped terminal's step-scale impedance c = {:.6g} ohm is "
                    "not finite and positive",
                    ibrs_.at(m).name, c_ohm));
  }
  return gain_for(c_ohm);
}

bool WeccIbrStore::certify_topology(emt::detail::LoopNetwork& net, std::size_t first,
                                    std::size_t event_step, std::size_t topology) {
  if (event_step == 0) {
    // A new loop network (prepare() builds one per pass): the grid holds a
    // reference to it, so it is built again with it.
    cert_ = std::make_unique<DamperCertificate>(net, c_.front().wb_rad_s * net.h_s());
    term_g_s_.assign(net.terminal_count(), 0.0);
    loop_g_s_ = damper_g_s_;
    remeasures_.clear();
    certified_.clear();
    // This pass decides afresh, except where a later scheduled
    // topology of an earlier pass held it; the test seam may hold it from the
    // rest.
    for (std::size_t m = 0; m < ibrs_.size(); ++m) {
      comp_live_[m] = comp_seam_ == CompSeam::kHold || held_from_rest_[m] != 0 ? 0 : 1;
    }
    pin_overrode_.assign(ibrs_.size(), 0);
    cover_failures_.clear();
    cover_unbalanced_.assign(ibrs_.size(), 0);
    cover_blocked_.assign(ibrs_.size(), {});
    initial_loops_.assign(ibrs_.size(), std::nullopt);
    gains_in_force_.clear();
    windows_.clear();
    in_window_ = false;
    chain_sets_.clear();  // the rest (a cover's compensation) may differ from the last pass
  }
  ensure_chain_set(net.h_s());
  const auto seen = std::ranges::find_if(certified_, [&](const Certified& c) {
    return c.topology == topology && c.gains_s == loop_g_s_;
  });
  if (seen != certified_.end()) {
    gains_in_force_.emplace_back(event_step, loop_g_s_);
    return false;  // this state with these gains passed already
  }
  const bool moved = certify_replay(net, first, event_step);
  if (!moved) {
    certified_.push_back({.topology = topology, .gains_s = loop_g_s_});
  }
  gains_in_force_.emplace_back(event_step, loop_g_s_);
  return moved;
}

bool WeccIbrStore::certify_replay(emt::detail::LoopNetwork& net, std::size_t first,
                                  std::size_t event_step) {
  // The certificate on one topology of the scheduled replay;
  // every count reads one network. A round certifies every node on one sample and
  // stamps its re-measured gains after it; a further round certifies every
  // node again on the network with them. A node is re-measured once per
  // topology, so each further round follows at least one node's only
  // re-measure (bounded: at most one round per node and a last one).
  std::ranges::fill(remeasured_here_, 0);
  for (std::size_t round = 0; round <= ibrs_.size(); ++round) {
    if (replay_round(net, first, event_step)) {
      return true;  // a cover or a held compensation: the pass starts again
    }
    // A lone node's own count holds its re-measured gain exactly
    // (p does not depend on the node's own terms), so only another node's
    // verdict needs the new sample.
    const bool others = nodes_in_loop() > 1;
    if (stamp_pending_gains(event_step, net.h_s(), false) == 0 || !others) {
      return false;
    }
  }
  throw Error("damper certificate: more rounds than nodes on one topology (an invariant)");
}

bool WeccIbrStore::replay_round(emt::detail::LoopNetwork& net, std::size_t first,
                                std::size_t event_step) {
  const double h_s = net.h_s();
  sample_certificate(net, first, true);
  std::ranges::fill(pending_g_s_, std::numeric_limits<double>::quiet_NaN());
  std::ranges::fill(pending_cover_, 0);
  bool restart = false;               // a pin's cover or a held compensation: the pass starts again
  std::vector<std::size_t> failed;    // nodes that fail here
  std::vector<std::size_t> deferred;  // fail only through the open loop
  std::size_t t = first;
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if (!is_damped_lead(m)) {
      continue;  // the node is its lead's terminal
    }
    if (units_in_loop(m) == 0) {
      ++t;  // scheduled to trip by this step: it injects nothing
      continue;
    }
    const bool cover = on_cover_[m] != 0;
    const PllLoop pll = certified_pll_loop(m, h_s);
    const double own_g_s = node_gain_s(m, false);
    CertificateVerdict v = certify_sampled(t, pll, own_g_s, 0.0, cover, true);
    certificates_.push_back(
        {.inverter = m, .event_step = event_step, .gain_s = own_g_s, .cover = cover, .verdict = v});
    if (cover && replay_cover_node(t, m, event_step, pll, own_g_s, v)) {
      restart = true;
    }
    if (!cover && !v.passed() && event_step != 0 && remeasured_here_[m] == 0) {
      v = remeasured(net, t, m, event_step, pll);
    }
    if (!cover && event_step == 0) {
      initial_loops_[m] = v;
    }
    if (const std::optional<bool> pin_moved = apply_cover_pin(m, cover, v)) {
      restart = restart || *pin_moved;
      ++t;
      continue;
    }
    if (!cover && !v.passed()) {
      (v.fails_through_the_open_loop() ? deferred : failed).push_back(m);
    }
    ++t;
  }
  for (const std::size_t m : failed) {
    take_cover(m);  // every unit of the node
  }
  // A terminal failing only
  // through open-loop zeros it does not see waits for the pass after the
  // terminals that do see them took the cover; a pass that covers nothing
  // else covers it. And not while another node's re-measured
  // gain waits to be stamped, which changes the open loop it failed on.
  const bool gains_pending = nodes_in_loop() > 1 && std::ranges::any_of(pending_g_s_, [](double g) {
                               return !std::isnan(g);
                             });
  if (failed.empty() && !restart && !gains_pending) {
    for (const std::size_t m : deferred) {
      take_cover(m);
    }
  }
  // The covers go in after the round, whose counts all read
  // the network it sampled; the pass then starts again on the new circuit.
  bool moved = restart;
  for (std::size_t k = 0; k < ibrs_.size(); ++k) {
    moved = moved || pending_cover_[k] != 0;
    on_cover_[k] = pending_cover_[k] != 0 ? 1 : on_cover_[k];
  }
  return moved;
}

void WeccIbrStore::take_cover(std::size_t m) {
  // Pending until the round ends.
  for (const std::size_t k : units_[m]) {
    pending_cover_[k] = 1;
  }
}

void WeccIbrStore::sample_certificate(const emt::detail::LoopNetwork& net, std::size_t first,
                                      bool fresh_allowed) {
  cert_->sample(fresh_allowed, stamped_terminal_gains(net, first));
  std::ranges::copy(loop_g_s_, sampled_g_s_.begin());
  std::ranges::copy(on_cover_, sampled_cover_.begin());
}

CertificateVerdict WeccIbrStore::certify_sampled(std::size_t t, const PllLoop& pll, double own_g_s,
                                                 double extra_g_s, bool cover, bool fresh_allowed) {
  // The count reads the sampled
  // grid and solves points off it on the network as it is now, so a stamp
  // changed since sample() would mix two operators in one winding.
  if (!std::ranges::equal(loop_g_s_, sampled_g_s_) ||
      !std::ranges::equal(on_cover_, sampled_cover_)) {
    throw Error(
        "damper certificate: the loop network was re-stamped since the certificate's sample(), so "
        "a count would read two networks");
  }
  return cert_->certify(t, pll, own_g_s, extra_g_s, cover, fresh_allowed);
}

std::size_t WeccIbrStore::stamp_pending_gains(std::size_t event_step, double h_s, bool in_force) {
  std::size_t stamped = 0;
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if (std::isnan(pending_g_s_[m])) {
      continue;
    }
    split_node_gain(m, pending_g_s_[m], in_force);
    remeasured_here_[m] = 1;
    if (!in_force) {
      remeasures_.push_back(
          {.step = event_step, .inverter = m, .gain_s = pending_g_s_[m], .h_s = h_s});
    }
    pending_g_s_[m] = std::numeric_limits<double>::quiet_NaN();
    ++stamped;
  }
  return stamped;
}

std::size_t WeccIbrStore::nodes_in_loop() const {
  std::size_t n = 0;
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    n += is_damped_lead(m) && units_in_loop(m) > 0 ? 1U : 0U;
  }
  return n;
}

void WeccIbrStore::hold_from_rest(std::size_t m) {
  for (const std::size_t k : units_[m]) {
    held_from_rest_[k] = 1;
  }
}

bool WeccIbrStore::replay_cover_node(std::size_t t, std::size_t m, std::size_t event_step,
                                     const PllLoop& pll, double own_g_s,
                                     const CertificateVerdict& v) {
  const bool followed = comp_live_[m] != 0;
  const CertificateVerdict running = running_cover_verdict(t, m, pll, own_g_s, v, true);
  const bool follows = node_comp_follows(m, pll.h_s);
  note_cover_verdict(m, event_step, cover_verdict(running, follows), running, follows);
  if (event_step == 0) {
    initial_loops_[m] = running;  // the loop that runs
    return false;
  }
  if (followed && comp_live_[m] == 0) {
    // Held here, the compensation is held for the whole run, so
    // the topologies before this one, the initial one among them, ran a loop
    // this pass did not count. The pass starts again with it held from the
    // rest.
    hold_from_rest(m);
    return true;
  }
  return false;
}

std::optional<bool> WeccIbrStore::apply_cover_pin(std::size_t m, bool cover,
                                                  const CertificateVerdict& v) {
  const std::optional<bool> pin = node_cover_pin(m);
  if (!pin) {
    return std::nullopt;
  }
  // A pinned node takes the cover at the first pass and keeps an explicit
  // damper the certificate fails (WeccIbr::cover_pin).
  bool moved = false;
  if (*pin && !cover) {
    take_cover(m);
    moved = true;
  }
  if (!*pin && !v.passed()) {
    pin_overrode_[m] = 1;
  }
  return moved;
}

CertificateVerdict WeccIbrStore::running_cover_verdict(std::size_t t, std::size_t m,
                                                       const PllLoop& counted, double own_g_s,
                                                       const CertificateVerdict& v,
                                                       bool fresh_allowed) {
  // An active path is left following only on a
  // loop proven stable, so a loop accepted unproven has none.
  if (!v.compensation_holds() || (counted.comp_pu != std::complex<double>{} &&
                                  cover_verdict(v, true) != CoverVerdict::kProven)) {
    hold_cover_comp(m);  // a no-op under the test seam kKeep
  }
  const PllLoop running = certified_pll_loop(m, counted.h_s);
  if (running.comp_pu == counted.comp_pu && running.e0_pu == counted.e0_pu) {
    return v;
  }
  return certify_sampled(t, running, own_g_s, 0.0, true, fresh_allowed);
}

bool WeccIbrStore::node_comp_follows(std::size_t m, double h_s) const {
  return node_pll_loop(m, h_s).comp_pu != std::complex<double>{};
}

void WeccIbrStore::note_cover_verdict(std::size_t m, std::size_t event_step, CoverVerdict outcome,
                                      const CertificateVerdict& v, bool comp_follows) {
  // The cover's count decides. A pinned
  // node keeps the cover the pin gave it and says so on its interface line.
  if (outcome == CoverVerdict::kUnbalanced) {
    cover_unbalanced_[m] = 1;
    return;
  }
  if (outcome == CoverVerdict::kUnbalancedElsewhere) {
    if (cover_blocked_[m].count == 0) {
      cover_blocked_[m] = {.first_terminal = v.first_unbalanced, .count = v.unbalanced_terminals};
    }
    return;
  }
  if (outcome != CoverVerdict::kNotProven) {
    return;
  }
  if (node_cover_pin(m)) {
    pin_overrode_[m] = 1;
    return;
  }
  cover_failures_.push_back(
      {.node = m, .event_step = event_step, .verdict = v, .comp_follows = comp_follows});
}

void WeccIbrStore::check_initial_loops() const {
  // A compensation counted following on the initial
  // topology follows in the run; a later scheduled topology that held it
  // made prepare() certify the held loop again (certify_replay).
  for (std::size_t m = 0; m < initial_loops_.size(); ++m) {
    const std::optional<CertificateVerdict>& v = initial_loops_[m];
    if (v && v->comp_follows && comp_live_[m] == 0) {
      throw Error(
          std::format("{}: the initial topology's loop was counted with the cover's "
                      "compensation following, but the run holds it (an invariant)",
                      ibrs_[m].name));
    }
  }
}

void WeccIbrStore::check_cover_verdicts() const {
  if (cover_failures_.empty()) {
    return;
  }
  const CoverFailure& f = cover_failures_.front();
  throw SolverError(
      std::format("{}: the damper certificate fails on the passive cover at event step {} ({}): {}",
                  ibrs_[f.node].name, f.event_step, f.verdict.counts_text(),
                  cover_failure_reason(f.verdict, f.comp_follows)));
}

std::span<const double> WeccIbrStore::stamped_terminal_gains(const emt::detail::LoopNetwork& net,
                                                             std::size_t first) {
  // G needs every non-passive stamp of
  // the network, so a terminal of another store would leave one out.
  std::size_t t = first;
  std::ranges::fill(term_g_s_, 0.0);
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if (!is_damped_lead(m)) {
      continue;
    }
    if (t >= term_g_s_.size()) {
      break;
    }
    double g = 0.0;
    for (const std::size_t k : units_[m]) {
      g += in_loop(k) && loop_g_s_[k] > 0.0 ? loop_g_s_[k] : 0.0;  // as loop_stamp()
    }
    term_g_s_[t++] = g;
  }
  if (first != 0 || t != net.terminal_count() || term_g_s_.size() != t) {
    throw Error(std::format(
        "damper certificate: the loop network has {} terminals, this store {} from {}; the open "
        "loop's count needs every terminal's damper gain",
        net.terminal_count(), t - first, first));
  }
  return term_g_s_;
}

const std::string& WeccIbrStore::terminal_name(std::size_t t) const {
  // As stamped_terminal_gains(): the loop network holds this store's
  // terminals only, from 0.
  std::size_t slot = 0;
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if (!is_damped_lead(m)) {
      continue;
    }
    if (slot++ == t) {
      return ibrs_[m].name;
    }
  }
  throw Error(
      std::format("damper certificate: no damped terminal {} in this store of {}", t, slot));
}

std::optional<bool> WeccIbrStore::node_cover_pin(std::size_t m) const {
  const std::optional<bool> pin = ibrs_[units_[m].front()].cover_pin;
  for (const std::size_t k : units_[m]) {
    if (ibrs_[k].cover_pin != pin) {
      throw Error(
          std::format("{} and {} share a terminal but not a cover pin: the node has one "
                      "damper",
                      ibrs_[units_[m].front()].name, ibrs_[k].name));
    }
  }
  return pin;
}

std::size_t WeccIbrStore::loop_states() const {
  // y_e = -w (1 - w)^4 / 16 has degree kNyquistDamperOrder + 1 in w,
  // the cover's taps degree kCoverTaps - 1, on each of the three phases.
  std::size_t n = 0;
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if (damper_g_s_[m] > 0.0) {
      n += 3 * (kNyquistDamperOrder + 1 + (on_cover_[m] != 0 ? kCoverTaps - 1 : 0));
    }
  }
  return n;
}

std::size_t WeccIbrStore::damped_inverter(std::size_t local) const {
  std::size_t seen = 0;
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if (is_damped_lead(m) && seen++ == local) {
      return m;
    }
  }
  throw Error(std::format("WeccIbrStore: no certified terminal {}", local));
}

emt::detail::LoopModel::PllTerms WeccIbrStore::pll_terms(std::size_t local, cd w) const {
  // P_a at w e^{j phi_b}, P_b the conjugate path's, and Y_b's
  // delay w e^{2 j phi_b}, as DamperCertificate::d_at forms them.
  const std::size_t m = damped_inverter(local);
  const PllLoop pll = node_pll_loop(m, h_s_);
  const cd rot = util::polar(1.0, c_[m].wb_rad_s * h_s_);
  return {.p_a = pll_admittance_dq(pll, w * rot),
          .p_b = std::conj(pll_admittance_dq(pll, std::conj(w) * std::conj(rot))),
          .w_b = w * rot * rot};
}

emt::detail::LoopModel::ContinuousPll WeccIbrStore::pll_continuous(std::size_t local, cd s) const {
  // The continuous PLL's terms at s.
  const std::size_t m = damped_inverter(local);
  const PllLoop pll = node_pll_loop(m, h_s_);
  const double wb = c_[m].wb_rad_s;
  const cd j{0.0, 1.0};
  return {.p_a = pll_admittance_continuous(pll, s - (j * wb)),
          .p_b = std::conj(pll_admittance_continuous(pll, std::conj(s) + (j * wb))),
          .s_b = s - (2.0 * j * wb)};
}

std::array<cd, 4> WeccIbrStore::pll_poles(std::size_t local) const {
  // G_c = w_b (K_p s + K_i) / (s^2 + a s + b) with a = v_t0 w_b K_p
  // and b = v_t0 w_b K_i; its poles in real arithmetic.
  const PllLoop pll = node_pll_loop(damped_inverter(local), h_s_);
  const double a = pll.vt0_pu * pll.wb_rad_s * pll.kp;
  const double b = pll.vt0_pu * pll.wb_rad_s * pll.ki;
  const double disc = (a * a) - (4.0 * b);
  const double half = 0.5 * std::sqrt(std::abs(disc));
  const cd p1 = disc >= 0.0 ? cd{(-0.5 * a) + half, 0.0} : cd{-0.5 * a, half};
  const cd p2 = disc >= 0.0 ? cd{(-0.5 * a) - half, 0.0} : cd{-0.5 * a, -half};
  const cd jwb{0.0, pll.wb_rad_s};
  return {jwb + p1, jwb + p2, jwb + std::conj(p1), jwb + std::conj(p2)};
}

std::array<cd, 3> WeccIbrStore::pll_pole_points(std::size_t local) const {
  // P_a = P_dq(w e^{j phi}) has its poles
  // where w e^{j phi} = omega_i, at z = e^{j phi} / omega_i; P_b has them at
  // e^{j phi} / conj omega_i, the same set since N is real.
  const std::size_t m = damped_inverter(local);
  const cd rot = util::polar(1.0, c_[m].wb_rad_s * h_s_);
  std::array<cd, 3> out{};
  const std::array<cd, 3> omega = pll_denominator_roots(node_pll_loop(m, h_s_));
  for (std::size_t i = 0; i < out.size(); ++i) {
    out.at(i) = std::isfinite(omega.at(i).real()) ? util::divide(rot, omega.at(i)) : cd{};
  }
  return out;
}

std::vector<double> WeccIbrStore::loop_gains() const {
  // One per certified terminal: the node's total.
  std::vector<double> out;
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if (is_damped_lead(m)) {
      out.push_back(node_gain_s(m, false));
    }
  }
  return out;
}

void WeccIbrStore::set_loop_gains(std::span<const double> gains) {
  std::size_t local = 0;
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if (!is_damped_lead(m)) {
      continue;
    }
    const double g = gains[local++];
    if (units_[m].size() == 1) {
      loop_g_s_.at(m) = g;  // a lone inverter, bit for bit
    } else if (g != node_gain_s(m, false)) {
      // A node handed back its own total keeps its shares, so a save and
      // restore is exact for any number of units.
      split_node_gain(m, g, false);
    }
  }
  if (local != gains.size()) {
    throw Error("WeccIbrStore::set_loop_gains: one gain per certified terminal");
  }
}

std::vector<double> WeccIbrStore::replay_gains(std::size_t event_step) const {
  // The gains the replay had in force after the step.
  // A run whose certificate the test seam skipped has no replay; its gains
  // are the measured ones throughout.
  if (cert_ == nullptr) {
    return loop_gains();
  }
  const auto in_force = std::ranges::find_last_if(
      gains_in_force_, [event_step](const auto& g) { return g.first <= event_step; });
  if (in_force.begin() == gains_in_force_.end()) {
    throw Error(
        std::format("WeccIbrStore: no replayed gains at or before event step {}", event_step));
  }
  const std::vector<double>& g = in_force.begin()->second;
  std::vector<double> out;
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if (!is_damped_lead(m)) {
      continue;
    }
    if (units_[m].size() == 1) {
      out.push_back(g.at(m));  // a lone inverter, bit for bit
      continue;
    }
    // The node's total over its units in the loop at the
    // event step (a unit that trips keeps a stale share in the record).
    double total = 0.0;
    for (const std::size_t k : units_[m]) {
      if (!(scheduled_trip_.at(k) <= event_step)) {
        total += g.at(k);
      }
    }
    out.push_back(total);
  }
  return out;
}

const std::vector<double>* WeccIbrStore::window_gains_at(std::size_t event_step, unsigned r) const {
  const auto it = std::ranges::find_if(
      windows_, [&](const WindowGains& w) { return w.step == event_step && w.r == r; });
  return it == windows_.end() ? nullptr : &it->gains_s;
}

std::vector<double> WeccIbrStore::certify_window(emt::detail::LoopNetwork& net, std::size_t first,
                                                 std::size_t event_step, unsigned r) {
  // With no cover, the window gain G_d(c(h / r)), c read from this network at
  // w = 0 as the certificate reads it at h.
  if (const std::vector<double>* known = window_gains_at(event_step, r)) {
    loop_g_s_ = *known;
    return loop_gains();
  }
  std::vector<cd> y(net.terminal_count());
  net.admittances(cd{}, y, true);
  // g holds each unit's share; a node's window gain G_d(c(h / r)) is its
  // total, split over its units in the loop and certified
  // once at its lead's terminal.
  std::vector<double> g(ibrs_.size(), 0.0);
  std::vector<std::size_t> slot(ibrs_.size(), 0);
  seed_window_gains(first, y, g, slot);
  fan_out_node_gains(g);
  DamperCertificate cert(net, c_.front().wb_rad_s * net.h_s());
  term_g_s_.assign(net.terminal_count(), 0.0);
  ensure_chain_set(net.h_s());
  const auto active = [&](std::size_t m) { return window_active(m); };
  const auto stamp = [&](std::span<const double> gains) {
    sample_window_gains(cert, net, first, gains, true);
  };
  const auto certify = [&](std::size_t m) {
    const double own_g_s = node_gain_s(m, false);
    const CertificateVerdict v =
        cert.certify(slot[m], certified_pll_loop(m, net.h_s()), own_g_s, 0.0, false, true);
    certificates_.push_back({.inverter = m,
                             .event_step = event_step,
                             .gain_s = own_g_s,
                             .cover = false,
                             .verdict = v,
                             .ratio = r});
    return v;
  };
  const auto refuse = [&](std::size_t m, const CertificateVerdict& v) {
    throw SolverError(std::format(
        "{}: the damper certificate fails in the window at h / {} after event step {} (at "
        "{:.6g} S: {})",
        ibrs_[m].name, r, event_step, node_gain_s(m, false), v.counts_text()));
  };
  certify_window_gains(std::span<double>(g), active, stamp, certify, refuse);
  fan_out_node_gains(g);
  windows_.push_back({.step = event_step, .r = r, .gains_s = g});
  loop_g_s_ = g;
  return loop_gains();
}

void WeccIbrStore::seed_window_gains(std::size_t first, const std::vector<cd>& y,
                                     std::vector<double>& g, std::vector<std::size_t>& slot) const {
  std::size_t t = first;
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if (!(damper_g_s_[m] > 0.0)) {
      continue;
    }
    if (on_cover_[m] != 0) {
      // A terminal on the cover keeps its stamped gain: the cover's taps sit
      // in the time-step matrix, which a window does not change.
      g[m] = damper_g_s_[m];
    }
    if (lead_[m] != m) {
      continue;
    }
    slot[m] = t++;
    if (on_cover_[m] == 0) {
      const std::size_t in = units_in_loop(m);
      const auto n = static_cast<double>(in > 0 ? in : units_[m].size());
      g[m] = window_scale_ * damped_gain_s(m, util::divide(1.0, y.at(slot[m])).real()) / n;
    }
  }
}

bool WeccIbrStore::window_active(std::size_t m) const {
  return is_damped_lead(m) && on_cover_[m] == 0 && units_in_loop(m) > 0;
}

void WeccIbrStore::sample_window_gains(DamperCertificate& cert, const emt::detail::LoopNetwork& net,
                                       std::size_t first, std::span<const double> gains,
                                       bool fresh_allowed) {
  std::ranges::copy(gains, loop_g_s_.begin());
  fan_out_node_gains(loop_g_s_);
  if (&cert == cert_.get()) {
    sample_certificate(net, first, fresh_allowed);  // certify_sampled reads it
    return;
  }
  cert.sample(fresh_allowed, stamped_terminal_gains(net, first));
}

void WeccIbrStore::window_gains(std::size_t k, unsigned r) {
  if (r == 1) {
    in_window_ = false;
    return;
  }
  const std::vector<double>* w = window_gains_at(k, r);
  if (w == nullptr) {
    // Keeping the previous window's gains would run this window at gains
    // certified for another network.
    throw Error(
        std::format("refine: no damper gains were certified for the window at h / {} at "
                    "step {}",
                    r, k));
  }
  std::ranges::copy(*w, window_g_s_.begin());
  in_window_ = true;
}

CertificateVerdict WeccIbrStore::remeasured(emt::detail::LoopNetwork& net, std::size_t t,
                                            std::size_t m, std::size_t event_step,
                                            const PllLoop& pll) {
  // The gain from this topology's c (the loop network at w = 0 is the time-step
  // matrix), and the node's gain, as the certificate takes
  // them.
  std::vector<cd> y(net.terminal_count());
  net.admittances(cd{}, y, true);
  const double g = damped_gain_s(m, util::divide(1.0, y.at(t)).real());
  const double own_g_s = node_gain_s(m, false);
  // The count adds the change of the node's own gain to its sampled Y_1, so
  // it reads the sampled network; the gain is stamped after the
  // round.
  const CertificateVerdict v = certify_sampled(t, pll, own_g_s, g - own_g_s, false, true);
  certificates_.push_back(
      {.inverter = m, .event_step = event_step, .gain_s = g, .cover = false, .verdict = v});
  if (v.passed()) {
    pending_g_s_[m] = g;
  }
  return v;
}

bool WeccIbrStore::in_loop(std::size_t m) const {
  // during the replay, the schedule's state at the replayed step;
  // otherwise the run's.
  if (replay_step_) {
    return !(scheduled_trip_.at(m) <= *replay_step_);
  }
  return !s_[m].tripped;
}

std::vector<std::size_t> WeccIbrStore::loop_event_steps() const {
  std::vector<std::size_t> out;
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if (damper_g_s_[m] > 0.0 && scheduled_trip_.at(m) != TripSteps::kNoTrip) {
      out.push_back(scheduled_trip_[m]);
    }
  }
  return out;
}

void WeccIbrStore::set_loop_replay_step(std::optional<std::size_t> k) {
  replay_step_ = k;
}

void WeccIbrStore::append_loop_state(std::size_t k, std::vector<char>& out) const {
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    out.push_back(scheduled_trip_.at(m) <= k ? 1 : 0);
  }
}

bool WeccIbrStore::loop_state_matches(std::size_t k) const {
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if ((scheduled_trip_[m] <= k) != s_[m].tripped) {
      return false;
    }
  }
  return true;
}

bool WeccIbrStore::loop_changed_at(std::size_t k) const {
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if (damper_g_s_[m] > 0.0 && s_[m].tripped && trips_.due(m, k)) {
      return true;
    }
  }
  return false;
}

void WeccIbrStore::finish_interfaces(std::vector<InterfaceReport>& reports) const {
  // Each record against its
  // terminal's final c, once every certificate pass has set it; the
  // alternate chains of parameter changes are checked as they bind.
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    check_lvacm_loop(m, ibrs_[m].p);
  }
  check_shared_lvacm_loops();
  check_initial_loops();
  check_cover_verdicts();
  for (InterfaceReport& r : reports) {
    const std::optional<std::size_t> m = index_of(r.device);
    if (!m) {
      continue;
    }
    // The node's certificate is its lead's. The line
    // carries the counts U_0 rests on, so a p > 0 from other units'
    // open-loop zeros is not read as this unit's own instability. They are
    // the counts of the loop that runs, and only proven ones, so the line
    // states what was certified.
    const CertificateVerdict* rest = initial_loops_.empty() || !initial_loops_.at(lead_[*m])
                                         ? nullptr
                                         : &*initial_loops_[lead_[*m]];
    if (rest != nullptr && rest->unstable_without > 0 && !rest->poles_unresolved &&
        !rest->unresolved) {
      r.unstable_at_rest = true;
      r.rest_count = rest->unstable_without;
      r.rest_short_poles = rest->short_poles;
      r.rest_open_zeros = rest->open_zeros;
      r.rest_y_count = rest->y_count;
    }
    r.feedthrough_gain = r.c_pu * feedthrough_[*m];
    if (on_cover_[*m] != 0 && comp_live_[*m] == 0) {
      r.damper += " (compensation held)";
    }
    if (ibrs_[*m].cover_pin) {
      const bool overrode = !pin_overrode_.empty() && pin_overrode_.at(lead_[*m]) != 0;
      r.damper += overrode ? " (pinned; certificate failed)" : " (pinned)";
    }
    const std::string_view edge = on_cover_[*m] != 0 ? rest_edge_of(lead_[*m]) : std::string_view{};
    if (!edge.empty()) {
      // No derivative, no count.
      r.damper += std::format(" (loop not certified: rest on a limit edge ({}))", edge);
    } else if (on_cover_[*m] != 0 && !cover_unbalanced_.empty() &&
               cover_unbalanced_.at(lead_[*m]) != 0) {
      r.damper += " (loop not certified: unbalanced)";
    } else if (on_cover_[*m] != 0 && !cover_blocked_.empty() &&
               cover_blocked_.at(lead_[*m]).count != 0) {
      // The label names the terminal whose unbalance blocks p.
      const UnbalancedElsewhere& b = cover_blocked_[lead_[*m]];
      r.damper += b.count == 1 ? std::format(" (loop not certified: unbalanced at {})",
                                             terminal_name(b.first_terminal))
                               : std::format(" (loop not certified: unbalanced at {} and {} more)",
                                             terminal_name(b.first_terminal), b.count - 1);
    }
  }
}

void WeccIbrStore::topology_event(emt::detail::LoopNetwork& net, std::size_t first, std::size_t k,
                                  bool scheduled,
                                  const std::function<void(std::span<double>)>& solve) {
  if (!scheduled) {
    certify_in_loop(net, first, k, solve);
    return;
  }
  // The re-measures the scheduled replay found for step k.
  for (const Remeasure& r : remeasures_) {
    if (r.step == k && units_in_loop(r.inverter) > 0) {
      // Inside a window the fine factorisation's c is not
      // the one certified; the replay's node gain, measured at h, is.
      split_node_gain(r.inverter,
                      h_s_ == r.h_s
                          ? damped_gain_s(r.inverter, c_ohm_from(solve, solve_buffer_, r.inverter))
                          : r.gain_s,
                      true);
    }
  }
}

void WeccIbrStore::certify_window_in_loop(emt::detail::LoopNetwork& net, std::size_t first,
                                          std::size_t k) {
  // Run-time paths: a run-time topology inside a window keeps the
  // window's gains, and the rule's passes run jointly over every terminal, as
  // at prepare(). Allocates nothing.
  // One slot per node, its lead's, certified with the
  // node's shares in force summed over its units still in the loop.
  const auto slot = [&](std::size_t m) {
    std::size_t t = first;
    for (std::size_t j = 0; j < m; ++j) {
      t += is_damped_lead(j) ? 1U : 0U;
    }
    return t;
  };
  const auto active = [&](std::size_t m) { return window_active(m); };
  const auto stamp = [&](std::span<const double> gains) {
    sample_window_gains(*cert_, net, first, gains, false);
  };
  const auto certify = [&](std::size_t m) {
    return certify_sampled(slot(m), certified_pll_loop(m, net.h_s()), node_gain_s(m, false), 0.0,
                           false, false);
  };
  const auto refuse = [&](std::size_t m, const CertificateVerdict& v) {
    throw SolverError(std::format(
        "{}: the damper certificate fails at the run-time topology of event step {} inside a "
        "window ({})",
        ibrs_[m].name, k, v.counts_text()));
  };
  certify_window_gains(std::span<double>(window_g_s_), active, stamp, certify, refuse);
  fan_out_node_gains(window_g_s_);
  // No count at h holds this topology for a cover's compensation, so
  // it stays held after the window too.
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if (lead_[m] == m && on_cover_[m] != 0) {
      hold_cover_comp(m);
    }
  }
}

void WeccIbrStore::certify_in_loop(emt::detail::LoopNetwork& net, std::size_t first, std::size_t k,
                                   const std::function<void(std::span<double>)>& solve) {
  if (in_window_) {
    certify_window_in_loop(net, first, k);
    return;
  }
  // A run-time topology, certified with the gains in force; a
  // tripped inverter injects nothing, one on the cover is passive. Item 5:
  // rounds as at prepare(), each node re-measured at most once (bounded); a
  // failure stops the run once no other node's gain waits to be stamped.
  loop_g_s_ = damper_g_s_;
  std::ranges::fill(remeasured_here_, 0);
  for (std::size_t round = 0; round <= ibrs_.size(); ++round) {
    std::ranges::fill(pending_g_s_, std::numeric_limits<double>::quiet_NaN());
    const std::optional<RunTimeFailure> failure = certify_in_loop_round(net, first, solve);
    const bool others = nodes_in_loop() > 1;
    const bool pending = std::ranges::any_of(pending_g_s_, [](double g) { return !std::isnan(g); });
    if (failure && !(pending && others)) {
      refuse_run_time(*failure, k);
    }
    if (stamp_pending_gains(k, net.h_s(), true) == 0 || !others) {
      return;
    }
  }
  throw Error("damper certificate: more rounds than nodes at a run-time topology (an invariant)");
}

void WeccIbrStore::refuse_run_time(const RunTimeFailure& f, std::size_t k) const {
  const CertificateVerdict& v = f.verdict;
  if (f.cover) {
    throw SolverError(std::format(
        "{}: the damper certificate fails on the passive cover at the run-time topology of "
        "event step {} ({}; closest at {:.5f} pi rad per step): {}",
        ibrs_[f.node].name, k, v.counts_text(), v.worst_theta / std::numbers::pi,
        cover_failure_reason(v, f.comp_follows)));
  }
  throw SolverError(
      std::format("{}: the damper certificate fails at the run-time topology of event step {} "
                  "({}; closest at {:.5f} pi rad per step)",
                  ibrs_[f.node].name, k, v.counts_text(), v.worst_theta / std::numbers::pi));
}

std::optional<WeccIbrStore::RunTimeFailure> WeccIbrStore::certify_in_loop_round(
    emt::detail::LoopNetwork& net, std::size_t first,
    const std::function<void(std::span<double>)>& solve) {
  std::optional<RunTimeFailure> failure;
  bool sampled = false;
  const auto sample_once = [&] {
    if (!sampled) {
      sample_certificate(net, first, false);
      sampled = true;
    }
  };
  std::size_t t = first;
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if (!is_damped_lead(m)) {
      continue;  // the node is its lead's terminal
    }
    const std::size_t tm = t++;
    if (units_in_loop(m) == 0) {
      continue;
    }
    if (on_cover_[m] != 0) {
      // The cover's compensation is certified with the loop and held
      // when the count fails; the count of the loop that then runs
      // decides the cover, as at prepare().
      sample_once();
      const PllLoop pll = certified_pll_loop(m, net.h_s());
      const double own_g_s = node_gain_s(m, false);
      const CertificateVerdict vc = certify_sampled(tm, pll, own_g_s, 0.0, true, false);
      const CertificateVerdict vr = running_cover_verdict(tm, m, pll, own_g_s, vc, false);
      const bool follows = node_comp_follows(m, net.h_s());
      if (!failure && cover_verdict(vr, follows) == CoverVerdict::kNotProven &&
          !node_cover_pin(m)) {
        failure = RunTimeFailure{.node = m, .verdict = vr, .cover = true, .comp_follows = follows};
      }
      continue;
    }
    sample_once();
    const PllLoop pll = certified_pll_loop(m, net.h_s());
    const double own_g_s = node_gain_s(m, true);
    CertificateVerdict v = certify_sampled(tm, pll, own_g_s, 0.0, false, false);
    if (v.passed()) {
      continue;
    }
    if (remeasured_here_[m] == 0) {
      const double g = damped_gain_s(m, c_ohm_from(solve, solve_buffer_, m));
      v = certify_sampled(tm, pll, own_g_s, g - own_g_s, false, false);
      if (v.passed()) {
        pending_g_s_[m] = g;
        continue;
      }
    }
    if (!failure) {
      failure = RunTimeFailure{.node = m, .verdict = v, .cover = false, .comp_follows = false};
    }
  }
  return failure;
}

void WeccIbrStore::hold_cover_comp(std::size_t m) {
  if (comp_seam_ == CompSeam::kKeep) {
    return;  // the test seam: the uncertified loop runs on
  }
  for (const std::size_t k : units_[m]) {
    comp_live_[k] = 0;
  }
}

void WeccIbrStore::cover_stamp_values(emt::detail::Circuit& c) const {
  // The cover's tap a_0 G_d on the plane.
  for (std::size_t m = 0; m < ibrs_.size(); ++m) {
    if (on_cover_[m] == 0) {
      continue;
    }
    const auto& nd = ibrs_[m].nodes;
    const double g0 = kCoverTapsA.front() * damper_g_s_[m];
    for (std::size_t j = 0; j < 3; ++j) {
      for (std::size_t l = 0; l < 3; ++l) {
        emt::detail::add_value(c.values, emt::detail::find_slot(c.pattern, nd[j], nd[l]),
                               g0 * three_phase::plane_factor(j, l));
      }
    }
  }
}

void WeccIbrStore::cover_after_solve(std::size_t m, const Vec3& v_v, Rule rule) {
  const std::optional<Vec3> dx =
      cover_[m].update(v_v, cover_drawn_a_[m], damper_g_s_[m], rule == Rule::BackwardEulerHalf,
                       c_[m].wb_rad_s * h_s_);
  if (!dx) {
    return;
  }
  // The pair's X [pu of i_pk] takes the cover's own current.
  cd u{};
  for (std::size_t j = 0; j < 3; ++j) {
    u += (*dx)[j] * std::conj(three_phase::phase_rotation(j));
  }
  s_[m].injection.adjust_pair((2.0 / 3.0) * u / c_[m].ipk_a);
}

}  // namespace dommel::devices
