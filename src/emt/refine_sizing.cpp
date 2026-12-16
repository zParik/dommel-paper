#include "emt/refine_sizing.hpp"

#include "dommel/errors.hpp"
#include "dommel/netlist.hpp"

#include "emt/device.hpp"
#include "emt/loop_mode.hpp"
#include "emt/loop_network.hpp"
#include "emt/mode_count.hpp"
#include "emt/mode_finder.hpp"
#include "emt/refine_excitation.hpp"
#include "emt/refine_rectified.hpp"
#include "util/elementary.hpp"
#include "util/magnitude.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <complex>
#include <cstdint>
#include <format>
#include <functional>
#include <limits>
#include <map>
#include <numbers>
#include <numeric>
#include <optional>
#include <string_view>

namespace dommel::emt::detail {

using cd = std::complex<double>;

std::vector<SizingEvent> sizing_events(
    const Circuit& c, std::span<const char> initial,
    std::span<const std::pair<std::size_t, std::vector<char>>> replay) {
  const SwitchStore& sw = c.switches;
  if (initial.size() != sw.a.size()) {
    throw Error("sizing_events: one initial state per switch");
  }
  std::vector<SizingEvent> out;
  std::vector<char> state(initial.begin(), initial.end());
  for (const auto& [k, closed] : replay) {  // bounded by the schedule's length
    SizingEvent e{.step = k, .before = state, .after = closed, .ports = {}};
    for (std::size_t i = 0; i < closed.size(); ++i) {
      if ((closed[i] != 0) != (state[i] != 0)) {
        e.ports.push_back({.index = i,
                           .a = sw.a[i],
                           .b = sw.b[i],
                           .g_on_s = sw.g_on[i],
                           .closing = closed[i] != 0});
      }
    }
    if (e.ports.empty()) {
      throw Error(std::format("sizing_events: the replay's entry at step {} toggles nothing", k));
    }
    state = closed;
    out.push_back(std::move(e));
  }
  return out;
}

std::vector<double> port_amplitudes(const Circuit& c, const Netlist& net, double f0_hz,
                                    std::span<const PhasorStamp> stamps, const SizingEvent& e) {
  Circuit pre = c;
  if (e.before.size() != pre.switches.closed.size()) {
    throw Error("port_amplitudes: one pre-event state per switch");
  }
  pre.switches.closed = e.before;
  const std::vector<cd> v = solve_steady_state(pre, net, f0_hz, stamps);
  std::vector<double> out;
  out.reserve(e.ports.size());
  for (const SwitchPort& p : e.ports) {
    const double v_ab = util::magnitude(node_value(v, p.a) - node_value(v, p.b));
    out.push_back(p.closing ? v_ab : p.g_on_s * v_ab);
  }
  return out;
}

namespace {

/// Modes closer than this fraction of |z| are one entry.
constexpr double kMergeWidth = 1e-6;
/// The residue's radius as a fraction of the gap.
constexpr double kResidueFraction = 0.25;
/// The network mode is the sizing's mode while the inverters' PLL paths move it
/// by at most this fraction of its decay rate.
constexpr double kPllShiftFraction = 0.01;
/// The inner circle's radius and its initial samples (the certificate's
/// N_c).
constexpr double kInnerRho = 0.5;
constexpr std::size_t kInnerSamples = 128;
/// Sectors per half circle, the cost model's S.
constexpr std::size_t kSectors = 16;
/// The audit may read a ray with cells up to this many times finer
/// than its own (64 per edge), 4096 per ray; a cost bound, past which the
/// sizing refuses with the ray's bound and its parts.
constexpr std::size_t kMaxAuditRayFactor = 64;
/// The sector around z = -1 that counts the alternation's zero,
/// delta = 2^-13 on every side.
constexpr double kBoxDelta = 1.0 / 8192.0;
constexpr Sector kNyquistBox{.theta_a_rad = std::numbers::pi - kBoxDelta,
                             .theta_b_rad = std::numbers::pi + kBoxDelta,
                             .r_in = 1.0 - kBoxDelta,
                             .r_out = 1.0 + kBoxDelta};
constexpr std::size_t kBoxSamples = 4;
/// The finer count of the check of F_a on the unit box and of the
/// deflated rounds about z = -1: the finder's confirming factor of
/// 4 over kBoxSamples.
constexpr std::size_t kConfirmBoxSamples = 16;
/// The sector around z = 1 that counts the counted function's order
/// there (the inductors' pole), beta = 2^-20 on every side: a zero inside it is
/// a mode with |s| below about 2 beta / h (0.05 1/s at h = 1/24000 s).
constexpr Sector kUnitBox{.theta_a_rad = -kUnitBoxHalfWidth,
                          .theta_b_rad = kUnitBoxHalfWidth,
                          .r_in = 1.0 - kUnitBoxHalfWidth,
                          .r_out = 1.0 + kUnitBoxHalfWidth};
/// The point at which a topology's matrix is tested for block
/// circulance before its sequence split, a generic z inside the region
/// (every search point is tested again).
constexpr cd kCirculantProbe{0.6, 0.55};

/// A rounding-split cluster becomes one entry with its
/// multiplicities summed; the first entry keeps its place.
std::vector<Mode> merge_close(const std::vector<Mode>& modes) {
  std::vector<Mode> out;
  for (const Mode& m : modes) {  // bounded by the mode table
    auto near = std::ranges::find_if(out, [&m](const Mode& o) {
      return util::magnitude(o.z - m.z) <= kMergeWidth * util::magnitude(m.z);
    });
    if (near == out.end()) {
      out.push_back(m);
    } else {
      near->multiplicity += m.multiplicity;
    }
  }
  return out;
}

/// scale (x[a] - x[b]), ground (-1) reading 0.
struct Observable {
  int a = -1;
  int b = -1;
  double scale = 1.0;
};

cd observe(const Observable& o, std::span<const cd> x) {
  return o.scale * (node_value(x, o.a) - node_value(x, o.b));
}

/// The searched region and what the residue circles need of its edges.
struct Region {
  std::vector<Sector> sectors;
  double r_in = 0.0;
  double r_out = 0.0;
  cd low_ray;  // unit direction of the ray at 2 pi f_lo h
};

/// The distance from mode m to the nearest other singularity of Z
/// the search can know of: the other modes and their mirrors, its own
/// mirror, and the region's edges, beyond which unfound zeros may lie.
double gap_of(const Mode& m, std::span<const Mode> all, const Region& g) {
  const double r = util::magnitude(m.z);
  double gap = std::min({r - g.r_in, g.r_out - r, util::magnitude(m.z + 1.0)});
  if (m.z.imag() != 0.0) {
    gap = std::min(gap, 2.0 * std::abs(m.z.imag()));
  }
  const cd along = m.z * std::conj(g.low_ray);
  gap = std::min(gap, along.real() >= 0.0 ? std::abs(along.imag()) : r);
  for (const Mode& o : all) {
    if (&o != &m) {
      gap = std::min({gap, util::magnitude(m.z - o.z), util::magnitude(m.z - std::conj(o.z))});
    }
  }
  if (!(gap > 0.0)) {
    throw SolverError(std::format(
        "refine sizing: the mode at z = {} {}j touches another singularity or the region's edge",
        m.z.real(), m.z.imag()));
  }
  return gap;
}

}  // namespace

void check_unit_order(const AnalyticFn& f_divided, int n_1) {
  // F_a = F (1 - w)^-n_1 winds 0 on the box exactly when n_1
  // is F's winding there, i.e. winding_F(box) - winding_Fa(box) = n_1. F_a
  // carries no pole at z = 1 when n_1 is right, so it is counted at
  // kConfirmBoxSamples, finer than the count of F, against a misread of F
  // (zeros inside the box beside the pole).
  const int left = winding_of(f_divided, kUnitBox, kConfirmBoxSamples).zeros;
  if (left != 0) {
    throw SolverError(std::format(
        "refine sizing: the order at z = 1 counted on its box is {}, but the counted function "
        "with that order divided out still winds {} there (zeros within 2^-20 of z = 1, modes "
        "below about 0.05 1/s, beside the inductors' pole)",
        n_1, left));
  }
}

int divide_unit_order(LoopNetwork& net) {
  const AnalyticFn f = [&net](cd z) { return net.counted(util::divide(1.0, z)); };
  const int n = winding_of(f, kUnitBox, kBoxSamples).zeros;
  net.set_unit_order(n);
  const AnalyticFn fa = [&net](cd z) { return net.counted_audit(util::divide(1.0, z)); };
  check_unit_order(fa, n);
  return n;
}

std::size_t mode_table_bound(const Circuit& c,
                             std::span<const std::unique_ptr<DeviceStore>> devices) {
  if (!c.lines.name.empty()) {
    throw NetlistError(
        std::format("refine sizing: line '{}': a Bergeron line has no refined time step",
                    c.lines.name.front()));
  }
  std::size_t n = c.inductors.g.size() + c.capacitors.g.size();
  for (const char s : c.transformers.series) {
    n += s != 0 ? 1U : 0U;
  }
  for (const std::size_t w : c.coupled_inductors.n) {
    n += w;
  }
  for (const auto& d : devices) {
    if (const LoopModel* model = loop_model_for(*d, LoopUse::States)) {
      n += model->loop_states();
    }
  }
  if (n > kMaxModeTable) {
    throw NetlistError(std::format(
        "refine sizing: the mode table needs {} entries (the reactive states), above its limit "
        "{}",
        n, kMaxModeTable));
  }
  return n;
}

namespace {

/// Whether a and b are the same double pair bit for bit, the identity of
/// the input a cached network read answers.
bool same_bits(cd a, cd b) {
  return std::bit_cast<std::uint64_t>(a.real()) == std::bit_cast<std::uint64_t>(b.real()) &&
         std::bit_cast<std::uint64_t>(a.imag()) == std::bit_cast<std::uint64_t>(b.imag());
}

/// Every store's certified terminals in store order, as the damper
/// certificate numbers them, with each one's store and index there.
std::vector<std::array<int, 3>> certified_terminals(
    std::span<const std::unique_ptr<DeviceStore>> devices,
    std::vector<std::pair<LoopModel*, std::size_t>>& owners) {
  std::vector<std::array<int, 3>> out;
  for (const auto& d : devices) {
    LoopModel* model = d->loop_model();
    if (model == nullptr) {
      continue;
    }
    const std::vector<std::array<int, 3>> t = model->certified_terminals();
    for (std::size_t k = 0; k < t.size(); ++k) {
      owners.emplace_back(model, k);
      out.push_back(t[k]);
    }
  }
  return out;
}

/// A mode's first-order PLL shift over its decay rate,
/// whether it was moved onto the run's loop D_h, D_h's own roots s_+ and
/// conj s_-, their plant limits, the count of its cluster's roots (zero
/// otherwise), and whether the entry is made by the terminal's own damper.
struct PllEffect {
  double over_sigma = 0.0;
  bool moved = false;
  std::array<cd, 2> roots{};
  std::array<cd, 2> limits{};
  std::size_t cluster_roots = 0;  // 2 for a lone mode and its image
  bool stamp_made = false;
};

/// What the sizing keeps of a moved entry for the levels h / r:
/// its terminal, its network mode at h, the roots of D_h in each direction's
/// cluster (in z) and every one of those roots as a ring with its limit.
struct MovedEntry {
  PllTerminal p;
  cd s_net;
  std::array<std::vector<cd>, 2> roots_z;
  std::array<cd, 2> own_z{};  // the ring itself in each direction, in z
  std::vector<char> visible;  // per start of loop_starts: Y_1 sees it
  /// Each direction's member points, 2 j for start j and 2 j + 1
  /// for its image, one per root of the cluster.
  std::array<std::vector<std::size_t>, 2> points;
  std::vector<LoopRing> rings;
};

/// Each port's residue at one mode, per observable, in s.
using Residues = std::vector<std::vector<cd>>;  // [port][observable]

/// One port's earlier rings that take the convolution form on a
/// mode: a flag per ring, and per flagged ring its near member s_n, its
/// zero's offset w from z_k in residue radii and its amplitude A_j.
struct PortPairs {
  std::vector<char> flags;
  std::vector<cd> near;
  std::vector<cd> w;
  std::vector<double> a;
};

/// The near members, in s alone (w = 0), of the earlier rings that
/// can take the convolution form on mode m, a superset of the final pairs.
std::vector<cd> near_in_s(const Mode& m, std::span<const PortBound> pb) {
  std::vector<cd> out;
  for (const PortBound& q : pb) {
    for (const auto& [s_j, a_j] : q.rings) {
      const cd s_n = nearer_member(m.s, s_j);
      if (convolution_form(m.s, s_n, 0.0)) {
        out.push_back(s_n);
      }
    }
  }
  return out;
}

/// The earlier rings of each port that take the convolution form
/// on mode m. `radius` gives m's residue radius; it is asked for only when a
/// ring passes the test in s, so a mode without one runs as before.
std::vector<PortPairs> convolution_pairs(const Mode& m, std::span<const PortBound> pb,
                                         const std::function<double()>& radius, double h_s) {
  std::vector<PortPairs> out(pb.size());
  for (std::size_t p = 0; p < pb.size(); ++p) {
    out[p].flags.assign(pb[p].rings.size(), 0);
    for (std::size_t j = 0; j < pb[p].rings.size(); ++j) {
      const auto& [s_j, a_j] = pb[p].rings[j];
      const cd s_n = nearer_member(m.s, s_j);
      if (!convolution_form(m.s, s_n, 0.0)) {
        continue;
      }
      const cd w = (bilinear_zero(s_n, h_s) - m.z) / radius();
      if (convolution_form(m.s, s_n, util::magnitude(w))) {
        out[p].flags[j] = 1;
        out[p].near.push_back(s_n);
        out[p].w.push_back(w);
        out[p].a.push_back(a_j);
      }
    }
  }
  return out;
}

/// The sizing of one schedule.
class Sizer {
 public:
  explicit Sizer(const SizingInputs& in)
      : in_(in),
        h_(in.c.h),
        net_(in.c, in.devices, certified_terminals(in.devices, owners_), in.klu, in.threads),
        lim_{.max_modes = mode_table_bound(in.c, in.devices),
             .unit_box_rad = kUnitBoxHalfWidth,
             .max_ray_factor = kMaxAuditRayFactor} {
    out_.f_lo_hz = low_frequency_bound_hz(h_, in.run_steps, in.k);
    region_.sectors = search_region(h_, out_.f_lo_hz, kSectors);
    region_.r_in = region_.sectors.front().r_in;
    region_.r_out = region_.sectors.front().r_out;
    region_.low_ray = util::polar(1.0, region_.sectors.front().theta_a_rad);
    out_.scored_probes = in.probes.size();
    rings_.resize(in.events.size());
    for (std::size_t i = 0; i < in.events.size(); ++i) {
      rings_[i].resize(in.events[i].ports.size());
    }
  }

  RefinePolicy run() {
    prepare_rectified();
    std::vector<ScheduledPolicy> sched;
    for (std::size_t i = 0; i < in_.events.size(); ++i) {  // bounded by the schedule
      stamp_replay_gains(in_.events[i].step);
      const std::size_t t = topology_of(in_.events[i].after);
      EventPolicy p;
      out_.events.push_back(size_one(i, t, p));
      sched.push_back({.step = in_.events[i].step, .topology = t, .policy = p});
    }
    const ScheduleWindows w = merge_windows(sched, in_.run_steps, in_.k);
    out_.windows = w.windows;
    out_.in_force = w.in_force;
    for (std::size_t i = 0; i < out_.events.size(); ++i) {
      out_.events[i].r = w.r_at_event[i];
      out_.events[i].m_star = w.m_star[i];
      out_.events[i].decidable = w.decidable[i] != 0;
    }
    return std::move(out_);
  }

 private:
  /// One topology's zeros: the modes, the search's cost and the order of the
  /// full network's alternation zero at z = -1.
  struct Search {
    std::vector<Mode> modes;
    FinderStats stats;
    int nyquist_order = 0;
    bool split = false;
  };

  /// The search on network s (-1 the full one, 0 or 1 a sequence network),
  /// each zero standing for `multiplicity` zeros of det A. Returns
  /// n_s, the box count of the alternation's zero of its counted function.
  int search_network_into(int s, int multiplicity, Search& out) {
    net_.set_sequence(s);
    const AnalyticFn f = [this](cd z) { return net_.counted(util::divide(1.0, z)); };
    // The alternation's zero at z = -1, counted and divided out;
    // read on the counted function deflated by its own count.
    const DeflatedFn deflated = [this](cd z, int j) {
      net_.set_nyquist_order(j);
      return net_.counted(util::divide(1.0, z));
    };
    const int n_s = box_order(deflated, kNyquistBox, kBoxSamples, kConfirmBoxSamples).order;
    if (n_s < 0) {
      throw SolverError(std::format(
          "refine sizing: the counted function winds {} on the box about z = -1, a pole there "
          "that (1 + w)^k_C with k_C {} does not cancel",
          n_s, net_.capacitor_pole_order()));
    }
    net_.set_nyquist_order(n_s);
    // The order at z = 1, the inductors' pole, counted and divided
    // out of the function the audit counts, so its bound sees only zeros.
    FinderLimits lim = lim_;
    lim.unit_order = divide_unit_order(net_);
    // The series RL entries' and the stators' real poles, which the
    // low wedge's winding nets against its zeros.
    lim.real_poles = net_.real_poles();
    FinderStats st;
    const AnalyticFn f_audit = [this](cd z) { return net_.counted_audit(util::divide(1.0, z)); };
    for (Mode m : find_modes(f, f_audit, region_.sectors, h_, lim, &st)) {
      m.multiplicity *= multiplicity;
      out.modes.push_back(m);
    }
    out.stats.newton_failures += st.newton_failures;
    out.stats.clusters += st.clusters;
    out.stats.multi_evaluations += st.multi_evaluations;
    out.stats.recounts += st.recounts;
    out.stats.audit_evaluations += st.audit_evaluations;
    out.stats.audit_repairs += st.audit_repairs;
    out.stats.audit_ray_factor = std::max(out.stats.audit_ray_factor, st.audit_ray_factor);
    return n_s;
  }

  Search search_network(int s, int multiplicity) {
    Search out;
    out.nyquist_order = search_network_into(s, multiplicity, out);
    return out;
  }

  /// A block-circulant network searched on A_1 (each zero double in
  /// det A) and A_0. Each counted function carries (1 + w)^k_C, k_C the full
  /// network's capacitor rank, which bounds either sequence's pole order
  /// at z = -1, so the full network's alternation order is
  /// m_-1 = n_0 + 2 n_1 - 2 k_C.
  Search search_sequences() {
    Search out;
    out.split = true;
    const int n1 = search_network_into(1, 2, out);
    const int n0 = search_network_into(0, 1, out);
    out.nyquist_order = n0 + (2 * n1) - (2 * net_.capacitor_pole_order());
    if (out.nyquist_order < 0) {
      throw SolverError(std::format(
          "refine sizing: the sequence networks' zeros at z = -1 ({} and {} with k_C {}) give a "
          "negative order for the full network",
          n0, n1, net_.capacitor_pole_order()));
    }
    net_.set_sequence(-1);
    net_.set_nyquist_order(out.nyquist_order);
    return out;
  }

  /// The topology's index, searched when first met.
  std::size_t topology_of(const std::vector<char>& after) {
    // The loop network stamps the gains in force, so a topology is
    // its switch states and those gains.
    const std::pair<std::vector<char>, std::vector<std::vector<double>>> key{after,
                                                                             all_loop_gains()};
    const auto it = std::ranges::find(keys_, key);
    if (it != keys_.end()) {
      return static_cast<std::size_t>(it - keys_.begin());
    }
    net_.set_switches(after);
    const std::size_t f0 = net_.factorisations();
    const std::size_t b0 = net_.pivot_fallbacks();
    const double t0 = in_.clock_s();
    Search found;
    // A network with no reactive state has no mode to search for.
    if (lim_.max_modes > 0) {
      found = net_.has_phase_triples() && net_.circulant_at(util::divide(1.0, kCirculantProbe))
                  ? search_sequences()
                  : search_network(-1, 1);
      check_alternation_order(found.nyquist_order);
    }
    modes_.push_back(merge_close(found.modes));
    const std::vector<Mode> network = modes_.back();
    const std::vector<PllEffect> pll = apply_pll_paths(modes_.back());
    out_.topologies.push_back(topology_cost(found, network, pll, f0, b0, t0));
    keys_.push_back(key);
    return keys_.size() - 1;
  }

  /// The box count against the structure;
  /// an open switch's leakage adds up to one real zero per
  /// component it alone keeps from being free.
  void check_alternation_order(int nyquist_order) const {
    const int lo = net_.alternation_order();
    const int hi = net_.alternation_order_without_open_switches();
    if (nyquist_order < lo || nyquist_order > hi) {
      throw SolverError(std::format(
          "refine sizing: the alternation's zero at z = -1 counts {} on its box, the network's "
          "structure gives {} ({} with the open switches removed; a zero within 2^-13 of z = -1, "
          "or a structure the rule does not read)",
          nyquist_order, lo, hi));
    }
  }

  /// One topology's search cost and mode list, from the factorisation and
  /// pivot-fallback counts `f0`, `b0` and the clock `t0` before it.
  [[nodiscard]] RefineTopology topology_cost(const Search& found, const std::vector<Mode>& network,
                                             const std::vector<PllEffect>& pll, std::size_t f0,
                                             std::size_t b0, double t0) const {
    RefineTopology cost{.modes = modes_.back().size(),
                        .newton_failures = found.stats.newton_failures,
                        .factorisations = net_.factorisations() - f0,
                        .mode_table = lim_.max_modes,
                        .nyquist_order = static_cast<std::size_t>(found.nyquist_order),
                        .multi_evaluations = found.stats.multi_evaluations,
                        .recounts = found.stats.recounts,
                        .sequence_split = found.split,
                        .audit_evaluations = found.stats.audit_evaluations,
                        .pivot_fallbacks = net_.pivot_fallbacks() - b0,
                        .mode_list = {},
                        .wall_s = in_.clock_s() - t0};
    for (std::size_t k = 0; k < modes_.back().size(); ++k) {
      const Mode& m = modes_.back()[k];
      cost.zeros += static_cast<std::size_t>(m.multiplicity);
      cost.clustered += m.multiplicity > 1 ? 1U : 0U;
      if (!m.conjugate) {
        cost.mode_list.push_back({.f_hz = m.f_hz,
                                  .sigma_1_s = m.sigma_1_s,
                                  .z_abs = util::magnitude(m.z_run),
                                  .multiplicity = m.multiplicity,
                                  .pll_shift_over_sigma = pll[k].over_sigma,
                                  .pll_moved = pll[k].moved,
                                  .network_f_hz = network[k].f_hz,
                                  .network_sigma_1_s = network[k].sigma_1_s,
                                  .loop_roots_1_s = pll[k].roots,
                                  .loop_cluster_roots = pll[k].cluster_roots,
                                  .plant_roots_1_s = pll[k].limits,
                                  .stamp_made = pll[k].stamp_made});
      }
    }
    return cost;
  }

  /// The probes' phase nodes (three per probe, in pu of the base), then the
  /// next event's ports: the current of a switch closed now, the voltage
  /// across one open now.
  std::vector<Observable> observables(std::size_t i) const {
    std::vector<Observable> out;
    for (const ScoredBus& p : in_.probes) {
      for (const int node : p.nodes) {
        out.push_back({.a = node, .b = -1, .scale = 1.0 / p.base_v});
      }
    }
    if (i + 1 < in_.events.size()) {
      const SizingEvent& e = in_.events[i];
      for (const SwitchPort& q : in_.events[i + 1].ports) {
        const bool closed = e.after[q.index] != 0;
        out.push_back({.a = q.a, .b = q.b, .scale = closed ? q.g_on_s : 1.0});
      }
    }
    for (const std::size_t m : rectified_) {  // after the ports
      for (const int node : machines_[m].nodes) {
        out.push_back({.a = node, .b = -1, .scale = 1.0 / machines_[m].base_v});
      }
    }
    return out;
  }

  /// The index of the first rectified input's observable at event i.
  std::size_t rectified_offset(std::size_t i) const {
    const std::size_t next = i + 1 < in_.events.size() ? in_.events[i + 1].ports.size() : 0;
    return (3 * in_.probes.size()) + next;
  }

  /// The run's machines, the ones whose regulator reads |v|, and
  /// per event their coefficient C_i = w_b (T_end - t_e) max |S_i| / (2
  /// H_tot) [rad per pu s], the max over the event's post-event topology and
  /// every later one's, with |V1_i| [pu] on the event's own.
  void prepare_rectified() {
    machines_ = run_machines(in_.devices, phasor_tan_half(h_, in_.f0_hz));
    double two_h = 0.0;
    for (std::size_t m = 0; m < machines_.size(); ++m) {
      two_h += machines_[m].two_h_sys_s;
      if (machines_[m].rectified) {
        rectified_.push_back(m);
      }
    }
    if (rectified_.empty()) {
      return;
    }
    if (!(two_h > 0.0)) {
      throw Error("size_schedule: needs the machines' inertia (2 H on the system base > 0)");
    }
    const std::size_t n = in_.events.size();
    std::vector<std::vector<double>> s(n);
    v1_.assign(n, {});
    for (std::size_t i = 0; i < n; ++i) {  // bounded by the schedule
      BiasSensitivity b =
          bias_sensitivity(in_.c, in_.net, in_.f0_hz, in_.stamps, in_.events[i].after, machines_);
      s[i] = std::move(b.s_pu);
      v1_[i] = std::move(b.v1_pu);
    }
    coi_.assign(n, std::vector<double>(rectified_.size(), 0.0));
    const double w_b = 2.0 * std::numbers::pi * in_.f0_hz;
    for (std::size_t q = 0; q < rectified_.size(); ++q) {
      double s_max = 0.0;
      for (std::size_t i = n; i-- > 0;) {  // bounded by the schedule
        s_max = std::max(s_max, s[i][rectified_[q]]);
        const double t_rem = static_cast<double>(in_.run_steps - in_.events[i].step) * h_;
        coi_[i][q] = w_b * t_rem * s_max / two_h;
      }
    }
  }

  /// sum_i C_i B_k,i over b_acc for mode m at event i (P), B at the largest
  /// phase's amplitude, and with a pair in the convolution
  /// form (near not empty) alpha from the ring and regular parts a and the
  /// secular coefficient b, with S the secular
  /// tail's beta. P = +inf for a ring at a rectified input that
  /// does not decay (its bias has no finite integral).
  struct BiasCoefficients {
    double p = 0.0;
    double s = 0.0;
  };
  BiasCoefficients bias_coefficients(std::size_t i, const Mode& m, const Residues& r,
                                     std::span<const double> u, std::span<const PortPairs> pairs,
                                     const std::vector<std::vector<cd>>& regular, std::size_t n_obs,
                                     std::span<const cd> near) const {
    BiasCoefficients sum;
    const std::size_t first = rectified_offset(i);
    for (std::size_t q = 0; q < rectified_.size(); ++q) {
      double a = 0.0;
      double b = 0.0;
      for (std::size_t j = 0; j < 3; ++j) {
        const std::size_t o = first + (3 * q) + j;
        a = std::max(a, amplitude(r, u, o) + regular_amplitude(pairs, regular, n_obs, o));
        b = std::max(b, secular_amplitude(r, pairs, o));
      }
      if (a == 0.0 && b == 0.0) {
        continue;
      }
      if (!(m.sigma_1_s > 0.0)) {
        return {.p = std::numeric_limits<double>::infinity(), .s = 0.0};
      }
      const double v1 = v1_[i][rectified_[q]];
      if (near.empty()) {
        sum.p += coi_[i][q] * bias_integral_bound(a, m.s, v1);
        continue;
      }
      if (!(v1 > 0.0)) {
        throw Error(std::format("size_schedule: needs a terminal voltage (V {} pu)", v1));
      }
      const ConfluentNorm c = confluent_norm(a, b, m.s, near);
      sum.p += coi_[i][q] * c.alpha * c.alpha / v1;
      sum.s += coi_[i][q] * c.beta * c.beta / v1;
    }
    return {.p = sum.p / in_.k.b_acc, .s = sum.s / in_.k.b_acc};
  }

  /// The port's unit injection: g_on (e_a - e_b) per volt for a
  /// closing, e_a - e_b per ampere for an opening.
  std::vector<cd> port_rhs(const SwitchPort& p) const {
    std::vector<cd> b(net_.unknowns());
    const double g = p.closing ? p.g_on_s : 1.0;
    if (p.a >= 0) {
      b[static_cast<std::size_t>(p.a)] += g;
    }
    if (p.b >= 0) {
      b[static_cast<std::size_t>(p.b)] -= g;
    }
    return b;
  }

  /// Each port's residues at m on the circle of `radius`, and the regular
  /// part Z_-k at each of its convolved pairs, [port][pair * obs + o].
  Residues residues(const Mode& m, double radius, const SizingEvent& e,
                    std::span<const Observable> obs, std::span<const PortPairs> pairs,
                    std::vector<std::vector<cd>>& regular) {
    Residues out(e.ports.size(), std::vector<cd>(obs.size()));
    regular.assign(e.ports.size(), {});
    std::vector<cd> x(net_.unknowns());
    for (std::size_t p = 0; p < e.ports.size(); ++p) {
      const std::vector<cd> b = port_rhs(e.ports[p]);
      const VectorFn sample = [&](cd z, std::span<cd> v) {
        net_.solve_at(util::divide(1.0, z), b, x);
        for (std::size_t o = 0; o < obs.size(); ++o) {
          v[o] = observe(obs[o], x);
        }
      };
      regular[p].resize(pairs[p].w.size() * obs.size());
      residues_and_regular_z(sample, m.z, radius, pairs[p].w, out[p], regular[p]);
      for (cd& r : out[p]) {
        r = residue_s(r, m.z, h_);
      }
    }
    return out;
  }

  /// Each mode's first-order shift by the inverters' PLL
  /// paths over its decay rate, the larger of z_k's and conj z_k's (returned
  /// per mode). An excited mode moved by more than 1 % of its decay rate is
  /// sized on the run's loop D_h instead of the network's mode, and kept in
  /// moved_ for the levels h / r.
  std::vector<PllEffect> apply_pll_paths(std::vector<Mode>& modes) {
    std::vector<PllEffect> out(modes.size());
    moved_.emplace_back(modes.size());
    network_.push_back(modes);
    if (owners_.empty()) {
      return out;
    }
    const std::vector<Mode> network = modes;
    std::vector<cd> r_z(owners_.size());
    std::vector<cd> y(owners_.size());
    std::vector<double> per(owners_.size(), 0.0);
    std::vector<double> worst(owners_.size(), 0.0);
    for (std::size_t k = 0; k < modes.size(); ++k) {
      const double radius = kResidueFraction * gap_of(network[k], network, region_);
      std::ranges::fill(worst, 0.0);
      for (const cd z : {network[k].z, std::conj(network[k].z)}) {
        out[k].over_sigma =
            std::max(out[k].over_sigma, pll_shift(z, radius, r_z, y, per) / network[k].sigma_1_s);
        for (std::size_t t = 0; t < per.size(); ++t) {
          worst[t] = std::max(worst[t], per[t]);
        }
      }
      // Only an entry the sizing excites is
      // moved. A conjugate entry is the mirror of a listed mode, moved in
      // its place; a real one (f = 0) is read by no part of the policy.
      if (out[k].over_sigma > kPllShiftFraction && excited_by_sizing(network[k])) {
        const double over = out[k].over_sigma;
        out[k] = move_mode(modes[k], network, worst, y, moved_.back()[k]);
        out[k].over_sigma = over;
      }
    }
    return out;
  }

  /// The zeros of Y_1 the sizing knows, in z at step h_s: every
  /// network mode that is not a mirror entry and its mirror (a real
  /// mode is its own).
  static std::vector<cd> loop_starts(std::span<const Mode> network, double h_s) {
    std::vector<cd> out;
    for (const Mode& o : network) {
      if (o.conjugate) {
        continue;
      }
      out.push_back(bilinear_zero(o.s, h_s));
      if (o.s.imag() != 0.0) {
        out.push_back(bilinear_zero(std::conj(o.s), h_s));
      }
    }
    return out;
  }

  /// Whether Y_1 without terminal p's own damper has no zero on
  /// the first sector about z_k, the entry then being made by that damper.
  bool stamp_made(const PllTerminal& p, cd z_k, std::span<const cd> starts, std::span<cd> y) {
    const LoopSector q = loop_sector(net_, p, z_k, starts, y);
    std::vector<double> g = p.store->loop_gains();
    const std::vector<double> kept = g;
    g.at(p.local) = 0.0;
    owner(p)->set_loop_gains(g);
    const int n = positive_zeros(net_, q);
    owner(p)->set_loop_gains(kept);
    return n == 0;
  }

  /// Each direction's member points, the starts the terminal sees
  /// and their images that lie in its cluster's sector: one per zero of
  /// Y_a Y_b there, so as many as the cluster's roots; SolverError otherwise.
  static void member_points(MovedEntry& e, std::span<const cd> starts,
                            std::span<const LoopSector> sectors) {
    for (std::size_t br = 0; br < 2; ++br) {
      e.points.at(br) = points_in(e.p, sectors[br], starts, e.visible, e.roots_z.at(br).size());
    }
  }

  /// Where Newton on the plant's D_c starts for root z of D_h: the
  /// root's offset from its nearest start carried to that start's continuous
  /// place. A zero z_j of Y_a is at s_j in both; its image z_j e^{2 j phi} is
  /// at s_j + 2 j w_b in D_c (the frame rotation is exact in z, not in s).
  /// The label is root z's; the offset is that of z_free, z
  /// continued to the loop without dampers.
  cd limit_start(const MovedEntry& e, std::size_t br, cd z, cd z_free,
                 std::span<const cd> starts) const {
    const cd rot = discrete_form(e.p)(z).w_b * z;
    const std::size_t code = label_of(z, starts, e.points.at(br), rot);
    const cd at = starts[code / 2];
    const cd s_j = bilinear_mode(at, h_);
    if (code % 2 == 0) {
      return bilinear_mode(z_free, h_);
    }
    const cd image = s_j + (s_j - e.p.store->pll_continuous(e.p.local, s_j).s_b);
    return image + (bilinear_mode(z_free, h_) - bilinear_mode(at * rot, h_));
  }

  /// Every store's loop gains `kept` times `scale`.
  void set_scaled_loop_gains(const std::vector<std::vector<double>>& kept, double scale) {
    for (std::size_t i = 0; i < in_.devices.size(); ++i) {
      std::vector<double> g = kept[i];
      for (double& x : g) {
        x *= scale;
      }
      if (LoopModel* model = in_.devices[i]->loop_model()) {
        model->set_loop_gains(g);
      }
    }
  }

  /// Every ring's plant limit, with every terminal's damper stamp out of the
  /// loop network; the limit is read from the ring continued
  /// to that loop.
  void plant_limits(MovedEntry& e, std::span<const cd> starts) {
    const std::vector<std::vector<double>> kept = all_loop_gains();
    for (std::size_t br = 0; br < 2; ++br) {
      for (const cd z : e.roots_z.at(br)) {
        const cd z_free = damper_free_root(
            net_, e.p, z, [&](double scale) { set_scaled_loop_gains(kept, scale); });
        e.rings.push_back({.s_h = bilinear_mode(z, h_),
                           .s_inf = plant_limit(net_, e.p, limit_start(e, br, z, z_free, starts))});
      }
    }
    set_all_loop_gains(kept);
  }

  /// Mode m on the run's loop D_h at the terminal with the largest
  /// first-order shift (`shift`, per terminal [1/s]), from z_k and from
  /// conj z_k, each with its cluster; the slowest decay and the highest
  /// frequency over both clusters' roots. A mode its terminal's own damper
  /// makes is not moved.
  PllEffect move_mode(Mode& m, std::span<const Mode> network, std::span<const double> shift,
                      std::span<cd> y, std::optional<MovedEntry>& keep) {
    const auto top = std::ranges::max_element(shift);
    const auto t = static_cast<std::size_t>(top - shift.begin());
    const double rest = std::accumulate(shift.begin(), shift.end(), 0.0) - *top;
    if (rest > kPllShiftFraction * m.sigma_1_s) {
      throw SolverError(std::format(
          "refine sizing: the mode at {:.6g} Hz, sigma {:.6g} 1/s is moved by {:.3g} 1/s by "
          "inverters other than the one D_k is solved at, above {} of its decay rate; the "
          "several-terminal D_k is not built",
          m.f_hz, m.sigma_1_s, rest, kPllShiftFraction));
    }
    const PllTerminal p{.store = owners_[t].first, .local = owners_[t].second, .t = t};
    const std::vector<cd> starts = loop_starts(network, h_);
    if (stamp_made(p, m.z, starts, y)) {
      return {.stamp_made = true};
    }
    MovedEntry e{
        .p = p, .s_net = m.s, .roots_z = {}, .own_z = {}, .visible = {}, .points = {}, .rings = {}};
    std::array<LoopSector, 2> sectors{};
    PllEffect out{.moved = true};
    double sigma = std::numeric_limits<double>::infinity();
    double w = 0.0;
    for (std::size_t br = 0; br < 2; ++br) {
      const LoopMode lm = loop_mode(net_, p, br == 0 ? m.z : std::conj(m.z), starts, y);
      e.roots_z.at(br) = lm.roots;
      e.own_z.at(br) = lm.root;
      sectors.at(br) = lm.sector;
      out.roots.at(br) = bilinear_mode(br == 0 ? lm.root : std::conj(lm.root), h_);
      out.cluster_roots = std::max(out.cluster_roots, lm.roots.size());
      for (const cd z : lm.roots) {
        sigma = std::min(sigma, -bilinear_mode(z, h_).real());
        w = std::max(w, std::abs(bilinear_mode(z, h_).imag()));
      }
    }
    e.visible =
        visible_starts(net_, p, starts, sectors, std::vector<char>(starts.size(), kUntested));
    member_points(e, starts, sectors);
    plant_limits(e, starts);
    out.limits = {limit_of(e, out.roots[0]), std::conj(limit_of(e, std::conj(out.roots[1])))};
    m.sigma_1_s = sigma;
    m.s = {-sigma, w};
    m.f_hz = w / (2.0 * std::numbers::pi);
    m.z_run = bilinear_zero(m.s, h_);
    keep = std::move(e);
    return out;
  }

  /// The limit of ring s_h of e.
  static cd limit_of(const MovedEntry& e, cd s_h) {
    const auto it = std::ranges::min_element(
        e.rings, {}, [&](const LoopRing& g) { return util::magnitude(g.s_h - s_h); });
    return it->s_inf;
  }

  /// The store that owns terminal p, writable.
  LoopModel* owner(const PllTerminal& p) const {
    const auto it = std::ranges::find_if(in_.devices,
                                         [&](const auto& d) { return d->loop_model() == p.store; });
    if (it == in_.devices.end()) {
      throw Error("refine sizing: a certified terminal's store is not among the devices");
    }
    return (*it)->loop_model();
  }

  /// Every store's loop gains, by store.
  std::vector<std::vector<double>> all_loop_gains() const {
    std::vector<std::vector<double>> out;
    for (const auto& d : in_.devices) {
      const LoopModel* model = d->loop_model();
      out.push_back(model != nullptr ? model->loop_gains() : std::vector<double>{});
    }
    return out;
  }

  void set_all_loop_gains(const std::vector<std::vector<double>>& g) {
    for (std::size_t i = 0; i < in_.devices.size(); ++i) {
      if (LoopModel* model = in_.devices[i]->loop_model()) {
        model->set_loop_gains(g[i]);
      }
    }
  }

  /// The gains the replay had in force after the event at `step`,
  /// stamped in every store's loop.
  void stamp_replay_gains(std::size_t step) {
    for (const auto& d : in_.devices) {
      LoopModel* model = d->loop_model();
      if (model != nullptr && !model->certified_terminals().empty()) {
        model->set_loop_gains(model->replay_gains(step));
      }
    }
  }

  /// The start point nearest z among every start and its image
  /// (2 j + 1 for start j's image), the label a root keeps across steps.
  static std::size_t label_of(cd z, std::span<const cd> starts, std::span<const std::size_t> points,
                              cd rot) {
    std::size_t best = points.front();
    double gap = std::numeric_limits<double>::infinity();
    for (const std::size_t code : points) {
      const cd at = code % 2 == 0 ? starts[code / 2] : starts[code / 2] * rot;
      if (util::magnitude(z - at) < gap) {
        gap = util::magnitude(z - at);
        best = code;
      }
    }
    return best;
  }

  [[noreturn]] void refuse_level(cd s_h, unsigned r, std::string_view why) const {
    throw SolverError(std::format(
        "refine sizing: the ring at s = ({:.6g}, {:.6g}) 1/s at h has no ring of its own at "
        "h / {}: {}",
        s_h.real(), s_h.imag(), r, why));
  }

  /// Entry e's rings at h / r on `ln`. Each
  /// direction's cluster is counted about the zero of det A_1 at h / r;
  /// its roots are matched one to one to the roots at h by the
  /// start each lies nearest (a zero of Y_1 or its image, the image a
  /// rotation in z at each step, so no fixed map in s carries it), and the
  /// ring's own root, continued by Newton from T_{h/r}^-1(T_h(z_h)), must be
  /// the one matched to it. Any other outcome is a SolverError.
  std::vector<cd> level_rings(LoopNetwork& ln, const MovedEntry& e, std::span<const cd> starts_h,
                              std::span<const cd> starts, unsigned r, std::span<cd> y) const {
    const double h_r = h_ / static_cast<double>(r);
    std::vector<cd> out;
    for (std::size_t br = 0; br < 2; ++br) {
      const cd s_k = br == 0 ? e.s_net : std::conj(e.s_net);
      const cd own_h = bilinear_zero(s_k, h_);
      const cd z0 = positive_zero(ln, bilinear_zero(s_k, h_r));
      std::vector<cd> at_r(starts.begin(), starts.end());
      for (std::size_t j = 0; j < starts_h.size(); ++j) {
        at_r[j] = starts_h[j] == own_h ? z0 : at_r[j];
      }
      const MemberRoots lm = member_roots(ln, e.p, z0, starts, at_r, e.visible, e.points.at(br), y);
      const cd rot_r = discrete_form(e.p)(z0).w_b * z0;
      cd rot_h{1.0, 0.0};
      for (unsigned i = 0; i < r; ++i) {  // bounded: r <= r_cap; phi_h = r phi_r
        rot_h *= rot_r;
      }
      const std::vector<cd>& roots_h = e.roots_z.at(br);
      std::vector<std::size_t> labels_r;
      for (const cd z : lm.roots) {
        labels_r.push_back(label_of(z, at_r, lm.points, rot_r));
      }
      const cd own = loop_root(ln, e.p, bilinear_zero(bilinear_mode(e.own_z.at(br), h_), h_r));
      for (const cd z_h : roots_h) {
        const std::size_t label = label_of(z_h, starts_h, e.points.at(br), rot_h);
        const auto it = std::ranges::find(labels_r, label);
        if (it == labels_r.end() || std::ranges::count(labels_r, label) != 1) {
          refuse_level(bilinear_mode(z_h, h_), r,
                       "no root of the cluster there lies by its start alone");
        }
        const cd z = lm.roots[static_cast<std::size_t>(it - labels_r.begin())];
        if (z_h == e.own_z.at(br) && util::magnitude(z - own) > kDistinct * util::magnitude(z)) {
          refuse_level(bilinear_mode(z_h, h_), r, "Newton continues it to another root");
        }
        out.push_back(bilinear_mode(z, h_r));
      }
    }
    return out;
  }

  /// The rings at h / r of every moved entry of topology t, the
  /// window's gains certified first (in_.at_level), cached per (t, r).
  const std::vector<std::vector<cd>>& level_of(std::size_t i, std::size_t t, unsigned r) {
    const auto key = std::make_pair(t, r);
    if (const auto it = level_cache_.find(key); it != level_cache_.end()) {
      return it->second;
    }
    if (!in_.at_level) {
      throw Error("size_schedule: SizingInputs::at_level is required with certified terminals");
    }
    const double h_r = h_ / static_cast<double>(r);
    std::vector<std::vector<cd>> out(modes_[t].size());
    const double t0 = in_.clock_s();
    in_.at_level(in_.events[i].step, in_.events[i].after, r, [&](LoopNetwork& ln) {
      const std::size_t f0 = ln.factorisations();
      // The mode table is found at h; its zeros at h / r are det A_1's
      // there, which T_{h/r}^-1 T_h only predicts.
      const std::vector<cd> starts = level_starts(ln, loop_starts(network_[t], h_r));
      const std::vector<cd> starts_h = loop_starts(network_[t], h_);
      std::vector<cd> y(owners_.size());
      for (std::size_t k = 0; k < out.size(); ++k) {
        if (moved_[t][k]) {
          out[k] = level_rings(ln, *moved_[t][k], starts_h, starts, r, y);
        }
      }
      level_cost_.factorisations += ln.factorisations() - f0;
    });
    ++level_cost_.levels;
    level_cost_.wall_s += in_.clock_s() - t0;
    return level_cache_.emplace(key, std::move(out)).first->second;
  }

  /// sum_t |R_s P_a Y_b / (Y_b - P_b)| at z, each terminal's term into
  /// `per`: the residues of every terminal's Z_1 = 1 / Y_1 by the eight points,
  /// then P_a, P_b and Y_b.
  double pll_shift(cd z, double radius, std::span<cd> r_z, std::span<cd> y, std::span<double> per) {
    const VectorFn sample = [&](cd p, std::span<cd> v) {
      net_.admittances(util::divide(1.0, p), y, true);
      for (std::size_t t = 0; t < v.size(); ++t) {
        v[t] = util::divide(1.0, y[t]);
      }
    };
    residues_z(sample, z, radius, r_z);
    double sum = 0.0;
    // terminals that share a w_b read Y_1 from one solve; y holds
    // every terminal's value at w_b and nothing below changes the network.
    std::optional<cd> solved_w;
    for (std::size_t t = 0; t < owners_.size(); ++t) {
      const LoopModel::PllTerms p =
          owners_[t].first->pll_terms(owners_[t].second, util::divide(1.0, z));
      if (!solved_w || !same_bits(*solved_w, p.w_b)) {
        net_.admittances(p.w_b, y, true);
        solved_w = p.w_b;
      }
      const cd y_b = y[t];
      per[t] = util::magnitude(residue_s(r_z[t], z, h_) * p.p_a * util::divide(y_b, y_b - p.p_b));
      sum += per[t];
    }
    return sum;
  }

  /// 2 sum_e |R_k,o,e| |U_e(s_k)| at observable o.
  static double amplitude(const Residues& r, std::span<const double> u, std::size_t o) {
    double sum = 0.0;
    for (std::size_t p = 0; p < r.size(); ++p) {
      sum += util::magnitude(r[p][o]) * u[p];
    }
    return 2.0 * sum;
  }

  /// sum_e sum_j A_j |Z_-k,e,o(z_n,j)|, the regular part's ring.
  static double regular_amplitude(std::span<const PortPairs> pairs,
                                  const std::vector<std::vector<cd>>& regular, std::size_t n_obs,
                                  std::size_t o) {
    double sum = 0.0;
    for (std::size_t p = 0; p < pairs.size(); ++p) {
      for (std::size_t j = 0; j < pairs[p].a.size(); ++j) {
        sum += pairs[p].a[j] * util::magnitude(regular[p][(j * n_obs) + o]);
      }
    }
    return sum;
  }

  /// b_o = sum_e |R_k,o,e| sum_j A_j, the secular term's coefficient.
  static double secular_amplitude(const Residues& r, std::span<const PortPairs> pairs,
                                  std::size_t o) {
    double sum = 0.0;
    for (std::size_t p = 0; p < pairs.size(); ++p) {
      double a = 0.0;
      for (const double a_j : pairs[p].a) {
        a += a_j;
      }
      sum += util::magnitude(r[p][o]) * a;
    }
    return sum;
  }

  /// The two cases the convolution form does not cover.
  static void refuse_pairs(const Mode& m, bool moved, bool carried) {
    if (moved || carried) {
      throw SolverError(std::format(
          "refine sizing: an earlier ring takes the convolution form on mode s = ({:.6g}, "
          "{:.6g}) 1/s, whose {} is not derived",
          m.s.real(), m.s.imag(),
          moved ? "entry the PLL paths move" : "ring carried to a later event"));
    }
  }

  struct ProbeGains {
    double ga = 0.0;
    double gt = 0.0;
    std::size_t read = 0;
  };
  RefineEventPolicy size_one(std::size_t i, std::size_t t, EventPolicy& policy);
  ProbeGains probe_gains(const Mode& m, const Residues& r, std::span<const double> u,
                         std::span<const PortPairs> pairs,
                         const std::vector<std::vector<cd>>& regular, std::size_t n_obs) const;
  void ring_to_next_event(std::size_t i, const Mode& m, const Residues& r,
                          std::span<const double> u);
  void excite(std::size_t i, std::size_t k, std::span<const PortBound> pb,
              std::vector<ExcitedMode>& excited, RefineEventPolicy& ev);
  void inner_term(std::size_t i, std::span<const PortBound> pb, RefineEventPolicy& ev);

  const SizingInputs& in_;
  /// Each certified terminal's store and its index there.
  std::vector<std::pair<LoopModel*, std::size_t>> owners_;
  double h_;
  LoopNetwork net_;
  FinderLimits lim_;
  Region region_;
  std::vector<std::pair<std::vector<char>, std::vector<std::vector<double>>>> keys_;
  std::vector<std::vector<Mode>> modes_;
  /// rings_[i][p]: the earlier rings (s_j, A_j) at event i's port p.
  std::vector<std::vector<std::vector<std::pair<cd, double>>>> rings_;
  RefinePolicy out_;
  /// The run's machines, the indices of the rectified ones, and per
  /// event C_i (by rectified index) and |V1| (by machine index).
  std::vector<MachineTerminal> machines_;
  std::vector<std::size_t> rectified_;
  std::vector<std::vector<double>> coi_;
  std::vector<std::vector<double>> v1_;
  /// Each topology's moved entries by mode-table index, the rings
  /// at h / r per (topology, r) and per entry, and the levels' cost since
  /// the event in sizing began.
  std::vector<std::vector<std::optional<MovedEntry>>> moved_;
  std::vector<std::vector<Mode>> network_;  // each topology's table before any move
  std::map<std::pair<std::size_t, unsigned>, std::vector<std::vector<cd>>> level_cache_;
  struct LevelCost {
    std::size_t levels = 0;
    std::size_t factorisations = 0;
    double wall_s = 0.0;
  } level_cost_;
};

RefineEventPolicy Sizer::size_one(std::size_t i, std::size_t t, EventPolicy& policy) {
  const SizingEvent& e = in_.events[i];
  net_.set_switches(e.after);
  const std::size_t f0 = net_.factorisations();
  const double t0 = in_.clock_s();
  RefineEventPolicy ev{
      .step = e.step, .topology = t, .ports = e.ports.size(), .rectified = rectified_.size()};
  const std::vector<double> i_sym = port_amplitudes(in_.c, in_.net, in_.f0_hz, in_.stamps, e);
  // The run's first event sits in the steady state (no offset, no
  // ring); a later one takes I_dc = I_sym and the previous event's rings.
  std::vector<PortBound> pb;
  for (std::size_t p = 0; p < e.ports.size(); ++p) {
    pb.push_back({.i_sym = i_sym[p], .i_dc = i == 0 ? 0.0 : i_sym[p], .rings = rings_[i][p]});
    ev.earlier_rings += rings_[i][p].size();
  }
  std::vector<ExcitedMode> excited;
  level_cost_ = {};
  for (std::size_t k = 0; k < modes_[t].size(); ++k) {  // bounded by the mode table
    if (excited_by_sizing(modes_[t][k])) {
      excite(i, k, pb, excited, ev);
    }
  }
  policy = size_event(excited, h_, in_.run_steps, in_.k);
  ev.levels = level_cost_.levels;
  ev.level_factorisations = level_cost_.factorisations;
  ev.level_wall_s = level_cost_.wall_s;
  ev.r_need = policy.r_need;
  ev.window_steps = policy.window_steps;
  ev.undamped = policy.undamped;
  ev.sized = excited.size();
  ev.unrefined = policy.unrefined;
  inner_term(i, pb, ev);
  ev.factorisations = net_.factorisations() - f0;
  ev.wall_s = in_.clock_s() - t0;
  return ev;
}

/// Mode m of event i: its G a at the scored probes when it can fail,
/// and its ring at the next event's ports.
void Sizer::excite(std::size_t i, std::size_t k, std::span<const PortBound> pb,
                   std::vector<ExcitedMode>& excited, RefineEventPolicy& ev) {
  const Mode& m = modes_[ev.topology][k];
  const std::optional<MovedEntry>& moved = moved_[ev.topology][k];
  std::optional<double> radius;
  const auto radius_of = [&] {
    if (!radius) {
      radius = kResidueFraction * gap_of(m, modes_[ev.topology], region_);
    }
    return *radius;
  };
  const bool next = i + 1 < in_.events.size();
  // The test in s bounds w* from above, so a mode it leaves unsized needs
  // no residue circle (the order of the steps).
  // With a rectified input every mode carries a bias to size.
  if (!moved.has_value() && !next && rectified_.empty() &&
      !needs_sizing_rad(convolved_frequency_rad_s(m, near_in_s(m, pb)), h_, in_.run_steps, in_.k)) {
    return;
  }
  const std::vector<PortPairs> pairs = convolution_pairs(m, pb, radius_of, h_);
  std::vector<cd> near;
  for (const PortPairs& q : pairs) {
    near.insert(near.end(), q.near.begin(), q.near.end());
  }
  // A moved entry's drift has its own terms; size_event decides.
  // With a rectified input every mode carries a bias to size.
  const bool sized =
      moved.has_value() ||
      needs_sizing_rad(convolved_frequency_rad_s(m, near), h_, in_.run_steps, in_.k) ||
      !rectified_.empty();
  if (!sized && !next) {
    return;
  }
  refuse_pairs(m, !near.empty() && moved.has_value(), !near.empty() && next);
  const SizingEvent& e = in_.events[i];
  const std::vector<Observable> obs = observables(i);
  std::vector<std::vector<cd>> regular;
  const Residues r = residues(m, radius_of(), e, obs, pairs, regular);
  const double w0 = 2.0 * std::numbers::pi * in_.f0_hz;
  std::vector<double> u;
  for (std::size_t p = 0; p < pb.size(); ++p) {
    u.push_back(port_bound(pb[p], m.s, w0, pairs[p].flags));
  }
  if (sized) {
    const ProbeGains pg = probe_gains(m, r, u, pairs, regular, obs.size());
    const BiasCoefficients bias =
        rectified_.empty() ? BiasCoefficients{}
                           : bias_coefficients(i, m, r, u, pairs, regular, obs.size(), near);
    ExcitedMode x{.mode = m,
                  .ga_over_b = pg.ga,
                  .read_steps = pg.read,
                  .bias_coeff_over_b = bias.p,
                  .bias_secular_over_b = bias.s,
                  .rings = {},
                  .levels = {},
                  .gt_over_b = pg.gt,
                  .convolved = near};
    ev.bias_over_b += bias_over_b(x, h_, in_.k.event_step);
    if (moved) {
      x.rings = moved->rings;
      x.levels = [this, i, t = ev.topology, k](unsigned ratio) {
        return level_of(i, t, ratio).at(k);
      };
    }
    ev.ga_over_b = std::max(ev.ga_over_b, peak_over_b(x, h_));
    excited.push_back(std::move(x));
  }
  if (next) {
    ring_to_next_event(i, m, r, u);
  }
}

/// The ring of mode m's response to event i at event i + 1's ports.
void Sizer::ring_to_next_event(std::size_t i, const Mode& m, const Residues& r,
                               std::span<const double> u) {
  const SizingEvent& e = in_.events[i];
  const SizingEvent& n = in_.events[i + 1];
  const double decay = power_by_squaring(util::magnitude(m.z_run), n.step - e.step);
  for (std::size_t p = 0; p < n.ports.size(); ++p) {
    const double a = amplitude(r, u, (3 * in_.probes.size()) + p) * decay;
    rings_[i + 1][p].emplace_back(m.s, a);
  }
}

/// Mode m's G a / b_acc, G t / b_acc and read window over the scored
/// probes: both parts of the ring are read through the same window, so the
/// fractional end adds to both (the gain G_p').
Sizer::ProbeGains Sizer::probe_gains(const Mode& m, const Residues& r, std::span<const double> u,
                                     std::span<const PortPairs> pairs,
                                     const std::vector<std::vector<cd>>& regular,
                                     std::size_t n_obs) const {
  const double g = phasor_gain(warped_frequency_hz(m.f_hz, h_), in_.f0_hz);
  ProbeGains out;
  for (std::size_t q = 0; q < in_.probes.size(); ++q) {
    for (std::size_t j = 0; j < 3; ++j) {
      const std::size_t o = (3 * q) + j;
      const double g_q = g + in_.probes[q].gain_extra;
      out.ga = std::max(
          out.ga,
          g_q * (amplitude(r, u, o) + regular_amplitude(pairs, regular, n_obs, o)) / in_.k.b_acc);
      out.gt = std::max(out.gt, g_q * secular_amplitude(r, pairs, o) / in_.k.b_acc);
    }
    out.read = std::max(out.read, in_.probes[q].read_steps);
  }
  return out;
}

/// Every mode inside |z| = 1/2 together, at each scored probe, as the phasor
/// bound over its read window.
void Sizer::inner_term(std::size_t i, std::span<const PortBound> pb, RefineEventPolicy& ev) {
  if (in_.probes.empty()) {
    return;
  }
  const SizingEvent& e = in_.events[i];
  const std::vector<Observable> obs = observables(i);
  std::vector<cd> x(net_.unknowns());
  // One sweep per port, one solve per circle sample,
  // which gives every observable; m[k] sums M(Z_k,e) max |U_e| over the ports.
  std::vector<double> m(obs.size(), 0.0);
  std::vector<double> peak(obs.size(), 0.0);
  for (std::size_t p = 0; p < e.ports.size(); ++p) {
    const std::vector<cd> b = port_rhs(e.ports[p]);
    const VectorTransferFn z_fn = [&](cd z, std::span<cd> out) {
      net_.solve_at(util::divide(1.0, z), b, x);
      for (std::size_t k = 0; k < obs.size(); ++k) {
        out[k] = observe(obs[k], x);
      }
    };
    inner_ring_bounds(z_fn, kInnerRho, kInnerSamples, peak);
    const double inj = inner_injection_bound(pb[p], kInnerRho, h_);
    for (std::size_t k = 0; k < obs.size(); ++k) {
      m[k] += peak[k] * inj;
    }
  }
  double m_max = 0.0;
  for (std::size_t q = 0; q < in_.probes.size(); ++q) {
    const double m_q = std::max({m[3 * q], m[(3 * q) + 1], m[(3 * q) + 2]});
    m_max = std::max(m_max, m_q);
    const double phasor = inner_phasor_bound(m_q, kInnerRho, in_.probes[q].weight_steps);
    ev.inner_over_b = std::max(ev.inner_over_b, phasor / in_.k.b_acc);
  }
  ev.inner_steps = steps_to_decay(kInnerRho, m_max / (in_.k.eta * in_.k.b_acc));
}

}  // namespace

RefinePolicy size_schedule(const SizingInputs& in) {
  if (in.clock_s == nullptr) {
    throw Error("size_schedule: SizingInputs::clock_s is required (the cost reports' clock)");
  }
  Sizer s(in);
  return s.run();
}

}  // namespace dommel::emt::detail
