#include "emt/circuit.hpp"

#include "dommel/errors.hpp"

#include "emt/device.hpp"
#include "emt/grid_time.hpp"
#include "util/elementary.hpp"
#include "util/index.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <memory>
#include <numeric>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace dommel::emt::detail {

namespace {

/// Fills the topology and parameters of every store and allocates the
/// per-element state vectors (zeroed).
void fill_stores(const Netlist& net, Circuit& c) {
  const double h = c.h_companion;  // the L and C companions only

  auto& rs = c.resistors;
  for (const auto& e : net.resistors()) {
    rs.a.push_back(e.a);
    rs.b.push_back(e.b);
    rs.g.push_back(1.0 / e.r);
  }
  rs.slot.resize(rs.g.size());

  auto& ls = c.inductors;
  for (const auto& e : net.inductors()) {
    ls.a.push_back(e.a);
    ls.b.push_back(e.b);
    ls.g.push_back(h / (2.0 * e.l));
  }
  ls.i_hist.assign(ls.g.size(), 0.0);
  ls.i.assign(ls.g.size(), 0.0);
  ls.v.assign(ls.g.size(), 0.0);
  ls.slot.resize(ls.g.size());

  auto& cs = c.capacitors;
  for (const auto& e : net.capacitors()) {
    cs.a.push_back(e.a);
    cs.b.push_back(e.b);
    cs.g.push_back(2.0 * e.c / h);
  }
  cs.i_hist.assign(cs.g.size(), 0.0);
  cs.i.assign(cs.g.size(), 0.0);
  cs.v.assign(cs.g.size(), 0.0);
  cs.slot.resize(cs.g.size());

  auto& vs = c.voltage_sources;
  for (const auto& e : net.voltage_sources()) {
    vs.pos.push_back(e.pos);
    vs.neg.push_back(e.neg);
    vs.row.push_back(c.n);
    vs.w.push_back(e.w);
    c.unknown_names.push_back("branch current of " + e.name);
    ++c.n;
  }
  vs.slot.resize(vs.row.size());

  auto& is = c.current_sources;
  for (const auto& e : net.current_sources()) {
    is.from.push_back(e.from);
    is.to.push_back(e.to);
    is.w.push_back(e.w);
  }
  is.value.assign(is.w.size(), 0.0);

  fill_switch_store(net, c);
  fill_line_store(net, c);
  fill_transformer_store(net, c);
  fill_coupled_inductor_store(net, c);
}

CscPattern build_pattern(const Circuit& c, std::span<const std::unique_ptr<DeviceStore>> devices) {
  PatternBuilder pb;
  // Every node gets a diagonal entry so an isolated node yields a numerically
  // singular (not structurally empty) column and a clean SolverError.
  for (int k = 0; k < c.node_count; ++k) {
    pb.add(k, k);
  }
  const auto& rs = c.resistors;
  for (std::size_t e = 0; e < rs.g.size(); ++e) {
    pb.add_two_terminal(rs.a.at(e), rs.b.at(e));
  }
  const auto& ls = c.inductors;
  for (std::size_t e = 0; e < ls.g.size(); ++e) {
    pb.add_two_terminal(ls.a.at(e), ls.b.at(e));
  }
  const auto& cs = c.capacitors;
  for (std::size_t e = 0; e < cs.g.size(); ++e) {
    pb.add_two_terminal(cs.a.at(e), cs.b.at(e));
  }
  const auto& vs = c.voltage_sources;
  for (std::size_t e = 0; e < vs.row.size(); ++e) {
    pb.add(vs.pos.at(e), vs.row.at(e));
    pb.add(vs.row.at(e), vs.pos.at(e));
    pb.add(vs.neg.at(e), vs.row.at(e));
    pb.add(vs.row.at(e), vs.neg.at(e));
  }
  const auto& sw = c.switches;
  for (std::size_t e = 0; e < sw.a.size(); ++e) {
    pb.add_two_terminal(sw.a.at(e), sw.b.at(e));
  }
  add_line_pattern(c, pb.raw());
  add_transformer_pattern(c, pb.raw());
  add_coupled_inductor_pattern(c, pb.raw());
  for (const auto& d : devices) {
    d->collect_pattern(pb);
  }
  return pb.build(c.n);
}

void resolve_and_stamp(Circuit& c, std::span<const std::unique_ptr<DeviceStore>> devices) {
  const auto& p = c.pattern;
  c.values.assign(p.row_idx.size(), 0.0);
  std::span<double> values(c.values);

  auto& rs = c.resistors;
  for (std::size_t e = 0; e < rs.g.size(); ++e) {
    rs.slot.at(e) = conductance_slots(p, rs.a.at(e), rs.b.at(e));
    add_conductance(values, rs.slot.at(e), rs.g.at(e));
  }
  auto& ls = c.inductors;
  for (std::size_t e = 0; e < ls.g.size(); ++e) {
    ls.slot.at(e) = conductance_slots(p, ls.a.at(e), ls.b.at(e));
    add_conductance(values, ls.slot.at(e), ls.g.at(e));
  }
  auto& cs = c.capacitors;
  for (std::size_t e = 0; e < cs.g.size(); ++e) {
    cs.slot.at(e) = conductance_slots(p, cs.a.at(e), cs.b.at(e));
    add_conductance(values, cs.slot.at(e), cs.g.at(e));
  }
  auto& vs = c.voltage_sources;
  for (std::size_t e = 0; e < vs.row.size(); ++e) {
    const int k = vs.row.at(e);
    Slots& s = vs.slot.at(e);
    s = {find_slot(p, vs.pos.at(e), k), find_slot(p, k, vs.pos.at(e)),
         find_slot(p, vs.neg.at(e), k), find_slot(p, k, vs.neg.at(e))};
    add_value(values, s.at(0), 1.0);
    add_value(values, s.at(1), 1.0);
    add_value(values, s.at(2), -1.0);
    add_value(values, s.at(3), -1.0);
  }
  stamp_switches(c);
  stamp_lines(c);
  stamp_transformers(c);
  stamp_coupled_inductors(c);
  for (const auto& d : devices) {
    d->stamp(c);
  }
}

}  // namespace

Slots conductance_slots(const CscPattern& p, int a, int b) {
  return {find_slot(p, a, a), find_slot(p, a, b), find_slot(p, b, a), find_slot(p, b, b)};
}

void add_conductance(std::span<double> values, const Slots& s, double g) {
  add_value(values, s.at(0), g);
  add_value(values, s.at(1), -g);
  add_value(values, s.at(2), -g);
  add_value(values, s.at(3), g);
}

void check_connectivity(const Netlist& net, std::span<const std::unique_ptr<DeviceStore>> devices) {
  NodeUnionFind uf(net.node_count());
  for (const auto& e : net.resistors()) {
    uf.unite(e.a, e.b);
  }
  for (const auto& e : net.inductors()) {
    uf.unite(e.a, e.b);
  }
  for (const auto& e : net.capacitors()) {
    uf.unite(e.a, e.b);  // companion conductance 2C/h
  }
  for (const auto& e : net.voltage_sources()) {
    uf.unite(e.pos, e.neg);
  }
  for (const auto& e : net.switches()) {
    uf.unite(e.a, e.b);  // both open and closed are finite resistors
  }
  for (const auto& e : net.transformers()) {
    uf.unite(e.p1, e.p2);  // windings never unioned across each other
    uf.unite(e.s1, e.s2);
  }
  for (const auto& e : net.lines()) {
    uf.unite(e.a, ground);  // each end terminates to ground through Zc
    uf.unite(e.b, ground);
  }
  for (const auto& e : net.coupled_inductors()) {
    for (std::size_t k = 0; k < e.from.size(); ++k) {
      uf.unite(e.from.at(k), e.to.at(k));  // each winding is its own DC path
    }
  }
  for (const auto& d : devices) {
    d->connect_dc_paths(uf);
  }

  std::string names;
  for (std::size_t k = 0; k < net.node_count(); ++k) {
    const auto node = static_cast<NodeId>(k);
    if (!uf.connected(node, ground)) {
      if (!names.empty()) {
        names += ", ";
      }
      names += net.node_name(node);
    }
  }
  if (!names.empty()) {
    throw SolverError("floating node(s) with no path to ground: " + names);
  }
}

void check_voltage_source_loops(const Netlist& net) {
  NodeUnionFind uf(net.node_count());
  for (const auto& e : net.voltage_sources()) {
    if (uf.connected(e.pos, e.neg)) {
      throw SolverError("loop of ideal voltage sources: " + e.name);
    }
    uf.unite(e.pos, e.neg);
  }
}

Circuit build_circuit(const Netlist& net, double h,
                      std::span<const std::unique_ptr<DeviceStore>> devices, double h_companion_s) {
  Circuit c;
  c.h = h;
  c.h_companion = h_companion_s > 0.0 ? h_companion_s : h;
  c.node_count = static_cast<int>(net.node_count());
  c.n = c.node_count;
  for (int k = 0; k < c.node_count; ++k) {
    c.unknown_names.push_back(net.node_name(k));
  }
  fill_stores(net, c);
  c.pattern = build_pattern(c, devices);
  resolve_and_stamp(c, devices);
  return c;
}

void reset_state(Circuit& c) {
  std::ranges::fill(c.inductors.i_hist, 0.0);
  std::ranges::fill(c.inductors.i, 0.0);
  std::ranges::fill(c.inductors.v, 0.0);
  std::ranges::fill(c.capacitors.i_hist, 0.0);
  std::ranges::fill(c.capacitors.i, 0.0);
  std::ranges::fill(c.capacitors.v, 0.0);
  std::ranges::fill(c.current_sources.value, 0.0);
  reset_switches(c);
  reset_lines(c);
  reset_transformers(c);
  reset_coupled_inductors(c);
}

void apply_initial_phasors(Circuit& c, double omega, std::span<const std::complex<double>> v) {
  using cd = std::complex<double>;
  // Trapezoidal steady state at omega: an inductor's i_n = g v_n + i_{n-1}
  // + g v_{n-1} gives I = g V (z + 1)/(z - 1) = -j g V / tan(omega h / 2)
  // (z = e^{j omega h}; with g = h/(2L) that is V / (s L),
  // s = j (2/h) tan(omega h / 2)); a capacitor's i_n = g v_n - g v_{n-1}
  // - i_{n-1} gives I = g V (z - 1)/(z + 1) = j tan(omega h / 2) g V (= s C V).
  const double tan_half = util::tangent(omega * c.h / 2.0);
  auto& ls = c.inductors;
  for (std::size_t e = 0; e < ls.g.size(); ++e) {
    const cd vp = phasor_at(v, ls.a.at(e)) - phasor_at(v, ls.b.at(e));
    const cd ip = cd{0.0, -1.0 / tan_half} * ls.g.at(e) * vp;
    ls.v.at(e) = vp.real();
    ls.i.at(e) = ip.real();
  }
  auto& cs = c.capacitors;
  for (std::size_t e = 0; e < cs.g.size(); ++e) {
    const cd vp = phasor_at(v, cs.a.at(e)) - phasor_at(v, cs.b.at(e));
    const cd ip = cd{0.0, tan_half} * cs.g.at(e) * vp;
    cs.v.at(e) = vp.real();
    cs.i.at(e) = ip.real();
  }
  // Resistors, switches and sources hold no state; each source's value at
  // t = 0 enters through the Rule::Initial solve.
  init_lines(c, omega, v);
  init_transformers(c, tan_half, v);
  init_coupled_inductors(c, tan_half, v);
}

namespace {

void fill_source_events(std::span<const Waveform> ws, double h, std::size_t n_steps,
                        BeforeStart before, SourceEvents& ev) {
  // Search half a step past the last simulated grid time: an event in
  // (n_steps*h, n_steps*h + h/2] still rounds down onto step n_steps (the
  // final row) and must not be missed just because it falls after t_end
  // when t_end is not a multiple of h. Anything that rounds to n_steps + 1
  // or later is dropped below.
  const double window = event_window(h, n_steps);
  ev.begin.assign(1, 0);
  ev.step.clear();
  ev.time.clear();
  for (const auto& w : ws) {
    for (const double te : discontinuities(w, window, before)) {  // sorted ascending
      const std::size_t k = snap_step(te, h);
      if (k > n_steps) {
        continue;
      }
      if (ev.step.size() > ev.begin.back() && ev.step.back() == k) {
        continue;  // several jumps of one source on one step: keep the earliest
      }
      ev.step.push_back(k);
      ev.time.push_back(te);
    }
    ev.begin.push_back(ev.step.size());
  }
  ev.cursor.assign(ws.size(), 0);
  for (std::size_t e = 0; e < ws.size(); ++e) {
    ev.cursor.at(e) = ev.begin.at(e);
  }
}

}  // namespace

std::vector<std::size_t> init_source_events(Circuit& c, std::size_t n_steps, BeforeStart before) {
  fill_source_events(c.voltage_sources.w, c.h, n_steps, before, c.voltage_sources.events);
  fill_source_events(c.current_sources.w, c.h, n_steps, before, c.current_sources.events);
  std::vector<std::size_t> steps;
  for (const auto* ev : {&c.voltage_sources.events, &c.current_sources.events}) {
    for (const std::size_t k : ev->step) {
      if (k < n_steps) {
        steps.push_back(k);
      }
    }
  }
  sorted_unique(steps);
  return steps;
}

std::vector<SnappedEvent> snapped_events(const Netlist& net, double h, std::size_t n_steps) {
  const double window = event_window(h, n_steps);
  std::vector<SnappedEvent> result;
  auto consider = [&](const std::string& element, double te) {
    report_snapped(element, te, h, n_steps, result);
  };
  for (const auto& e : net.voltage_sources()) {
    for (const double te : discontinuities(e.w, window)) {
      consider(e.name, te);
    }
  }
  for (const auto& e : net.current_sources()) {
    for (const double te : discontinuities(e.w, window)) {
      consider(e.name, te);
    }
  }
  for (const auto& e : net.switches()) {
    for (const double te : e.toggle_times) {
      consider(e.name, te);
    }
  }
  return result;
}

// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

namespace {

/// Value of source `e` for a solve at time `t` (grid step `grid_step`) under
/// `rule`: the pre-event left limit if one of its discontinuities snapped to
/// `grid_step`, else the right-continuous value. Advances the cursor. The
/// Rule::Initial solve at t = 0 takes the left limit at 0 with the formula
/// run before 0 (the steady state contains the source) and moves no cursor.
double source_value(const Waveform& w, SourceEvents& ev, std::size_t e, Rule rule,
                    std::size_t grid_step, double t) {
  if (rule == Rule::Initial) {
    return evaluate_left(w, t, BeforeStart::Formula);
  }
  if (grid_step == kOffGrid) {
    return evaluate(w, t);
  }
  std::size_t& cur = ev.cursor[e];
  const std::size_t end = ev.begin[e + 1];
  while (cur < end && ev.step[cur] < grid_step) {
    ++cur;
  }
  if (cur < end && ev.step[cur] == grid_step) {
    // An event snapped up (te < t_k) must not leak into t_k: take the value
    // just before te. On or snapped down, the left limit at t_k.
    return evaluate_left(w, std::min(ev.time[cur], t));
  }
  return evaluate(w, t);
}

}  // namespace

void load_rhs(Circuit& c, Rule rule, double t, std::size_t grid_step, std::span<double> rhs) {
  std::ranges::fill(rhs, 0.0);

  // Inductor: trapezoidal i_hist = i + g v; backward Euler (h/2) i_hist = i;
  // initial (reproduce the stored state) i_hist = i - g v.
  auto& ls = c.inductors;
  for (std::size_t e = 0; e < ls.g.size(); ++e) {
    const double gv = ls.g[e] * ls.v[e];
    const double ih = rule == Rule::Trapezoidal         ? ls.i[e] + gv
                      : rule == Rule::BackwardEulerHalf ? ls.i[e]
                                                        : ls.i[e] - gv;
    ls.i_hist[e] = ih;
    inject(rhs, ls.a[e], -ih);
    inject(rhs, ls.b[e], ih);
  }

  // Capacitor: trapezoidal i_hist = g v + i; backward Euler (h/2) i_hist = g v;
  // initial (reproduce the stored state) i_hist = g v - i.
  auto& cs = c.capacitors;
  for (std::size_t e = 0; e < cs.g.size(); ++e) {
    const double gv = cs.g[e] * cs.v[e];
    const double ih = rule == Rule::Trapezoidal         ? gv + cs.i[e]
                      : rule == Rule::BackwardEulerHalf ? gv
                                                        : gv - cs.i[e];
    cs.i_hist[e] = ih;
    inject(rhs, cs.a[e], ih);
    inject(rhs, cs.b[e], -ih);
  }

  auto& vs = c.voltage_sources;
  for (std::size_t e = 0; e < vs.row.size(); ++e) {
    rhs[util::uz(vs.row[e])] = source_value(vs.w[e], vs.events, e, rule, grid_step, t);
  }

  auto& is = c.current_sources;
  for (std::size_t e = 0; e < is.w.size(); ++e) {
    const double v = source_value(is.w[e], is.events, e, rule, grid_step, t);
    is.value[e] = v;
    inject(rhs, is.to[e], v);
    inject(rhs, is.from[e], -v);
  }

  load_line_rhs(c, t, grid_step, rhs);
  load_transformer_rhs(c, rule, rhs);
  load_coupled_inductor_rhs(c, rule, rhs);
}

void update_state(Circuit& c, std::span<const double> x) {
  auto& ls = c.inductors;
  for (std::size_t e = 0; e < ls.g.size(); ++e) {
    const double v = at(x, ls.a[e]) - at(x, ls.b[e]);
    ls.v[e] = v;
    ls.i[e] = ls.g[e] * v + ls.i_hist[e];
  }
  auto& cs = c.capacitors;
  for (std::size_t e = 0; e < cs.g.size(); ++e) {
    const double v = at(x, cs.a[e]) - at(x, cs.b[e]);
    cs.v[e] = v;
    cs.i[e] = cs.g[e] * v - cs.i_hist[e];
  }
  update_lines(c, x);
  update_transformers(c, x);
  update_coupled_inductors(c, x);
}

void size_event_stages(const Circuit& c, EventStages& s) {
  for (std::size_t j = 0; j < kEventSlots; ++j) {
    s.l[j].assign(c.inductors.i.size(), 0.0);
    s.c[j].assign(c.capacitors.v.size(), 0.0);
    s.t[j].assign(c.transformers.i.size(), 0.0);
    s.k[j].assign(c.coupled_inductors.i.size(), 0.0);
  }
}

void save_event_stage(const Circuit& c, EventStages& s, std::size_t slot) {
  std::ranges::copy(c.inductors.i, s.l[slot].begin());
  std::ranges::copy(c.capacitors.v, s.c[slot].begin());
  std::ranges::copy(c.transformers.i, s.t[slot].begin());
  std::ranges::copy(c.coupled_inductors.i, s.k[slot].begin());
}

namespace {
void restage_values(std::vector<double>& x,
                    const std::array<std::vector<double>, kEventSlots>& slots,
                    const StageWeights& w) {
  for (std::size_t e = 0; e < x.size(); ++e) {
    x[e] = stage_start(
        std::array<double, kEventSlots>{slots[0][e], slots[1][e], slots[2][e], slots[3][e]}, w);
  }
}
}  // namespace

void restage_event(Circuit& c, const EventStages& s, const StageWeights& w) {
  restage_values(c.inductors.i, s.l, w);
  restage_values(c.capacitors.v, s.c, w);
  restage_values(c.transformers.i, s.t, w);
  restage_values(c.coupled_inductors.i, s.k, w);
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

}  // namespace dommel::emt::detail
