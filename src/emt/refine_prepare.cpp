#include "emt/refine_prepare.hpp"

#include "dommel/errors.hpp"
#include "dommel/netlist.hpp"

#include "emt/circuit.hpp"
#include "emt/device.hpp"
#include "emt/grid_time.hpp"
#include "emt/loop_network.hpp"
#include "emt/refine_sizing.hpp"
#include "emt/refine_window.hpp"
#include "emt/sparse_lu.hpp"
#include "util/finite_checks.hpp"
#include "util/index.hpp"
#include "util/wall_clock.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <functional>
#include <iterator>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace dommel::emt::detail {

RefinePrepare::RefinePrepare(const RefineContext& context) : RefineContext(context) {}

RefinePrepare::~RefinePrepare() = default;

/// After initialise() (the PLL path is linearised at the rest): each store's
/// damper certificate on the initial topology and then at each scheduled
/// switch event step in order.
/// True when a terminal moved to the passive cover.
bool RefinePrepare::certify_dampers() {
  CertifiedTerms certified = certified_terms();
  std::vector<std::array<int, 3>> terms = std::move(certified.terms);
  loop_first = std::move(certified.first);
  loop_network.reset();
  scheduled_states.clear();
  scheduled_cursor = 0;
  if (terms.empty() || !damper_certificate) {
    return false;
  }
  loop_network = std::make_unique<detail::LoopNetwork>(circuit, devices, std::move(terms),
                                                       lu->name() == "klu", opt.threads);
  set_replay_step(0);
  if (certify_stores(0, 0)) {
    set_replay_step(std::nullopt);
    return true;
  }
  scheduled_states = replay_steps();
  std::vector<std::vector<char>> distinct{replay_key(0, circuit.switches.closed)};
  bool moved = false;
  for (const auto& [k, closed] : scheduled_states) {
    const std::vector<char> key = replay_key(k, closed);
    auto it = std::ranges::find(distinct, key);
    if (it == distinct.end()) {
      distinct.push_back(key);
      it = std::prev(distinct.end());
    }
    loop_network->set_switches(closed);
    set_replay_step(k);
    if (certify_stores(k, static_cast<std::size_t>(it - distinct.begin()))) {
      moved = true;
      break;
    }
  }
  set_replay_step(std::nullopt);
  loop_network->set_switches(circuit);
  return moved;
}

RefinePrepare::CertifiedTerms RefinePrepare::certified_terms() const {
  CertifiedTerms out;
  for (const detail::LoopModel* model : loop_models) {
    out.first.push_back(out.terms.size());
    const std::vector<std::array<int, 3>> t = model->certified_terminals();
    out.terms.insert(out.terms.end(), t.begin(), t.end());
  }
  return out;
}

/// Every step at which a scheduled switch event or a
/// scheduled device event that changes the loop network acts, in order,
/// with the switch states it leaves.
std::vector<std::pair<std::size_t, std::vector<char>>> RefinePrepare::replay_steps() const {
  const auto& sw = switch_states;
  std::vector<std::size_t> steps;
  for (const detail::LoopModel* model : loop_models) {
    const std::vector<std::size_t> k = model->loop_event_steps();
    steps.insert(steps.end(), k.begin(), k.end());
  }
  for (const auto& e : sw) {
    steps.push_back(e.first);
  }
  detail::sorted_unique(steps);
  std::vector<std::pair<std::size_t, std::vector<char>>> out;
  std::vector<char> closed = circuit.switches.closed;
  std::size_t i = 0;
  for (const std::size_t k : steps) {  // bounded by the schedule's length
    while (i < sw.size() && sw[i].first <= k) {
      closed = sw[i].second;
      ++i;
    }
    out.emplace_back(k, closed);
  }
  return out;
}

/// The replay's state at step k: the switch states and each store's
/// scheduled loop state.
std::vector<char> RefinePrepare::replay_key(std::size_t k, const std::vector<char>& closed) const {
  std::vector<char> key = closed;
  for (const detail::LoopModel* model : loop_models) {
    model->append_loop_state(k, key);
  }
  return key;
}

void RefinePrepare::set_replay_step(std::optional<std::size_t> k) {
  for (detail::LoopModel* model : loop_models) {
    model->set_loop_replay_step(k);
  }
}

bool RefinePrepare::certify_stores(std::size_t event_step, std::size_t topology) {
  bool moved = false;
  for (std::size_t i = 0; i < loop_models.size(); ++i) {
    moved = loop_models[i]->certify_topology(*loop_network, loop_first[i], event_step, topology) ||
            moved;
  }
  return moved;
}

/// At event step k, after its refactorisation: the scheduled states prepare()
/// certified, or a run-time topology the stores certify now.
/// Does not allocate with KLU.
void RefinePrepare::certify_event(std::size_t k) {
  if (!loop_network) {
    return;
  }
  while (scheduled_cursor < scheduled_states.size() &&
         scheduled_states[scheduled_cursor].first < k) {
    ++scheduled_cursor;
  }
  // The match key is the full replay state, the switch
  // states and each store's loop state (a run-time or unscheduled trip
  // makes it differ).
  const bool scheduled =
      scheduled_cursor < scheduled_states.size() && scheduled_states[scheduled_cursor].first == k &&
      scheduled_states[scheduled_cursor].second == circuit.switches.closed &&
      std::ranges::all_of(loop_models, [k](const auto* m) { return m->loop_state_matches(k); });
  if (!scheduled) {
    loop_network->set_switches(circuit);
  }
  for (std::size_t i = 0; i < loop_models.size(); ++i) {
    loop_models[i]->topology_event(*loop_network, loop_first[i], k, scheduled, solve_in_place);
  }
}

/// Every store's window gains at each sized event whose ratio r
/// is above 1, recorded in the event's policy, and kept by the stores for
/// the run.
void RefinePrepare::certify_windows() {
  if (!refine || !loop_network) {
    return;
  }
  for (emt::RefineEventPolicy& e : refine->events) {  // bounded by the schedule
    if (e.r <= 1) {
      continue;
    }
    e.window_gains_s.clear();
    at_level(e.step, replay_state(switch_states, e.step), e.r, [&](detail::LoopNetwork& /*ln*/) {
      for (const detail::LoopModel* model : loop_models) {
        const std::vector<double> g = model->loop_gains();
        e.window_gains_s.insert(e.window_gains_s.end(), g.begin(), g.end());
      }
    });
  }
}

/// The switch states the schedule leaves at event step k.
const std::vector<char>& RefinePrepare::replay_state(
    std::span<const std::pair<std::size_t, std::vector<char>>> replay, std::size_t k) {
  const auto it = std::ranges::find(replay, k, &std::pair<std::size_t, std::vector<char>>::first);
  if (it == replay.end()) {
    throw Error(
        std::format("refine: the sized event at step {} is not a scheduled switch state", k));
  }
  return it->second;
}

/// `use` on the loop network at h / r of the switch
/// states `closed` after event step k, every store at h / r and every
/// damped terminal at the window's certified gains; the stores' steps,
/// replay step and loop gains are restored after.
void RefinePrepare::at_level(std::size_t k, std::span<const char> closed, unsigned r,
                             const std::function<void(detail::LoopNetwork&)>& use) {
  std::vector<std::vector<double>> saved;
  const double h_f = opt.dt / static_cast<double>(r);
  for (const auto& d : devices) {
    const detail::LoopModel* model = d->loop_model();
    saved.push_back(model != nullptr ? model->loop_gains() : std::vector<double>{});
  }
  detail::set_device_steps(devices, h_f, prewarp_w0());
  const auto restore = [&] {
    set_replay_step(std::nullopt);
    detail::set_device_steps(devices, opt.dt, prewarp_w0());
    for (std::size_t i = 0; i < devices.size(); ++i) {
      if (detail::LoopModel* model = devices[i]->loop_model()) {
        model->set_loop_gains(saved[i]);
      }
    }
  };
  try {
    const detail::Circuit fine =
        detail::build_circuit(net, h_f, devices, detail::companion_step(h_f, prewarp_w0()));
    detail::LoopNetwork ln(fine, devices, certified_terms().terms, lu->name() == "klu",
                           opt.threads);
    ln.set_switches(closed);
    set_replay_step(k);
    for (std::size_t i = 0; i < loop_models.size(); ++i) {
      (void)loop_models[i]->certify_window(ln, loop_first[i], k, r);
    }
    use(ln);
  } catch (...) {
    restore();
    throw;
  }
  restore();
}

/// What the sizing does not cover yet,
/// each a NetlistError naming its reason.
void RefinePrepare::refuse_refine_inputs() const {
  const bool sized = opt.refine == Refine::Auto;
  const std::string pre = sized ? "refine = \"auto\": " : "refine = \"fixed\": ";
  const std::string doc = "";
  if (lu->name() != "klu") {
    throw NetlistError(pre + "the refinement needs KLU's routines, not the " +
                       std::string(lu->name()) + " backend" + doc);
  }
  if (!opt.cda) {
    throw NetlistError(pre +
                       "without CDA each event leaves the trapezoid's alternation at z = -1 "
                       "undamped" +
                       doc);
  }
  if (sized && !solve_phasors) {
    throw NetlistError(pre +
                       "the first event's port quantity is the run's steady state; call "
                       "set_steady_state()" +
                       doc);
  }
  if (!relay_params.empty()) {
    throw NetlistError(pre + "a relay's run-time trip is not sized in the loop" + doc);
  }
  if (!bank.empty()) {
    throw NetlistError(pre + "a perturbation's fine history is not built" + doc);
  }
  for (const auto& d : devices) {
    if (d->external_io()) {
      throw NetlistError(pre + "external I/O over fine solves is not built" + doc);
    }
    const detail::LoopModel* model = d->loop_model();
    if (model != nullptr && !model->loop_event_steps().empty()) {
      throw NetlistError(pre + "a " + std::string(d->device_noun()) +
                         "'s scheduled loop event has no port quantity" + doc);
    }
  }
  if (sized) {
    refuse_unsized_devices();
  }
  refuse_unsized_events(pre, doc);
  if (opt.prewarp == Prewarp::Off && !opt.unwarped_refine_for_tests) {
    throw NetlistError(pre +
                       "needs prewarp Exact: a "
                       "window's change of step would jump every companion's reactance at w0, "
                       "as the case reader and the CLI refuse");
  }
}

/// Every store's loop model. A store without one
/// (an inverter, whose PLL path moves the modes; a ZIP load) refuses in
/// DeviceStore::loop_refusal with a NetlistError naming itself.
void RefinePrepare::refuse_unsized_devices() const {
  for (const auto& d : devices) {
    if (const detail::LoopModel* model = detail::loop_model_for(*d, detail::LoopUse::States)) {
      (void)model->loop_states();
    }
  }
}

/// Every event step must be a scheduled switch toggle.
void RefinePrepare::refuse_unsized_events(const std::string& pre, const std::string& doc) const {
  for (const std::size_t k : events.steps()) {
    if (std::ranges::none_of(switch_states, [k](const auto& e) { return e.first == k; })) {
      throw NetlistError(std::format(
          "{}the event at step {} is not a scheduled switch toggle (a source discontinuity or a "
          "device's own event); its excitation is not built{}",
          pre, k, doc));
    }
  }
  if (!breakpoints.steps().empty()) {
    throw NetlistError(pre + "a control-only event's excitation is not built" + doc);
  }
}

/// refine_ratio and refine_window_s belong
/// to Refine::Fixed and to nothing else.
void RefinePrepare::refuse_fixed_options() const {
  const bool given = opt.refine_ratio != 0 || opt.refine_window_s != 0.0;
  if (opt.refine != Refine::Fixed) {
    if (given) {
      throw NetlistError(
          "refine_ratio and refine_window_s are refine = \"fixed\"'s; the run's "
          "refine is not \"fixed\"");
    }
    return;
  }
  const unsigned r = opt.refine_ratio;
  if (r == 0 || r > kMaxRefineRatio || (r & (r - 1U)) != 0) {
    throw NetlistError(
        std::format("refine = \"fixed\": refine_ratio {} must be a power of two from 1 to {}", r,
                    kMaxRefineRatio));
  }
  if (!util::is_positive_finite(opt.refine_window_s) || opt.refine_window_s < opt.dt) {
    throw NetlistError(std::format(
        "refine = \"fixed\": refine_window_s {} must be finite and at least the step {} s",
        opt.refine_window_s, opt.dt));
  }
}

/// Every scheduled switch event at refine_ratio, its window
/// refine_window_s long; windows that touch or overlap are one.
void RefinePrepare::fix_windows() {
  refine.emplace();
  refine->fixed = true;
  const double steps_exact = std::round(opt.refine_window_s / opt.dt);
  // A window longer than the run ends with it; the comparison keeps the cast in range.
  const std::size_t steps =
      steps_exact >= static_cast<double>(n_steps) ? n_steps : static_cast<std::size_t>(steps_exact);
  const std::vector<char>* before = &circuit.switches.closed;
  for (const auto& [k, closed] : switch_states) {  // in step order, bounded by the schedule
    std::size_t ports = 0;
    for (std::size_t i = 0; i < closed.size(); ++i) {
      ports += closed[i] != (*before)[i] ? 1U : 0U;
    }
    before = &closed;
    const std::size_t end = std::min(k + steps, n_steps);
    refine->events.push_back(emt::RefineEventPolicy{.step = k,
                                                    .ports = ports,
                                                    .r = opt.refine_ratio,
                                                    .r_need = opt.refine_ratio,
                                                    .window_steps = end - k});
    if (!refine->windows.empty() && k <= refine->windows.back().end) {
      refine->windows.back().end = std::max(refine->windows.back().end, end);
    } else {
      refine->windows.push_back({.start = k, .end = end, .r = opt.refine_ratio});
    }
  }
}

/// The test seam's policy (SimulatorTestAccess::force_refine_window): every
/// sized event at the forced ratio, one window from the first for its length.
void RefinePrepare::force_window() {
  if (!forced_window || refine->events.empty()) {
    return;
  }
  const auto [window_s, r] = *forced_window;
  for (RefineEventPolicy& e : refine->events) {
    e.r = r;
  }
  const std::size_t start = refine->events.front().step;
  const auto steps = static_cast<std::size_t>(std::llround(window_s / opt.dt));
  refine->windows = {{.start = start, .end = std::min(start + steps, n_steps), .r = r}};
}

/// With Refine::Auto, every scheduled
/// switch event sized on the circuit prepare() certified.
void RefinePrepare::prepare_refine_policy() {
  refine.reset();
  refuse_fixed_options();
  if (opt.refine == Refine::Off) {
    prepare_refine_loop();
    return;
  }
  if (opt.refine_r_cap == 0 || opt.refine_r_cap > kMaxRefineRatio ||
      (opt.refine_r_cap & (opt.refine_r_cap - 1U)) != 0) {
    throw NetlistError(std::format(
        "refine_r_cap {}: the cap on the refinement's ratio must be a power of two from 1 to {}",
        opt.refine_r_cap, kMaxRefineRatio));
  }
  refuse_refine_inputs();
  if (opt.refine == Refine::Fixed) {
    fix_windows();
    prepare_refine_loop();
    return;
  }
  const std::vector<detail::ScoredBus> probes = scored_buses();
  const std::vector<detail::SizingEvent> ev =
      detail::sizing_events(circuit, circuit.switches.closed, switch_states);
  refine = detail::size_schedule(
      {.c = circuit,
       .net = net,
       .devices = devices,
       .stamps = phasor_stamps,
       .events = ev,
       .probes = probes,
       .f0_hz = frequency_hz,
       .run_steps = n_steps,
       .klu = true,
       .threads = opt.threads,
       .k = {.window_cap = opt.refine_r_cap, .event_step = opt.event_step},
       .at_level = [this](std::size_t k, std::span<const char> closed, unsigned r,
                          const auto& use) { at_level(k, closed, r, use); },
       .clock_s = &util::monotonic_seconds});
  force_window();
  prepare_refine_loop();
}

/// The window cursor and a step set per ratio, when the policy
/// opened a window. A run left inside a window by an earlier advance()
/// first returns to its own step.
void RefinePrepare::prepare_refine_loop() {
  if (refine_r != 1) {
    detail::install_step_set(step_sets.front(), circuit, prewarp_w0(), devices);
    refine_r = 1;
  }
  refine_cursor.reset();
  step_sets.clear();
  if (refine && !refine->windows.empty()) {
    refine_cursor.emplace(*refine);
    step_sets.push_back(detail::capture_step_set(circuit, 1));
    for (const unsigned r : refine_cursor->ratios()) {
      step_sets.push_back(detail::build_step_set(net, circuit, devices, r, prewarp_w0()));
    }
  }
  choose_sequences();
}

/// A pivot sequence per step set, chosen here by one factorisation
/// of its own matrix at the initial topology (the step set's switch-free
/// base with those switches restamped), and for each other scheduled
/// topology the step set's sequence where it holds for the topology's
/// matrix (SparseLu::kept_sequence_holds: no zero pivot, backward error
/// within the guard's bound), else one of the topology's own. So every
/// refactorisation at run time keeps a sequence that holds for the step
/// and the topology in force and allocates nothing, and a topology the
/// step set's sequence serves refactors as it did with one sequence (a
/// relay's run-time trip to it gives the scheduled trip's bits).
/// Slot 0 is the run's own at h and the
/// initial topology, factored by prepare(). The slots are the step sets (1
/// without a window) times the distinct scheduled topologies (at most one
/// more than the schedule's toggle steps); the ones no topology needs are
/// never factored and hold no numeric object.
void RefinePrepare::choose_sequences() {
  topologies.assign(1, circuit.switches.closed);
  for (const auto& [k, closed] : switch_states) {
    if (std::ranges::find(topologies, closed) == topologies.end()) {
      topologies.push_back(closed);
    }
  }
  const std::size_t n_topo = topologies.size();
  const std::size_t sets = std::max<std::size_t>(step_sets.size(), 1);
  topology_slot.assign(sets * n_topo, 0);
  lu->keep_sequences(sets * n_topo);
  if (sets * n_topo == 1) {
    return;
  }
  const std::vector<double> run_values = circuit.values;
  const std::vector<double> run_base = circuit.switches.base_values;
  const std::vector<char> run_closed = circuit.switches.closed;
  const auto load = [&](std::size_t set, std::size_t topo) {
    const std::vector<double>& base = step_sets.empty() ? run_base : step_sets[set].base;
    std::ranges::copy(base, circuit.values.begin());
    if (!circuit.switches.a.empty()) {
      std::ranges::copy(base, circuit.switches.base_values.begin());
      circuit.switches.closed = topologies[topo];
      restamp_switches(circuit);
    }
  };
  for (std::size_t set = 0; set < sets; ++set) {
    const std::size_t own = set * n_topo;
    topology_slot[own] = own;
    load(set, 0);
    lu->use_sequence(own);
    lu->factor(circuit.values);
    for (std::size_t topo = 1; topo < n_topo; ++topo) {
      load(set, topo);
      lu->use_sequence(own);
      if (lu->kept_sequence_holds(circuit.values)) {
        topology_slot[own + topo] = own;
        continue;
      }
      topology_slot[own + topo] = own + topo;
      lu->use_sequence(own + topo);
      lu->factor(circuit.values);
    }
    // The probes refactored the step set's slot on other topologies (one
    // that met a zero pivot leaves it unusable): its own values again.
    load(set, 0);
    lu->use_sequence(own);
    lu->factor(circuit.values);
  }
  circuit.values = run_values;
  circuit.switches.base_values = run_base;
  circuit.switches.closed = run_closed;
  // A backend that keeps one factorisation (Eigen) now holds the last
  // step set's; slot 0's own values again (KLU: the same pivots and values,
  // so the same factors to the bit).
  lu->use_sequence(0);
  lu->factor(circuit.values);
}

/// The slot of the step set installed and the switch states
/// `closed`. States no schedule reaches (a relay's run-time trip) use the
/// step set's own sequence, which the guard on kept sequences checks, as a
/// scheduled topology that sequence serves does. No allocation.
std::size_t RefinePrepare::sequence_slot(std::span<const char> closed) const {
  if (topologies.empty()) {
    return 0;
  }
  const auto it = std::ranges::find_if(
      topologies, [closed](const std::vector<char>& t) { return std::ranges::equal(t, closed); });
  const std::size_t topo =
      it == topologies.end() ? 0 : static_cast<std::size_t>(it - topologies.begin());
  const std::size_t set = step_sets.empty() ? 0 : step_set_index(refine_r);
  return topology_slot[(set * topologies.size()) + topo];
}

/// Index of the step set of ratio r in step_sets.
std::size_t RefinePrepare::step_set_index(unsigned r) const {
  return static_cast<std::size_t>(&step_set(r) - step_sets.data());
}

/// The step set of ratio r (prepared for every ratio the cursor gives).
const detail::StepSet& RefinePrepare::step_set(unsigned r) const {
  const auto it = std::ranges::find(step_sets, r, &detail::StepSet::r);
  if (it == step_sets.end()) {
    throw Error(std::format("refine: no step set for ratio {}", r));
  }
  return *it;
}
}  // namespace dommel::emt::detail
