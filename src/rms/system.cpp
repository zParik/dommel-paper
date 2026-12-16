#include "rms/system.hpp"

#include "dommel/errors.hpp"

#include "build/case_topology.hpp"
#include "emt/grid_time.hpp"
#include "rms/genrou_rms.hpp"
#include "rms/gfl_avg_rms.hpp"
#include "rms/wecc_ibr_rms.hpp"
#include "rms/zip_load_rms.hpp"
#include "util/elementary.hpp"

#include <algorithm>
#include <complex>
#include <cstddef>
#include <format>
#include <map>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace dommel::rms::detail {

namespace {

bool has_device_at(const DeviceStore& store, int slot) {
  for (std::size_t d = 0; d < store.size(); ++d) {
    if (store.bus_of(d) == slot) {
      return true;
    }
  }
  return false;
}

}  // namespace

void System::add_store(std::unique_ptr<DeviceStore> store, std::span<const std::size_t> covered) {
  const int index = static_cast<int>(stores.size());
  // Every claim is checked before any state changes: a refusal on a later
  // index, or in add_diagonal, must leave no generator claiming an index
  // that the next store added would then carry.
  for (const std::size_t g : covered) {
    if (g >= generators.size()) {
      throw Error(std::format("rms: store {} claims generator index {} of {}", index, g,
                              generators.size()));
    }
    const BuiltGenerator& gen = generators.at(g);
    const std::string label = build::detail::gen_label(gen.bus, gen.id);
    if (gen.store >= 0) {
      throw Error(std::format("rms: generator {} is claimed by store {} and again by store {}",
                              label, gen.store, index));
    }
    if (!has_device_at(*store, gen.slot)) {
      throw Error(std::format("rms: store {} claims generator {} but has no device at its bus",
                              index, label));
    }
  }
  std::vector<std::pair<int, std::complex<double>>> diag;
  store->admittances(diag);
  for (const auto& [slot, y_pu] : diag) {
    network.add_diagonal(slot, y_pu);
  }
  stores.push_back(std::move(store));
  for (const std::size_t g : covered) {
    generators.at(g).store = index;
  }
}

namespace {

/// The builder options this engine does not carry are refused, never
/// ignored: a run that silently dropped a controller would answer a
/// different question than the case asks. Called after the device stores
/// are built, so a refusal a device builder makes comes first.
void refuse_uncarried_options(const build::Options& build) {
  if (!build.externals.empty()) {
    throw NetlistError("rms: external controllers are not supported by the RMS engine");
  }
}

std::vector<std::complex<double>> power_flow_voltages(const pf::Solution& sol, const Network& net) {
  std::vector<std::complex<double>> v0(net.size());
  for (std::size_t slot = 0; slot < net.size(); ++slot) {
    const std::size_t b = net.bus_index_of(static_cast<int>(slot));
    v0.at(slot) = util::polar(sol.vm.at(b), sol.va_rad.at(b));
  }
  return v0;
}

/// Calls `visit(gi, slot)` for every built generator (build::detail::
/// generator_is_built, the EMT builder's rule), in case order: the one walk
/// behind System::generators and the device stores.
template <class Visit>
void for_each_built_generator(const grid::Case& c, const build::detail::Topology& topo,
                              const Network& net, const Visit& visit) {
  for (std::size_t gi = 0; gi < c.generators.size(); ++gi) {
    const grid::Generator& gen = c.generators.at(gi);
    if (build::detail::generator_is_built(c, topo, gen)) {
      visit(gi, net.slot_of(c.bus_index(gen.bus)));
    }
  }
}

std::vector<System::BuiltGenerator> built_generators(const grid::Case& c,
                                                     const build::detail::Topology& topo,
                                                     const Network& net) {
  std::vector<System::BuiltGenerator> out;
  for_each_built_generator(c, topo, net, [&](std::size_t gi, int slot) {
    const grid::Generator& gen = c.generators.at(gi);
    out.push_back({.bus = gen.bus, .id = gen.id, .slot = slot, .store = -1});
  });
  return out;
}

/// The scenario's trip time of generator `gi`, if it has one.
std::optional<double> trip_time_of(const System& sys, std::size_t gi) {
  const auto trip = sys.events.gen_trips.find(gi);
  return trip == sys.events.gen_trips.end() ? std::nullopt : std::optional<double>(trip->second);
}

/// y_f = 1 / r_pu on the faulted bus's diagonal from the fault's on
/// time to its off time. r_pu is on the bus's Zbase, which is the system
/// base at that bus, so the conductance is 1 / r_pu pu on the system base
/// (the EMT builder's r_pu Zbase ohms, three_phase.cpp add_bus_faults).
void add_fault_changes(System& sys, const grid::Case& c) {
  for (const auto& [index, fault] : sys.events.faults) {
    const int slot = sys.network.slot_of(c.bus_index(fault.bus));
    sys.changes.push_back({.kind = TimedChange::Kind::BusFault,
                           .change = sys.network.diagonal_change(slot, {1.0 / fault.r_pu, 0.0}),
                           .t_on_s = fault.t,
                           .t_off_s = fault.t + fault.duration,
                           .element = "bus_fault " + std::to_string(fault.bus),
                           .branch = kNoBranch});
  }
}

/// The from-end breaker's opening (Network::branch_open_change)
/// while it is open. The toggles of a branch alternate open, close, open,
/// ... from the closed breaker (resolve_events checks the sequence), so the
/// open intervals are [toggle 0, toggle 1), [toggle 2, toggle 3), ..., the
/// last unbounded when the count is odd.
void add_branch_changes(System& sys, const grid::Case& c) {
  for (const auto& [bi, toggles] : sys.events.branch_toggles) {
    const grid::Branch& br = c.branches.at(bi);
    const std::string element = "branch " + build::detail::branch_label(br.from, br.to, br.id);
    for (std::size_t i = 0; i < toggles.size(); i += 2) {
      sys.changes.push_back({.kind = TimedChange::Kind::BranchOpen,
                             .change = sys.network.branch_open_change(bi),
                             .t_on_s = toggles.at(i),
                             .t_off_s = i + 1 < toggles.size()
                                            ? std::optional<double>(toggles.at(i + 1))
                                            : std::nullopt,
                             .element = element,
                             .branch = bi});
    }
  }
}

/// -y_m of every machine of `store` with a trip time, from that
/// time on; the store freezes the machine at the same step (on_event). A
/// relayed machine (in System::relayed) gets the same change at the same
/// position with no on time, its run-time slot,
/// whose index its System::relayed entry takes.
void add_trip_changes(System& sys, const GenrouRmsStore& store) {
  for (std::size_t d = 0; d < store.size(); ++d) {
    const std::optional<double> trip = store.trip_time_s(d);
    const auto relayed = std::ranges::find(sys.relayed, store.name(d), &System::Relayed::device);
    const bool slot = relayed != sys.relayed.end();
    if (!trip && !slot) {
      continue;
    }
    if (slot) {
      relayed->change = sys.changes.size();
    }
    sys.changes.push_back(
        {.kind = TimedChange::Kind::GenTrip,
         .change = sys.network.diagonal_change(store.bus_of(d), -store.admittance_of(d)),
         .t_on_s = trip,
         .t_off_s = std::nullopt,
         .element = "gen_trip " + store.name(d),
         .branch = kNoBranch});
  }
}

/// System::relayed in the order both engines share (build::detail::
/// relayed_device_names), each with no slot until add_trip_changes gives a
/// machine its own; an inverter keeps none, since its trip changes no
/// admittance.
std::vector<System::Relayed> relayed_devices(const grid::Case& c,
                                             const build::detail::ResolvedEvents& events) {
  std::vector<System::Relayed> out;
  for (std::string& name : build::detail::relayed_device_names(c, events)) {
    out.push_back({.device = std::move(name), .change = kNoChange});
  }
  return out;
}

/// The records of the two device kinds and the generators each claims, in
/// one walk over the built generators (the EMT builder's rule, three_phase.
/// cpp add_generators: an [[ibr]] record makes an inverter, anything else a
/// GENROU machine).
struct DeviceRecords {
  std::vector<GenrouRmsRecord> machines;
  std::vector<std::size_t> machine_generators;
  std::vector<WeccIbrRmsRecord> inverters;
  std::vector<std::size_t> inverter_generators;
  std::vector<GflAvgRmsRecord> gfls;
  std::vector<std::size_t> gfl_generators;
};

DeviceRecords device_records(const System& sys, const grid::Case& c, const pf::Solution& sol,
                             const grid::Dynamics& dyn, double gfl_probe_dt_s) {
  DeviceRecords out;
  std::size_t g = 0;
  for_each_built_generator(c, sys.topo, sys.network, [&](std::size_t gi, int slot) {
    const std::size_t index = g++;
    if (const grid::IbrDynamics* ibr = build::detail::ibr_record(dyn, c.generators.at(gi))) {
      out.inverters.push_back(wecc_ibr_rms_record(c, sol, *ibr, gi, slot, trip_time_of(sys, gi)));
      out.inverter_generators.push_back(index);
      return;
    }
    if (const grid::GflDynamics* gfl = build::detail::gfl_record(dyn, c.generators.at(gi))) {
      const std::string name =
          build::detail::generator_name(c.generators.at(gi).bus, c.generators.at(gi).id);
      out.gfls.push_back(
          gfl_avg_rms_record(c, sol, *gfl, gi, slot, trip_time_of(sys, gi), gfl_probe_dt_s,
                             std::ranges::contains(sys.relayed, name, &System::Relayed::device)));
      out.gfl_generators.push_back(index);
      return;
    }
    out.machines.push_back(genrou_rms_record(c, sol, dyn, gi, slot, trip_time_of(sys, gi)));
    out.machine_generators.push_back(index);
  });
  return out;
}

/// The ZIP records of every built load (build::detail::load_is_built, the
/// EMT builder's rule), in case order.
std::vector<ZipLoadRmsRecord> zip_load_records(const System& sys, const grid::Case& c,
                                               const pf::Solution& sol) {
  std::vector<ZipLoadRmsRecord> out;
  for (const grid::Load& load : c.loads) {
    if (build::detail::load_is_built(c, sys.topo, load)) {
      out.push_back(zip_load_rms_record(c, sol, load, sys.network.slot_of(c.bus_index(load.bus))));
    }
  }
  return out;
}

/// One GenrouRmsStore for the built generators with a machine record and
/// one WeccIbrRmsStore for those with an [[ibr]] record and one
/// GflAvgRmsStore at the RMS step `dt_s` for those with an [[ibr_gfl]]
/// record (its fast probe at `gfl_probe_dt_s`), each claiming its
/// generators; nothing without dynamics (check_generator_coverage then
/// refuses every generator at prepare()). With Options::loads_as_zip one
/// ZipLoadRmsStore for every in-service load at a built bus (the
/// network then carries no load admittance), which claims no generator.
void add_device_stores(System& sys, const grid::Case& c, const pf::Solution& sol,
                       const grid::Dynamics* dyn, const build::Options& build,
                       const GflSteps& gfl) {
  if (dyn != nullptr) {
    DeviceRecords r = device_records(sys, c, sol, *dyn, gfl.probe_dt_s);
    sys.machine_count = r.machine_generators.size();
    sys.inverter_count = r.inverter_generators.size() + r.gfl_generators.size();
    if (!r.machines.empty()) {
      auto machines = std::make_unique<GenrouRmsStore>(std::move(r.machines));
      add_trip_changes(sys, *machines);
      sys.add_store(std::move(machines), r.machine_generators);
    }
    if (!r.inverters.empty()) {
      sys.add_store(std::make_unique<WeccIbrRmsStore>(std::move(r.inverters)),
                    r.inverter_generators);
    }
    if (!r.gfls.empty()) {
      sys.add_store(std::make_unique<GflAvgRmsStore>(std::move(r.gfls), gfl.dt_s),
                    r.gfl_generators);
    }
  }
  if (build.loads_as_zip) {
    std::vector<ZipLoadRmsRecord> loads = zip_load_records(sys, c, sol);
    if (!loads.empty()) {
      sys.add_store(std::make_unique<ZipLoadRmsStore>(std::move(loads)), {});
    }
  }
}

}  // namespace

System make_system(const grid::Case& c, const pf::Solution& sol, const grid::Dynamics* dyn,
                   const build::Options& build, const GflSteps& gfl) {
  grid::validate(c);
  build::detail::Topology topo = build::detail::built_topology(c);
  build::detail::check_build_inputs(c, sol, dyn, topo, "rms", build::detail::SharedBus::Refuse);
  if (sol.tap.size() != c.branches.size()) {
    throw NetlistError("rms: solution tap is not sized to solved_case.branches");
  }
  build::detail::ResolvedEvents events =
      build::detail::resolve_events(c, topo, build.events, dyn != nullptr);
  build::detail::resolve_relayed(c, topo, build.relayed, dyn != nullptr, events);
  Network network(c, sol, topo,
                  build.loads_as_zip ? LoadModel::ZipDevice : LoadModel::ConstantImpedance);
  std::vector<std::complex<double>> v0 = power_flow_voltages(sol, network);
  std::vector<System::BuiltGenerator> generators = built_generators(c, topo, network);
  System sys{.topo = std::move(topo),
             .events = std::move(events),
             .changes = {},
             .network = std::move(network),
             .stores = {},
             .v0_pu = std::move(v0),
             .generators = std::move(generators),
             .relayed = {}};
  sys.relayed = relayed_devices(c, sys.events);
  add_fault_changes(sys, c);
  add_branch_changes(sys, c);
  add_device_stores(sys, c, sol, dyn, build, gfl);
  refuse_uncarried_options(build);
  return sys;
}

namespace {

/// How many toggles of one breaker land on each step k < n_steps.
using ToggleCounts = std::map<std::size_t, std::size_t>;

/// The event steps a change contributes, with the EMT engine's toggle
/// parity per switch. A trip
/// toggles once, so its step is an event step. A fault is one switch
/// toggled at its on and off steps: two steps, or, for a fault whose on and
/// off times snap to one step, two toggles on one step, which parity makes
/// a no-op with no event step there (as the EMT engine's switch; its change is never active,
/// on_step <= k < off_step being empty). A breaker's open intervals are one switch, keyed here by
/// the element name every interval of the branch carries: its toggles are counted per step, and
/// only a step with an odd count is an event step (an open and the close that follows it, or a
/// close and the reopening, on one step leave the breaker as it was: EMT refactors nothing and
/// takes no half steps there, and the event semantics forbid this engine to
/// differ).
void add_event_steps(const TimedChange& ch, std::size_t on, std::size_t off, std::size_t n_steps,
                     std::map<std::string, ToggleCounts>& breakers,
                     std::vector<std::size_t>& steps) {
  if (ch.kind == TimedChange::Kind::BusFault && on == off) {
    return;
  }
  for (const std::size_t k : {on, off}) {
    if (k >= n_steps) {
      continue;  // kNoOffStep, or past the run
    }
    if (ch.kind == TimedChange::Kind::BranchOpen) {
      ++breakers[ch.element][k];
    } else {
      steps.push_back(k);
    }
  }
}

void add_odd_toggle_steps(const std::map<std::string, ToggleCounts>& breakers,
                          std::vector<std::size_t>& steps) {
  for (const auto& [element, counts] : breakers) {
    for (const auto& [k, count] : counts) {
      if (count % 2 == 1) {
        steps.push_back(k);
      }
    }
  }
}

}  // namespace

Schedule schedule_changes(std::span<const TimedChange> changes, double dt_s, std::size_t n_steps) {
  Schedule out;
  out.changes.reserve(changes.size());
  std::map<std::string, ToggleCounts> breakers;
  for (const TimedChange& ch : changes) {
    const std::size_t on = ch.t_on_s ? emt::detail::snap_step(*ch.t_on_s, dt_s) : kNoOffStep;
    const std::size_t off = ch.t_off_s ? emt::detail::snap_step(*ch.t_off_s, dt_s) : kNoOffStep;
    out.changes.push_back({.change = ch.change,
                           .on_step = on,
                           .off_step = off,
                           .kind = ch.kind,
                           .branch = ch.branch});
    if (ch.t_on_s) {
      emt::detail::report_snapped(ch.element, *ch.t_on_s, dt_s, n_steps, out.snapped);
    }
    if (ch.t_off_s) {
      emt::detail::report_snapped(ch.element, *ch.t_off_s, dt_s, n_steps, out.snapped);
    }
    add_event_steps(ch, on, off, n_steps, breakers, out.steps);
  }
  add_odd_toggle_steps(breakers, out.steps);
  emt::detail::sorted_unique(out.steps);
  return out;
}

void check_generator_coverage(const System& sys) {
  for (const System::BuiltGenerator& gen : sys.generators) {
    if (gen.store < 0) {
      throw NetlistError("rms: generator " + build::detail::gen_label(gen.bus, gen.id) +
                         " has no device model (the RMS engine has no ideal-source generator; "
                         "build with grid::Dynamics records for every in-service generator)");
    }
  }
  if (sys.generators.empty()) {
    throw NetlistError(
        "rms: the case has no in-service generator at a built bus: an RMS run needs at least one "
        "in-service generator with a dynamics record (without one its network has no source)");
  }
}

}  // namespace dommel::rms::detail
