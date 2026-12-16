#include "dommel/rms/simulator.hpp"

#include "dommel/cyber/params.hpp"
#include "dommel/errors.hpp"
#include "dommel/protection/params.hpp"
#include "dommel/result.hpp"
#include "dommel/stl/params.hpp"

#include "cyber/bank.hpp"
#include "cyber/injector.hpp"
#include "emt/grid_time.hpp"
#include "emt/probe_spec.hpp"
#include "emt/run_record.hpp"
#include "emt/sparse_lu.hpp"
#include "protection/relay.hpp"
#include "protection/relay_run.hpp"
#include "protection/transducer.hpp"
#include "rms/dc_network.hpp"
#include "rms/device.hpp"
#include "rms/driving_point.hpp"
#include "rms/genrou_rms.hpp"
#include "rms/newton.hpp"
#include "rms/switching_network.hpp"
#include "rms/system.hpp"
#include "rms/wecc_ibr_rms.hpp"
#include "stl/monitor.hpp"
#include "util/magnitude.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <format>
#include <functional>
#include <iterator>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::rms {

namespace {

/// A recorded column: |V| of a slot (vt(<bus>)), or a device store's value.
struct Probe {
  int slot = -1;
  const double* target = nullptr;
};

/// The store of kind `Store` (const for a getter) among `stores` that holds
/// the device `name`, and the device's index in it; Error "<hook>: no
/// <noun> \"<name>\" in the run" when none does (SimulatorTestAccess).
template <class Store>
std::pair<Store*, std::size_t> device_named(
    std::span<const std::unique_ptr<detail::DeviceStore>> stores, std::string_view name,
    std::string_view hook, std::string_view noun) {
  for (const auto& s : stores) {
    if (auto* store = dynamic_cast<Store*>(s.get())) {
      if (const std::optional<std::size_t> d = store->index_of(name)) {
        return {store, *d};
      }
    }
  }
  throw Error(std::format("{}: no {} \"{}\" in the run", hook, noun, name));
}

}  // namespace

void validate(const Options& opt) {
  emt::detail::validate_step_options(opt.dt_s, opt.t_end_s);
  if (opt.dt_s > kMaxRmsStepS) {
    // The trapezoidal lag of a 0.02 s block alternates
    // past 2 T.
    throw NetlistError(
        std::format("rms: dt = {} s is above kMaxRmsStepS = {} s", opt.dt_s, kMaxRmsStepS));
  }
}

struct Simulator::Impl {
  Impl(const grid::Case& solved, const pf::Solution& sol, const grid::Dynamics* dyn,
       const build::Options& build, Options opt_in)
      : opt(opt_in),
        n_steps(emt::detail::step_count(opt.t_end_s, opt.dt_s)),
        sys(detail::make_system(solved, sol, dyn, build,
                                {.dt_s = opt.dt_s, .probe_dt_s = opt.gfl_probe_dt_s})),
        schedule(detail::schedule_changes(sys.changes, opt.dt_s, n_steps)),
        lu(detail::make_jacobian_lu(opt.backend)) {}

  Options opt;
  std::size_t n_steps;
  detail::System sys;
  // The network changes on the grid, fixed by the options and
  // so snapped at construction.
  detail::Schedule schedule;
  std::unique_ptr<emt::detail::SparseLu> lu;

  // The probe columns and, from prepare(), the planned rows (the EMT
  // engine's bookkeeping, src/emt/run_record.hpp).
  emt::detail::RunRecorder<Probe> recorder;
  std::vector<std::complex<double>> v;  // the accepted bus voltages [pu], by slot
  // V_{k-1}, the accepted voltages a step before (sized in
  // prepare()), and whether the last step was an event step (the guard).
  std::vector<std::complex<double>> v_previous;
  bool previous_step_event = false;
  std::optional<detail::NewtonWorkspace> ws;
  std::vector<detail::Change> active;  // the changes in force, rebuilt at each event step
  emt::detail::EventCursor events;     // the run's network event steps
  // Perturbation injectors: the bank, the common step of a paired run
  // (set_paired_run), the grid prepare() snapped them on, their snapped
  // windows, and the second cursor: the breakpoints that are not network
  // event steps, each a control-only event step.
  cyber::Bank bank;
  std::optional<double> paired_dt_s;
  cyber::Grid grid;
  std::vector<cyber::SnappedWindow> windows;
  emt::detail::EventCursor breakpoints;
  // The breakpoints whose jump reaches a network stamp that are no network
  // event step: the control-only event work, with CDA's half steps.
  emt::detail::EventCursor damped_breakpoints;
  std::size_t step = 0;
  std::size_t newton_total = 0;
  int newton_max_one = 0;
  double max_residual_pu = 0.0;
  double max_jacobian_norm = 0.0;
  detail::SolverCounters counters;
  // Bumped by every set-point setter of Simulator (the key of the held
  // Jacobian).
  std::uint64_t input_epoch = 0;
  bool prepared = false;
  bool network_jacobian_only = false;  // SimulatorTestAccess::hold_jacobian_to_network
  // SimulatorTestAccess::refresh_jacobian_every_update and
  // hold_jacobian_to_network: the solver without the chord.
  detail::JacobianPolicy policy = detail::JacobianPolicy::HoldWithinSolve;
  // SimulatorTestAccess::set_held_blocks.
  detail::HeldBlocks held_blocks = detail::kProductHeldBlocks;
  // SimulatorTestAccess::sample_breakpoints_plainly: no control-only event
  // step, so a breakpoint off the network event steps enters by plain
  // sampling.
  bool plain_breakpoints = false;
  // The right-limit refresh before CDA's half steps at a network event step;
  // false only through
  // SimulatorTestAccess::skip_network_step_refresh, the null test's
  // comparison run.
  bool network_step_refresh = true;
  std::function<void(const detail::SimulatorTestAccess::SolveView&)> observer;
  std::optional<detail::NewtonStats> last_stats;  // for the observer
  // Options::stator_dc_terms: the
  // event-time network and the DC network, sized in prepare(), and the
  // network epoch and the stores' in-service changes the last event-time
  // solve saw (the handle_event invariant).
  std::optional<detail::EventNetwork> event_net;
  std::optional<detail::DcNetwork> dc_net;
  std::uint64_t seen_network_epoch = 0;
  std::uint64_t seen_service_changes = 0;
  // The transducers: the one-cycle trapezoid means of |V| that vt_fund,
  // vt_fund_min and vt_fund_max record, and the six-cycle frequency means of
  // f_meas.
  protection::RmsVoltageTransducers fundamental;
  protection::FrequencyMeans frequency_means;
  // Run-time trips: each relayed device
  // (System::relayed, in its order), the store that trips it, its index
  // there and its run-time slot in schedule.changes, resolved in prepare().
  struct RelayTarget {
    detail::DeviceStore* store = nullptr;
    std::size_t device = 0;
    std::size_t change = 0;
    bool decided = false;  // a decision of this run, applied or after the run
    // A decision of the device's own protection:
    // its element, value and step.
    std::optional<detail::InternalTrip> internal;
    std::size_t internal_step = 0;
    bool internal_after_run = false;
  };
  std::vector<RelayTarget> relayed;
  // The indices into `relayed` of the devices with a protection of their
  // own (DeviceStore::has_internal_trip), resolved in prepare().
  std::vector<std::size_t> internal_relayed;
  // The specifications and their monitors on the common grid (the run's
  // step, or a paired run's common step), as in the EMT engine.
  std::vector<stl::Params> specifications;
  stl::RunContext monitor_run;
  stl::Monitor monitor;
  // Each f_bus(<bus>) probe's name and bus, checked at prepare() against
  // the rocof records that read a bus frequency (stl::check_bus_frequency_probe).
  std::vector<std::pair<std::string, int>> bus_frequency_probes;
  // The relays on the same common grid, as in the EMT engine: the records,
  // the signals each reads, the relayed index of each device, the relays; M,
  // the monitors' and the relays' one stride; the run's solver failure, if it
  // had one.
  std::vector<protection::RelayParams> relay_params;
  std::vector<protection::RelayInputs> relay_inputs;
  std::vector<std::size_t> relay_devices;
  protection::RelayGrid relay_grid;
  protection::Relays relays;
  std::size_t common_stride = 1;
  std::optional<protection::RunFailure> failure;

  void add_probe(std::string name, Probe p) {
    recorder.add(std::move(name), p, prepared);
  }

  /// vt(<bus>).
  void probe_bus_voltage(std::string_view spec, std::string_view bus) {
    add_probe(std::string(spec), Probe{.slot = bus_slot(spec, bus)});
  }

  /// vt_fund(<bus>), vt_fund_min(<bus>), vt_fund_max(<bus>): all three the
  /// one-cycle trapezoid mean of |V|.
  void probe_fundamental(std::string_view spec, std::string_view bus) {
    add_probe(std::string(spec), Probe{.target = fundamental.add(bus_slot(spec, bus), spec)});
  }

  /// f_bus(<bus>): the bus's frequency
  /// on the run's own step, beside a rocof record that reads it (checked at
  /// prepare()). bus_slot has refused a name that is not a bus number.
  void probe_bus_frequency(std::string_view spec, std::string_view bus) {
    add_probe(std::string(spec),
              Probe{.target = &fundamental.add_frequency(bus_slot(spec, bus), spec)->f_hz});
    bus_frequency_probes.emplace_back(spec, emt::detail::parse_bus_number(bus).value());
  }

  /// The value of the first store that provides `kind` for `device`, or
  /// null when none does.
  [[nodiscard]] const double* device_value(std::string_view spec, std::string_view kind,
                                           std::string_view device) const {
    for (const auto& s : sys.stores) {
      const double* target = nullptr;
      if (s->probe(kind, device, target)) {
        if (target == nullptr) {
          throw Error("probe " + std::string(spec) + ": device store gave no value to sample");
        }
        return target;
      }
    }
    return nullptr;
  }

  /// device_value as the callable the shared registration code takes
  /// (stl::device_signals, protection::relay_inputs).
  [[nodiscard]] auto value_of() const {
    return [this](std::string_view spec, std::string_view kind, std::string_view device) {
      return device_value(spec, kind, device);
    };
  }

  /// f_meas(<name>): the angle form of a machine's rotor angle or an
  /// inverter's PLL angle.
  void probe_frequency_mean(std::string_view spec, std::string_view device) {
    const double* mean = frequency_means.add(
        spec, device, [&](std::string_view kind) { return device_value(spec, kind, device); });
    add_probe(std::string(spec), Probe{.target = mean});
  }

  /// The slot of `bus`, a bus number in canonical decimal, of a built bus.
  [[nodiscard]] int bus_slot(std::string_view spec, std::string_view bus) const {
    const std::string name(spec);
    const std::optional<int> number = emt::detail::parse_bus_number(bus);
    if (!number) {
      throw NetlistError("probe " + name + ": \"" + std::string(bus) + "\" is not a bus number");
    }
    const int bus_index = sys.network.bus_index_of_number(*number);
    if (bus_index < 0) {
      throw NetlistError("probe " + name + ": unknown bus " + std::string(bus));
    }
    const int slot = sys.network.slot_of(static_cast<std::size_t>(bus_index));
    if (slot < 0) {
      throw NetlistError("probe " + name + ": bus " + std::string(bus) +
                         " is isolated or has nothing in service attached, so it is not built");
    }
    return slot;
  }

  /// A device probe: the first store that provides `kind` for `device`.
  void probe_device(std::string_view spec, std::string_view kind, std::string_view device) {
    if (const double* target = device_value(spec, kind, device)) {
      add_probe(std::string(spec), Probe{.target = target});
      return;
    }
    throw NetlistError("probe " + std::string(spec) + ": unknown probe kind \"" +
                       std::string(kind) + "\" for \"" + std::string(device) +
                       "\" (no device of the case provides it)");
  }

  /// inj(<name>), inj_x(<name>): the bank's values of perturbation `name`.
  void probe_injector(std::string_view spec, std::string_view kind, std::string_view name) {
    add_probe(std::string(spec), Probe{.target = cyber::probe_target(
                                           bank, spec, kind != emt::detail::kInjectorProbe, name)});
  }

  /// The run's network event steps, sorted and unique: the schedule's, then
  /// each store's (event_steps also sets the store's own trip steps); then
  /// the injectors' breakpoints that are not among them (a breakpoint
  /// on a network event step is a network event step, with no input bump).
  void collect_events(const cyber::Breakpoints& b) {
    std::vector<std::size_t> steps = schedule.steps;
    for (const auto& s : sys.stores) {
      for (const std::size_t k : s->event_steps(opt.dt_s, n_steps)) {
        if (k < n_steps) {
          steps.push_back(k);
        }
      }
    }
    events.reset(std::move(steps), relayed.size(), n_steps);
    std::vector<std::size_t> control_only;  // snap_bank's lists are sorted and unique
    std::vector<std::size_t> damped;
    if (!plain_breakpoints) {
      std::ranges::set_difference(b.control_only, events.steps(), std::back_inserter(control_only));
      std::ranges::set_difference(b.network, events.steps(), std::back_inserter(damped));
    }
    breakpoints.reset(std::move(control_only), 0, n_steps);
    damped_breakpoints.reset(std::move(damped), 0, n_steps);
    active.clear();
    active.reserve(schedule.changes.size());
  }

  /// Each injector checked on its device, the bank's bytes
  /// bounded before any history or alternate model exists, then bound and
  /// started (cyber::bind_bank). After the stores' initialise().
  void bind_injectors() {
    if (bank.empty()) {
      return;
    }
    cyber::bind_bank(bank, grid, sys.stores);
    windows = bank.windows();
  }

  /// The relayed devices, each found in the store that can trip it, and
  /// each machine's run-time slot inactive again: a trip is the run's, so a
  /// second prepare() starts the relayed case over.
  void resolve_relayed() {
    relayed.clear();
    internal_relayed.clear();
    for (const detail::System::Relayed& r : sys.relayed) {
      if (r.change != detail::kNoChange) {
        schedule.changes.at(r.change).on_step = detail::kNoOffStep;
      }
      RelayTarget t{.store = nullptr,
                    .device = 0,
                    .change = r.change,
                    .decided = false,
                    .internal = std::nullopt,
                    .internal_step = 0,
                    .internal_after_run = false};
      for (const auto& s : sys.stores) {
        if (const std::optional<std::size_t> i = s->trip_index(r.device)) {
          t.store = s.get();
          t.device = *i;
        }
      }
      if (t.store == nullptr) {
        throw Error("relayed device '" + r.device + "': no device store can trip it");
      }
      if (t.store->has_internal_trip(t.device)) {
        internal_relayed.push_back(relayed.size());
      }
      relayed.push_back(t);
    }
  }

  /// Relayed device r trips at event step k, decided after the accepted solve into t_k (or, for k =
  /// 0, before the first step): k joins the network cursor, the device's run-time slot takes k as
  /// its on step (a trip is permanent: its off step stays kNoOffStep) and its store's trip step is
  /// written, so step k's handle_event applies the slot in its scheduled position, freezes the
  /// device and, with the stator DC model, forms the jump (nothing here
  /// changes the network or a device's service state, so check_topology
  /// passes). An inverter has no slot: its trip changes no admittance, and its
  /// event step's Network::apply only bumps the epoch. Every refusal comes
  /// first, as at EMT fidelity: an r that names no relayed device, a device
  /// with a decision of this run already, a k the cursor refuses, a store trip
  /// step set already. A valid device's k not below the run's steps is
  /// AfterTheRun: the decision is recorded and nothing is applied.
  /// Allocation-free.
  emt::detail::RunTimeTrip trip(std::size_t r, std::size_t k) {
    if (!prepared) {
      throw Error("trip: prepare() must be called first");
    }
    return schedule_trip(r, k);
  }

  /// trip()'s work, also for the relays' decision on row 0 in prepare(). The
  /// GFL-AVG protection at RMS: the EMT engine's rule
  /// (emt::detail::trip_internal) on the accepted step n.
  /// Allocation-free.
  void trip_internal(std::size_t n) {
    emt::detail::trip_internal(
        relayed, internal_relayed, n,
        [this](std::size_t r, std::size_t k) {
          return schedule_trip(r, k) == emt::detail::RunTimeTrip::AfterTheRun;
        },
        [this](std::size_t r) { relays.device_tripped(r); });
  }

  emt::detail::RunTimeTrip schedule_trip(std::size_t r, std::size_t k) {
    return emt::detail::schedule_trip(
        relayed, r, k, n_steps, events,
        [this](std::size_t i) -> const std::string& { return sys.relayed.at(i).device; },
        [this](const RelayTarget& t, std::size_t trip_step, bool /*new_step*/) {
          if (t.change != detail::kNoChange) {
            schedule.changes.at(t.change).on_step = trip_step;
          }
        });
  }

  /// The devices the monitors read: every machine with its inertia M = (2
  /// H) (S / S_base) from its constants, in the GENROU store's order, and
  /// every inverter.
  struct MonitorDevices {
    std::vector<std::pair<std::string, double>> machines;
    std::vector<std::string> inverters;
  };
  [[nodiscard]] MonitorDevices monitor_devices() const {
    MonitorDevices out;
    for (const auto& st : sys.stores) {
      if (const auto* g = dynamic_cast<const detail::GenrouRmsStore*>(st.get())) {
        for (std::size_t d = 0; d < g->size(); ++d) {
          const detail::GenrouRmsConstants& k = g->constants(d);
          out.machines.emplace_back(g->name(d), stl::inertia_pu(k.rotor.two_h, k.base_ratio));
        }
      } else if (const auto* w = dynamic_cast<const detail::WeccIbrRmsStore*>(st.get())) {
        for (std::size_t d = 0; d < w->size(); ++d) {
          out.inverters.push_back(w->name(d));
        }
      }
    }
    return out;
  }

  /// The signals the specifications read, registered with the transducers
  /// before prepare_transducers() sizes them (the EMT engine's rule): every
  /// machine (the GENROU store's, in its order, with M = (2 H) (S / S_base)
  /// from its constants) and inverter, and the buses' |V| means.
  void register_monitor_signals() {
    monitor_run = {};
    if (specifications.empty()) {
      return;
    }
    // The common grid: a paired run's common step, else the run's own.
    stl::set_common_grid(monitor_run, specifications, n_steps, opt.dt_s,
                         paired_dt_s.value_or(opt.dt_s), opt.t_end_s, sys.network.f_hz());
    common_stride = monitor_run.stride;
    refuse_native_off_the_common_grid();
    const MonitorDevices devices = monitor_devices();
    std::vector<std::string> machine_names;
    machine_names.reserve(devices.machines.size());
    for (const auto& m : devices.machines) {
      machine_names.push_back(m.first);
    }
    const std::vector<std::string>& inverters = devices.inverters;
    const stl::Needs need = stl::needs(specifications, machine_names, inverters);
    for (const auto& [name, inertia] : devices.machines) {
      monitor_run.machines.push_back(stl::device_signals(need, name, emt::detail::kMachineSpeedKind,
                                                         inertia, value_of(), frequency_means));
    }
    for (const std::string& name : inverters) {
      monitor_run.inverters.push_back(stl::device_signals(
          need, name, emt::detail::kInverterFrequencyKind, 0.0, value_of(), frequency_means));
    }
    register_buses(need);
  }

  /// Each f_bus probe beside a rocof record that reads its bus (the native
  /// records share monitor_run here), else the probe's refusal.
  void check_bus_frequency_probes() const {
    for (const auto& [spec, bus] : bus_frequency_probes) {
      stl::check_bus_frequency_probe(monitor_run, spec, bus);
    }
  }

  /// The |V| means of the buses `need` lists, and the bus frequencies
  /// of those its RoCoF records read, on the monitors' run.
  void register_buses(const stl::Needs& need) {
    const auto slot_of = [this](const std::string& spec, int bus) {
      try {
        return bus_slot(spec, std::to_string(bus));
      } catch (const NetlistError& e) {
        stl::refuse_bus(specifications, bus, e.what());
      }
    };
    for (const int bus : need.buses) {
      const std::string spec = std::format("vt_fund({}) of the specifications", bus);
      const double* mean = fundamental.add(slot_of(spec, bus), spec);
      monitor_run.buses.push_back({.bus = bus, .fund = mean, .min = mean, .max = mean});
    }
    for (const int bus : need.bus_frequencies) {
      const std::string spec = std::format("f_bus({}) of the specifications", bus);
      stl::bus_signals(monitor_run, bus).frequency =
          fundamental.add_frequency(slot_of(spec, bus), spec);
    }
  }

  /// A native record is scored on the
  /// engine's own step, which at RMS is the common grid when M = 1 (every
  /// case file's RMS run), so it shares the common monitor; a run of step
  /// finer than its common grid (set_paired_run with dt < H) would need a
  /// second monitor, which is not built, so it is refused.
  void refuse_native_off_the_common_grid() const {
    if (common_stride == 1) {
      return;
    }
    for (const stl::Params& p : specifications) {
      if (p.resolution == stl::Resolution::Native) {
        stl::detail::refuse(
            p, std::format("resolution = \"native\" at RMS fidelity reads the engine's own step, "
                           "which is the common grid only when M = 1; this run has M = {}",
                           common_stride));
      }
    }
  }

  /// The monitors, with every device's trip step (after collect_events).
  void prepare_monitors() {
    if (specifications.empty()) {
      monitor = stl::Monitor{};
      return;
    }
    monitor_run.attack_edges_s = stl::attack_edges(windows);
    stl::prepare_monitor(monitor, specifications, monitor_run, sys.stores);
  }

  /// The EMT engine's rule for the relays:
  /// each relay's device checked to be of its kind, its bus's |V| mean (which
  /// vt_fund_min and vt_fund_max both record at RMS) and its
  /// device's f_meas registered before prepare_transducers(), on the common
  /// grid (a paired run's common step, else the run's own) with t_end on it
  /// and whole cycles. Each refusal begins with the relay's origin.
  void register_relay_signals() {
    relay_inputs.clear();
    relay_devices.clear();
    if (relay_params.empty()) {
      return;
    }
    const protection::RelayRunGrid g =
        protection::relay_grid(relay_params, n_steps, opt.dt_s, paired_dt_s.value_or(opt.dt_s),
                               opt.t_end_s, sys.network.f_hz(), false);
    relay_grid = g.grid;
    common_stride = g.stride;
    for (const protection::RelayParams& p : relay_params) {
      register_relay(p);
    }
  }

  void register_relay(const protection::RelayParams& p) {
    const auto bus_extremes = [this](const std::string& spec, int bus) {
      const double* mean = fundamental.add(bus_slot(spec, std::to_string(bus)), spec);
      return protection::BusExtremes{.min = mean, .max = mean};
    };
    const auto bus_frequency = [this](const std::string& spec, int bus) {
      return fundamental.add_frequency(bus_slot(spec, std::to_string(bus)), spec);
    };
    relay_inputs.push_back(
        protection::relay_inputs(p, value_of(), bus_extremes, bus_frequency, frequency_means));
    relay_devices.push_back(protection::relayed_index(sys.relayed, p));
  }

  /// The monitors and then the relays at the run's step `n`, a common
  /// instant n = j M, after the transducers took the full step and the row
  /// was recorded.
  void sample_common(std::size_t n) {
    protection::sample_common(
        n, common_stride, monitor, relays, [] {},
        [this](std::size_t r, std::size_t k) {
          return schedule_trip(r, k) == emt::detail::RunTimeTrip::AfterTheRun;
        });
  }

  /// The transducers' refusals and rings on the common grid (the run's
  /// own step, or the common step of a paired run), f0 the network's
  /// frequency.
  void prepare_transducers() {
    const double common_dt_s = paired_dt_s.value_or(opt.dt_s);
    const double f0_hz = sys.network.f_hz();
    std::vector<protection::TransducerNeed> needs;
    if (!fundamental.empty()) {
      needs.push_back(fundamental.need(f0_hz, opt.dt_s, common_dt_s));
    }
    if (!frequency_means.empty()) {
      needs.push_back(frequency_means.need(f0_hz, opt.dt_s, common_dt_s));
    }
    protection::check_transducer_bytes(needs);
    if (!fundamental.empty()) {
      fundamental.prepare(f0_hz, opt.dt_s, common_dt_s);
    }
    if (!frequency_means.empty()) {
      frequency_means.prepare(f0_hz, opt.dt_s, common_dt_s);
    }
  }

  /// Every store's check of its map at
  /// the run's step, with the network's driving-point impedances at
  /// prepare() (factored only when a store asks for one).
  void check_steps() const {
    detail::DrivingPointImpedance z_th(sys.network, opt.backend);
    for (const auto& s : sys.stores) {
      s->check_step(opt.dt_s, z_th);
    }
  }

  void prepare() {
    detail::check_generator_coverage(sys);
    common_stride = 1;
    register_monitor_signals();
    check_bus_frequency_probes();
    register_relay_signals();
    prepare_transducers();
    // The rows opt.record_every plans, the EMT engine's rule (RunRecorder::
    // plan). Memory: rows x (probes + 1) x 8 B for the result (the time
    // column too; rt::result_bytes, which a caller checks before prepare(),
    // io::run_offline), plus the Newton workspace (N x 32 B for the two
    // complex vectors, 2N x 24 B for the residual, the update and the row
    // sums, nnz(J) x 8 B for the Jacobian's values, 32 B per device for
    // the blocks, 16 B per slot for the diagonal slots) and N x 16 B for
    // the voltages; every size is fixed here, nothing grows in advance().
    recorder.plan(n_steps, opt.record_every);
    v = sys.v0_pu;
    v_previous = v;
    previous_step_event = false;
    ws.emplace(sys.network, sys.stores);
    ws->device_blocks = !network_jacobian_only;
    ws->policy = policy;
    ws->held_blocks = held_blocks;
    sys.network.seal();
    sys.network.apply({});
    lu->analyse(sys.network.pattern());
    for (const auto& s : sys.stores) {
      s->initialise(v);
    }
    check_steps();
    windows.clear();
    resolve_relayed();
    // On the run's grid (the common step of a paired run, else dt_s).
    collect_events(cyber::snap_bank(bank, grid, sys.stores, opt.dt_s, n_steps, paired_dt_s));
    bind_injectors();
    prepare_monitors();
    relays.prepare(relay_params, relay_inputs, relay_devices, relay_grid);
    if (opt.stator_dc_terms) {
      prepare_switching();
    }
    step = 0;
    newton_total = 0;
    newton_max_one = 0;
    max_residual_pu = 0.0;
    counters = {};
    last_stats.reset();
    max_jacobian_norm = detail::factor_initial_jacobian(sys.network, sys.stores,
                                                        {.t_s = 0.0,
                                                         .dt_s = opt.dt_s,
                                                         .m = control::wecc::Method::Trapezoidal,
                                                         .input_epoch = input_epoch},
                                                        v, *lu, *ws);
    prepared = true;
    // The history before t = 0 is the steady state the run starts from.
    if (!fundamental.empty()) {
      fundamental.start(v);
    }
    frequency_means.start();
    record();  // row 0 is the power-flow state, no solve
    sample_common(0);
  }

  /// The DC network's inductor count n_s, from its element list
  /// (DcNetwork::elements_of; its refusals propagate).
  [[nodiscard]] std::size_t dc_inductors() const {
    return detail::DcNetwork::elements_of(sys.network, sys.stores).inductors.size();
  }

  [[nodiscard]] detail::StatorDcBytes model_bytes() const {
    return detail::stator_dc_bytes(sys.network.size(), sys.network.branch_count(),
                                   sys.machine_count, dc_inductors());
  }

  /// The model's buffers counted and refused above
  /// kMaxStatorDcBytes before any is sized, the event-time network and the
  /// DC network sized (nothing is factored before an event: the LU and the
  /// modes are formed afresh at each one, so a device-only bus or a kept
  /// pivot cannot fail here), each store's own sizes and refusals, and the
  /// topology epoch the invariant starts from.
  void prepare_switching() {
    const std::size_t inductors = dc_inductors();
    detail::check_stator_dc_bytes(
        detail::stator_dc_bytes(sys.network.size(), sys.network.branch_count(), sys.machine_count,
                                inductors),
        sys.network.size(), sys.machine_count, inductors, detail::kMaxStatorDcBytes);
    event_net.emplace(sys.network, sys.stores);
    dc_net.emplace(sys.network, sys.stores);
    for (const auto& s : sys.stores) {
      s->prepare_switching(opt.dt_s, *dc_net);
    }
    record_topology();
  }

  [[nodiscard]] std::uint64_t service_changes() const {
    std::uint64_t sum = 0;
    for (const auto& s : sys.stores) {
      sum += s->service_changes();
    }
    return sum;
  }

  void record_topology() {
    seen_network_epoch = sys.network.epoch();
    seen_service_changes = service_changes();
  }

  /// The handle_event invariant: before step k's work, the network and every
  /// device's in-service state are as the last event-time solve (or
  /// prepare()) left them. A change made elsewhere would get no jump and no
  /// error; it is refused here, naming the step.
  void check_topology(std::size_t k) const {
    const std::uint64_t epoch = sys.network.epoch();
    const std::uint64_t service = service_changes();
    if (epoch != seen_network_epoch || service != seen_service_changes) {
      throw SolverError(std::format(
          "rms: the stator DC model at step {} (t = {} s): the network (apply count {} against "
          "{}) or a device's in-service state ({} changes against {}) changed outside an event "
          "step, so no jump was formed for it; every run-time change must pass through the "
          "event step's handle_event",
          k, emt::detail::grid_time(k, opt.dt_s), epoch, seen_network_epoch, service,
          seen_service_changes));
    }
  }

  // NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

  /// At event step `k`: dV of M_new dV = (M_old - M_new) V_k - I_rem on the
  /// full event-time network (detail::solve_event: the topology, the
  /// in-service ports, the dense LU afresh), the DC network's jump, loop
  /// basis and modes from it (DcNetwork::on_event), both handed to every
  /// store; then the topology epoch the next steps are checked against.
  void switching(std::size_t k) {
    if (!event_net || !dc_net) {
      throw Error("rms: a switching step without its event network (prepare() builds both)");
    }
    detail::EventNetwork& ev = *event_net;
    const double t_s = emt::detail::grid_time(k, opt.dt_s);
    detail::solve_event(ev, sys.network, schedule.changes, k, sys.stores, v, t_s);
    ++counters.event_factorisations;
    dc_net->on_event(sys.network, ev, schedule.changes, k, sys.stores, v, t_s);
    const detail::SwitchingView view{.t_s = t_s, .dv_pu = ev.dv(), .dc = *dc_net};
    for (const auto& s : sys.stores) {
      s->on_switching(view);
    }
    record_topology();
  }

  double sample(const Probe& p) const {
    return p.slot >= 0 ? util::magnitude(v[static_cast<std::size_t>(p.slot)]) : *p.target;
  }

  /// The next row, at its grid time (RunRecorder::record).
  void record() {
    recorder.record(opt.record_every, opt.dt_s, [this](const Probe& p) { return sample(p); });
  }

  /// At event step k, after row k holds the pre-event solve: the active set
  /// is every change with on_step <= k < off_step, so the values are
  /// recomputed from the base and nothing is applied twice; then each store
  /// acts on its own devices (a trip's freeze).
  void handle_event(std::size_t k) {
    active.clear();
    for (const detail::ScheduledChange& sc : schedule.changes) {
      if (detail::active_at(sc, k)) {
        active.push_back(sc.change);
      }
    }
    if (event_net) {
      event_net->hold_pre_event(sys.network, v);
    }
    sys.network.apply(active);
    for (const auto& s : sys.stores) {
      s->on_event(k);
    }
    if (event_net) {
      switching(k);
    }
  }

  /// A breakpoint step that is not a network event step. Each store's
  /// on_event (a no-op on such a step: no device trips there), then the
  /// input epoch, so the chord's key differs at the step's first solve.
  /// No hold_pre_event, no Network::apply (whose epoch bump
  /// would fail check_topology at k + 1) and no switching(k) (which would
  /// re-form the DC network's modes of an unchanged network).
  void control_only_event(std::size_t k) {
    for (const auto& s : sys.stores) {
      s->on_event(k);
    }
    ++input_epoch;
  }

  /// One solve into `t_s` over `dt_s` under `m` from the first iterate `v`,
  /// `accepted` the previous solve's accepted voltages (v itself unless the
  /// predictor moved it), its stats folded into the run's diagnostics.
  /// `p2` is the solve's target in half steps (2k + 2
  /// for step k's full step, 2k + 1 for its first half step): the injectors'
  /// taps are written from it before the solve, their probes and
  /// history after it (the history takes the full-step solves only).
  void solve(double t_s, double dt_s, control::wecc::Method m,
             std::span<const std::complex<double>> accepted, std::int64_t p2) {
    bank.before_solve(p2);
    if (observer) {
      observer({.net = sys.network,
                .stores = sys.stores,
                .t_s = t_s,
                .dt_s = dt_s,
                .m = m,
                .v_pu = accepted,
                .start_pu = v,
                .previous = last_stats ? &*last_stats : nullptr});
    }
    if (!lu || !ws) {
      throw Error("rms: a solve before prepare() made its LU and workspace");
    }
    const detail::NewtonStats st = detail::newton_solve(
        sys.network, sys.stores, {.t_s = t_s, .dt_s = dt_s, .m = m, .input_epoch = input_epoch}, v,
        *lu, *ws);
    detail::count_solve(counters, st);
    last_stats = st;
    newton_total += static_cast<std::size_t>(st.iterations);
    newton_max_one = std::max(newton_max_one, st.iterations);
    max_residual_pu = std::max(max_residual_pu, st.residual_inf_pu);
    max_jacobian_norm = std::max(max_jacobian_norm, st.jacobian_norm);
    bank.after_solve(p2);  // after the stores' accept() inside newton_solve
  }

  /// Step k -> k + 1: at a network event step the changes due at k
  /// (handle_event), at a control-only breakpoint step the stores'
  /// on_event and the input bump (the two cursors are disjoint by
  /// collect_events), then, at a network event step with Options::cda, two
  /// backward-Euler solves of dt / 2 into t_k + dt / 2 and t_{k+1}, at a
  /// control-only step with it the selective step; otherwise one trapezoidal
  /// solve into t_{k+1}, from the extrapolation where its guard allows (not
  /// at an event step of either kind, not at the step after one, not at step
  /// 0). Then the row record_every asks for.
  void step_once(std::size_t k) {
    const StepKind kind = take_events(k);
    solve_step(k, kind);
    previous_step_event = kind != StepKind::Plain;
    finish_step(k);
  }

  /// What step k is: a network event step, a control-only breakpoint step
  /// or neither.
  enum class StepKind : std::uint8_t { Plain, Network, Damped, ControlOnly };

  /// Step k's events, in step_once's order: the topology check, the network
  /// event or else the control-only breakpoint.
  StepKind take_events(std::size_t k) {
    if (event_net) {
      check_topology(k);
    }
    const bool net = events.take(k);
    const bool ctl = breakpoints.take(k);
    const bool damped = damped_breakpoints.take(k);
    if (net) {
      handle_event(k);
      return StepKind::Network;
    }
    if (ctl || damped) {
      control_only_event(k);
      return damped ? StepKind::Damped : StepKind::ControlOnly;
    }
    return StepKind::Plain;
  }

  /// Each store's right-limit refresh at step k under the bank's
  /// right-limit taps.
  void refresh_right_limits(std::size_t k) {
    bank.before_right_limit(k);
    for (const auto& s : sys.stores) {
      s->refresh_right_limit();
    }
  }

  /// Step k's solves into t_{k+1}: at a network event step with cda the
  /// stores' right-limit refresh
  /// and two backward-Euler half steps; at a control-only step with
  /// cda the refresh and one trapezoidal solve; one trapezoidal solve
  /// otherwise, from the extrapolation where its guard allows (at no event
  /// step).
  void solve_step(std::size_t k, StepKind kind) {
    const double h = opt.dt_s;
    const double t_next = emt::detail::grid_time(k + 1, h);
    const auto p2_next = 2 * static_cast<std::int64_t>(k + 1);
    const bool event = kind != StepKind::Plain;
    if ((kind == StepKind::Network || kind == StepKind::Damped) && opt.cda) {
      if (network_step_refresh) {
        refresh_right_limits(k);
      }
      const double t_half = (static_cast<double>(k) + 0.5) * h;
      solve(t_half, h / 2.0, control::wecc::Method::BackwardEuler, v, p2_next - 1);
      solve(t_next, h / 2.0, control::wecc::Method::BackwardEuler, v, p2_next);
    } else if (event) {
      if (opt.cda) {
        refresh_right_limits(k);
      }
      solve(t_next, h, control::wecc::Method::Trapezoidal, v, p2_next);
    } else {
      // Not an event step on this branch: the guard's event_now is false.
      detail::start_iterate(v, v_previous, detail::extrapolates(k, false, previous_step_event));
      solve(t_next, h, control::wecc::Method::Trapezoidal, v_previous, p2_next);
    }
  }

  /// After step k's accepted full step: the transducers, the row
  /// record_every asks for, then the monitors and the relays.
  void finish_step(std::size_t k) {
    if (!fundamental.empty()) {
      fundamental.after_full_step(k + 1, v);
    }
    frequency_means.after_full_step(k + 1);
    const std::size_t stride = opt.record_every;
    if (stride != 0 && (k + 1) % stride == 0) {
      record();
    }
    sample_common(k + 1);
    trip_internal(k + 1);
  }

  // NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

  bool advance(std::size_t steps) {
    if (!prepared) {
      throw Error("prepare() must be called before advance()");
    }
    const std::size_t end = emt::detail::advance_end(step, steps, n_steps);
    for (; step < end; ++step) {
      protection::recording_failure(failure, emt::detail::grid_time(step + 1, opt.dt_s),
                                    [&] { step_once(step); });
    }
    return step < n_steps;
  }
};

Simulator::Simulator(const grid::Case& solved, const pf::Solution& sol, const grid::Dynamics* dyn,
                     const build::Options& build, Options opt) {
  validate(opt);
  impl_ = std::make_unique<Impl>(solved, sol, dyn, build, opt);
}

Simulator::Simulator(Simulator&&) noexcept = default;
Simulator& Simulator::operator=(Simulator&&) noexcept = default;
Simulator::~Simulator() = default;

void Simulator::probe(std::string_view spec) {
  // Before any lookup: a transducer probe registers in its set before the
  // recorder sees it, so a late one must not get that far.
  if (impl_->prepared) {
    throw Error(emt::detail::probe_after_prepare(spec));
  }
  const auto parsed = emt::detail::split_probe_spec(spec);
  if (!parsed) {
    throw NetlistError(
        "probe \"" + std::string(spec) +
        "\": expected \"<kind>(<name>)\", e.g. \"vt(<bus>)\" or \"speed(<machine>)\"");
  }
  if (parsed->kind == emt::detail::kNodeVoltageProbe ||
      parsed->kind == emt::detail::kCurrentProbe) {
    throw NetlistError("rms: probe kind '" + std::string(parsed->kind) +
                       "' is an EMT probe; the RMS run has node voltages only as vt(<bus>)");
  }
  if (parsed->kind == emt::detail::kBusVoltageProbe) {
    impl_->probe_bus_voltage(spec, parsed->name);
  } else if (emt::detail::is_fundamental_probe_kind(parsed->kind)) {
    impl_->probe_fundamental(spec, parsed->name);
  } else if (parsed->kind == emt::detail::kFrequencyMeanProbe) {
    impl_->probe_frequency_mean(spec, parsed->name);
  } else if (parsed->kind == emt::detail::kBusFrequencyProbe) {
    impl_->probe_bus_frequency(spec, parsed->name);
  } else if (parsed->kind == emt::detail::kInjectorProbe ||
             parsed->kind == emt::detail::kInjectorInputProbe) {
    impl_->probe_injector(spec, parsed->kind, parsed->name);
  } else {
    impl_->probe_device(spec, parsed->kind, parsed->name);
  }
}

void Simulator::add_perturbation(cyber::Params p) {
  Impl& im = *impl_;
  if (im.prepared) {
    throw Error(
        "add_perturbation: must be called before prepare(), which sizes every history "
        "and alternate model before the time loop");
  }
  im.bank.add(std::move(p));
}

void Simulator::set_paired_run(double common_dt_s) {
  Impl& im = *impl_;
  if (im.prepared) {
    throw Error("set_paired_run: must be called before prepare()");
  }
  im.paired_dt_s = cyber::checked_common_step("set_paired_run", common_dt_s);
}

const std::vector<cyber::SnappedWindow>& Simulator::snapped_perturbations() const {
  return impl_->windows;
}

void Simulator::add_specification(stl::Params p) {
  Impl& im = *impl_;
  if (im.prepared) {
    throw Error("add_specification: must be called before prepare(), which sizes every monitor");
  }
  stl::add_checked(im.specifications, std::move(p));
}

std::vector<SpecificationScore> Simulator::scores() const {
  return impl_->monitor.scores();
}

std::size_t Simulator::formula_count() const {
  return impl_->monitor.formula_count();
}

void Simulator::scores_into(std::span<LiveFormulaScore> out) const {
  const Impl& im = *impl_;
  // The monitor samples j with j M <= step; none before prepare().
  const std::size_t taken = im.prepared ? (im.step / im.common_stride) + 1 : 0;
  im.monitor.live_scores_into(taken, out);
}

void Simulator::add_relay(protection::RelayParams p) {
  Impl& im = *impl_;
  if (im.prepared) {
    throw Error(
        "add_relay: must be called before prepare(), which sizes every relay and its "
        "transducers");
  }
  protection::check_relay_added(
      p, im.relay_params,
      std::ranges::contains(im.sys.relayed, p.device, &detail::System::Relayed::device));
  im.relay_params.push_back(std::move(p));
}

std::vector<RelayReport> Simulator::relays() const {
  return impl_->relays.reports();
}

OutcomeRecord Simulator::outcome() const {
  const Impl& im = *impl_;
  OutcomeRecord out =
      protection::make_outcome(im.relays, im.monitor.scores(), im.failure,
                               im.prepared && im.step == im.n_steps, im.step, im.n_steps);
  emt::detail::append_internal_trips(
      out, im.relayed, [&im](std::size_t r) { return im.sys.relayed.at(r).device; }, im.opt.dt_s);
  return out;
}

void Simulator::prepare() {
  impl_->failure.reset();
  protection::recording_failure(impl_->failure, 0.0, [this] { impl_->prepare(); });
}

bool Simulator::advance(std::size_t steps) {
  return impl_->advance(steps);
}

Result Simulator::run() {
  prepare();
  impl_->advance(impl_->n_steps);
  return impl_->recorder.result();
}

const Result& Simulator::result() const {
  return impl_->recorder.result();
}

std::size_t Simulator::total_steps() const {
  return impl_->n_steps;
}

std::size_t Simulator::record_every() const {
  return impl_->opt.record_every;
}

std::size_t Simulator::probe_count() const {
  return impl_->recorder.probe_count();
}

std::size_t Simulator::stator_dc_bytes() const {
  const Impl& im = *impl_;
  return im.opt.stator_dc_terms ? im.model_bytes().total() : 0;
}

const std::vector<emt::SnappedEvent>& Simulator::snapped_events() const {
  return impl_->schedule.snapped;
}

std::string_view Simulator::backend_name() const {
  return impl_->lu->name();
}

std::size_t Simulator::newton_iterations() const {
  return impl_->newton_total;
}

int Simulator::max_newton_iterations_in_one_solve() const {
  return impl_->newton_max_one;
}

double Simulator::max_kcl_residual_pu() const {
  return impl_->max_residual_pu;
}

double Simulator::max_jacobian_norm() const {
  return impl_->max_jacobian_norm;
}

std::size_t Simulator::bus_count() const {
  return impl_->sys.network.size();
}

std::size_t Simulator::machine_count() const {
  return impl_->sys.machine_count;
}

std::size_t Simulator::inverter_count() const {
  return impl_->sys.inverter_count;
}

void detail::SimulatorTestAccess::add_store(Simulator& sim, std::unique_ptr<DeviceStore> store,
                                            std::span<const std::size_t> covered_generators) {
  Simulator::Impl& im = *sim.impl_;
  if (im.prepared) {
    throw Error("add_store: must be called before prepare()");
  }
  im.sys.add_store(std::move(store), covered_generators);
}

const detail::Network& detail::SimulatorTestAccess::network(const Simulator& sim) {
  return sim.impl_->sys.network;
}

void detail::SimulatorTestAccess::set_pivot_threshold(Simulator& sim, double pivot_threshold) {
  Simulator::Impl& im = *sim.impl_;
  if (im.prepared) {
    throw Error("set_pivot_threshold: must be called before prepare()");
  }
  im.lu = emt::detail::make_sparse_lu(im.opt.backend, pivot_threshold);
}

void detail::SimulatorTestAccess::hold_jacobian_to_network(Simulator& sim) {
  Simulator::Impl& im = *sim.impl_;
  if (im.prepared) {
    throw Error("hold_jacobian_to_network: must be called before prepare()");
  }
  im.network_jacobian_only = true;
  im.policy = JacobianPolicy::RefreshEveryUpdate;
}

void detail::SimulatorTestAccess::refresh_jacobian_every_update(Simulator& sim) {
  Simulator::Impl& im = *sim.impl_;
  if (im.prepared) {
    throw Error("refresh_jacobian_every_update: must be called before prepare()");
  }
  im.policy = JacobianPolicy::RefreshEveryUpdate;
}

void detail::SimulatorTestAccess::sample_breakpoints_plainly(Simulator& sim) {
  Simulator::Impl& im = *sim.impl_;
  if (im.prepared) {
    throw Error("sample_breakpoints_plainly: must be called before prepare()");
  }
  im.plain_breakpoints = true;
}

void detail::SimulatorTestAccess::skip_network_step_refresh(Simulator& sim) {
  Simulator::Impl& im = *sim.impl_;
  if (im.prepared) {
    throw Error("skip_network_step_refresh: must be called before prepare()");
  }
  im.network_step_refresh = false;
}

void detail::SimulatorTestAccess::set_held_blocks(Simulator& sim, HeldBlocks blocks) {
  Simulator::Impl& im = *sim.impl_;
  if (im.prepared) {
    throw Error("set_held_blocks: must be called before prepare()");
  }
  im.held_blocks = blocks;
}

void detail::SimulatorTestAccess::set_stator_dc_cutoff(Simulator& sim, double tol_pu) {
  Simulator::Impl& im = *sim.impl_;
  if (im.prepared) {
    throw Error("set_stator_dc_cutoff: must be called before prepare()");
  }
  for (const auto& s : im.sys.stores) {
    if (auto* g = dynamic_cast<GenrouRmsStore*>(s.get())) {
      g->set_dc_cutoff_speed_pu(tol_pu);
    }
  }
}

void detail::SimulatorTestAccess::set_stator_dc_truncation(Simulator& sim, bool on) {
  Simulator::Impl& im = *sim.impl_;
  if (im.prepared) {
    throw Error("set_stator_dc_truncation: must be called before prepare()");
  }
  for (const auto& s : im.sys.stores) {
    if (auto* g = dynamic_cast<GenrouRmsStore*>(s.get())) {
      g->set_dc_truncation(on);
    }
  }
}

const detail::DcNetwork* detail::SimulatorTestAccess::dc_network(const Simulator& sim) {
  const Simulator::Impl& im = *sim.impl_;
  return im.dc_net ? &*im.dc_net : nullptr;
}

detail::SolverCounters detail::SimulatorTestAccess::solver_counters(const Simulator& sim) {
  return sim.impl_->counters;
}

std::uint64_t detail::SimulatorTestAccess::input_epoch(const Simulator& sim) {
  return sim.impl_->input_epoch;
}

void detail::SimulatorTestAccess::apply_outside_event(Simulator& sim,
                                                      std::span<const Change> active) {
  Simulator::Impl& im = *sim.impl_;
  if (!im.prepared) {
    throw Error("apply_outside_event: must be called after prepare()");
  }
  im.sys.network.apply(active);
}

void detail::SimulatorTestAccess::store_events_outside_event(Simulator& sim, std::size_t step) {
  Simulator::Impl& im = *sim.impl_;
  if (!im.prepared) {
    throw Error("store_events_outside_event: must be called after prepare()");
  }
  for (const auto& s : im.sys.stores) {
    s->on_event(step);
  }
}

void detail::SimulatorTestAccess::observe_solves(Simulator& sim,
                                                 std::function<void(const SolveView&)> observer) {
  Simulator::Impl& im = *sim.impl_;
  if (im.prepared) {
    throw Error("observe_solves: must be called before prepare()");
  }
  im.observer = std::move(observer);
}

std::span<const std::unique_ptr<detail::DeviceStore>> detail::SimulatorTestAccess::stores(
    const Simulator& sim) {
  return sim.impl_->sys.stores;
}

const detail::EventNetwork* detail::SimulatorTestAccess::event_network(const Simulator& sim) {
  const Simulator::Impl& im = *sim.impl_;
  return im.event_net ? &*im.event_net : nullptr;
}

std::size_t detail::SimulatorTestAccess::control_only_steps(const Simulator& sim) {
  return sim.impl_->breakpoints.size();
}

std::size_t detail::SimulatorTestAccess::relayed_device(const Simulator& sim,
                                                        std::string_view name) {
  const std::vector<System::Relayed>& list = sim.impl_->sys.relayed;
  const auto it = std::ranges::find(list, name, &System::Relayed::device);
  if (it == list.end()) {
    throw Error("relayed_device: '" + std::string(name) + "' is not a relayed device");
  }
  return static_cast<std::size_t>(it - list.begin());
}

emt::detail::RunTimeTrip detail::SimulatorTestAccess::trip(Simulator& sim, std::size_t r,
                                                           std::size_t k) {
  return sim.impl_->trip(r, k);
}

void detail::SimulatorTestAccess::set_relay_input(Simulator& sim, std::string_view device,
                                                  protection::Quantity q, const double* x) {
  if (!sim.impl_->prepared) {
    throw Error("set_relay_input: must be called after prepare(), which builds the relays");
  }
  sim.impl_->relays.set_input(device, q, x);
}

double Simulator::vref(std::string_view machine) const {
  const auto [g, m] =
      device_named<const detail::GenrouRmsStore>(impl_->sys.stores, machine, "vref()", "machine");
  return g->vref(m);
}

void Simulator::set_vref(std::string_view machine, double vref_pu) {
  const auto [g, m] =
      device_named<detail::GenrouRmsStore>(impl_->sys.stores, machine, "set_vref()", "machine");
  g->set_vref(m, vref_pu);
  ++impl_->input_epoch;
}

double Simulator::pref(std::string_view machine) const {
  const auto [g, m] =
      device_named<const detail::GenrouRmsStore>(impl_->sys.stores, machine, "pref()", "machine");
  return g->pref(m);
}

void Simulator::set_pref(std::string_view machine, double pref_pu) {
  const auto [g, m] =
      device_named<detail::GenrouRmsStore>(impl_->sys.stores, machine, "set_pref()", "machine");
  g->set_pref(m, pref_pu);
  ++impl_->input_epoch;
}

void Simulator::set_plant_pref(std::string_view inverter, double p_pu) {
  const auto [w, m] = device_named<detail::WeccIbrRmsStore>(impl_->sys.stores, inverter,
                                                            "set_plant_pref()", "inverter");
  w->set_plant_pref(m, p_pu);
  ++impl_->input_epoch;
}

void Simulator::set_qref(std::string_view inverter, double q_pu) {
  const auto [w, m] =
      device_named<detail::WeccIbrRmsStore>(impl_->sys.stores, inverter, "set_qref()", "inverter");
  w->set_qref(m, q_pu);
  ++impl_->input_epoch;
}

void Simulator::set_pref_hold(std::string_view inverter, double p_pu) {
  const auto [w, m] = device_named<detail::WeccIbrRmsStore>(impl_->sys.stores, inverter,
                                                            "set_pref_hold()", "inverter");
  w->set_pref_hold(m, p_pu);
  ++impl_->input_epoch;
}

}  // namespace dommel::rms
