#include "dommel/emt/simulator.hpp"

#include "dommel/cyber/params.hpp"
#include "dommel/errors.hpp"
#include "dommel/protection/params.hpp"
#include "dommel/result.hpp"
#include "dommel/stl/params.hpp"

#include "cyber/bank.hpp"
#include "cyber/injector.hpp"
#include "emt/circuit.hpp"
#include "emt/device.hpp"
#include "emt/fidelity_access.hpp"
#include "emt/grid_time.hpp"
#include "emt/loop_network.hpp"
#include "emt/probe_spec.hpp"
#include "emt/refine_prepare.hpp"
#include "emt/refine_sizing.hpp"
#include "emt/refine_window.hpp"
#include "emt/run_record.hpp"
#include "emt/solve_hook.hpp"
#include "emt/sparse_lu.hpp"
#include "protection/relay.hpp"
#include "protection/relay_run.hpp"
#include "protection/transducer.hpp"
#include "stl/monitor.hpp"
#include "util/elementary.hpp"
#include "util/finite_checks.hpp"
#include "util/index.hpp"
#include "util/wall_clock.hpp"
#include "util/worker_pool.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <format>
#include <functional>
#include <iterator>
#include <map>
#include <memory>
#include <numbers>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

namespace dommel::emt {

namespace {

enum class ProbeKind : std::uint8_t {
  Ground,
  Node,
  Resistor,
  Inductor,
  Capacitor,
  VoltageSource,
  CurrentSource,
  Switch,
  Line,
  Transformer,
  CoupledInductor,
  Device,      // a device store's ProbeTarget
  BusVoltage,  // vt(<bus>)
};

/// `index` is the unknown index for Node and the element index within its
/// store for the netlist element kinds. `winding` selects which winding of a
/// CoupledInductor is sampled (0 for every other kind). `target` is a
/// Device probe's value; `phase` (the unknowns of <bus>.a|b|c) and
/// `inv_base` (1 / peak phase base) define a BusVoltage probe.
struct Probe {
  ProbeKind kind;
  int index = 0;
  int winding = 0;
  const double* target = nullptr;
  std::array<int, 3> phase{};
  double inv_base = 0.0;
};

template <class Element>
int index_of(const std::vector<Element>& elements, std::string_view name) {
  const auto it = std::ranges::find(elements, name, &Element::name);
  return it == elements.end() ? -1 : static_cast<int>(it - elements.begin());
}

}  // namespace

struct Simulator::Impl {
  Impl(Netlist net_in, Options opt_in)
      : net(std::move(net_in)),
        opt(opt_in),
        n_steps(detail::step_count(opt.t_end, opt.dt)),
        devices(detail::make_device_stores(net, opt.dt)),
        circuit(detail::build_circuit(net, opt.dt, devices)),
        lu(detail::make_sparse_lu(opt.backend, std::nullopt, opt.klu_replay)),
        prep({.net = net,
              .opt = opt,
              .devices = devices,
              .circuit = circuit,
              .lu = lu,
              .solve_in_place = solve_in_place,
              .damper_certificate = damper_certificate,
              .solve_phasors = solve_phasors,
              .frequency_hz = frequency_hz,
              .n_steps = n_steps,
              .phasor_stamps = phasor_stamps,
              .relay_params = relay_params,
              .bank = bank,
              .events = events,
              .breakpoints = breakpoints,
              .forced_window = forced_window,
              .scored_buses = [this] { return scored_buses(); },
              .prewarp_w0 = [this] { return prewarp_w0(); }}) {
    lu->bound_kept_backward_error(kKeptSequenceUnitsPerUnknown);
  }

  /// A refactorisation on a kept pivot
  /// sequence must solve with a normwise backward error of at most n u, the
  /// order of what Gaussian elimination without growth guarantees; the
  /// factorisations that chose their pivots measured at most 0.035 n u.
  static constexpr double kKeptSequenceUnitsPerUnknown = 1.0;

  Netlist net;
  Options opt;
  std::size_t n_steps;
  // Device stores (declared before `circuit`, which is compiled with them).
  std::vector<std::unique_ptr<detail::DeviceStore>> devices;
  detail::Circuit circuit;
  std::unique_ptr<detail::SparseLu> lu;

  // The probe columns (the memory plan reads their count before
  // prepare()) and, from prepare(), the planned rows.
  detail::RunRecorder<Probe> recorder;
  std::vector<double> x;       // right-hand side in, solution out
  detail::EventCursor events;  // network event steps: CDA's half steps under opt.cda
  detail::EventStages stages;  // x_n and the stages of a four-stage event step's elements
  // The injectors' breakpoints that are not network event steps, each a
  // control-only event step under opt.cda;
  // empty without CDA, whose breakpoints stay in `events`.
  detail::EventCursor breakpoints;
  std::vector<SnappedEvent> snapped;
  std::size_t step = 0;
  std::size_t factor_count = 0;
  std::size_t n_solves = 0;
  bool prepared = false;
  // Set once prepare_monitors() has sized the monitors; false from the start of
  // prepare(), so a prepare() that failed before them scores nothing.
  bool monitors_built = false;
  // The right-limit refresh at a network event step under CDA;
  // false only through
  // detail::SimulatorTestAccess::skip_network_step_refresh, the null test's
  // comparison run.
  bool network_step_refresh = true;
  // detail::SimulatorTestAccess::skip_damper_certificate (a test seam).
  bool damper_certificate = true;
  // Simulator::damper_wall(): set by prepare_certified_network() when it
  // certified at least one terminal.
  std::optional<DamperWall> damper_wall;
  // With Options::time_damper: the run-time certificate's time [s].
  double certificate_events_s = 0.0;
  // detail::SimulatorTestAccess::force_refine_window (a test seam): the
  // window's length [s] and ratio that replace the sized policy's.
  std::optional<std::pair<double, unsigned>> forced_window;
  // Real-time runtime access (detail::SimulatorRtAccess): null outside a
  // real-time session, so every solve stays hook-free by default.
  detail::SolveHook* hook = nullptr;
  // Initial steady state: w and one phasor per node, given directly
  // (set_initial_phasors) or solved at prepare() (set_steady_state).
  bool have_phasors = false;
  bool solve_phasors = false;  // set_steady_state: node_phasors computed at prepare()
  double frequency_hz = 0.0;
  double omega = 0.0;
  std::vector<std::complex<double>> node_phasors;
  // Extra steady-state stamps: every device store's phasor_stamp (its
  // Norton admittance and phasor injection), rebuilt at prepare().
  std::vector<detail::PhasorStamp> phasor_stamps;
  // Every device store's measure_interfaces, at prepare().
  std::vector<InterfaceReport> interfaces;
  // A x = b in place with the current factorisation, for the stores'
  // interface reports (measure_interfaces).
  const std::function<void(std::span<double>)> solve_in_place = [this](std::span<double> b) {
    lu->solve(b);
  };
  // vt(<bus>) bases: peak phase-to-ground base voltage per bus number.
  std::map<int, double> bus_bases;
  bool have_bus_bases = false;
  // Perturbation injectors: the bank, the common
  // step of a paired run (set_paired_run), the grid prepare() snapped them
  // on, and their snapped windows.
  cyber::Bank bank;
  std::optional<double> paired_dt_s;
  // The monitors' common grid of set_monitor_step(): the specifications and
  // the f_meas transducers sample it, the perturbations do not snap on it.
  std::optional<double> monitor_dt_s;
  cyber::Grid grid;
  std::vector<cyber::SnappedWindow> windows;
  // The transducers: the
  // one-cycle fundamental voltages of the buses that vt_fund, vt_fund_min or
  // vt_fund_max name, and the six-cycle frequency means of f_meas.
  protection::EmtVoltageTransducers fundamental;
  // Run-time trips: each relayed device of
  // the netlist (Netlist::relayed_devices, in its order), the store that
  // trips it, its index there and its breaker's switches, resolved in
  // prepare().
  struct RelayTarget {
    detail::DeviceStore* store = nullptr;
    std::size_t device = 0;
    std::array<std::size_t, 3> breaker{};
    bool decided = false;  // a decision of this run, applied or after the run
    // A decision of the device's own protection (DeviceStore::internal_trip):
    // its element, value and step.
    std::optional<detail::InternalTrip> internal;
    std::size_t internal_step = 0;
    bool internal_after_run = false;
  };
  std::vector<RelayTarget> relayed;
  // The indices into `relayed` of the devices with a protection of their
  // own (DeviceStore::has_internal_trip), resolved in prepare(): the only
  // ones trip_internal polls.
  std::vector<std::size_t> internal_relayed;
  // The stores that override each per-step hook (DeviceStore::step_hooks), in
  // store order, resolved in prepare(): the only ones the time loop calls.
  std::vector<const detail::DeviceStore*> correcting;
  std::vector<detail::DeviceStore*> windowed;
  std::vector<detail::DeviceStore*> refreshing;
  // The specifications and their
  // monitors on the common grid of set_monitor_step() or set_paired_run():
  // the records in the order added, the run they read (built in prepare()
  // before the transducers are sized), the monitors, and M, the steps per
  // common step.
  std::vector<stl::Params> specifications;
  // One scoring channel: the run the records read, their monitor and the
  // frequency means they sample.
  struct MonitorChannel {
    stl::RunContext run;
    stl::Monitor monitor;
    protection::FrequencyMeans means;
  };
  MonitorChannel common;
  // The native records: scored on the
  // run's own step by a monitor of their own, on frequency means sampled
  // at every step (the running form); `native_buses` when one reads
  // the voltage magnitudes, formed then at every step. `split` keeps the
  // records' order for the scores.
  stl::ResolutionSplit split;
  MonitorChannel native;
  // The fidelity trace: the
  // record step s_0 its native rows are taken at, set before prepare() by
  // detail::SimulatorFidelityAccess::set_trace; none, no trace.
  std::optional<double> trace_step_s;
  // The display's trace: set_live_trace;
  // the same rows on the common grid, without the switch flags, dropped
  // with a note when above stl::kMaxFidelityBytes. The fidelity trace wins
  // when both are set.
  bool live_trace = false;
  std::string live_trace_note;
  bool native_buses = false;
  // Each f_bus(<bus>) probe's name and bus, checked at prepare() against
  // the rocof records that read a bus frequency (stl::check_bus_frequency_probe).
  std::vector<std::pair<std::string, int>> bus_frequency_probes;
  // The relays on the same common
  // grid: the records in the order added, the signals each reads
  // (registered before the transducers are sized), the netlist's relayed
  // index of each device, and the relays. M = H / dt, the run's steps per
  // common step, is the monitors' and the relays' one stride.
  std::vector<protection::RelayParams> relay_params;
  std::vector<protection::RelayInputs> relay_inputs;
  std::vector<std::size_t> relay_devices;
  protection::RelayGrid relay_grid;
  protection::Relays relays;
  std::size_t common_stride = 1;
  // The run's solver failure, if it stopped on a SolverError (the outcome).
  std::optional<protection::RunFailure> failure;
  // The certificate and refinement pipeline of prepare(), and what it leaves
  // for the time loop (declared after every member it reads).
  detail::RefinePrepare prep;

  /// Common checks of set_initial_phasors / set_steady_state.
  void check_start_frequency(std::string_view who, double f) const {
    if (prepared) {
      throw Error(std::string(who) + ": must be called before prepare()");
    }
    // Nyquist: the trapezoidal steady state needs tan(w dt / 2) finite.
    if (!util::is_positive_finite(f) || f * opt.dt >= 0.5) {
      throw NetlistError(std::string(who) +
                         ": frequency must be finite and in (0, 1/(2 dt)), got " +
                         std::to_string(f) + " Hz");
    }
  }

  void add_probe(std::string name, Probe p) {
    recorder.add(std::move(name), p, prepared);
  }

  /// A bus of a vt(<bus>) or transducer probe: its number, the unknowns of
  /// its phase nodes <bus>.a|b|c and its peak phase-to-ground base [V].
  struct BusNodes {
    int number = 0;
    std::array<int, 3> phase{};
    double base_pk_v = 0.0;
  };

  /// `bus` must be a bus number with a base from set_bus_bases() and phase
  /// nodes <bus>.a|b|c in the netlist.
  [[nodiscard]] BusNodes bus_nodes(std::string_view spec, std::string_view bus) const {
    const std::string name(spec);
    if (!have_bus_bases) {
      throw NetlistError("probe " + name + ": no bus base voltages (call set_bus_bases() first)");
    }
    const std::string text(bus);
    const std::optional<int> number = detail::parse_bus_number(text);
    if (!number) {
      throw NetlistError("probe " + name + ": \"" + text + "\" is not a bus number");
    }
    const auto base = bus_bases.find(*number);
    if (base == bus_bases.end()) {
      throw NetlistError("probe " + name + ": no base voltage for bus " + text);
    }
    BusNodes b{.number = *number, .base_pk_v = base->second};
    constexpr std::array<const char*, 3> kPhase = {".a", ".b", ".c"};
    const std::string unknown = "probe " + name + ": unknown node ";
    for (std::size_t k = 0; k < kPhase.size(); ++k) {
      std::string node = text;
      node += kPhase.at(k);
      const auto id = net.find_node(node);
      if (!id) {
        throw NetlistError(unknown + node);
      }
      b.phase.at(k) = *id;
    }
    return b;
  }

  /// vt(<bus>).
  void probe_bus_voltage(std::string_view spec, std::string_view bus) {
    const BusNodes b = bus_nodes(spec, bus);
    add_probe(
        std::string(spec),
        Probe{.kind = ProbeKind::BusVoltage, .phase = b.phase, .inv_base = 1.0 / b.base_pk_v});
  }

  /// vt_fund(<bus>), vt_fund_min(<bus>), vt_fund_max(<bus>): the one-cycle
  /// fundamental voltage of the bus's phases.
  void probe_fundamental(std::string_view spec, std::string_view kind, std::string_view bus) {
    const BusNodes b = bus_nodes(spec, bus);
    const protection::FundamentalOutputs out =
        fundamental.add(b.number, b.phase, b.base_pk_v, spec);
    const double* value = kind == detail::kFundamentalProbe      ? out.fund
                          : kind == detail::kFundamentalMinProbe ? out.min
                                                                 : out.max;
    add_probe(std::string(spec), Probe{.kind = ProbeKind::Device, .target = value});
  }

  /// f_bus(<bus>): the bus's frequency
  /// on the run's own step, beside a rocof record that reads it (checked at
  /// prepare()).
  void probe_bus_frequency(std::string_view spec, std::string_view bus) {
    const BusNodes b = bus_nodes(spec, bus);
    const protection::BusFrequencyOutput* out =
        fundamental.add_frequency(b.number, b.phase, b.base_pk_v, spec);
    add_probe(std::string(spec), Probe{.kind = ProbeKind::Device, .target = &out->f_hz});
    bus_frequency_probes.emplace_back(spec, b.number);
  }

  /// The value of the first device store that provides `kind` for a device
  /// named `device`, or null when none does.
  [[nodiscard]] const double* device_value(std::string_view spec, std::string_view kind,
                                           std::string_view device) const {
    for (const auto& d : devices) {
      detail::ProbeTarget target;
      if (d->probe(kind, device, target)) {
        if (target.value == nullptr) {
          throw Error("probe " + std::string(spec) + ": device store gave no value to sample");
        }
        return target.value;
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
    const double* mean = common.means.add(
        spec, device, [&](std::string_view kind) { return device_value(spec, kind, device); });
    add_probe(std::string(spec), Probe{.kind = ProbeKind::Device, .target = mean});
  }

  /// A device probe: the first device store that provides `kind` for a
  /// device named `device`.
  void probe_device(std::string_view spec, std::string_view kind, std::string_view device) {
    if (const double* value = device_value(spec, kind, device)) {
      add_probe(std::string(spec), Probe{.kind = ProbeKind::Device, .target = value});
      return;
    }
    // No such device: name what `device` should have been, from every store
    // that has this kind ("machine", "machine or load").
    std::string nouns;
    for (const auto& d : devices) {
      const std::string_view noun = d->device_noun();
      if (d->has_probe_kind(kind) && nouns.find(noun) == std::string::npos) {
        nouns += nouns.empty() ? "" : " or ";
        nouns += noun;
      }
    }
    if (!nouns.empty()) {
      throw NetlistError("unknown " + nouns + " '" + std::string(device) + "' for probe " +
                         std::string(spec));
    }
    throw NetlistError("probe " + std::string(spec) + ": unknown probe kind \"" +
                       std::string(kind) + "\" for \"" + std::string(device) +
                       "\" (no device of the netlist provides it)");
  }

  /// On the pivot sequence of the step set and switch topology in
  /// force.
  void factor(double t) {
    lu->use_sequence(prep.sequence_slot(circuit.switches.closed));
    try {
      lu->factor(circuit.values);
    } catch (const SolverError& e) {
      const int col = lu->failed_column();
      std::string where = col >= 0 && util::uz(col) < circuit.unknown_names.size()
                              ? ": unknown " + circuit.unknown_names.at(util::uz(col))
                              : std::string{};
      if (lu->kept_sequence_failed()) {
        throw SolverError("the matrix could not be refactored at t=" + std::to_string(t) + where +
                          ": " + detail::kept_sequence_cause(col, e.what()));
      }
      throw SolverError("singular matrix at t=" + std::to_string(t) + where + " (" + e.what() +
                        ")");
    }
    ++factor_count;
  }

  /// inj(<name>), inj_x(<name>): the bank's values of perturbation `name`.
  void probe_injector(std::string_view spec, std::string_view kind, std::string_view name) {
    add_probe(std::string(spec), Probe{.kind = ProbeKind::Device,
                                       .target = cyber::probe_target(
                                           bank, spec, kind != detail::kInjectorProbe, name)});
  }

  /// Each injector checked on its device, the bank's bytes
  /// bounded before any history or alternate model exists, then bound and
  /// started (cyber::bind_bank). After the stores' initialise().
  void bind_injectors() {
    if (bank.empty()) {
      return;
    }
    cyber::bind_bank(bank, grid, devices);
    windows = bank.windows();
  }

  /// The run's event steps, sorted and unique: the network event steps
  /// (source and switch events, each device's steps before n_steps, and the
  /// breakpoints whose jump reaches a network stamp, `b.network`) in
  /// `events`, and the other breakpoints that are none of them in
  /// `breakpoints`. Without
  /// CDA every breakpoint is an event step of `events`, as before the
  /// selective rule.
  void collect_events(const cyber::Breakpoints& b) {
    std::vector<std::size_t> steps = detail::init_source_events(
        circuit, n_steps, have_phasors ? BeforeStart::Formula : BeforeStart::Zero);
    const auto switch_events = detail::init_switch_events(circuit, n_steps);
    steps.insert(steps.end(), switch_events.begin(), switch_events.end());
    for (const auto& d : devices) {
      for (const std::size_t k : d->event_steps(opt.dt, n_steps)) {
        if (k < n_steps) {
          steps.push_back(k);
        }
      }
    }
    steps.insert(steps.end(), b.network.begin(), b.network.end());
    if (!opt.cda) {
      steps.insert(steps.end(), b.control_only.begin(), b.control_only.end());
    }
    events.reset(std::move(steps), relayed.size(), n_steps);
    std::vector<std::size_t> control_only;
    if (opt.cda) {
      std::ranges::set_difference(b.control_only, events.steps(), std::back_inserter(control_only));
    }
    breakpoints.reset(std::move(control_only), 0, n_steps);
  }

  /// The relayed devices, each found in the store that can trip it, and
  /// its breaker's switches by name (Netlist::add_relayed_device checked
  /// that they exist).
  void resolve_relayed() {
    relayed.clear();
    internal_relayed.clear();
    for (const RelayedDevice& r : net.relayed_devices()) {
      RelayTarget t{};
      for (const auto& d : devices) {
        if (const std::optional<std::size_t> i = d->trip_index(r.device)) {
          t.store = d.get();
          t.device = *i;
        }
      }
      if (t.store == nullptr) {
        throw Error("relayed device '" + r.device + "': no device store can trip it");
      }
      for (std::size_t p = 0; p < t.breaker.size(); ++p) {
        t.breaker.at(p) = util::uz(index_of(net.switches(), r.breaker.at(p)));
      }
      if (t.store->has_internal_trip(t.device)) {
        internal_relayed.push_back(relayed.size());
      }
      relayed.push_back(t);
    }
  }

  void resolve_loop_models() {
    prep.loop_models.clear();
    for (const auto& d : devices) {
      if (detail::LoopModel* model = d->loop_model()) {
        prep.loop_models.push_back(model);
      }
    }
  }

  void resolve_step_hooks() {
    correcting.clear();
    windowed.clear();
    refreshing.clear();
    for (const auto& d : devices) {
      const detail::DeviceStore::StepHooks hooks = d->step_hooks();
      if (hooks.correct_solution) {
        correcting.push_back(d.get());
      }
      if (hooks.window_gains) {
        windowed.push_back(d.get());
      }
      if (hooks.refresh_right_limit) {
        refreshing.push_back(d.get());
      }
    }
  }

  /// Relayed device r trips at event step k,
  /// decided after the accepted solve into t_k (or, for k = 0, before the
  /// first step): k joins the event cursor, its breaker's three run-time
  /// toggles and its store's trip step are written, and step k's
  /// handle_event does the rest, as for a scheduled trip. Every refusal
  /// comes first, before anything changes or is recorded: an r
  /// that names no relayed device (detail::checked_relay_index), a device
  /// with a decision of this run already, applied or after the run (each
  /// relayed device trips at most once), a k the cursor refuses
  /// (EventCursor::check_schedule: already passed, or past its slots), a
  /// store trip step set already (trip_at). A valid device's k not below
  /// the run's steps is AfterTheRun: the decision is recorded and nothing
  /// is applied. Allocation-free.
  detail::RunTimeTrip trip(std::size_t r, std::size_t k) {
    if (!prepared) {
      throw Error("trip: prepare() must be called first");
    }
    return schedule_trip(r, k);
  }

  /// trip()'s work, also for the relays' decision on row 0 at the end of
  /// prepare().
  detail::RunTimeTrip schedule_trip(std::size_t r, std::size_t k) {
    return detail::schedule_trip(
        relayed, r, k, n_steps, events,
        [this](std::size_t i) -> const std::string& { return net.relayed_devices().at(i).device; },
        [this](const RelayTarget& t, std::size_t trip_step, bool new_step) {
          if (new_step && opt.cda) {
            ++n_solves;  // a new event step: one more solve, its second half step
          }
          for (const std::size_t e : t.breaker) {
            detail::set_runtime_toggle(circuit, e, trip_step);
          }
        });
  }

  /// The common grid H of the monitors and the frequency means: a paired
  /// run's common step, else the step of set_monitor_step(), else none.
  [[nodiscard]] std::optional<double> common_dt_s() const {
    return paired_dt_s ? paired_dt_s : monitor_dt_s;
  }

  /// common_dt_s() where the caller refused its absence first; Error naming
  /// that invariant otherwise.
  [[nodiscard]] double common_h_s() const {
    const std::optional<double> h = common_dt_s();
    if (!h) {
      throw Error(
          "the common grid H is read before it is set (its caller refuses a run without it)");
    }
    return *h;
  }

  /// The common grid of the specifications:
  /// the step of set_monitor_step() or of
  /// set_paired_run(), M = H / dt an integer, the run's steps M n_H, and f0
  /// from the steady state.
  void check_monitor_grid() {
    if (!have_phasors) {
      throw NetlistError(
          "the specifications need the system frequency f0 of set_steady_state() or "
          "set_initial_phasors()");
    }
    if (!common_dt_s()) {
      throw NetlistError(
          "the specifications are scored on the common grid H, which an EMT run has from "
          "set_monitor_step() or as one half of a paired run, set_paired_run()");
    }
    stl::set_common_grid(common.run, specifications, n_steps, opt.dt, common_h_s(), opt.t_end,
                         frequency_hz);
    common_stride = common.run.stride;
  }

  /// The signals the specifications read (stl::needs), each machine's and
  /// inverter's raw signal and, where a template reads it, its f_meas, and
  /// the buses' voltage transducers: registered with the transducers here,
  /// before prepare_transducers() sizes them, so the monitors read the
  /// probes' own values (one evaluation path).
  void register_monitor_signals() {
    common.run = {};
    native.run = {};
    split = stl::split_by_resolution(specifications);
    native_buses = false;
    if (specifications.empty()) {
      return;
    }
    check_monitor_grid();
    register_run(common.run, split.common, common.means);
    if (!split.native.empty()) {
      stl::set_common_grid(native.run, split.native, n_steps, opt.dt, opt.dt, opt.t_end,
                           frequency_hz);
      native.run.common_h_s = common_h_s();
      register_run(native.run, split.native, native.means);
      native_buses = !native.run.buses.empty();
    }
  }

  /// Each f_bus probe beside a rocof record that reads its bus (such a
  /// record is native, so it is on native.run), else the probe's refusal.
  void check_bus_frequency_probes() const {
    for (const auto& [spec, bus] : bus_frequency_probes) {
      stl::check_bus_frequency_probe(native.run, spec, bus);
    }
  }

  /// The devices and buses `specs` read, registered on `run` with `means`
  /// (the common grid's frequency means, or the native ones) and the
  /// voltage transducers.
  void register_run(stl::RunContext& run, std::span<const stl::Params> specs,
                    protection::FrequencyMeans& means) {
    std::vector<std::string> machines;
    std::vector<std::string> inverters;
    for (const GenrouMachine& m : net.genrou_machines()) {
      machines.push_back(m.name);
    }
    for (const WeccIbr& w : net.wecc_ibrs()) {
      inverters.push_back(w.name);
    }
    const stl::Needs need = stl::needs(specs, machines, inverters);
    for (const GenrouMachine& m : net.genrou_machines()) {
      run.machines.push_back(stl::device_signals(
          need, m.name, detail::kMachineSpeedKind,
          stl::inertia_pu(2.0 * m.p.H, m.p.mbase_mva / m.sys_base_mva), value_of(), means));
    }
    for (const WeccIbr& w : net.wecc_ibrs()) {
      run.inverters.push_back(stl::device_signals(need, w.name, detail::kInverterFrequencyKind, 0.0,
                                                  value_of(), means));
    }
    register_buses(run, need);
    if (trace_step_s) {
      register_switch_flags(run);
    }
  }

  /// The switch flags of the fidelity trace: each WECC inverter's
  /// seven and each GFL-AVG inverter's ten, by their probe kinds.
  void register_switch_flags(stl::RunContext& run) {
    for (const WeccIbr& w : net.wecc_ibrs()) {
      register_flags(run, detail::kTraceFlagKinds, w.name);
    }
    for (const GflAvg& g : net.gfl_avgs()) {
      register_flags(run, detail::kGflTraceFlagKinds, g.name);
    }
  }

  /// Device `name`'s flags of `kinds` on `run`; an inverter store that does
  /// not bind one is an Error, never a trace blind to that switch.
  void register_flags(stl::RunContext& run, std::span<const std::string_view> kinds,
                      const std::string& name) {
    for (const std::string_view kind : kinds) {
      const std::string spec = std::format("{}({}) of the fidelity trace", kind, name);
      const double* flag = device_value(spec, kind, name);
      if (flag == nullptr) {
        throw Error(std::format("the fidelity trace: no {} value for inverter {}", kind, name));
      }
      run.switch_flags.push_back(flag);
      run.switch_flag_labels.push_back(std::format("{}({})", kind, name));
    }
  }

  /// The voltage transducers of the buses `need` lists, and the bus
  /// frequencies of those its RoCoF records read, on `run`.
  void register_buses(stl::RunContext& run, const stl::Needs& need) {
    const auto nodes = [this](const std::string& spec, int bus) {
      try {
        return bus_nodes(spec, std::to_string(bus));
      } catch (const NetlistError& e) {
        stl::refuse_bus(specifications, bus, e.what());
      }
    };
    for (const int bus : need.buses) {
      const std::string spec = std::format("vt_fund({}) of the specifications", bus);
      const BusNodes b = nodes(spec, bus);
      const protection::FundamentalOutputs out =
          fundamental.add(b.number, b.phase, b.base_pk_v, spec);
      run.buses.push_back(
          {.bus = bus, .fund = out.fund, .min = out.min, .max = out.max, .phases = out.phases});
    }
    for (const int bus : need.bus_frequencies) {
      const std::string spec = std::format("f_bus({}) of the specifications", bus);
      const BusNodes b = nodes(spec, bus);
      stl::bus_signals(run, bus).frequency =
          fundamental.add_frequency(b.number, b.phase, b.base_pk_v, spec);
    }
  }

  /// The monitors on the run registered above, with every device's trip
  /// step (after collect_events, whose event_steps set them): sized here,
  /// after their refusals.
  void prepare_monitors() {
    common.monitor = stl::Monitor{};
    native.monitor = stl::Monitor{};
    common.run.attack_edges_s = stl::attack_edges(windows);
    native.run.attack_edges_s = common.run.attack_edges_s;
    live_trace_note.clear();
    if (trace_step_s) {
      common.monitor.set_trace(1);
      native.monitor.set_trace(trace_native_stride());
    } else if (live_trace) {
      // The native rows at the common instants, so both traces share one
      // time axis.
      common.monitor.set_trace(1);
      native.monitor.set_trace(live_native_stride());
    }
    if (!split.common.empty()) {
      stl::bind_trip_steps(common.run, devices);
      common.monitor.build(split.common, common.run);
    }
    if (!split.native.empty()) {
      stl::bind_trip_steps(native.run, devices);
      native.monitor.build(split.native, native.run);
    }
    // kMaxMonitorBytes bounds every monitor of the run together, so the
    // two are checked as one before either is sized.
    stl::Monitor::check_total_bytes(common.monitor, native.monitor);
    if (!trace_step_s && live_trace) {
      drop_live_trace_above_limit();
    }
    stl::Monitor::check_trace_bytes(common.monitor, native.monitor);
    common.monitor.allocate();
    native.monitor.allocate();
    monitors_built = true;
  }

  /// The native trace's stride under set_live_trace: M, the common grid's,
  /// where the run's last step is a whole number of them and M fits a
  /// change word (stl::FidelityTrace's two refusals); every step otherwise.
  [[nodiscard]] std::size_t live_native_stride() const {
    const std::size_t m = common_stride;
    const bool fits = m >= 1 && m <= stl::kMaxChangeStride && n_steps % m == 0;
    return fits ? m : 1;
  }

  /// A live trace is a display's, not a result: above stl::kMaxFidelityBytes
  /// the run goes on without it and says why, where the fidelity trace
  /// refuses.
  void drop_live_trace_above_limit() {
    const std::size_t total = common.monitor.trace().bytes() + native.monitor.trace().bytes();
    if (total > stl::kMaxFidelityBytes) {
      common.monitor.drop_trace();
      native.monitor.drop_trace();
      live_trace_note = std::format(
          "no live trace: the monitors' signals need {} bytes, above the limit of {} bytes "
          "(stl::kMaxFidelityBytes)",
          total, stl::kMaxFidelityBytes);
    }
  }

  /// The formulas each monitor has read so far: the common monitor samples
  /// j with j M <= step, the native one every step up to `step`;
  /// none before prepare_monitors().
  [[nodiscard]] std::size_t common_taken() const {
    return monitors_built ? (step / common_stride) + 1 : 0;
  }
  [[nodiscard]] std::size_t native_taken() const {
    return monitors_built ? step + 1 : 0;
  }

  /// The specifications' scores in their case order; none when prepare()
  /// failed before prepare_monitors() sized the monitors (an RMS run's
  /// unbuilt monitor scores nothing the same way), so the outcome of such a
  /// run carries its failure instead of reading monitors that do not exist.
  [[nodiscard]] std::vector<SpecificationScore> specification_scores() const {
    if (!monitors_built) {
      return {};
    }
    return stl::Monitor::merged_scores(split, common.monitor, native.monitor);
  }

  /// The fidelity trace's native stride s_0 / dt: the record step
  /// s_0 a whole number of the run's steps, at least one.
  [[nodiscard]] std::size_t trace_native_stride() const {
    const double s0 = *trace_step_s;
    if (!(s0 >= opt.dt) || detail::is_off_grid(s0, opt.dt)) {
      throw NetlistError(std::format(
          "the fidelity trace: the record step s_0 = {:.17g} s is not a whole number of the "
          "run's steps dt = {:.17g} s",
          s0, opt.dt));
    }
    return detail::snap_step(s0, opt.dt);
  }

  /// The native monitor at the run's step `n`, after the common grid's
  /// monitors and relays: every step is one of its samples.
  void sample_native(std::size_t n) {
    if (!native.monitor.empty()) {
      native.monitor.sample(n);
    }
  }

  /// Each relay's device, which
  /// add_relay() found among the netlist's relayed devices, checked to be of
  /// the relay's kind; its measured bus's vt_fund_min and vt_fund_max and
  /// its device's f_meas registered with the transducers here, before
  /// prepare_transducers() sizes them (one evaluation path with the
  /// probes); the common grid of set_monitor_step() or set_paired_run(),
  /// with M = H / dt an integer, t_end on the H grid and whole cycles at dt
  /// and H. Each refusal begins with the relay's origin.
  void register_relay_signals() {
    relay_inputs.clear();
    relay_devices.clear();
    if (relay_params.empty()) {
      return;
    }
    const protection::RelayParams& first = relay_params.front();
    if (!have_phasors) {
      protection::refuse(first,
                         "a relay needs the system frequency f0 of set_steady_state() or "
                         "set_initial_phasors()");
    }
    if (!common_dt_s()) {
      protection::refuse(first,
                         "a relay decides on the common grid H, which an EMT run has from "
                         "set_monitor_step() or as one half of a paired run, set_paired_run()");
    }
    const protection::RelayRunGrid g = protection::relay_grid(
        relay_params, n_steps, opt.dt, common_h_s(), opt.t_end, frequency_hz, true);
    relay_grid = g.grid;
    common_stride = g.stride;
    for (const protection::RelayParams& p : relay_params) {
      register_relay(p);
    }
  }

  void register_relay(const protection::RelayParams& p) {
    const auto bus_extremes = [this](const std::string& spec, int bus) {
      const BusNodes b = bus_nodes(spec, std::to_string(bus));
      const protection::FundamentalOutputs out =
          fundamental.add(b.number, b.phase, b.base_pk_v, spec);
      return protection::BusExtremes{.min = out.min, .max = out.max};
    };
    const auto bus_frequency = [this](const std::string& spec, int bus) {
      const BusNodes b = bus_nodes(spec, std::to_string(bus));
      return fundamental.add_frequency(b.number, b.phase, b.base_pk_v, spec);
    };
    relay_inputs.push_back(
        protection::relay_inputs(p, value_of(), bus_extremes, bus_frequency, common.means));
    relay_devices.push_back(protection::relayed_index(net.relayed_devices(), p));
  }

  /// The monitors and then the relays at the run's step `n`, a common
  /// instant n = j M, after the transducers took the full step and the row
  /// was recorded (`published`: record() formed the voltage magnitudes
  /// already), the order of the relay rule.
  void sample_common(std::size_t n, bool published) {
    protection::sample_common(
        n, common_stride, common.monitor, relays,
        [this, published] {
          if (!published && !native_buses && !fundamental.empty()) {
            fundamental.publish();
          }
        },
        [this](std::size_t r, std::size_t k) {
          return schedule_trip(r, k) == detail::RunTimeTrip::AfterTheRun;
        });
  }

  [[nodiscard]] bool has_transducers() const {
    return !fundamental.empty() || !common.means.empty() || !native.means.empty();
  }

  /// A store with external I/O, the controller-in-the-loop bridge, which no
  /// perturbation and no relay may share a run with (an attack never reaches
  /// real hardware).
  [[nodiscard]] bool has_external_io() const {
    return std::ranges::any_of(devices, [](const auto& d) { return d->external_io(); });
  }

  /// The transducers' refusals and rings:
  /// f0 is the steady state's frequency, so a start from the zero
  /// state, which has neither f0 nor a history before t = 0, is refused; the
  /// one-cycle phasors need N = 1 / (f0 dt) integer; the frequency means
  /// read the common grid, which an EMT run has only as one half of a
  /// paired run.
  void prepare_transducers() {
    if (!has_transducers()) {
      return;
    }
    if (!have_phasors) {
      throw NetlistError(
          "the transducer probes (vt_fund, vt_fund_min, vt_fund_max, f_meas, f_bus) need the "
          "system frequency and the run's steady state before t = 0"
          ": call set_steady_state() or set_initial_phasors() "
          "before prepare()");
    }
    if (!common.means.empty() && !common_dt_s()) {
      throw NetlistError(
          "the frequency mean f_meas at EMT fidelity reads the device's angle at the common "
          "grid's samples n = j M, never at the fine samples, and an EMT run has a common grid "
          "only as one half of a paired run or as the monitors' grid: call set_paired_run() or "
          "set_monitor_step()");
    }
    std::vector<protection::TransducerNeed> needs;
    if (!fundamental.empty()) {
      needs.push_back(fundamental.need(frequency_hz, opt.dt));
    }
    if (!common.means.empty()) {
      needs.push_back(common.means.need(frequency_hz, opt.dt, common_h_s()));
    }
    if (!native.means.empty()) {
      needs.push_back(native.means.need(frequency_hz, opt.dt, opt.dt));
    }
    protection::check_transducer_bytes(needs);
    if (!fundamental.empty()) {
      fundamental.prepare(frequency_hz, opt.dt);
    }
    if (!common.means.empty()) {
      common.means.prepare(frequency_hz, opt.dt, common_h_s());
    }
    if (!native.means.empty()) {
      native.means.prepare(frequency_hz, opt.dt, opt.dt);
    }
  }

  /// Sample 0 and the history before t = 0 of every transducer, from row
  /// 0's solution `x` and the steady state.
  void start_transducers() {
    if (!fundamental.empty()) {
      fundamental.start(x, node_phasors);
    }
    common.means.start();
    native.means.start();
  }

  /// The transducers after the full-step solve into step `n`.
  void sample_transducers(std::size_t n) {
    if (!fundamental.empty()) {
      fundamental.push(x);
    }
    common.means.after_full_step(n);
    native.means.after_full_step(n);
    if (native_buses) {
      fundamental.publish();
    }
  }

  /// Every store's interface reports from the factorisation at t = 0
  /// (DeviceStore::measure_interfaces).
  void measure_interfaces() {
    interfaces.clear();
    for (const auto& d : devices) {
      std::vector<InterfaceReport> r = d->measure_interfaces(solve_in_place, util::uz(circuit.n));
      for (InterfaceReport& one : r) {
        one.dt_s = opt.dt;
      }
      interfaces.insert(interfaces.end(), std::make_move_iterator(r.begin()),
                        std::make_move_iterator(r.end()));
    }
  }

  /// The network half of prepare(): the factorisation at t = 0, the
  /// interfaces it measures, the steady state and each device's initial
  /// state.
  void prepare_network() {
    detail::reset_state(circuit);
    prep.topologies.clear();  // analyse() keeps one sequence until choose_sequences()
    lu->analyse(circuit.pattern);
    factor(0.0);
    measure_interfaces();
    phasor_stamps.clear();
    for (const auto& d : devices) {
      phasor_stamps.emplace_back(
          [dev = d.get()](detail::PhasorSystem& sys) { dev->phasor_stamp(sys); });
    }
    if (solve_phasors) {
      node_phasors = detail::solve_steady_state(circuit, net, frequency_hz, phasor_stamps);
    }
    detail::NodePhasors device_phasors;
    if (have_phasors) {
      detail::apply_initial_phasors(circuit, omega, node_phasors);
      device_phasors = {.frequency_hz = frequency_hz,
                        .omega = omega,
                        .tan_half = util::tangent(omega * opt.dt / 2.0),
                        .v = node_phasors};
    }
    for (const auto& d : devices) {
      d->initialise(circuit, device_phasors);
    }
  }

  /// w0 [rad/s] of the exact prewarp, the
  /// steady state's; 0 without the prewarp. NetlistError for the prewarp
  /// without a steady state.
  [[nodiscard]] double prewarp_w0() const {
    if (opt.prewarp == Prewarp::Off) {
      return 0.0;
    }
    if (!have_phasors) {
      throw NetlistError(
          "prewarp = \"exact\" needs a run from set_steady_state() or set_initial_phasors(), "
          "whose frequency is the prewarp's w0");
    }
    return omega;
  }

  /// The run's circuit built again at h, its companions (and every device's)
  /// at the run's companion step, its events filled again.
  void build_run_circuit() {
    const double w0 = prewarp_w0();
    detail::set_device_steps(devices, opt.dt, w0);
    circuit = detail::build_circuit(net, opt.dt, devices, detail::companion_step(opt.dt, w0));
    (void)detail::init_source_events(circuit, n_steps,
                                     have_phasors ? BeforeStart::Formula : BeforeStart::Zero);
    (void)detail::init_switch_events(circuit, n_steps);
  }

  /// prepare_network() with the damper certificate: a terminal that fails
  /// moves to the passive cover, and the circuit is rebuilt (its pattern
  /// then holds the cover's entries) and prepared again.
  /// Bounded: each pass moves at least one terminal to the cover or holds a
  /// covered terminal's compensation from the rest, each at most once per
  /// terminal.
  void prepare_certified_network() {
    if (opt.prewarp == Prewarp::Exact) {
      build_run_circuit();
    }
    prepare_network();
    prep.switch_states = detail::scheduled_switch_states(circuit);
    const std::size_t terminals = prep.certified_terms().terms.size();
    double certifying_s = 0.0;
    const auto certify = [&] {
      const double t0_s = util::monotonic_seconds();
      const bool moved = prep.certify_dampers();
      certifying_s += util::monotonic_seconds() - t0_s;
      return moved;
    };
    for (std::size_t pass = 0; certify(); ++pass) {
      if (pass >= 2 * terminals) {
        throw Error("damper certificate: more passes than twice the terminals (an invariant)");
      }
      build_run_circuit();
      prepare_network();
    }
    // The sizing on the certified network,
    // then each window's gains at the ratio the policy put in force. A window
    // changes no stamp of the time-step matrix (no cover enters), so no
    // rebuild follows.
    prep.prepare_refine_policy();
    const double windows_t0_s = util::monotonic_seconds();
    prep.certify_windows();
    certifying_s += util::monotonic_seconds() - windows_t0_s;
    for (const detail::LoopModel* model : prep.loop_models) {
      model->finish_interfaces(interfaces);
    }
    if (terminals > 0 && damper_certificate) {
      damper_wall = DamperWall{};
      damper_wall->certificate_prepare_s = certifying_s;
    }
  }

  /// The buses whose vt_fund a specification reads; a specification
  /// that scores a frequency is refused.
  [[nodiscard]] std::vector<detail::ScoredBus> scored_buses() const {
    std::vector<int> buses;
    for (const stl::Params& s : specifications) {
      const bool vt = s.kind == stl::Template::Envelope ||
                      (s.kind == stl::Template::Damping && s.signal == stl::DampingSignal::VtFund);
      if (!vt) {
        throw NetlistError(std::format(
            "refine = \"auto\": specification '{}' scores a frequency, whose gain on a kilohertz "
            "ring is not derived",
            s.name));
      }
      buses.insert(buses.end(), s.buses.begin(), s.buses.end());
    }
    detail::sorted_unique(buses);
    std::vector<detail::ScoredBus> out;
    if (buses.empty()) {
      return out;
    }
    const protection::CycleWindow w = protection::cycle_window(frequency_hz, opt.dt, "refine");
    for (const int bus : buses) {
      const std::string text = std::to_string(bus);
      const BusNodes b = bus_nodes("vt_fund(" + text + ")", text);
      out.push_back({.bus = bus,
                     .nodes = b.phase,
                     .base_v = b.base_pk_v,
                     .read_steps = w.read_steps,
                     .weight_steps = w.weight_steps,
                     .gain_extra = w.gain_extra});
    }
    return out;
  }

  /// A four-stage run sizes the element
  /// stage slots and refuses a device store without the re-solve hooks,
  /// naming it, before any solve.
  void prepare_event_stages() {
    if (!four_stage()) {
      return;
    }
    for (const auto& d : devices) {
      if (!d->takes_restage()) {
        throw NetlistError(
            std::format("the four-stage event step has no re-solve for a {}; "
                        "run the case with event_step = \"cda_pair\"",
                        d->device_noun()));
      }
    }
    detail::size_event_stages(circuit, stages);
  }

  [[nodiscard]] bool four_stage() const {
    return opt.cda && opt.event_step == EventStep::FourStage;
  }

  /// The angles that grow with t
  /// (a sine source's 2 pi f t + phase, a device's frame angle) stay inside
  /// util::sincos's range up to the run's last grid time, or prepare()
  /// refuses the run before any work.
  void require_angle_ranges() const {
    const double t_last_s = detail::grid_time(n_steps, opt.dt);
    const auto source = [t_last_s](const std::string& name, const Waveform& w) {
      if (const Sine* s = std::get_if<Sine>(&w)) {
        util::require_angle_range(name, "source angle", 2.0 * std::numbers::pi * s->freq_hz,
                                  t_last_s, std::abs(s->phase_rad));
      }
    };
    for (const auto& e : net.voltage_sources()) {
      source(e.name, e.w);
    }
    for (const auto& e : net.current_sources()) {
      source(e.name, e.w);
    }
    for (const auto& d : devices) {
      d->require_frame_range(t_last_s);
    }
  }

  void prepare() {
    monitors_built = false;
    damper_wall.reset();
    certificate_events_s = 0.0;
    require_angle_ranges();
    detail::check_connectivity(net, devices);
    detail::check_voltage_source_loops(net);
    common_stride = 1;
    register_monitor_signals();
    check_bus_frequency_probes();
    register_relay_signals();
    prepare_transducers();
    // The rows opt.record_every plans (RunRecorder::plan).
    recorder.plan(n_steps, opt.record_every);
    x.assign(util::uz(circuit.n), 0.0);
    snapped = detail::snapped_events(net, opt.dt, n_steps);
    windows.clear();
    resolve_relayed();
    resolve_step_hooks();
    resolve_loop_models();
    // On the run's grid (the common step of a paired run, else dt).
    collect_events(cyber::snap_bank(bank, grid, devices, opt.dt, n_steps, paired_dt_s));
    // Without CDA, or at a control-only event step, a step is one solve.
    n_solves = n_steps + (opt.cda ? events.size() : 0);
    step = 0;
    prepare_certified_network();
    prepare_event_stages();
    bind_injectors();
    prepare_monitors();
    relays.prepare(relay_params, relay_inputs, relay_devices, relay_grid);
    if (have_phasors) {
      // Steady-state element states, then one solve at t = 0 for the
      // algebraic unknowns (source and ideal-winding branch currents,
      // internal nodes) to record as row 0. The solve is not written back
      // into element state (Rule::Initial).
      detail::load_rhs(circuit, detail::Rule::Initial, 0.0, 0, x);
      inject_devices(detail::Rule::Initial, 0.0);
      lu->solve(x);
    }
    start_transducers();
    // Row 0: the initial state. From the zero state x is all zeros, so every
    // netlist probe reads 0 and each device probe its initialised value
    // (e.g. a machine's synchronous speed).
    record();
    sample_common(0, true);
    sample_native(0);
    // The damper's per-solve time counts the time loop only, from here.
    if (opt.time_damper) {
      for (detail::LoopModel* model : prep.loop_models) {
        model->time_damper();
      }
    }
    prepared = true;
  }

  void inject_devices(detail::Rule rule, double t) {
    for (const auto& d : devices) {
      d->inject(x, t, rule);
    }
  }

  /// One solve into the target `p2` in half steps (2k + 2 for step k's
  /// full step, 2k + 1 for its CDA half step): the injectors' taps from that
  /// index before it, their probes and history after it
  /// (the history takes the full-step solves only).
  void solve(detail::Rule rule, double t, std::size_t grid_step, std::int64_t p2) {
    bank.before_solve(p2);
    solve_network(rule, t, grid_step);
    bank.after_solve(p2);
  }

  void solve_network(detail::Rule rule, double t, std::size_t grid_step) {
    detail::load_rhs(circuit, rule, t, grid_step, x);
    inject_devices(rule, t);
    lu->solve(x);
    for (const detail::DeviceStore* d : correcting) {
      d->correct_solution(x);
    }
    detail::update_state(circuit, x);
    for (const auto& d : devices) {
      d->update(x, t, rule);
    }
  }

  /// The element and device stage states
  /// into slot `slot` (0: x_n, j: the stage X_j) of a four-stage event step.
  void save_stages(std::size_t slot) {
    detail::save_event_stage(circuit, stages, slot);
    for (const auto& d : devices) {
      d->save_stage(slot);
    }
  }

  /// One re-solve of the four-stage event step, the
  /// backward-Euler h/2 solve at t (the pair's second solve's time, on grid
  /// point `grid_step`) from the start sum_j w[j] slot_j. Only the
  /// companion states move; the stores hold every control and explicit
  /// injection.
  void restage_solve(const detail::StageWeights& w, double t, std::size_t grid_step) {
    detail::restage_event(circuit, stages, w);
    for (const auto& d : devices) {
      d->restage(w);
    }
    detail::load_rhs(circuit, detail::Rule::BackwardEulerHalf, t, grid_step, x);
    for (const auto& d : devices) {
      d->inject_restage(x, t);
    }
    lu->solve(x);
    for (const auto& d : devices) {
      d->correct_solution(x);
    }
    detail::update_state(circuit, x);
    for (const auto& d : devices) {
      d->update_restage(x, t);
    }
  }

  /// The CDA pair's second solve into the target `p2`, at t on grid point
  /// `grid_step`; under the four-stage event step its two re-solves follow
  /// inside the same bank bracket (the taps of p2 stay in force, and
  /// no tapped signal moves in a re-solve), so the bank, the solve hook and
  /// an external controller see the pair's two solves, as under CdaPair.
  void pair_second_solve(double t, std::size_t grid_step, std::int64_t p2) {
    bank.before_solve(p2);
    solve_network(detail::Rule::BackwardEulerHalf, t, grid_step);
    if (four_stage()) {
      save_stages(2);
      restage_solve(detail::kStage3Start, t, grid_step);
      save_stages(3);
      restage_solve(detail::kStage4Start, t, grid_step);
    }
    bank.after_solve(p2);
  }

  // Per-step code below indexes with operator[]: probe and element indices
  // were validated when the probe was added and the circuit built, and this
  // runs once per probe per step.
  // NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

  [[nodiscard]] double node_voltage(int k) const {
    return k < 0 ? 0.0 : x[util::uz(k)];
  }

  [[nodiscard]] double sample(const Probe& p) const {
    const auto e = util::uz(p.index);
    switch (p.kind) {
      case ProbeKind::Ground:
        return 0.0;
      case ProbeKind::Node:
        return x[e];
      case ProbeKind::Resistor: {
        const auto& rs = circuit.resistors;
        return rs.g[e] * (node_voltage(rs.a[e]) - node_voltage(rs.b[e]));
      }
      case ProbeKind::Inductor:
        return circuit.inductors.i[e];
      case ProbeKind::Capacitor:
        return circuit.capacitors.i[e];
      case ProbeKind::VoltageSource:
        // The branch unknown flows from + through the source; the probe is the
        // current leaving + into the external circuit.
        return -x[util::uz(circuit.voltage_sources.row[e])];
      case ProbeKind::CurrentSource:
        return circuit.current_sources.value[e];
      case ProbeKind::Switch: {
        // Current from the first node to the second, at the current state.
        const auto& sw = circuit.switches;
        const double g = sw.closed[e] != 0 ? sw.g_on[e] : sw.g_off[e];
        return g * (node_voltage(sw.a[e]) - node_voltage(sw.b[e]));
      }
      case ProbeKind::Line:
        // Current entering the line at end a.
        return circuit.lines.i_ab[e];
      case ProbeKind::Transformer:
        // Primary branch current j into the ideal winding at its p side.
        return x[util::uz(circuit.transformers.row[e])];
      case ProbeKind::CoupledInductor:
        return circuit.coupled_inductors.i[(e * detail::kMaxWindings) + util::uz(p.winding)];
      case ProbeKind::Device:
        return *p.target;
      case ProbeKind::BusVoltage: {
        const double va = node_voltage(p.phase[0]);
        const double vb = node_voltage(p.phase[1]);
        const double vc = node_voltage(p.phase[2]);
        return std::sqrt((2.0 / 3.0) * ((va * va) + (vb * vb) + (vc * vc))) * p.inv_base;
      }
    }
    return 0.0;
  }

  /// The next row of the result (row 0 at prepare(), then each multiple
  /// of the stride), at its grid time (RunRecorder::record).
  void record() {
    // With a native record on the buses every step published them already
    // (sample_transducers, start_transducers at row 0).
    if (!fundamental.empty() && !native_buses) {
      fundamental.publish();
    }
    recorder.record(opt.record_every, opt.dt, [this](const Probe& p) { return sample(p); });
  }

  /// Event work of step k: every device's on_event, then the switches
  /// toggling at k, using the matrix that solved t_k (pre-toggle); one
  /// refactorisation covers every switch toggling on this step, and none
  /// happens for a source-only event.
  void handle_event(std::size_t k) {
    for (const auto& d : devices) {
      d->on_event(k);
    }
    const bool toggled = detail::toggle_switches(circuit, k);
    if (toggled) {
      factor(static_cast<double>(k) * opt.dt);
    }
    // The stores' corrections first: the certificate's re-measured c reads
    // the corrected network.
    for (const auto& d : devices) {
      d->after_event(k, solve_in_place);
    }
    if (toggled || std::ranges::any_of(prep.loop_models,
                                       [k](const auto* m) { return m->loop_changed_at(k); })) {
      const double t0_s = opt.time_damper ? util::monotonic_seconds() : 0.0;
      prep.certify_event(k);
      if (opt.time_damper) {
        certificate_events_s += util::monotonic_seconds() - t0_s;
      }
    }
  }

  void begin_solve(double t, detail::Rule rule) {
    if (hook != nullptr) {
      hook->before_solve(t, rule);
    }
  }
  void end_solve(double t, detail::Rule rule) {
    if (hook != nullptr) {
      hook->after_solve(t, rule);
    }
  }

  /// Each device's right-limit refresh at step k under the bank's
  /// right-limit taps.
  void refresh_right_limits(std::size_t k) {
    bank.before_right_limit(k);
    for (detail::DeviceStore* d : refreshing) {
      d->refresh_right_limit();
    }
  }

  /// A control-only event step k:
  /// no device on_event and no switch (no network element changes and no
  /// network quantity jumps), the right-limit refresh, then one
  /// trapezoidal solve into t_{k+1}.
  void control_only_step(std::size_t k) {
    const double t_next = static_cast<double>(k + 1) * opt.dt;
    begin_solve(t_next, detail::Rule::Trapezoidal);
    refresh_right_limits(k);
    solve(detail::Rule::Trapezoidal, t_next, k + 1, 2 * static_cast<std::int64_t>(k + 1));
    end_solve(t_next, detail::Rule::Trapezoidal);
  }

  void step_once(std::size_t k) {
    const bool event = events.take(k);
    // A breakpoint that a run-time trip made a network event step stays one.
    if (breakpoints.take(k) && !event) {
      control_only_step(k);
    } else {
      network_step(k, event);
    }
    sample_transducers(k + 1);
    const std::size_t stride = opt.record_every;
    const bool row = stride != 0 && (k + 1) % stride == 0;
    if (row) {
      record();
    }
    sample_common(k + 1, row);
    sample_native(k + 1);
    trip_internal(k + 1);
  }

  /// Each relayed device without a decision
  /// whose own protection decided at the grid step n trips at event step n,
  /// through its breaker, as a relay's decision does, and its relays
  /// are disarmed: one trip per device, the first decision wins either way
  /// round. Only the devices of internal_relayed are polled.
  /// Allocation-free (detail::trip_internal).
  void trip_internal(std::size_t n) {
    detail::trip_internal(
        relayed, internal_relayed, n,
        [this](std::size_t r, std::size_t k) {
          return schedule_trip(r, k) == detail::RunTimeTrip::AfterTheRun;
        },
        [this](std::size_t r) { relays.device_tripped(r); });
  }

  /// The rest of a damped event step after its first half step: under the
  /// four-stage step X_1 into slot 1, then the pair's second solve and the
  /// re-solves (pair_second_solve), bracketed by the hook as one solve.
  void second_half(double t, std::size_t grid_step, std::int64_t p2) {
    if (four_stage()) {
      save_stages(1);
    }
    begin_solve(t, detail::Rule::BackwardEulerHalf);
    pair_second_solve(t, grid_step, p2);
    end_solve(t, detail::Rule::BackwardEulerHalf);
  }

  /// (j / d) of the way through step k, (k + j / d) h: exact at j = d,
  /// where it is (k + 1) h to the bit, and a binary fraction of h inside
  /// (d a power of two).
  [[nodiscard]] double fine_time(std::size_t k, unsigned j, unsigned d) const {
    return (static_cast<double>(k) + (static_cast<double>(j) / static_cast<double>(d))) * opt.dt;
  }

  /// The stores' damper gains at step k of the window cursor. An
  /// entry, a raise of the ratio or an event inside a window takes the gains
  /// certified for that event (an entry or a raise without them is an
  /// Error), and the exit restores the gains at h. Does not allocate.
  void window_gains(std::size_t k, const detail::WindowStep& w) {
    if (w.changed && w.r > 1 && std::ranges::none_of(prep.refine->events, [&](const auto& e) {
          return e.step == k && e.r == w.r;
        })) {
      throw Error(
          std::format("refine: the window's ratio {} at step {} has no certified damper "
                      "gains",
                      w.r, k));
    }
    for (detail::DeviceStore* d : windowed) {
      d->window_gains(k, w.r);
    }
  }

  /// Step k's solves when it is a network event step (`event`: the event
  /// work, then under opt.cda the right-limit refresh and CDA's two
  /// backward-Euler half steps, else one trapezoidal solve) or no event
  /// step (one trapezoidal solve). The refresh puts a jump of an injector's
  /// command into the first half step.
  /// Under the window cursor a change of ratio installs its step set
  /// before the event work, and is refactorised once on the step set's own
  /// pivot sequence (by the event's toggle
  /// when there is one); then r solves of h / r, the first a CDA pair of
  /// h / (2 r) half steps on an event step under CDA, the last on the grid
  /// point k + 1. Without a cursor r = 1, where fine_time is (k + 1) h and
  /// (k + 1/2) h to the bit: the unrefined step's solves.
  void network_step(std::size_t k, bool event) {
    const detail::WindowStep w =
        prep.refine_cursor ? prep.refine_cursor->at(k) : detail::WindowStep{};
    if (w.changed) {
      detail::install_step_set(prep.step_set(w.r), circuit, prewarp_w0(), devices);
      prep.refine_r = w.r;
    }
    const bool cda = event && opt.cda;
    const detail::Rule first = cda ? detail::Rule::BackwardEulerHalf : detail::Rule::Trapezoidal;
    const double t_first = cda ? fine_time(k, 1, 2 * w.r) : fine_time(k, 1, w.r);
    const std::size_t factors_before = factor_count;
    begin_solve(t_first, first);
    if (event) {
      handle_event(k);
    }
    if (w.changed || (event && w.r > 1)) {
      window_gains(k, w);
    }
    if (w.changed && factor_count == factors_before) {
      factor(static_cast<double>(k) * opt.dt);
    }
    if (cda && network_step_refresh) {
      refresh_right_limits(k);
    }
    solve_fine_steps(k, w.r, cda, t_first);
  }

  /// The r solves of step k at h / r (network_step), the first at `t_first`
  /// already begun.
  void solve_fine_steps(std::size_t k, unsigned r, bool cda, double t_first) {
    const auto p2_next = 2 * static_cast<std::int64_t>(k + 1);
    for (unsigned j = 1; j <= r; ++j) {  // bounded: r <= kMaxRefineRatio
      const double t_j = fine_time(k, j, r);
      const std::size_t grid_step = j == r ? k + 1 : detail::kOffGrid;
      if (j == 1 && cda) {
        if (four_stage()) {
          save_stages(0);
        }
        solve(detail::Rule::BackwardEulerHalf, t_first, detail::kOffGrid, p2_next - 1);
        end_solve(t_first, detail::Rule::BackwardEulerHalf);
        second_half(t_j, grid_step, p2_next);
        continue;
      }
      if (j > 1) {
        begin_solve(t_j, detail::Rule::Trapezoidal);
      }
      solve(detail::Rule::Trapezoidal, t_j, grid_step, p2_next);
      end_solve(t_j, detail::Rule::Trapezoidal);
    }
  }

  void advance(std::size_t steps) {
    if (!prepared) {
      throw Error("prepare() must be called before advance()");
    }
    const std::size_t end = detail::advance_end(step, steps, n_steps);
    for (; step < end; ++step) {
      protection::recording_failure(failure, detail::grid_time(step + 1, opt.dt),
                                    [&] { step_once(step); });
    }
  }

  // NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
};

Simulator::Simulator(const Netlist& net, Options opt) {
  detail::validate_step_options(opt.dt, opt.t_end);
  if (opt.threads < 1 || opt.threads > util::WorkerPool::kMaxThreads) {
    throw NetlistError(std::format("options: threads must be in [1, {}], got {}",
                                   util::WorkerPool::kMaxThreads, opt.threads));
  }
  impl_ = std::make_unique<Impl>(net, opt);
}

Simulator::Simulator(Simulator&&) noexcept = default;
Simulator& Simulator::operator=(Simulator&&) noexcept = default;
Simulator::~Simulator() = default;

void Simulator::probe_voltage(std::string_view node) {
  const auto id = impl_->net.find_node(node);
  if (!id) {
    throw NetlistError("probe v(" + std::string(node) + "): unknown node");
  }
  const Probe p = *id == ground ? Probe{.kind = ProbeKind::Ground, .index = 0}
                                : Probe{.kind = ProbeKind::Node, .index = *id};
  impl_->add_probe("v(" + std::string(node) + ")", p);
}

/// Splits `element` as "<base>[<digits>]" (a coupled inductor winding
/// selector) if it has that exact shape; otherwise returns `element` itself
/// as `base` with winding 0. Digits are capped at 6 characters so a
/// pathological spec can never overflow the manual accumulation below.
std::pair<std::string_view, int> split_winding(std::string_view element) {
  if (element.empty() || element.back() != ']') {
    return {element, 0};
  }
  const auto open = element.rfind('[');
  if (open == std::string_view::npos || open + 1 >= element.size() - 1) {
    return {element, 0};
  }
  const std::string_view digits = element.substr(open + 1, element.size() - open - 2);
  const bool all_digits = std::ranges::all_of(
      digits, [](char ch) { return std::isdigit(static_cast<unsigned char>(ch)) != 0; });
  if (digits.empty() || digits.size() > 6 || !all_digits) {
    return {element, 0};
  }
  int winding = 0;
  for (const char ch : digits) {
    winding = (winding * 10) + (ch - '0');
  }
  return {element.substr(0, open), winding};
}

void Simulator::probe_current(std::string_view element) {
  const Netlist& net = impl_->net;
  const std::string name = "i(" + std::string(element) + ")";

  // "<name>[k]" selects winding k of a coupled inductor; bracket-free
  // "<name>" selects winding 0. No other kind supports the bracket form, so
  // a bracketed spec that is not a coupled inductor's name falls through to
  // the plain lookup below (using the whole spec, brackets included) and
  // ends in "unknown element".
  const auto [base, winding] = split_winding(element);
  const int ci_index = index_of(net.coupled_inductors(), base);
  if (ci_index >= 0) {
    const auto& e = net.coupled_inductors().at(util::uz(ci_index));
    if (winding < 0 || util::uz(winding) >= e.from.size()) {
      throw NetlistError(name + ": winding " + std::to_string(winding) + " out of range (0.." +
                         std::to_string(e.from.size() - 1) + ")");
    }
    impl_->add_probe(
        name, Probe{.kind = ProbeKind::CoupledInductor, .index = ci_index, .winding = winding});
    return;
  }

  const std::array<std::pair<ProbeKind, int>, 8> candidates = {{
      {ProbeKind::Resistor, index_of(net.resistors(), element)},
      {ProbeKind::Inductor, index_of(net.inductors(), element)},
      {ProbeKind::Capacitor, index_of(net.capacitors(), element)},
      {ProbeKind::VoltageSource, index_of(net.voltage_sources(), element)},
      {ProbeKind::CurrentSource, index_of(net.current_sources(), element)},
      {ProbeKind::Switch, index_of(net.switches(), element)},
      {ProbeKind::Line, index_of(net.lines(), element)},
      {ProbeKind::Transformer, index_of(net.transformers(), element)},
  }};
  for (const auto& [kind, index] : candidates) {
    if (index >= 0) {
      impl_->add_probe(name, Probe{.kind = kind, .index = index});
      return;
    }
  }
  throw NetlistError("probe " + name + ": unknown element");
}

void Simulator::probe(std::string_view spec) {
  // Before any lookup: a transducer probe registers in its set before the
  // recorder sees it, so a late one must not get that far.
  if (impl_->prepared) {
    throw Error(detail::probe_after_prepare(spec));
  }
  const auto parsed = detail::split_probe_spec(spec);
  if (!parsed) {
    throw NetlistError("probe \"" + std::string(spec) +
                       "\": expected \"<kind>(<name>)\", e.g. \"v(<node>)\" or \"i(<element>)\"");
  }
  if (parsed->kind == detail::kNodeVoltageProbe) {
    probe_voltage(parsed->name);
  } else if (parsed->kind == detail::kCurrentProbe) {
    probe_current(parsed->name);
  } else if (parsed->kind == detail::kBusVoltageProbe) {
    impl_->probe_bus_voltage(spec, parsed->name);
  } else if (parsed->kind == detail::kInjectorProbe ||
             parsed->kind == detail::kInjectorInputProbe) {
    impl_->probe_injector(spec, parsed->kind, parsed->name);
  } else if (detail::is_fundamental_probe_kind(parsed->kind)) {
    impl_->probe_fundamental(spec, parsed->kind, parsed->name);
  } else if (parsed->kind == detail::kFrequencyMeanProbe) {
    impl_->probe_frequency_mean(spec, parsed->name);
  } else if (parsed->kind == detail::kBusFrequencyProbe) {
    impl_->probe_bus_frequency(spec, parsed->name);
  } else {
    impl_->probe_device(spec, parsed->kind, parsed->name);
  }
}

void Simulator::set_bus_bases(std::map<int, double> bases) {
  Impl& im = *impl_;
  if (im.prepared) {
    throw Error("set_bus_bases: must be called before prepare()");
  }
  for (const auto& [bus, base] : bases) {
    if (!util::is_positive_finite(base)) {
      throw NetlistError("set_bus_bases: bus " + std::to_string(bus) +
                         " has a base voltage that is not finite and positive (" +
                         std::to_string(base) + ")");
    }
  }
  im.bus_bases = std::move(bases);
  im.have_bus_bases = true;
}

void Simulator::set_initial_phasors(InitialPhasors p) {
  Impl& im = *impl_;
  if (im.solve_phasors) {
    throw Error("set_initial_phasors: set_steady_state() was already called (they are exclusive)");
  }
  const double f = p.frequency_hz;
  im.check_start_frequency("set_initial_phasors", f);
  const Netlist& net = im.net;
  std::vector<std::complex<double>> v(net.node_count());
  std::vector<char> seen(net.node_count() + 1, 0);  // indexed id + 1: ground is 0
  const auto nodes = std::move(p.nodes);
  for (const auto& [name, phasor] : nodes) {
    const auto id = net.find_node(name);
    if (!id) {
      throw NetlistError("initial phasors: unknown node " + name);
    }
    if (!util::finite(phasor)) {
      throw NetlistError("initial phasors: node " + name + " has a non-finite phasor");
    }
    const bool is_ground = *id == ground;
    if (is_ground && phasor != std::complex<double>{}) {
      throw NetlistError("initial phasors: ground (" + name + ") must be 0");
    }
    char& flag = seen.at(util::uz(*id + 1));
    if (flag != 0) {
      throw NetlistError("initial phasors: node " + name + " listed more than once");
    }
    flag = 1;
    if (!is_ground) {
      v.at(util::uz(*id)) = phasor;
    }
  }
  im.have_phasors = true;
  im.frequency_hz = f;
  im.omega = 2.0 * std::numbers::pi * f;
  im.node_phasors = std::move(v);
}

void Simulator::set_steady_state(double frequency_hz) {
  Impl& im = *impl_;
  if (im.have_phasors && !im.solve_phasors) {
    throw Error("set_steady_state: set_initial_phasors() was already called (they are exclusive)");
  }
  im.check_start_frequency("set_steady_state", frequency_hz);
  // Reject sources with no phasor now rather than at prepare().
  for (const auto& e : im.net.voltage_sources()) {
    static_cast<void>(detail::source_phasor(e.w, frequency_hz, e.name));
  }
  for (const auto& e : im.net.current_sources()) {
    static_cast<void>(detail::source_phasor(e.w, frequency_hz, e.name));
  }
  im.have_phasors = true;
  im.solve_phasors = true;
  im.frequency_hz = frequency_hz;
  im.omega = 2.0 * std::numbers::pi * frequency_hz;
  im.node_phasors.clear();
}

void Simulator::add_perturbation(cyber::Params p) {
  Impl& im = *impl_;
  if (im.prepared) {
    throw Error(
        "add_perturbation: must be called before prepare(), which sizes every history "
        "and alternate model before the time loop");
  }
  if (im.has_external_io()) {
    cyber::refuse(p,
                  "the simulator has external I/O, the controller-in-the-loop bridge, which no "
                  "perturbation may share a run with");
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

void Simulator::set_monitor_step(double common_dt_s) {
  Impl& im = *impl_;
  if (im.prepared) {
    throw Error("set_monitor_step: must be called before prepare()");
  }
  im.monitor_dt_s = cyber::checked_common_step("set_monitor_step", common_dt_s);
}

void Simulator::add_specification(stl::Params p) {
  Impl& im = *impl_;
  if (im.prepared) {
    throw Error("add_specification: must be called before prepare(), which sizes every monitor");
  }
  stl::add_checked(im.specifications, std::move(p));
}

std::vector<SpecificationScore> Simulator::scores() const {
  const Impl& im = *impl_;
  return im.specification_scores();
}

std::size_t Simulator::formula_count() const {
  const Impl& im = *impl_;
  if (!im.monitors_built) {
    return 0;
  }
  return im.common.monitor.formula_count() + im.native.monitor.formula_count();
}

void Simulator::scores_into(std::span<LiveFormulaScore> out) const {
  const Impl& im = *impl_;
  if (!im.monitors_built) {
    if (!out.empty()) {
      throw Error("scores_into: no formulas before prepare() sized the monitors");
    }
    return;
  }
  stl::Monitor::merged_live_scores(im.split, im.common.monitor, im.common_taken(),
                                   im.native.monitor, im.native_taken(), out);
}

void Simulator::set_live_trace(bool on) {
  Impl& im = *impl_;
  if (im.prepared) {
    throw Error("set_live_trace: must be called before prepare(), which sizes the monitors");
  }
  im.live_trace = on;
}

std::vector<LiveTraceView> Simulator::live_traces() const {
  const Impl& im = *impl_;
  std::vector<LiveTraceView> out;
  if (!im.monitors_built) {
    return out;
  }
  // Each signal's specification in case order: split.native_at lists the
  // records in case order, each monitor's specifications in their own.
  std::vector<std::size_t> common_spec;
  std::vector<std::size_t> native_spec;
  for (std::size_t i = 0; i < im.split.native_at.size(); ++i) {
    (im.split.native_at[i] != 0 ? native_spec : common_spec).push_back(i);
  }
  const auto view = [&](const stl::Monitor& m, std::span<const std::size_t> spec_of, double h_s) {
    const stl::FidelityTrace& t = m.trace();
    if (!t.on() || t.value_data() == nullptr) {
      return;
    }
    out.push_back({.row_step_s = h_s * static_cast<double>(t.layout().stride),
                   .rows_planned = t.rows(),
                   .values = t.value_data(),
                   .states = t.state_data(),
                   .signals = m.live_trace_signals(spec_of)});
  };
  view(im.common.monitor, common_spec, im.common.run.h_s);
  view(im.native.monitor, native_spec, im.native.run.h_s);
  return out;
}

std::vector<LiveFormula> Simulator::live_formulas() const {
  const Impl& im = *impl_;
  std::vector<LiveFormula> out;
  if (!im.monitors_built) {
    return out;
  }
  // live_traces() lists the common monitor's trace first when it has one.
  const auto has_trace = [](const stl::Monitor& m) {
    return m.trace().on() && m.trace().value_data() != nullptr;
  };
  const std::size_t common_trace = has_trace(im.common.monitor) ? 0 : LiveFormula::kNoTrace;
  const std::size_t native_trace = !has_trace(im.native.monitor)  ? LiveFormula::kNoTrace
                                   : has_trace(im.common.monitor) ? 1
                                                                  : 0;
  std::size_t c = 0;
  std::size_t n = 0;
  for (std::size_t spec = 0; spec < im.split.native_at.size(); ++spec) {
    const bool native = im.split.native_at[spec] != 0;
    const stl::Monitor& m = native ? im.native.monitor : im.common.monitor;
    const std::size_t trace = native ? native_trace : common_trace;
    for (std::vector<std::size_t>& signals : m.formula_signals(native ? n++ : c++)) {
      out.push_back({.spec = spec,
                     .trace = trace,
                     .signals = trace == LiveFormula::kNoTrace ? std::vector<std::size_t>{}
                                                               : std::move(signals)});
    }
  }
  return out;
}

void Simulator::live_trace_rows(std::span<std::size_t> out) const {
  const Impl& im = *impl_;
  std::size_t i = 0;
  for (const stl::Monitor* m : {&im.common.monitor, &im.native.monitor}) {
    const stl::FidelityTrace& t = m->trace();
    if (im.monitors_built && t.on() && t.value_data() != nullptr && i < out.size()) {
      out[i++] = t.recorded();
    }
  }
}

const std::string& Simulator::live_trace_note() const {
  return impl_->live_trace_note;
}

void Simulator::add_relay(protection::RelayParams p) {
  Impl& im = *impl_;
  if (im.prepared) {
    throw Error(
        "add_relay: must be called before prepare(), which sizes every relay and its "
        "transducers");
  }
  if (im.has_external_io()) {
    protection::refuse(p,
                       "the simulator has external I/O, the controller-in-the-loop bridge, which "
                       "no relay may share a run with: a relay's run-time event steps break the "
                       "real-time session's count of solves fixed at prepare()");
  }
  protection::check_relay_added(
      p, im.relay_params,
      std::ranges::contains(im.net.relayed_devices(), p.device, &RelayedDevice::device));
  im.relay_params.push_back(std::move(p));
}

std::vector<RelayReport> Simulator::relays() const {
  return impl_->relays.reports();
}

std::vector<InterfaceReport> Simulator::interfaces() const {
  return impl_->interfaces;
}

OutcomeRecord Simulator::outcome() const {
  const Impl& im = *impl_;
  OutcomeRecord out =
      protection::make_outcome(im.relays, im.specification_scores(), im.failure,
                               im.prepared && im.step == im.n_steps, im.step, im.n_steps);
  // The devices' own trips beside the relays'.
  detail::append_internal_trips(
      out, im.relayed, [&im](std::size_t r) { return im.net.relayed_devices().at(r).device; },
      im.opt.dt);
  return out;
}

void Simulator::prepare() {
  impl_->failure.reset();
  protection::recording_failure(impl_->failure, 0.0, [this] { impl_->prepare(); });
}

void Simulator::advance(std::size_t steps) {
  impl_->advance(steps);
}

double Simulator::dt() const {
  return impl_->opt.dt;
}

std::size_t Simulator::total_steps() const {
  return impl_->n_steps;
}

std::size_t Simulator::total_solves() const {
  return impl_->n_solves;
}

std::size_t Simulator::record_every() const {
  return impl_->opt.record_every;
}

std::size_t Simulator::probe_count() const {
  return impl_->recorder.probe_count();
}

bool Simulator::cda() const {
  return impl_->opt.cda;
}

EventStep Simulator::event_step() const {
  return impl_->opt.event_step;
}

double Simulator::t_end() const {
  return impl_->opt.t_end;
}

std::size_t Simulator::current_step() const {
  return impl_->step;
}

const Result& Simulator::result() const {
  return impl_->recorder.result();
}

const std::vector<SnappedEvent>& Simulator::snapped_events() const {
  return impl_->snapped;
}

Result Simulator::run() {
  prepare();
  advance(total_steps());
  return result();
}

std::optional<DamperWall> Simulator::damper_wall() const {
  std::optional<DamperWall> wall = impl_->damper_wall;
  if (wall && impl_->opt.time_damper) {
    double step_s = 0.0;
    for (const detail::LoopModel* model : impl_->prep.loop_models) {
      step_s += model->damper_step_wall_s();
    }
    wall->step_s = step_s;
    wall->certificate_events_s = impl_->certificate_events_s;
  }
  return wall;
}

std::size_t Simulator::factorisations() const {
  return impl_->factor_count;
}

const RefinePolicy* Simulator::refine_policy() const {
  return impl_->prep.refine ? &*impl_->prep.refine : nullptr;
}

std::string_view Simulator::backend_name() const {
  return impl_->lu->name();
}

void detail::SimulatorTestAccess::add_device_store(Simulator& sim,
                                                   std::unique_ptr<DeviceStore> store) {
  Simulator::Impl& im = *sim.impl_;
  if (im.prepared) {
    throw Error("add_device_store: must be called before prepare()");
  }
  if (store->external_io() && !im.bank.empty()) {
    throw NetlistError(
        "add_device_store: the simulator holds a perturbation, and external I/O, the "
        "controller-in-the-loop bridge, may not share a run with one");
  }
  if (store->external_io() && !im.relay_params.empty()) {
    protection::refuse(im.relay_params.front(),
                       "add_device_store: external I/O, the controller-in-the-loop bridge, may "
                       "not share a run with a relay");
  }
  im.devices.push_back(std::move(store));
  im.circuit = build_circuit(im.net, im.opt.dt, im.devices);
}

std::size_t detail::SimulatorTestAccess::control_only_steps(const Simulator& sim) {
  return sim.impl_->breakpoints.size();
}

void detail::SimulatorTestAccess::skip_network_step_refresh(Simulator& sim) {
  if (sim.impl_->prepared) {
    throw Error("skip_network_step_refresh: must be called before prepare()");
  }
  sim.impl_->network_step_refresh = false;
}

std::size_t detail::SimulatorTestAccess::loop_factorisations(const Simulator& sim) {
  return sim.impl_->prep.loop_network ? sim.impl_->prep.loop_network->factorisations() : 0;
}

const detail::Circuit& detail::SimulatorTestAccess::circuit(const Simulator& sim) {
  if (!sim.impl_->prepared) {
    throw Error("SimulatorTestAccess::circuit: must be called after prepare()");
  }
  return sim.impl_->circuit;
}

std::span<const std::unique_ptr<detail::DeviceStore>> detail::SimulatorTestAccess::device_stores(
    const Simulator& sim) {
  if (!sim.impl_->prepared) {
    throw Error("SimulatorTestAccess::device_stores: must be called after prepare()");
  }
  return sim.impl_->devices;
}

void detail::SimulatorTestAccess::force_refine_window(Simulator& sim, double window_s, unsigned r) {
  if (sim.impl_->prepared) {
    throw Error("force_refine_window: must be called before prepare()");
  }
  // The window and the ratio the seam forces meet the bounds
  // prepare_refine_policy() holds refine_r_cap to.
  if (!util::is_positive_finite(window_s)) {
    throw Error(
        std::format("force_refine_window: window_s {} must be positive and finite", window_s));
  }
  if (r == 0 || r > kMaxRefineRatio || (r & (r - 1U)) != 0) {
    throw Error(std::format("force_refine_window: r {} must be a power of two from 1 to {}", r,
                            kMaxRefineRatio));
  }
  sim.impl_->forced_window = std::pair{window_s, r};
}

void detail::SimulatorTestAccess::certify_window(Simulator& sim, std::size_t k, unsigned r) {
  Simulator::Impl& s = *sim.impl_;
  if (!s.prepared || !s.prep.loop_network) {
    throw Error("certify_window: needs a prepared run with a damper certificate");
  }
  s.prep.at_level(k, detail::RefinePrepare::replay_state(s.prep.switch_states, k), r,
                  [](detail::LoopNetwork& /*ln*/) {});
}

void detail::SimulatorTestAccess::skip_damper_certificate(Simulator& sim) {
  if (sim.impl_->prepared) {
    throw Error("skip_damper_certificate: must be called before prepare()");
  }
  sim.impl_->damper_certificate = false;
}

std::size_t detail::SimulatorTestAccess::relayed_device(const Simulator& sim,
                                                        std::string_view name) {
  const std::vector<RelayedDevice>& list = sim.impl_->net.relayed_devices();
  const auto it = std::ranges::find(list, name, &RelayedDevice::device);
  if (it == list.end()) {
    throw Error("relayed_device: '" + std::string(name) + "' is not a relayed device");
  }
  return static_cast<std::size_t>(it - list.begin());
}

detail::RunTimeTrip detail::SimulatorTestAccess::trip(Simulator& sim, std::size_t r,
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

namespace {

/// b - A y for the CSC matrix `a` on `p` (the residual of a solve of A y = b).
std::vector<double> residual(const detail::CscPattern& p, const std::vector<double>& a,
                             const std::vector<double>& y, std::vector<double> b) {
  for (std::size_t j = 0; j < y.size(); ++j) {
    for (auto idx = util::uz(p.col_ptr.at(j)); idx < util::uz(p.col_ptr.at(j + 1)); ++idx) {
      b.at(util::uz(p.row_idx.at(idx))) -= a.at(idx) * y.at(j);
    }
  }
  return b;
}

}  // namespace

detail::SimulatorTestAccess::FactorCheck detail::SimulatorTestAccess::factor_check(
    Simulator& sim, Backend reference) {
  Simulator::Impl& im = *sim.impl_;
  if (!im.prepared) {
    throw Error("factor_check: must be called after prepare()");
  }
  const CscPattern& p = im.circuit.pattern;
  const std::vector<double>& a = im.circuit.values;
  FactorCheck out;
  out.x = im.x;
  out.names = im.circuit.unknown_names;
  out.b = residual(p, a, out.x, std::vector<double>(im.x.size(), 0.0));
  for (double& v : out.b) {
    v = -v;  // 0 - A x
  }
  std::vector<double> row_sum(im.x.size(), 0.0);
  for (std::size_t j = 0; j + 1 < p.col_ptr.size(); ++j) {
    for (auto idx = util::uz(p.col_ptr.at(j)); idx < util::uz(p.col_ptr.at(j + 1)); ++idx) {
      row_sum.at(util::uz(p.row_idx.at(idx))) += std::abs(a.at(idx));
    }
  }
  out.matrix_norm_inf = std::ranges::max(row_sum);
  out.kept = out.b;
  im.lu->solve(out.kept);
  const std::unique_ptr<SparseLu> fresh = make_sparse_lu(reference);
  fresh->analyse(p);
  fresh->factor(a);
  out.fresh = out.b;
  fresh->solve(out.fresh);
  out.kept_residual = residual(p, a, out.kept, out.b);
  out.fresh_residual = residual(p, a, out.fresh, out.b);
  return out;
}

std::complex<double> detail::SimulatorTestAccess::steady_state_phasor(const Simulator& sim,
                                                                      std::string_view node) {
  const Simulator::Impl& im = *sim.impl_;
  const auto id = im.net.find_node(node);
  if (!im.prepared || !im.have_phasors || !id || *id == ground) {
    throw Error(
        "steady_state_phasor: needs a prepared steady-state start and a non-ground node, "
        "got \"" +
        std::string(node) + "\"");
  }
  return im.node_phasors.at(util::uz(*id));
}

void detail::SimulatorRtAccess::set_solve_hook(Simulator& sim, SolveHook* hook) noexcept {
  sim.impl_->hook = hook;
}

std::span<const std::unique_ptr<detail::DeviceStore>> detail::SimulatorRtAccess::device_stores(
    Simulator& sim) noexcept {
  return sim.impl_->devices;
}

bool detail::SimulatorRtAccess::holds_perturbations(const Simulator& sim) noexcept {
  return !sim.impl_->bank.empty();
}

bool detail::SimulatorRtAccess::holds_relays(const Simulator& sim) noexcept {
  return !sim.impl_->relay_params.empty();
}

void detail::SimulatorFidelityAccess::set_trace(Simulator& sim, double s0_s) {
  Simulator::Impl& im = *sim.impl_;
  if (im.prepared) {
    throw Error("the fidelity trace: set before prepare()");
  }
  if (!util::is_positive_finite(s0_s)) {
    throw Error(std::format("the fidelity trace: a record step s_0 of {} s", s0_s));
  }
  im.trace_step_s = s0_s;
}

bool detail::SimulatorFidelityAccess::prepared(const Simulator& sim) noexcept {
  return sim.impl_->prepared;
}

stl::FidelityRecord detail::SimulatorFidelityAccess::record(const Simulator& sim) {
  const Simulator::Impl& im = *sim.impl_;
  if (!im.trace_step_s || !im.prepared) {
    throw Error("the fidelity trace: a record of a run that was not prepared with a trace");
  }
  return stl::fidelity_record(im.split, im.common.monitor, im.native.monitor);
}

}  // namespace dommel::emt
