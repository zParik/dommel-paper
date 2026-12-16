#pragma once

// Devices: models the netlist's linear elements cannot express (machines,
// constant-power loads), attached to the network as Norton equivalents.
//
// A device kind is one DeviceStore holding every device of that kind as a
// structure of arrays. It stamps a constant conductance block into the MNA
// matrix once at build time -- devices never refactor the matrix -- and
// before every solve injects Norton currents computed from its own
// (predicted) states into the right-hand side; after the solve it reads the
// solved node voltages and advances its states.
//
// Device records live in the Netlist (e.g. GenrouMachine), and the
// Simulator compiles them into stores with make_device_stores(). A device
// adds no MNA unknowns: its terminals are ordinary netlist nodes (a NodeId
// is its own unknown index; ground is -1).

#include "dommel/cyber/params.hpp"
#include "dommel/emt/simulator.hpp"
#include "dommel/errors.hpp"
#include "dommel/netlist.hpp"

#include "cyber/bank.hpp"
#include "cyber/injector.hpp"
#include "emt/circuit.hpp"
#include "emt/mode_count.hpp"
#include "emt/run_record.hpp"
#include "emt/solve_hook.hpp"

#include <array>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

namespace dommel::protection {
enum class Quantity : std::uint8_t;  // src/protection/relay.hpp
}  // namespace dommel::protection

namespace dommel::emt::detail {

class LoopNetwork;  // src/emt/loop_network.hpp
class LoopStamp;    // src/emt/loop_network.hpp

/// What a device probe samples: `value` points at a double the store owns
/// and keeps current (after initialise() and every update()); it must stay
/// valid, at the same address, for the Simulator's lifetime. The Simulator
/// reads it once per recorded row.
struct ProbeTarget {
  const double* value = nullptr;
};

/// The initial steady state handed to DeviceStore::initialise(): one peak
/// phasor per node (cosine convention, indexed by NodeId, size node_count)
/// at `frequency_hz` -- given (set_initial_phasors) or solved with every
/// device's phasor_stamp (set_steady_state). `v` is empty when the
/// simulation starts from the zero state. `tan_half` = tan(omega h / 2): a
/// companion's trapezoidal steady state is its continuous one at
/// s = j (2/h) tan_half (see apply_initial_phasors).
struct NodePhasors {
  double frequency_hz = 0.0;
  double omega = 0.0;
  double tan_half = 0.0;
  std::span<const std::complex<double>> v;
};

/// What a loop-model request is for, which picks the refusal text of a store
/// that has no loop model (DeviceStore::loop_refusal): the damper
/// certificate's stamp, the refinement's sizing (the states it counts) or
/// its real poles.
enum class LoopUse : std::uint8_t { Stamp, States, Poles };

/// The loop (z-domain) model of a device store: what the damper certificate
/// and the refinement's sizing
/// need of it. A store reaches the engine's
/// loop code through DeviceStore::loop_model(); a store without one has
/// none of these members.
class LoopModel {
 public:
  LoopModel() = default;
  LoopModel(const LoopModel&) = delete;
  LoopModel& operator=(const LoopModel&) = delete;
  LoopModel(LoopModel&&) = delete;
  LoopModel& operator=(LoopModel&&) = delete;
  virtual ~LoopModel() = default;

  /// What the store's devices are called in the defaults' messages.
  [[nodiscard]] virtual std::string_view loop_noun() const = 0;
  /// unite the nodes the store's
  /// loop stamp joins at z = -1 (an inverter's damper couples its three
  /// phases there), for the alternation's structural order. Default: none.
  virtual void connect_nyquist_paths(NodeUnionFind& /*uf*/) const {}
  /// The pattern entries the store's
  /// admittances at z need beyond its time-step stamps' (an inverter's
  /// damper couples its three phases). Default: none.
  virtual void collect_loop_pattern(PatternBuilder& /*pb*/) const {}
  /// Adds the store's admittances at `s.w()`, the exact discrete
  /// transfer of what it puts into the network from the network's present
  /// voltages within a step (a machine's stator; an inverter's damper).
  /// Called only when a damper certificate runs.
  virtual void loop_stamp(LoopStamp& s) const = 0;
  /// The reactive history states the
  /// store's loop stamps carry, which bound the refinement's mode table (a
  /// machine stator's 3 x 3 RL block: three).
  [[nodiscard]] virtual std::size_t loop_states() const = 0;
  /// Appends the real poles of the
  /// admittances loop_stamp adds at step h_s, each with its residue's rank
  /// on the full network (a machine stator's 1 / (r_a + (2/h) l (1 - w) /
  /// (1 + w)) per sequence inductance). A store whose loop admittances are
  /// polynomials in w (an inverter's damper and cover) has none.
  virtual void loop_poles(double h_s, std::vector<RealPole>& out) const = 0;
  /// The three-phase terminals (node ids) whose loops the store
  /// certifies, at prepare() after initialise(). Default: none.
  [[nodiscard]] virtual std::vector<std::array<int, 3>> certified_terminals() const {
    return {};
  }
  /// At prepare(), certifies the store's terminals (from index `first` of
  /// `net`'s) on the topology `net` holds, the run's `topology`-th distinct
  /// switch state (0: the initial one), which the run enters at step
  /// `event_step` (0 for the initial one); prepare() calls it for the initial
  /// state and then for each scheduled event step in order.
  /// True when a terminal moved to the passive cover, or when a covered
  /// terminal's compensation is now held from the rest:
  /// prepare() then rebuilds the circuit (whose pattern then holds the
  /// cover's entries) and certifies again. Each terminal does each at most
  /// once. May allocate.
  virtual bool certify_topology(LoopNetwork& /*net*/, std::size_t /*first*/,
                                std::size_t /*event_step*/, std::size_t /*topology*/) {
    return false;
  }
  /// Options::time_damper, at prepare(): from now on the store times its
  /// dampers' per-solve work (their injected currents and their updates
  /// after the solve) with util::monotonic_seconds, two clock reads per
  /// inject() and per update(), and starts the sum at 0. Allocates nothing.
  /// Default: no damper, nothing to time.
  virtual void time_damper() {}
  /// The time [s] time_damper() has summed. Default: 0.
  [[nodiscard]] virtual double damper_step_wall_s() const {
    return 0.0;
  }
  /// The damper gains [S] the store's loop
  /// stamps use, one per certified terminal (in certified_terminals() order),
  /// and their replacement. prepare() only. Default: none.
  [[nodiscard]] virtual std::vector<double> loop_gains() const {
    return {};
  }
  virtual void set_loop_gains(std::span<const double> /*gains*/) {}
  /// The gains the scheduled replay had in force after the event at
  /// `event_step` (its re-measures), one per certified terminal.
  [[nodiscard]] virtual std::vector<double> replay_gains(std::size_t /*event_step*/) const {
    return {};
  }
  /// The window's damper gains at the topology `net` holds at its
  /// step h / r, the one a window puts in force after the event at
  /// `event_step`: G_d(c(h / r)) for every damped terminal (from index
  /// `first` of `net`'s), certified jointly, a failing terminal at 0 when its
  /// N_0 is 0, until nothing changes; SolverError otherwise. The store keeps
  /// them for the run and leaves them in its loop stamps; returns them, one
  /// per certified terminal. May allocate; prepare() only. Default: none.
  virtual std::vector<double> certify_window(LoopNetwork& /*net*/, std::size_t /*first*/,
                                             std::size_t /*event_step*/, unsigned /*r*/) {
    return {};
  }
  /// The PLL path at certified terminal `local` (an index into
  /// certified_terminals()) at the delay w: P_a and P_b,
  /// and the delay at which Y_b is read.
  struct PllTerms {
    std::complex<double> p_a;
    std::complex<double> p_b;
    std::complex<double> w_b;
  };
  [[nodiscard]] virtual PllTerms pll_terms(std::size_t /*local*/,
                                           std::complex<double> /*w*/) const {
    throw Error(std::string("pll_terms: a ") + std::string(loop_noun()) +
                " has no certified terminal");
  }
  /// The continuous PLL path at certified terminal `local` at s [1/s]:
  /// P_a = P_c(s - j w_b) and P_b = conj P_c(conj s + j w_b), and the point
  /// s_b = s - 2 j w_b at which Y_b is read.
  /// D_c reads Y_1 with the terminal's own loop stamp in
  /// it (its damper, and the cover where it runs), since the run holds it.
  struct ContinuousPll {
    std::complex<double> p_a;
    std::complex<double> p_b;
    std::complex<double> s_b;
  };
  /// The four poles [1/s] of P_a and P_b at certified terminal
  /// `local`: j w_b + p and j w_b + conj p for the PLL loop's two closed-loop
  /// poles p, the zeros of s^2 + v_t0 w_b (K_p s + K_i).
  [[nodiscard]] virtual std::array<std::complex<double>, 4> pll_poles(std::size_t /*local*/) const {
    throw Error(std::string("pll_poles: a ") + std::string(loop_noun()) +
                " has no certified terminal");
  }
  /// The points z = e^{j phi} / omega_i [z-plane] where P_a and P_b
  /// of pll_terms have their poles at certified terminal `local`, omega_i
  /// the roots of the real cubic N(w), at the store's present step.
  [[nodiscard]] virtual std::array<std::complex<double>, 3> pll_pole_points(
      std::size_t /*local*/) const {
    throw Error(std::string("pll_pole_points: a ") + std::string(loop_noun()) +
                " has no certified terminal");
  }
  [[nodiscard]] virtual ContinuousPll pll_continuous(std::size_t /*local*/,
                                                     std::complex<double> /*s*/) const {
    throw Error(std::string("pll_continuous: a ") + std::string(loop_noun()) +
                " has no certified terminal");
  }
  /// After the damper certificate at prepare(): the store completes its
  /// devices' interface reports (by device name) with what it found.
  /// Default: nothing.
  virtual void finish_interfaces(std::vector<InterfaceReport>& /*reports*/) const {}
  /// The steps at which a scheduled
  /// event of the store's devices changes the loop network (an inverter's
  /// trip); prepare()'s replay takes them with the switch events. Default:
  /// none.
  [[nodiscard]] virtual std::vector<std::size_t> loop_event_steps() const {
    return {};
  }
  /// The loop stamps as the schedule leaves the store at step `k`
  /// (a device scheduled to trip by k left out), or, with no value, as the
  /// run's present state. prepare()'s replay only.
  virtual void set_loop_replay_step(std::optional<std::size_t> /*k*/) {}
  /// Appends the store's scheduled loop state at step k (per device,
  /// 1 when it has tripped by k), the replay's key beside the switch
  /// states. prepare(); may allocate.
  virtual void append_loop_state(std::size_t /*k*/, std::vector<char>& /*out*/) const {}
  /// Whether the store's present loop state is the scheduled one at
  /// step k (a run-time or unscheduled trip makes it differ). Does not
  /// allocate.
  [[nodiscard]] virtual bool loop_state_matches(std::size_t /*k*/) const {
    return true;
  }
  /// Whether a device of the store changed the loop network at event
  /// step k (an inverter tripped there). Does not allocate.
  [[nodiscard]] virtual bool loop_changed_at(std::size_t /*k*/) const {
    return false;
  }
  /// At event step k after its refactorisation:
  /// `scheduled` when the switch states are those prepare() certified for
  /// k (its re-measured gains then apply), otherwise `net` holds the new
  /// states and the store certifies them. `solve` solves in place with the
  /// new factorisation. Does not allocate with KLU.
  virtual void topology_event(LoopNetwork& /*net*/, std::size_t /*first*/, std::size_t /*k*/,
                              bool /*scheduled*/,
                              const std::function<void(std::span<double>)>& /*solve*/) {}
};

/// One synchronous machine as the
/// refinement's rectified-input rule reads it. Its steady-state Norton form
/// is the one phasor_stamp() adds: the positive-sequence EMF `e_v` (a-phase,
/// peak V) behind the stator's discrete admittance `y1_s` [S] at s = j (2/h)
/// tan_half.
struct MachineTerminal {
  std::string_view name;
  std::array<int, 3> nodes{};
  double base_v = 0.0;       // peak phase base [V]
  double s_sys_va = 0.0;     // system base [VA]
  double two_h_sys_s = 0.0;  // 2 H on the system base [s]
  std::complex<double> e_v;
  std::complex<double> y1_s;
  /// A regulator reads |v| of this terminal (an in-process SEXS: the
  /// instantaneous sqrt(2/3 sum v^2)).
  bool rectified = false;
};

/// One device kind. Hooks in the order the Simulator calls them:
///
/// Build (Simulator construction; again whenever the circuit is recompiled,
/// so both must be repeatable for a fresh Circuit):
///  - collect_pattern: add the structural entries of the constant block;
///  - stamp: resolve their slots (find_slot) and add the constant
///    conductances into `c.values`. Never changed afterwards.
///
/// prepare() (may allocate):
///  - connect_dc_paths: unite the node pairs (or node and ground) the device
///    joins by a DC path, for check_connectivity;
///  - event_steps: the grid steps k (< total steps) at which on_event(k) is
///    needed; each becomes a network event step (CDA, like a switch);
///  - phasor_stamp (set_steady_state only): add the device's Norton
///    admittance at the trapezoidal steady-state frequency
///    s = j (2/h) sys.tan_half and its phasor current injection, consistent
///    with inject() so the solved steady state is exact for the discrete
///    system;
///  - initialise: reset every state; with phasors (`p.v` non-empty) set the
///    steady state the terminal phasors imply, as if it had run for all
///    t < 0 under the trapezoidal rule, so the first step continues it.
///    Probe targets hold their t = 0 values afterwards: row 0 records them,
///    from the zero state too (where every netlist probe reads 0).
///
/// Every solve (advance(); allocation-free, never allocate here):
///  - inject: add the Norton current of every device into `rhs` (which
///    already holds the netlist's terms) for the solve at time `t` under
///    `rule`; Rule::Initial is prepare()'s row-0 solve, which must reproduce
///    the stored t = 0 state (as a companion's i_hist = i - g v);
///  - update: after the solve (not after Rule::Initial), read the solution
///    `x` (size n; node k's voltage is x[k]) and advance the states;
///  - on_event: at every event step k (network or device), before that
///    step's solves; row k already holds the pre-event state. Every store
///    sees every event step and acts only on its own.
///
/// probe (before prepare()): if `kind` is one of the store's probe kinds
/// and `name` one of its devices, set `target` and return true; otherwise
/// return false. The kinds v, i and vt are the Simulator's own.
/// has_probe_kind: whether `kind` is one of those probe kinds (for any
/// device); device_noun: what the store's devices are called in messages
/// ("machine", "load"), e.g. "unknown machine '9_9' for probe speed(9_9)".
class DeviceStore {
 public:
  DeviceStore() = default;
  DeviceStore(const DeviceStore&) = delete;
  DeviceStore& operator=(const DeviceStore&) = delete;
  DeviceStore(DeviceStore&&) = delete;
  DeviceStore& operator=(DeviceStore&&) = delete;
  virtual ~DeviceStore() = default;

  virtual void collect_pattern(PatternBuilder& pb) = 0;
  virtual void stamp(Circuit& c) = 0;
  virtual void connect_dc_paths(NodeUnionFind& uf) const = 0;
  virtual void phasor_stamp(PhasorSystem& sys) = 0;
  virtual void initialise(const Circuit& c, const NodePhasors& p) = 0;
  virtual void inject(std::span<double> rhs, double t, Rule rule) = 0;
  virtual void update(std::span<const double> x, double t, Rule rule) = 0;
  virtual bool probe(std::string_view kind, std::string_view name, ProbeTarget& target) = 0;
  [[nodiscard]] virtual bool has_probe_kind(std::string_view kind) const = 0;
  [[nodiscard]] virtual std::string_view device_noun() const = 0;
  /// A store whose devices turn a
  /// frame angle w_b t + offset refuses, at prepare(), a run whose last grid
  /// time `t_end_s` takes it past util::sincos's range (NetlistError).
  virtual void require_frame_range(double /*t_end_s*/) const {}
  virtual std::vector<std::size_t> event_steps(double /*h*/, std::size_t /*n_steps*/) {
    return {};
  }
  virtual void on_event(std::size_t /*step*/) {}
  /// The four-stage event step: after the
  /// CDA pair, two more backward-Euler h/2 solves at t_{k+1} move the
  /// network-coupled companion states only; every control, rotor and
  /// explicit injection keeps the value the pair's second solve gave it.
  /// takes_restage: whether the store implements the four hooks below;
  /// prepare() refuses a four-stage run holding a store that does not.
  /// save_stage stores the companion states in slot `slot` (0: x_n, before
  /// the pair; j: the stage X_j). restage writes sum_j w[j] slot_j into
  /// them, the next stage's start. inject_restage adds the store's Norton
  /// current for that re-solve at t (the time of the pair's second solve)
  /// and update_restage reads its solution: the companion states and the
  /// probes that are functions of the terminal voltage and those states.
  /// All four are allocation-free. The defaults refuse.
  [[nodiscard]] virtual bool takes_restage() const {
    return false;
  }
  virtual void save_stage(std::size_t /*slot*/) {
    refuse_restage();
  }
  virtual void restage(const StageWeights& /*w*/) {
    refuse_restage();
  }
  virtual void inject_restage(std::span<double> /*rhs*/, double /*t*/) {
    refuse_restage();
  }
  virtual void update_restage(std::span<const double> /*x*/, double /*t*/) {
    refuse_restage();
  }
  /// A control-only event step:
  /// each device with an injector takes its controls' zero-length
  /// trapezoidal step at the last solve's instant, on the inputs that
  /// solve's update saw, under the taps the bank wrote for the right limit
  /// (cyber::Bank::before_right_limit). A store without injectable devices
  /// has nothing to refresh. Allocation-free.
  virtual void refresh_right_limit() {}
  /// The store's loop model,
  /// or null for a store without one. A store
  /// without one either refuses a use with loop_refusal or contributes
  /// nothing to it. Default: null.
  [[nodiscard]] virtual LoopModel* loop_model() {
    return nullptr;
  }
  /// What a store with no loop model says to a request for `use`: the
  /// NetlistError text of the refusal, or empty when the store contributes
  /// nothing to it (the controller-in-the-loop bridge stamps nothing).
  /// Default: the refusal naming device_noun().
  [[nodiscard]] virtual std::optional<std::string> loop_refusal(LoopUse use) const;
  /// The per-step hooks this store overrides: the engine lists the stores
  /// once at prepare() and calls a hook on those only. A store that
  /// overrides correct_solution, window_gains or refresh_right_limit
  /// returns step_hooks_of<itself>() (below), which reads the overrides
  /// themselves, so no list is kept by hand. Default: none.
  struct StepHooks {
    bool correct_solution = false;
    bool window_gains = false;
    bool refresh_right_limit = false;
  };
  [[nodiscard]] virtual StepHooks step_hooks() const {
    return {};
  }
  /// Whether the breakpoints of
  /// perturbation `p`, when it names a device of this store, jump the
  /// store's network injection at t_k^+ with no state between, so they are
  /// network event steps. False for a device the store does not hold, and
  /// for every machine and load: a machine's taps reach its stator only
  /// through the rotor's flux and speed, and no load takes an injector.
  [[nodiscard]] virtual bool breakpoint_reaches_network(const cyber::Params& /*p*/) const {
    return false;
  }
  /// As src/rms/device.hpp's breakpoint_acts: every EMT store steps every
  /// block of its devices, so every edge acts.
  [[nodiscard]] virtual bool breakpoint_acts(const cyber::Params& /*p*/) const {
    return true;
  }
  /// Run-time trips: trip_index is the index
  /// of device `name` in this store when the store can trip it (a GENROU
  /// machine or a WECC inverter), else empty; trip_at(d, k), after
  /// prepare(), makes grid step k device d's trip step, so that on_event(k)
  /// trips it exactly as it trips a scheduled one. trip_at throws Error
  /// naming the device if it has a trip step already (each relayed device
  /// trips at most once), and allocates nothing otherwise. A store that
  /// trips nothing keeps the defaults.
  [[nodiscard]] virtual std::optional<std::size_t> trip_index(std::string_view /*name*/) const {
    return std::nullopt;
  }
  virtual void trip_at(std::size_t /*d*/, std::size_t /*k*/) {
    throw Error("trip_at: this device store trips no device");
  }
  /// Device d's trip step (d as trip_index gives it), at an address stable
  /// from this store's event_steps() in a prepare() to the next
  /// (devices::TripSteps::step): what the monitors mask a tripped device's
  /// signals by. Null for a store that
  /// trips nothing.
  [[nodiscard]] virtual const std::size_t* trip_step(std::size_t /*d*/) const {
    return nullptr;
  }
  /// A device's own protection (the GFL-AVG
  /// inverter's DC undervoltage trip): device d (as trip_index gives it)
  /// decided at the last grid solve to trip, with the element's name and
  /// the value its count completed on. The engine polls each relayed device
  /// after every grid step and trips it through its breaker at the next
  /// event step, as a relay's decision. Empty when no such decision
  /// is pending or the device tripped already. Allocation-free.
  [[nodiscard]] virtual std::optional<InternalTrip> internal_trip(std::size_t /*d*/) const {
    return std::nullopt;
  }
  /// Whether device d (as trip_index gives it) has a protection of its own
  /// that internal_trip can report. The engine asks once at prepare() and
  /// polls only those devices (no virtual call per device per step for a
  /// device that cannot trip itself).
  [[nodiscard]] virtual bool has_internal_trip(std::size_t /*d*/) const {
    return false;
  }

  /// Perturbation injectors (prepare(), after
  /// initialise(), may allocate). injector_bytes: empty when `p` names no
  /// device of this store; else the device checks (cyber::check_on_inverter,
  /// check_on_machine: their NetlistErrors) and the bytes of the alternate
  /// model the injector would build. bind_injector: the slots of `p`
  /// on its device, a tap installed when `install` (an injector that
  /// installs nothing gets its probe's signal only). clear_injectors:
  /// every tap removed (prepare() starts over). A store without taps keeps
  /// the defaults.
  [[nodiscard]] virtual std::optional<std::size_t> injector_bytes(const cyber::Params& /*p*/,
                                                                  const cyber::Grid& /*g*/) const {
    return std::nullopt;
  }
  virtual cyber::Binding bind_injector(const cyber::Params& p, bool /*install*/) {
    throw Error("perturbation '" + p.name + "': the device store of '" + p.device +
                "' takes no injector");
  }
  virtual void clear_injectors() {}
  /// Whether the store carries the controller-in-the-loop bridge
  /// (devices::ExternalIoStore), which no perturbation may share a run with.
  [[nodiscard]] virtual bool external_io() const {
    return false;
  }
  /// Measures the network interface of each of the store's
  /// explicit-injection devices at the run's step
  /// from solves with the matrix
  /// prepare() factorises at t = 0 (`solve` solves A x = b in place for a b
  /// of size `n`), keeps what the devices need of it (the WECC inverter's
  /// Nyquist damper takes its gain from c)
  /// and returns the reports. prepare() calls it once, after that
  /// factorisation; it may allocate. A store without such a device (a
  /// machine stamps its own admittance) keeps the default, none.
  [[nodiscard]] virtual std::vector<InterfaceReport> measure_interfaces(
      const std::function<void(std::span<double>)>& /*solve*/, std::size_t /*n*/) {
    return {};
  }
  /// The store's step-dependent constants
  /// and its stamp at step `h_s`, at a refinement window's change of step
  /// (and at prepare(), to build a ratio's step set). Must not allocate. The
  /// default refuses: a store whose constants depend on the step and that
  /// has no step change cannot run refined.
  virtual void set_step(double /*h_s*/) {
    throw Error(std::string("the refinement's step change "
                            "has no step change for a ") +
                std::string(device_noun()));
  }
  /// After set_step(h_s), the step h_c_s
  /// its network companions take under the exact prewarp; clocks, controls
  /// and the rotor keep h_s, and the next set_step() resets it to h_s.
  /// Must not allocate. The default refuses: a store with a companion and
  /// no prewarped step cannot run prewarped.
  virtual void set_companion_step(double /*h_c_s*/) {
    throw NetlistError(std::string("the exact prewarp has no "
                                   "companion step for a ") +
                       std::string(device_noun()));
  }
  /// After set_step() at a window's change
  /// in the time loop (not at prepare()), from step from_h_s: the dynamic
  /// state the change touches (the inverter's frame-lead taper). Must not
  /// allocate. Default: nothing.
  virtual void step_changed(double /*from_h_s*/) {}
  /// The store's synchronous machines at
  /// tan_half = tan(omega h / 2), after set_steady_state() fixed their EMFs.
  /// prepare() only (allocates). Default: none.
  [[nodiscard]] virtual std::vector<MachineTerminal> machine_terminals(double /*tan_half*/) const {
    return {};
  }
  /// At run time: step k runs at ratio r. r = 1 restores the gains
  /// at h; r > 1 at a step certify_window() certified puts its gains in force;
  /// any other step keeps the gains in force. Must not allocate. Default:
  /// nothing.
  virtual void window_gains(std::size_t /*k*/, unsigned /*r*/) {}
  /// After every event step's work (its devices' on_event and any
  /// refactorisation), with `solve` on the matrix the step's solves use: a
  /// store whose stamp must leave the network at that step (a tripped
  /// inverter's passive cover) prepares its correction. Default: nothing.
  /// Does not allocate.
  virtual void after_event(std::size_t /*k*/,
                           const std::function<void(std::span<double>)>& /*solve*/) {}
  /// After every solve of the time loop, before any store's update(): the
  /// store corrects `x` for a stamp that has left the network.
  /// Default: nothing. Does not
  /// allocate.
  virtual void correct_solution(std::span<double> /*x*/) const {}

 private:
  [[noreturn]] void refuse_restage() const {
    throw Error(std::string("the four-stage event step has no "
                            "re-solve for a ") +
                std::string(device_noun()) + "; run it with event_step = \"cda_pair\"");
  }
};

/// The per-step hooks `T` overrides, read from the types of its member
/// pointers: `&T::f` has the type of the class that declares f (T or a base
/// below DeviceStore when overridden, DeviceStore when inherited), so the
/// comparison is a compile-time fact and no virtual member pointer is
/// compared. Each final store's step_hooks() returns step_hooks_of<itself>().
template <class T>
[[nodiscard]] constexpr DeviceStore::StepHooks step_hooks_of() {
  const auto overrides = []<class Base, class Derived>(Base, Derived) {
    return !std::is_same_v<Base, Derived>;
  };
  return {
      .correct_solution = overrides(&DeviceStore::correct_solution, &T::correct_solution),
      .window_gains = overrides(&DeviceStore::window_gains, &T::window_gains),
      .refresh_right_limit = overrides(&DeviceStore::refresh_right_limit, &T::refresh_right_limit),
  };
}

/// `store`'s loop model for `use`: null when the store contributes nothing
/// to it; throws the store's NetlistError when it has no model and refuses.
[[nodiscard]] LoopModel* loop_model_for(DeviceStore& store, LoopUse use);

/// One store per device kind that has records in `net`, for step `h`
/// (GENROU: src/devices/genrou.hpp).
[[nodiscard]] std::vector<std::unique_ptr<DeviceStore>> make_device_stores(const Netlist& net,
                                                                           double h);

/// Test hook: adds `store` -- a device kind without Netlist records, such
/// as the test-only ThevSource3 -- to `sim`
/// and recompiles its circuit with it. Throws `Error` after prepare(), and
/// `NetlistError` for a store carrying external I/O when `sim` holds a
/// perturbation.
/// Implemented in simulator.cpp; not for product code, which registers
/// devices through Netlist records.
struct SimulatorTestAccess {
  static void add_device_store(Simulator& sim, std::unique_ptr<DeviceStore> store);
  /// The steady-state phasor [V, peak, cosine convention] the run started
  /// node `node` from (set_steady_state or set_initial_phasors), after
  /// prepare(); Error otherwise or for ground.
  [[nodiscard]] static std::complex<double> steady_state_phasor(const Simulator& sim,
                                                                std::string_view node);
  /// The index of `name` among the netlist's relayed devices
  /// (Netlist::relayed_devices), for trip(); Error for a device that is not
  /// relayed.
  [[nodiscard]] static std::size_t relayed_device(const Simulator& sim, std::string_view name);
  /// The control-only event steps of the prepared run:
  /// its injector breakpoints that
  /// are no network event step, under CDA.
  [[nodiscard]] static std::size_t control_only_steps(const Simulator& sim);
  /// The null test's comparison run:
  /// the network event steps of `sim` take no right-limit refresh
  /// before CDA's half steps, as before the refresh was added.
  /// Throws `Error` after prepare(). Not for product code.
  static void skip_network_step_refresh(Simulator& sim);
  /// Runs `sim` without the damper certificate:
  /// the explicit damper alone on every terminal, as before the certificate,
  /// for the loud-failure test's divergent bench. Error after prepare().
  static void skip_damper_certificate(Simulator& sim);
  /// The order test's policy seam: after
  /// the sizing, every sized event runs at ratio r and the run holds one
  /// window from the first sized event for window_s, so every level of a
  /// step ladder refines the same interval at the same ratio. Error after
  /// prepare().
  static void force_refine_window(Simulator& sim, double window_s, unsigned r);
  /// The window certificate alone: the
  /// stores' window gains at ratio r on the loop network at h / r of the
  /// switch states after scheduled event step k, as the sizing's level does
  /// it, with the stores' steps and gains restored after; a refusal
  /// propagates. A bench for one window without the sizing's search. Error
  /// before prepare().
  static void certify_window(Simulator& sim, std::size_t k, unsigned r);
  /// The damper certificate's network factorisations so far (0 without
  /// one): the no-allocation test's proof that a run-time certificate ran.
  [[nodiscard]] static std::size_t loop_factorisations(const Simulator& sim);
  /// The run's circuit and device stores after prepare(), from which a test
  /// builds the sizing's loop network;
  /// Error before prepare().
  [[nodiscard]] static const Circuit& circuit(const Simulator& sim);
  [[nodiscard]] static std::span<const std::unique_ptr<DeviceStore>> device_stores(
      const Simulator& sim);
  /// A relay's decision: relayed device `r`
  /// trips at event step `k`, through the call the relays
  /// make inside the step loop; after prepare(), between advance() calls.
  static RunTimeTrip trip(Simulator& sim, std::size_t r, std::size_t k);
  /// The relays' input seam:
  /// the relay on `device` reads quantity `q` from `x` from the next
  /// common sample on, so a test feeds an element a chosen sequence through
  /// the engine's relay path; after prepare(), between advance() calls.
  static void set_relay_input(Simulator& sim, std::string_view device, protection::Quantity q,
                              const double* x);
  /// The open breaker's conditioning:
  /// the matrix A as it stands after the last solve, its solution x, the
  /// right side b = A x, and the solutions of A y = b with the run's own
  /// factors (`kept`, refactored on the kept pivot sequence) and with a
  /// fresh analysis and factorisation of the same values on backend
  /// `reference` (`fresh`; the other backend for an independent ordering
  /// and pivoting), each with its residual b - A y; per unknown, named by
  /// `names`, with ||A||_inf. After prepare(); allocates.
  struct FactorCheck {
    std::vector<double> x, b, kept, fresh, kept_residual, fresh_residual;
    std::vector<std::string> names;
    double matrix_norm_inf = 0.0;
  };
  [[nodiscard]] static FactorCheck factor_check(Simulator& sim, Backend reference);
};

/// The real-time runtime's access (src/rt/session.cpp).
struct SimulatorRtAccess {
  /// Installs `hook` (null removes it) for the following advance() calls;
  /// `hook` must outlive them.
  static void set_solve_hook(Simulator& sim, SolveHook* hook) noexcept;
  /// The device stores of `sim` in solve order (inject/update order).
  [[nodiscard]] static std::span<const std::unique_ptr<DeviceStore>> device_stores(
      Simulator& sim) noexcept;
  /// Whether `sim` holds a perturbation, which a real-time session refuses.
  [[nodiscard]] static bool holds_perturbations(const Simulator& sim) noexcept;
  /// Whether `sim` holds a relay, which a real-time session refuses.
  [[nodiscard]] static bool holds_relays(const Simulator& sim) noexcept;
};

}  // namespace dommel::emt::detail
