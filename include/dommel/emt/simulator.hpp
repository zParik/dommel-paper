#pragma once

#include "dommel/cyber/params.hpp"
#include "dommel/emt/backend.hpp"
#include "dommel/emt/event_step.hpp"
#include "dommel/emt/prewarp.hpp"
#include "dommel/emt/refine.hpp"
#include "dommel/emt/result.hpp"
#include "dommel/emt/snapped_event.hpp"
#include "dommel/live_feed.hpp"
#include "dommel/netlist.hpp"
#include "dommel/protection/params.hpp"
#include "dommel/result.hpp"
#include "dommel/stl/params.hpp"

#include <complex>
#include <cstddef>
#include <map>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::emt {

namespace detail {
struct SimulatorTestAccess;      // test hook for device stores (src/emt/device.hpp)
struct SimulatorRtAccess;        // real-time runtime's access (src/emt/device.hpp)
struct SimulatorFidelityAccess;  // the fidelity trace (src/emt/fidelity_access.hpp)
}  // namespace detail

/// A sinusoidal steady state to start a simulation from, given by its node
/// voltages at one frequency. Each phasor is the peak value in the cosine
/// convention: v(t) = Re{V e^{jwt}}, w = 2 pi frequency_hz. Every node not
/// listed is 0; ground is always 0 (it may be listed only with the value 0).
struct InitialPhasors {
  double frequency_hz = 0.0;
  std::vector<std::pair<std::string, std::complex<double>>> nodes;  // node name -> peak phasor
};

struct Options {
  double dt = 0.0;
  double t_end = 0.0;
  Backend backend = Backend::Auto;
  bool cda = true;  // a damped event step at discontinuities (event_step)
  /// The damped event step under cda. A case file sets it as [simulation]
  /// event_step = "four_stage" (the default) or "cda_pair".
  EventStep event_step = EventStep::FourStage;
  /// The companions' prewarp. A case file
  /// sets it as [simulation] prewarp = "off" (the default) or "exact";
  /// prepare() refuses Exact without a steady state to take w0 from, and
  /// for a device store whose companions have no prewarped step (GFL-AVG).
  /// A case file with refine = "auto" defaults to "exact" and refuses "off",
  /// and prepare() refuses refine Auto with prewarp Off the same
  /// way unless unwarped_refine_for_tests is set.
  Prewarp prewarp = Prewarp::Off;
  /// Test-only: lets prepare() take refine Auto with prewarp Off. The
  /// prewarp's own tests measure the jump a window leaves without it, and
  /// the refinement's tests that predate the prewarp pin their numbers on
  /// Off. No case file key or CLI flag sets it.
  bool unwarped_refine_for_tests = false;
  /// Waveform rows: 1 records every step, N >= 2 the steps 0, N, 2N, ...
  /// (a last step that is not a multiple of N is not recorded), 0 only row
  /// 0, the initial state. A case file sets it as [simulation]
  /// record_every, which a paced run must give (a 1e8-step
  /// run must not preallocate per-step columns).
  std::size_t record_every = 1;
  /// Event-local step refinement. Auto:
  /// prepare() sizes each scheduled switch event's ratio and window from
  /// the modes it excites at the specifications' vt_fund buses and reports
  /// them (refine_policy()), and the time loop runs each window at its ratio.
  /// prepare() refuses Auto with a
  /// `NetlistError` naming the reason for: the Eigen backend or a build
  /// without KLU; cda off (the alternation at z = -1); a run without set_steady_state(); a
  /// Bergeron line; an inverter (its PLL path); a device with no loop model (a ZIP load);
  /// external I/O; a relay; a perturbation; an event step that is not a scheduled switch toggle (a
  /// source discontinuity, a device's own event); a specification that scores a frequency (machine
  /// speed, f_meas, RoCoF, the centre of inertia). A case file sets it as [simulation] refine
  /// = "auto" or "off".
  Refine refine = Refine::Off;
  /// With Refine::Auto, the largest ratio the refinement takes (a power of
  /// two from 1 to kMaxRefineRatio). At 1
  /// every window the policy opens runs at h through the refined path, the
  /// unrefined run's solves operation for operation.
  unsigned refine_r_cap = kMaxRefineRatio;
  /// With Refine::Fixed: the ratio of
  /// every window (a power of two from 1 to kMaxRefineRatio) and each
  /// window's length [s] after its event (positive and finite, rounded to
  /// the step grid, at least one step). Both must be set with Fixed and left
  /// at 0 otherwise; prepare() refuses anything else with a NetlistError.
  /// Windows that touch or overlap run as one. Fixed takes Auto's refusals
  /// except the sizing's own (a device with no loop model, a specification
  /// that scores a frequency, a run without set_steady_state() other than
  /// through the prewarp). A case file sets [simulation] refine = "fixed",
  /// refine_ratio and refine_window_s.
  unsigned refine_ratio = 0;
  double refine_window_s = 0.0;
  /// With the KLU backend, each solve replays klu_solve on a schedule fixed
  /// at factorisation; false calls klu_solve
  /// itself. Both give the same bits, so the waveform does not depend
  /// on it; it exists to measure the replay's share of a step. The command
  /// line sets it false with --no-klu-replay; the constructor refuses false
  /// with a SolverError when the backend resolves to Eigen.
  bool klu_replay = true;
  /// Times the damper's own work beside the certificate at prepare()
  /// (DamperWall): the inverters' damper and cover work in every solve and
  /// the certificate at run-time events. Off by default, since it reads
  /// the clock in the time loop (two reads per inverter store and solve
  /// phase); the waveform does not depend on it. The command line sets it
  /// with --time-damper.
  bool time_damper = false;
  /// The threads the damper certificate's terminal solves run on, at
  /// prepare() and at run-time events:
  /// 1 to 64, the calling thread counted. Every value gives the
  /// same bits; the time loop itself runs on one thread. `[simulation]
  /// threads`; the command line sets it with --threads N.
  std::size_t threads = 1;
};

/// The damper's own wall time [s] (Simulator::damper_wall()), from
/// std::chrono::steady_clock.
struct DamperWall {
  /// The certificate at prepare(): every certification pass over the
  /// damped terminals and the
  /// refinement windows' gains. The
  /// network rebuild after a pass that moved a terminal to the passive
  /// cover is not in it.
  double certificate_prepare_s = 0.0;
  /// With Options::time_damper: the certificate at the events that change
  /// the loop network during the run.
  std::optional<double> certificate_events_s;
  /// With Options::time_damper: the dampers' and passive covers' per-solve
  /// work over the run, the currents they add to the injection and their
  /// updates after the solve.
  /// The damper's constant admittance in
  /// the matrix costs nothing per step and is not in it.
  std::optional<double> step_s;
};

/// Fixed-step EMT simulation of a netlist: modified nodal analysis with
/// trapezoidal companion models and a damped event step (Options::event_step:
/// by default the CDA pair of backward-Euler half steps and two more
/// backward-Euler h/2 solves at t_{k+1}) after every
/// discontinuity, including t = 0.
/// A source discontinuity snaps to the nearest grid step k: row k records the
/// solution with that source's pre-event (left-limit) value, and the step
/// k -> k+1 uses post-event values (row 0 is the zero state for t = 0, or
/// the initial steady state with set_initial_phasors() / set_steady_state();
/// device probes record each device's initial state either way, e.g. a
/// machine's synchronous speed from the zero state).
///
/// A switch follows the same left-limit rule: the solve into t_k uses its
/// pre-toggle conductance; then, at step k, every switch scheduled to toggle
/// there flips, the matrix is refactored exactly once for the step (however
/// many switches toggle), and the CDA half steps k -> k+1 use the post-toggle
/// conductance. Switch and source event steps merge into one sorted list, so
/// each triggers a single CDA sequence when both land on the same step.
///
/// Devices (Norton-injection models such as machines, compiled from the
/// netlist's device records) stamp a constant conductance once and inject
/// currents from their own states every solve; they never refactor the
/// matrix. Each starts from the initial state below (a device reads its
/// terminal phasors), may schedule its own event steps (treated like switch
/// events, with CDA) and may provide probe kinds of its own (probe()).
///
/// Initial state: the zero state by default; with set_initial_phasors() the
/// sinusoidal steady state given node phasors describe; with
/// set_steady_state() the exact steady state of the discretised network,
/// solved for (see there).
///
/// Lifecycle: construct, add probes (and optionally set initial phasors),
/// then either run() or prepare() followed by one or more advance() calls.
/// prepare() allocates everything and resets the simulation to its initial
/// state at t = 0. advance() is allocation-free
/// with the KLU backend (the default when built); the Eigen fallback
/// allocates inside SparseLU::solve (about two allocations per step) and,
/// on a refactorisation, inside SparseLU::factorize too (about twelve more
/// allocations per refactorisation) -- Dommel's own code allocates nothing
/// on either backend.
class Simulator {
 public:
  /// Validates `opt` (throws `NetlistError` if dt <= 0 or t_end < dt) and
  /// compiles the netlist (throws `NetlistError` for a line with tau < dt).
  /// The netlist is copied; `net` may be discarded.
  Simulator(const Netlist& net, Options opt);
  Simulator(const Simulator&) = delete;
  Simulator& operator=(const Simulator&) = delete;
  Simulator(Simulator&&) noexcept;
  Simulator& operator=(Simulator&&) noexcept;
  ~Simulator();

  /// Records the voltage of node `node` as column "v(<node>)". Throws
  /// `NetlistError` for an unknown node and `Error` after prepare().
  void probe_voltage(std::string_view node);
  /// Records the current of element `element` as column "i(<element>)":
  /// for a two-terminal element or switch, the current from its first node
  /// to its second (a switch uses the conductance of its state for that
  /// row's solve). For a Bergeron line it is the current entering the
  /// line at its end a; for a transformer, the primary branch current into
  /// the ideal primary winding at its p side (equal to the current entering
  /// p1).
  /// Throws `NetlistError` for an unknown element and `Error` after prepare().
  void probe_current(std::string_view element);
  /// Records a probe from a spec `"<kind>(<name>)"` as the column named by
  /// the string itself. `<kind>` is a lower-case letter followed by lower-case
  /// letters, digits or '_'; `<name>` is non-empty, has no parentheses and
  /// no leading or trailing whitespace. Kinds:
  ///  - `v(<node>)`, `i(<element>)`: probe_voltage() / probe_current();
  ///  - `vt(<bus>)`: the per-unit voltage magnitude of bus `<bus>` (a bus
  ///    number, as in set_bus_bases(), written in canonical decimal: digits
  ///    only, no sign, no leading zero) from the space vector of its phase
  ///    nodes `<bus>.a`, `<bus>.b`, `<bus>.c`:
  ///    sqrt(2/3 (va^2 + vb^2 + vc^2)) / base, `base` the bus's peak
  ///    phase-to-ground base voltage from set_bus_bases() (which must come
  ///    first). On a balanced sinusoid of peak Vm it is Vm / base on every
  ///    row;
  ///  - `inj(<name>)`, `inj_x(<name>)`: perturbation `<name>`'s applied
  ///    perturbation and the signal before its tap (add_perturbation(),
  ///    which must come first);
  ///  - `vt_fund(<bus>)`, `vt_fund_min(<bus>)`, `vt_fund_max(<bus>)`: the
  ///    trailing one-cycle fundamental phasor c_p of each phase of the bus
  ///    in pu of its base (set_bus_bases() first), the trapezoid rule over
  ///    the window's N + 1 samples, N = 1 / (f0 dt); vt_fund is |(c_a + a
  ///    c_b + a^2 c_c) / 3|, the others the smallest and largest |c_p|;
  ///  - `f_meas(<name>)`: the trailing six-cycle trapezoid mean of f0
  ///    speed of a machine or f0 freq of an inverter [Hz] on the common
  ///    grid of set_paired_run() or set_monitor_step(), sampled at the steps n = j M only and held
  ///    between them;
  ///    every transducer is defined from row 0: its window before t = 0
  ///    holds the periodic extension of the start's phasors at f0, the
  ///    frequency of set_steady_state() or set_initial_phasors(). After
  ///    set_steady_state() that is the run's own past and an unperturbed
  ///    run's transducers are constant from row 0 to rounding; after
  ///    set_initial_phasors() it is the given phasors' extension, a
  ///    convention, and the start's O((w dt)^2) transient shows in the
  ///    first rows. prepare() throws NetlistError for a transducer without
  ///    either start, for an f_meas without a common grid (set_paired_run() or set_monitor_step()),
  ///    for an f_meas or f_bus whose dt (or common step) holds a non-integer number of samples
  ///    per cycle, naming the step, f0 and N (the shipped 50 us step: N = 333.33; vt_fund
  ///    accepts it), for a vt_fund whose non-integer N is
  ///    below 8 or whose rotation does not repeat within 2^16 samples, and for rings and tables
  ///    above protection::kMaxTransducerBytes in all, naming the largest contributor;
  ///  - any other kind is a device probe (e.g. `speed(<machine>)`), valid
  ///    only when a device kind of the netlist provides that kind for a
  ///    device named `<name>`.
  /// Throws `NetlistError` for a malformed spec, an unknown node, element or
  /// bus, a bus without a base or a missing phase node, an f_meas of no
  /// machine or inverter, or a probe kind no device provides for `<name>`;
  /// `Error` after prepare().
  void probe(std::string_view spec);

  /// Peak phase-to-ground base voltage [V] per bus number, for vt(<bus>)
  /// probes (build::Built::bus_base_peak_v). Replaces any bases set before;
  /// probes already added keep the base they were added with. Throws
  /// `NetlistError` for a base that is not finite and positive, and `Error`
  /// after prepare().
  void set_bus_bases(std::map<int, double> bases);

  /// Starts the simulation from the sinusoidal steady state described by the
  /// node phasors `p` instead of the zero state; applied by every prepare().
  /// Replaces any phasors set before. Throws `Error` after prepare() or if
  /// set_steady_state() was called (the two are exclusive), and
  /// `NetlistError` for an unknown or repeated node name, a non-finite
  /// phasor, a nonzero phasor for ground, or a frequency that is not finite
  /// and in (0, 1/(2 dt)).
  ///
  /// At prepare(), every element with state takes the steady state its
  /// terminal phasors imply, as if that steady state had been running for
  /// all t < 0 under the simulator's own discretisation -- so the first
  /// trapezoidal step and every one after it continue the sinusoid exactly
  /// when the phasors are a steady state of the discretised network:
  ///  - inductor, coupled inductor, transformer series R-L and capacitor
  ///    currents from their trapezoidal steady-state admittances, i.e. the
  ///    continuous ones (V/(jwL), (jwL)^-1 V, V/(r + jwl), jwC V) evaluated
  ///    at the bilinear-transform frequency s = j (2/dt) tan(w dt / 2) in
  ///    place of jw (they agree to O((w dt)^2); the difference is a
  ///    discretisation effect of the trapezoidal rule, and using the
  ///    continuous values instead would leave a transient of that size);
  ///    a transformer's internal node is v_p2 + n (v_s1 - v_s2);
  ///  - Bergeron line ring buffers filled with the end voltages and currents
  ///    at the past grid times t = -m dt (m = 0 .. capacity-1), from the
  ///    line's steady state for the two end phasors with the delay that the
  ///    buffers' linear interpolation realises (the continuous e^{-jw tau}
  ///    up to O((w dt)^2));
  ///  - resistors, switches (at their starting state) and sources hold no
  ///    state. Each element's state at t = 0 is the real part of its phasor.
  /// Row 0 then records one MNA solve at t = 0 (sources at their left limit
  /// at 0) in which each inductor, capacitor, coupled inductor, transformer
  /// series branch and line end is represented as a Norton source of its
  /// stored t = 0 current in parallel with its companion conductance g about
  /// its stored t = 0 voltage: it carries i_stored + g (v_row0 - v_stored).
  /// The solve is recorded only; it overwrites no element state, and the
  /// recorded currents of those elements are the stored values i_stored.
  ///
  /// Consistency. When the phasors are an exact steady state of the
  /// discretised network, v_row0 = v_stored, row 0 equals the real parts of
  /// the phasors, and the run continues the sinusoid to rounding. When they
  /// are not (any phasors computed at jw, e.g. from a power flow, are off by
  /// O((w dt)^2), ~3e-5 relative at 60 Hz and 50 us; or simply wrong ones):
  ///  - the stored element states (currents, branch voltages, line buffers)
  ///    are still exactly those of the given phasors;
  ///  - row 0's node voltages, source currents and ideal-winding currents
  ///    come from the solve above, so they differ from Re{phasor} wherever
  ///    the phasors violate KCL, and an element's stored branch voltage then
  ///    differs from the difference of its row-0 node voltages;
  ///  - the recorded element currents are the stored ones, so row 0
  ///    satisfies KCL only up to g (v_row0 - v_stored) per element;
  ///  - the first step integrates from the stored (phasor) states, so the
  ///    mismatch starts a transient. Where the network damps it (e.g. jw
  ///    phasors at a node behind a resistance), it decays with the network's
  ///    own time constants. The trapezoidal rule never damps it where a
  ///    stored state contradicts one the sources pin exactly:
  ///    - a capacitor whose stored voltage contradicts a voltage pinned by
  ///      voltage sources (a node phasor that disagrees with a voltage
  ///      source at that node, or around a loop of voltage sources and
  ///      capacitors): its current alternates about the sinusoid step to
  ///      step, undamped, by (2C/dt) times the voltage error;
  ///    - dually, an inductor whose stored current contradicts a current
  ///      pinned by current sources (a cutset of inductors and current
  ///      sources): its voltage alternates, undamped, by (2L/dt) times the
  ///      current error;
  ///    - a stiff mode (time constant tau < dt/2, trapezoidal growth factor
  ///      (1 - dt/(2 tau)) / (1 + dt/(2 tau)) < 0): the error alternates
  ///      sign every step and decays only slowly as tau/dt -> 0.
  ///    An element whose terminal phasors are exact (e.g. a capacitor
  ///    directly on a source node given that source's phasor) starts exact
  ///    regardless.
  /// set_steady_state() avoids all of this by solving for the phasors.
  ///
  /// Sources are unchanged; each is taken to have followed its own formula
  /// for t < 0 (BeforeStart::Formula), so a t = 0 event (and CDA) is
  /// scheduled only for a source whose value at 0 differs from that
  /// formula's left limit at 0 -- a Step with t0 == 0 or a PWL vertical pair
  /// at 0 -- and never for one continuous at 0 (a Sine, a Dc, a Step or Ramp
  /// with t0 < 0, a PWL without a jump at 0).
  void set_initial_phasors(InitialPhasors p);

  /// Starts the simulation from the exact sinusoidal steady state of the
  /// discretised network at `frequency_hz`, driven by its own sources: at
  /// prepare() one complex MNA solve computes every node phasor, with each
  /// element at its trapezoidal steady-state admittance (resistors; switches
  /// at their starting state; L, C, coupled L and the transformer series
  /// R-L at s = j (2/dt) tan(w dt / 2); ideal transformer rows; lines as the
  /// two-port of their interpolated delay; every device at its Norton
  /// admittance and phasor injection) -- the network the time loop
  /// actually integrates -- and the state is then initialised from those
  /// phasors exactly as set_initial_phasors() does. Row 0 is therefore
  /// consistent with the stored states and the run continues the sinusoid
  /// to rounding, with no transient and no chatter.
  ///
  /// Each source contributes its phasor: a Sine A sin(w t + phi) at exactly
  /// `frequency_hz` with zero offset is A e^{j(phi - pi/2)} (cosine
  /// convention); a source identically zero before t = 0 (Dc 0, a
  /// zero-amplitude Sine, a Step or Ramp with t0 >= 0 or zero amplitude /
  /// slope, a PWL zero on (-inf, 0)) is 0, and any change it makes later is
  /// an ordinary event. Throws `NetlistError` naming any other source (a
  /// nonzero Dc, a Sine at another frequency or with an offset, a Step or
  /// Ramp already on before 0, a PWL nonzero before 0), and for a frequency
  /// that is not finite and in (0, 1/(2 dt)); `Error` after prepare() or if
  /// set_initial_phasors() was called (the two are exclusive). prepare()
  /// throws `SolverError` if the phasor system is singular (e.g. an
  /// undamped resonance at exactly this frequency, or a line at a half-wave
  /// resonance). The t = 0 event rule is set_initial_phasors()'.
  void set_steady_state(double frequency_hz);

  /// Adds a perturbation injector: one of the six
  /// classes of cyber::Params on one signal of one GENROU machine or WECC
  /// inverter, or one field of an inverter's controls, over a window. Every
  /// perturbation exists inside the simulation at control-signal level.
  /// prepare() snaps its window on the run's grid
  /// (the common step of set_paired_run(), else dt), makes each jump of
  /// its map an event step with the left-limit and CDA rules of the other
  /// events, checks it against its device and sizes its
  /// history; an injector whose map is the identity installs nothing,
  /// so its run is the run without it bit for bit. Probes
  /// inj(<name>) and inj_x(<name>) record the perturbation applied and the
  /// signal before its tap. Throws `NetlistError` for a record
  /// cyber::validate refuses, a name already used, and a simulator with
  /// external I/O (the controller-in-the-loop bridge); `Error` after
  /// prepare(), which sizes every ring and alternate model before the time
  /// loop. prepare() throws `NetlistError` for an unknown device and for a
  /// perturbation that fails the device checks or the history bound.
  void add_perturbation(cyber::Params p);
  /// Makes this run one half of a paired run on the common step
  /// `common_dt_s` (a case's [rms] dt): perturbations snap on that grid, so
  /// both fidelities act on the same instants; prepare() refuses
  /// perturbations unless `common_dt_s` is an integer multiple of dt. A
  /// single-fidelity run (the default) snaps on its own dt. `Error` after
  /// prepare().
  void set_paired_run(double common_dt_s);
  /// The perturbations' windows as prepare() snapped them, in the order
  /// added: the no-ops and off-grid times are reported here, not refused.
  /// Empty before prepare().
  [[nodiscard]] const std::vector<cyber::SnappedWindow>& snapped_perturbations() const;

  /// The common grid H of the monitors and the f_meas transducers (a case's
  /// [rms] dt) for a run that is not one half of a paired run: they sample
  /// the steps n = j M, M = H / dt, while the perturbations keep snapping on
  /// dt, so a monitor changes no waveform. set_paired_run() sets the same
  /// grid and the perturbations' snapping with it. `Error` after prepare().
  void set_monitor_step(double common_dt_s);
  /// Adds a specification: one of the
  /// four templates, scored online by a monitor on the common grid of
  /// set_monitor_step() or set_paired_run() at the steps n = j M after each
  /// accepted full step,
  /// reading the transducers (vt_fund, vt_fund_min, vt_fund_max, f_meas,
  /// one evaluation path with their probes) and the machines' speed and the
  /// inverters' freq. A monitor reads only: it adds no event step and
  /// changes no waveform. Throws `NetlistError` for a record stl::validate
  /// refuses or a name already used, and `Error` after prepare(). prepare()
  /// throws `NetlistError` for a run without set_monitor_step() or set_paired_run(), or a steady
  /// state, a t_end off the common grid, a horizon past t_end, a range of no
  /// instant, an unknown device or bus, a damping record without a clearing
  /// time or t_ref_s, and monitors above stl::kMaxMonitorBytes; advance()
  /// throws `SolverError` for a non-finite sample a monitor reads.
  void add_specification(stl::Params p);
  /// Each specification's robustness so far, in the order added (after the
  /// run: the run summary). Empty before prepare().
  [[nodiscard]] std::vector<SpecificationScore> scores() const;
  /// The formulas scores() lists over all its specifications (0 before
  /// prepare()).
  [[nodiscard]] std::size_t formula_count() const;
  /// Each formula's score so far, in the order of scores()' specifications
  /// and their formulas, with whether its sign is final.
  /// Allocates nothing; for a
  /// display between advance() calls. Throws `Error` when `out` does not
  /// hold exactly formula_count() entries.
  void scores_into(std::span<LiveFormulaScore> out) const;
  /// Records the monitors' signals at their common grid for a display:
  /// the fidelity trace's rows without
  /// its switch flags. Before prepare(); off by default. A trace above
  /// stl::kMaxFidelityBytes is dropped at prepare() and live_trace_note()
  /// says so; the run goes on. Changes no waveform and no score.
  void set_live_trace(bool on);
  /// The live traces after prepare(): the common monitor's, then the
  /// native one's, each present when its monitor has a specification
  /// (allocates; once after prepare()).
  [[nodiscard]] std::vector<LiveTraceView> live_traces() const;
  /// Each formula's live trace and the signals of it the formula reads, in
  /// scores_into() order (LiveFormula::trace is kNoTrace without a trace;
  /// allocates; once after prepare()).
  [[nodiscard]] std::vector<LiveFormula> live_formulas() const;
  /// The rows each live trace recorded so far, in live_traces() order.
  /// Allocates nothing.
  void live_trace_rows(std::span<std::size_t> out) const;
  /// Why set_live_trace(true) gave no trace (empty when it gave one).
  [[nodiscard]] const std::string& live_trace_note() const;
  /// Adds a relay: the generator
  /// relay of a GENROU machine or the ride-through trip of a WECC inverter,
  /// whose device the build lists among its relayed devices
  /// (build::Options::relayed, which gives it the breaker a trip opens). It
  /// decides at the common instants of set_monitor_step() or
  /// set_paired_run(), after the accepted full step into n = j M, the row
  /// and the monitors, on the transducers vt_fund_min and vt_fund_max of its
  /// bus and the f_meas of its device (one evaluation path with their
  /// probes); a decision at sample j trips the device at event step k = (j +
  /// n(T_b)) M through the engine's own event path, as a scheduled gen_trip
  /// at t_j would, or is recorded as after the run when k is not below the
  /// run's steps. Each relayed device trips at most once. Throws
  /// `NetlistError` "<origin>: relay on '<device>': <rule>" for a record
  /// protection::validate refuses, a device the build did not relay (a relay
  /// cannot be added after the build), a second relay on one device, and a
  /// simulator with external I/O (the controller-in-the-loop bridge);
  /// `Error` after prepare(). prepare() refuses, with the same prefix, a run
  /// without the common grid or a steady state, an M or a cycle that is not
  /// whole, t_end off the H grid, a device of the other kind, an unknown bus
  /// and relays above protection::kMaxRelayBytes; advance() throws
  /// `SolverError` for a non-finite sample a relay reads.
  void add_relay(protection::RelayParams p);
  /// Each relay as prepare() built it (its elements, those it could not
  /// build inside the run, its breaker time and notes), in the order added.
  [[nodiscard]] std::vector<RelayReport> relays() const;
  /// Each WECC inverter's network interface as prepare() measured it at the
  /// run's step (InterfaceReport),
  /// in netlist order; empty before prepare() and without an inverter.
  [[nodiscard]] std::vector<InterfaceReport> interfaces() const;
  /// The run's outcome: the kind, the trips,
  /// each element's trip margin, the specifications' robustness, and a
  /// SolverError's time and message. After the run (t_end reached, or a
  /// SolverError from prepare() or advance()); `Error` before.
  [[nodiscard]] OutcomeRecord outcome() const;

  /// Allocates result storage, analyses the pattern, performs the first
  /// factorisation and resets the state to its initial state at t = 0 (zero,
  /// or the steady state of set_initial_phasors() / set_steady_state()). May
  /// be called again to restart.
  void prepare();
  /// Advances by `steps` time steps (clamped to the steps remaining). Throws
  /// `Error` if prepare() has not been called. Allocation-free with the KLU
  /// backend; the Eigen fallback allocates inside SparseLU::solve every step
  /// and inside SparseLU::factorize on a refactorisation. With KLU, an event
  /// step whose matrix zeroes a pivot of the sequence chosen at prepare() is
  /// a SolverError naming that cause, also when the matrix is nonsingular.
  void advance(std::size_t steps);

  /// The step [s] (Options::dt): solve k + 1 is at double(k + 1) * dt, and
  /// a CDA half solve at (double(k) + 0.5) * dt.
  [[nodiscard]] double dt() const;
  /// N = ceil(t_end/dt - 1e-9).
  [[nodiscard]] std::size_t total_steps() const;
  /// Options::record_every.
  [[nodiscard]] std::size_t record_every() const;
  /// The probe columns added so far (besides time): the columns prepare()
  /// allocates per row, which a memory plan (rt::result_bytes) counts
  /// before prepare(), when result() holds no columns yet.
  [[nodiscard]] std::size_t probe_count() const;
  /// Options::cda: whether an event step solves twice (CDA half steps).
  [[nodiscard]] bool cda() const;
  /// Options::event_step: the damped event step under cda.
  [[nodiscard]] EventStep event_step() const;
  /// Options::t_end [s].
  [[nodiscard]] double t_end() const;
  /// Number of solves advance() performs over the whole run: total_steps()
  /// plus one per event step when cda is on (each CDA step solves twice;
  /// the four-stage event step's two re-solves belong to its second solve,
  /// and are not counted).
  /// Set by prepare(), and raised by one when a run-time trip adds an event
  /// step that was not one; 0 before it.
  [[nodiscard]] std::size_t total_solves() const;
  /// Number of steps taken since prepare(). The last recorded row index
  /// is current_step() when record_every() == 1, current_step() /
  /// record_every() (rounded down) at a stride N >= 2, since a step that is
  /// not a multiple of N records no row, and 0 when record_every() == 0,
  /// which records only the initial row. result().rows() counts the rows
  /// recorded in every case.
  [[nodiscard]] std::size_t current_step() const;
  /// The recorded rows: before prepare(), the probe columns with no row;
  /// the planned rows from it on.
  [[nodiscard]] const Result& result() const;
  /// Events whose requested time is off the step grid, with the grid time
  /// each snapped to (sources in netlist order, then switches). Filled by
  /// prepare(); empty before it.
  [[nodiscard]] const std::vector<SnappedEvent>& snapped_events() const;
  /// prepare(); advance(total_steps()); returns a copy of result().
  Result run();

  /// What prepare() sized with Options::refine = Auto:
  /// each post-event topology's search cost, each
  /// event's policy and the schedule's windows; nullptr with Refine::Off or
  /// before prepare().
  [[nodiscard]] const RefinePolicy* refine_policy() const;

  /// The damper's own wall time of the last prepare(); nothing before it,
  /// and for a run with no damped terminal to certify.
  [[nodiscard]] std::optional<DamperWall> damper_wall() const;

  /// Number of numeric factorisations since construction.
  [[nodiscard]] std::size_t factorisations() const;
  [[nodiscard]] std::string_view backend_name() const;

 private:
  friend struct detail::SimulatorTestAccess;
  friend struct detail::SimulatorRtAccess;
  friend struct detail::SimulatorFidelityAccess;
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

}  // namespace dommel::emt
