#pragma once

// Devices of the RMS engine: the machines, inverters and ZIP loads as
// discrete maps from their state at t_n and their terminal voltage at
// t_{n+1} to their state and Norton injection at t_{n+1},
// the RMS counterpart of the EMT engine's
// src/emt/device.hpp. A device kind is one DeviceStore holding every device
// of that kind as a structure of arrays; the Newton loop (src/rms/newton.hpp)
// calls each store once per iteration, never a device at a time.
//
// Buses are the network's slots (src/rms/network.hpp: the built buses in
// case order, 0 .. N-1), and every voltage and current span is indexed by
// slot. Currents are per unit on the system base, generator convention
// (into the bus).

#include "dommel/cyber/params.hpp"
#include "dommel/errors.hpp"
#include "dommel/rms/simulator.hpp"

#include "control/wecc_blocks.hpp"
#include "cyber/bank.hpp"
#include "cyber/injector.hpp"
#include "emt/run_record.hpp"
#include "util/magnitude.hpp"

#include <algorithm>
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
#include <utility>
#include <vector>

namespace dommel::protection {
enum class Quantity : std::uint8_t;  // src/protection/relay.hpp
}  // namespace dommel::protection

namespace dommel::rms::detail {

using InternalTrip = emt::detail::InternalTrip;  // src/emt/run_record.hpp, both engines'
class Network;
class DrivingPointImpedance;  // src/rms/driving_point.hpp
struct Change;                // src/rms/network.hpp
struct DcElements;            // src/rms/dc_elements.hpp
class DcNetwork;              // src/rms/dc_network.hpp
class EventNetwork;           // src/rms/switching_network.hpp

/// What a store sees of the network at a switching event,
/// after the event's changes are applied:
/// the event's instant, the frozen-source voltage change dV (one per slot)
/// of M_new dV = (M_old - M_new) V_k - I_rem, and the DC network after its
/// jump and projection (its modes and every inductor's share of each,
/// DcNetwork::share).
struct SwitchingView {
  double t_s;
  std::span<const std::complex<double>> dv_pu;
  // A view for one on_switching call, which outlives no network.
  const DcNetwork& dc;  // NOLINT(cppcoreguidelines-avoid-const-or-ref-data-members)
};

/// One device kind. Hooks in the order the Simulator calls them:
///
/// Build (System::add_store, before prepare(); may allocate):
///  - admittances: the store's constant contributions to Y_aug's diagonal
///    (a machine's stator admittance at its slot); none for an inverter
///    or a ZIP load, whose whole current is an injection (a
///    GFL-AVG's Y_C current is in it too);
///    the default adds none.
///
/// prepare() (may allocate):
///  - initialise: every state from the power-flow voltages `v_pu` (one per
///    slot) at the device's operating point; SolverError naming
///    the device for an impossible initial state. Probe targets hold their
///    t = 0 values afterwards;
///  - event_steps: the grid steps k < n_steps at which on_event(k) is
///    needed (a trip); each becomes an event step of the run;
///  - check_step: after initialise, refuses with a NetlistError naming the
///    device a model whose discrete map at the run's step `dt_s` leaves
///    its stated validity region, read with the driving-point impedance of
///    the network at its bus (`z_th`; the inverter's PLL),
/// and keeps what it read for the
///    injectors' checks; the default refuses nothing;
///  - step_candidates, then jacobian_blocks, once at the power-flow
///    voltages for the first factorisation (newton.hpp,
///    factor_initial_jacobian); those candidates are never accepted, so
///    row 0 and every probe target must read accepted state only, never a
///    candidate.
///
/// Every Newton iteration (advance(); allocation-free, never allocate here):
///  - step_candidates: for every device, from its accepted state at
///    t_n with the voltages `v_pu` at the step's end, over `dt_s` under
///    method `m` (BackwardEuler on a half step); writes the candidate
///    states and adds the Norton injections to `i_pu`;
///  - jacobian_blocks, the 2 x 2 real block dI/dV of every device at
///    its own slot by forward differences of its own map with kFdStepPu
///    around the candidate injection the store kept from the
///    step_candidates call just before it, at the same `v_pu` (the caller
///    guarantees that order: two more map evaluations per device, three
///    per iteration with the candidate; inside this one call
///    per store), written to `blocks[d]`; the store's constant admittance
///    is already in Y_aug and is not part of the block;
///  - frame_units, the transport of held blocks: units[d] = the unit
///    u of device d's own frame at the candidate of the last
///    step_candidates call, at the same `v_pu`. The device's map is
///    covariant under a turn of its frame: turning V and every angle state
///    of the device by u turns its injection by u, so the part of its
///    block that does not commute with rotations turns by u^2 and the rest
///    stays (src/rms/newton.hpp, FrameBlock). GENROU: e^{j(delta - pi/2)}
///    of the candidate's angle; an inverter or a ZIP load:
///    terminal_frame_unit of its terminal voltage;
///  - partial_blocks: the partial analytic block:
/// blocks[d] = dI/dV of device d's map at `v_pu` with its controls'
///    outputs and saturation terms frozen at the candidate of the last
///    step_candidates call, in closed form, and true; a kind without one
///    writes nothing and returns false (the default: the ZIP load). The
///    inverter's is its frame term, the derivative with its command held;
///  - add_map_noise: adds to noise_pu[slot of d] a bound on the error that
///    device d's own map leaves in the candidate injection of the last
///    step_candidates call [pu, system base]: the stopping noise of an
///    inner iteration, 0 for a map without one; the
///    acceptance floor reads it;
///  - accept: the candidates of the last step_candidates become the states
///    at t_{n+1} (called once per converged solve);
///  - on_event: at every event step k, before that step's solves; the
///    store acts on its own devices only;
///  - removed_injections: with rms::Options::stator_dc_terms, at every
///    event step after on_event(step): adds to i_pu[slot of d] the Norton
///    injection at its accepted state [pu, system base] of every device d
///    that on_event(step) took out of service (a machine's trip), which the
///    frozen-source solve at an event removes from the network's sources
///    with the device; a kind that takes no device out ignores it
///    (the default);
///  - switching_ports: with rms::Options::stator_dc_terms, at every event
///    step after on_event: adds 1 to ports_per_slot[slot of d] for every
///    device d in service that reads on_switching's view (a GENROU machine
///    not tripped: the in-service flags, so a part left with only a tripped
///    machine is set to the identity); a kind that reads none
///    adds nothing (the default);
///  - dc_presence: with rms::Options::stator_dc_terms, at every event step
///    after on_event: sets present[e] = 0 for every DC element e of the
///    store's (dc_elements) whose device is out of service (a tripped
///    machine's stator); the default changes nothing;
///  - on_switching: with rms::Options::stator_dc_terms, at every event step
///    after on_event, the network's frozen-source view of the switching;
/// a kind with no stator DC offset ignores it (the default).
///    prepare_switching, in prepare() before the time loop with the grid
///    step and the DC network (built from every store's dc_elements), lets
///    a kind size its own buffers and refuse what the model cannot take
///    (the default: nothing). switching_admittances, in prepare() too
///    (where the event-time network is sized): adds to y60_pu[slot of d]
///    device d's admittance at the switching instant that Y_aug does not
///    hold [pu, system base]: a ZIP load's rated admittance. GENROU's
///    y_m is in Y_aug already and the inverter's current is a held source
///    at the instant, so neither adds anything (the default). dc_elements,
///    with the model on before prepare() sizes anything (and from
///    rms::Simulator::stator_dc_bytes): appends the store's elements of the
///    DC network, tagged with the store and
///    the device (a GENROU stator; a ZIP load's conductance and inductor); the default appends
///    nothing (an inverter: a held source at DC).
///
/// service_changes (any time): how many times the store has changed a
/// device's in-service state since construction (a machine's trip; 0 for a
/// kind that never does, the default). Every such change must happen in
/// on_event, inside the event step: with rms::Options::stator_dc_terms the
/// Simulator compares the sum over the stores, with the network's epoch, at
/// every step against the values its last event-time solve saw, and a
/// change made anywhere else is a SolverError (the handle_event
/// invariant).
///
/// probe (before prepare()): if `kind` is one of the store's probe kinds
/// and `name` one of its devices, point `target` at the double the store
/// keeps current (after initialise() and every accept(); same address for
/// the store's lifetime) and return true; otherwise return false.
///
/// Perturbation injectors (prepare(), after
/// initialise(), may allocate; the EMT store's hooks of src/emt/device.hpp
/// in the same form, driven by cyber::bind_bank): injector_bytes is empty
/// when `p` names no device of this store, else runs the device checks
/// (cyber::check_on_inverter, check_on_machine: their NetlistErrors) and
/// returns the bytes of the alternate model the injector would build;
/// bind_injector gives the slots of `p` on its device, a tap
/// installed when `install` (an injector that installs nothing gets its
/// probe's signal only); clear_injectors removes every tap (prepare()
/// starts over). The bank writes the taps before each solve from the
/// solve's target index, so every iterate and forward difference of one
/// solve steps the same tapped map, and reads the signals before their taps
/// from the accepted state after it. A store without taps keeps the
/// defaults.
class DeviceStore {
 public:
  /// dI_r/dV_r, dI_r/dV_i; dI_i/dV_r, dI_i/dV_i [pu/pu].
  struct Block2x2 {
    double drr;
    double dri;
    double dir;
    double dii;
  };

  DeviceStore() = default;
  DeviceStore(const DeviceStore&) = delete;
  DeviceStore& operator=(const DeviceStore&) = delete;
  DeviceStore(DeviceStore&&) = delete;
  DeviceStore& operator=(DeviceStore&&) = delete;
  virtual ~DeviceStore() = default;

  virtual void admittances(std::vector<std::pair<int, std::complex<double>>>& /*diag*/) const {}
  virtual void initialise(std::span<const std::complex<double>> v_pu) = 0;
  virtual void check_step(double /*dt_s*/, DrivingPointImpedance& /*z_th*/) {}
  virtual void step_candidates(std::span<const std::complex<double>> v_pu, double dt_s,
                               control::wecc::Method m, std::span<std::complex<double>> i_pu) = 0;
  virtual void jacobian_blocks(std::span<const std::complex<double>> v_pu, double dt_s,
                               control::wecc::Method m, std::span<Block2x2> blocks) const = 0;
  virtual void frame_units(std::span<const std::complex<double>> v_pu,
                           std::span<std::complex<double>> units) const = 0;
  /// A kind without a partial analytic block writes nothing and says so.
  [[nodiscard]] virtual bool partial_blocks(std::span<const std::complex<double>> /*v_pu*/,
                                            double /*dt_s*/, control::wecc::Method /*m*/,
                                            std::span<Block2x2> /*blocks*/) const {
    return false;
  }
  virtual void add_map_noise(std::span<double> noise_pu) const = 0;
  virtual void accept() = 0;
  virtual void on_event(std::size_t step) = 0;
  /// A control-only event step:
  /// each device with an injector takes its controls' zero-length
  /// trapezoidal step at its accepted state, on the inputs the step that
  /// produced it saw, under the taps the bank wrote for the right limit
  /// (cyber::Bank::before_right_limit). A store without injectable devices
  /// has nothing to refresh. Allocation-free.
  virtual void refresh_right_limit() {}
  /// Whether the breakpoints of
  /// perturbation `p`, when it names a device of this store, jump the
  /// store's network injection at t_k^+ with no state between, so they are
  /// network event steps. False for a device the store does not hold, and
  /// for every machine and load: a machine's taps reach its stator only
  /// through the rotor's flux and speed, and no load takes an injector.
  [[nodiscard]] virtual bool breakpoint_reaches_network(const cyber::Params& /*p*/) const {
    return false;
  }
  /// Whether perturbation `p` can change, at its edges, anything
  /// this store steps, so that its breakpoints are event steps at all. False
  /// only where the store derives that the change moves no state and no
  /// injection of the run (the GFL-AVG RMS form's fast-loop fields, which it
  /// holds at quasi-steady state); the edges then take no event step, and
  /// the run is the plain run's, operation for operation.
  /// True for a device the store
  /// does not hold.
  [[nodiscard]] virtual bool breakpoint_acts(const cyber::Params& /*p*/) const {
    return true;
  }
  virtual void prepare_switching(double /*dt_s*/, const DcNetwork& /*dc*/) {}
  virtual void switching_admittances(std::span<std::complex<double>> /*y60_pu*/) const {}
  virtual void dc_elements(DcElements& /*out*/) const {}
  virtual void dc_presence(std::span<std::uint8_t> /*present*/) const {}
  virtual void removed_injections(std::size_t /*step*/,
                                  std::span<std::complex<double>> /*i_pu*/) const {}
  virtual void switching_ports(std::span<std::uint32_t> /*ports_per_slot*/) const {}
  virtual void on_switching(const SwitchingView& /*view*/) {}
  [[nodiscard]] virtual std::uint64_t service_changes() const {
    return 0;
  }
  virtual std::vector<std::size_t> event_steps(double dt_s, std::size_t n_steps) = 0;
  virtual bool probe(std::string_view kind, std::string_view name, const double*& target) = 0;
  /// The devices of the store; `blocks` of jacobian_blocks has this length.
  [[nodiscard]] virtual std::size_t size() const = 0;
  /// The network slot of device `d`.
  [[nodiscard]] virtual int bus_of(std::size_t d) const = 0;
  [[nodiscard]] virtual std::optional<std::size_t> injector_bytes(const cyber::Params& /*p*/,
                                                                  const cyber::Grid& /*g*/) const {
    return std::nullopt;
  }
  virtual cyber::Binding bind_injector(const cyber::Params& p, bool /*install*/) {
    throw Error("perturbation '" + p.name + "': the device store of '" + p.device +
                "' takes no injector");
  }
  virtual void clear_injectors() {}
  /// Run-time trips (the EMT store's hooks of
  /// src/emt/device.hpp in the same form): trip_index is the index of
  /// device `name` in this store when the store can trip it (a GENROU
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
  /// inverter's DC undervoltage trip; the EMT store's hooks in the same
  /// form): device d (as trip_index gives it) decided at the last accepted
  /// solve, with the element's name and value; empty otherwise. The
  /// engine asks has_internal_trip once at prepare() and polls only those
  /// devices after every accepted step. Allocation-free.
  [[nodiscard]] virtual std::optional<InternalTrip> internal_trip(std::size_t /*d*/) const {
    return std::nullopt;
  }
  [[nodiscard]] virtual bool has_internal_trip(std::size_t /*d*/) const {
    return false;
  }
};

/// The forward-difference block of one device's
/// map `i_of_v` (its Norton injection [pu] at a terminal voltage [pu]) at
/// `v_pu` with kFdStepPu, given `i0_pu` = i_of_v(v_pu), the candidate injection
/// the store kept from step_candidates: two evaluations here, three per Newton
/// iteration in all. The one place the difference is formed; every
/// store's jacobian_blocks calls it per device.
template <class Map>
[[nodiscard]] DeviceStore::Block2x2 forward_difference_block(const Map& i_of_v,
                                                             std::complex<double> v_pu,
                                                             std::complex<double> i0_pu) {
  const std::complex<double> di_dr = (i_of_v(v_pu + kFdStepPu) - i0_pu) / kFdStepPu;
  const std::complex<double> di_di =
      (i_of_v(v_pu + std::complex<double>(0.0, kFdStepPu)) - i0_pu) / kFdStepPu;
  return {.drr = di_dr.real(), .dri = di_di.real(), .dir = di_dr.imag(), .dii = di_di.imag()};
}

/// e^{j theta} of a terminal voltage `v_pu` of magnitude `vt_pu` (the
/// inverter's frame) as V / |V|: no trigonometry, and exact where V
/// is a unit. At V = 0 the angle is atan2(0, 0) = 0, so the frame's unit is
/// 1, the same convention theta itself takes there.
[[nodiscard]] inline std::complex<double> terminal_frame_unit(std::complex<double> v_pu,
                                                              double vt_pu) {
  return vt_pu > 0.0 ? v_pu / vt_pu : std::complex<double>{1.0, 0.0};
}

/// terminal_frame_unit of each device's terminal voltage: units[d] for the
/// device at slot slots[d] of `v_pu`, its magnitude by util::magnitude. The
/// DeviceStore::frame_units of every store whose frame is its terminal's
/// (the inverter and the ZIP load; the transport of held blocks).
inline void terminal_frame_units(std::span<const int> slots,
                                 std::span<const std::complex<double>> v_pu,
                                 std::span<std::complex<double>> units) {
  // slots[d] is a slot of v_pu and units has one entry per device, as every
  // store's spans are sized.
  // NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
  for (std::size_t d = 0; d < slots.size(); ++d) {
    const std::complex<double> v = v_pu[static_cast<std::size_t>(slots[d])];
    units[d] = terminal_frame_unit(v, util::magnitude(v));
  }
  // NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
}

/// The index of the device named `name` in a store's `names` (one entry per
/// device, in device order), if any.
[[nodiscard]] inline std::optional<std::size_t> index_of_name(std::span<const std::string> names,
                                                              std::string_view name) {
  const auto it = std::ranges::find(names, name);
  if (it == names.end()) {
    return std::nullopt;
  }
  return static_cast<std::size_t>(it - names.begin());
}

/// Points `target` at values[k] for the k with kinds[k] == kind and returns
/// true; returns false if `kind` is none of `kinds`. The binding of
/// DeviceStore::probe for a store whose kinds and values are parallel
/// arrays (the EMT stores' devices::bind_probe binds into an EMT probe
/// target; the RMS target is the bare pointer, so the RMS stores need no
/// EMT header).
template <std::size_t N>
bool bind_rms_probe(const std::array<std::string_view, N>& kinds,
                    const std::array<const double*, N>& values, std::string_view kind,
                    const double*& target) {
  const auto it = std::ranges::find(kinds, kind);
  if (it == kinds.end()) {
    return false;
  }
  target = values.at(static_cast<std::size_t>(it - kinds.begin()));
  return true;
}

struct NewtonStats;                    // src/rms/newton.hpp
struct SolverCounters;                 // src/rms/newton.hpp
enum class HeldBlocks : std::uint8_t;  // src/rms/newton.hpp

/// Test hook: adds `store`, a device kind without case records,
/// to `sim` before
/// prepare(), as the device model of the in-service built generators
/// `covered_generators` (indices into the case's in-service generators at
/// built buses, in case order; System::add_store's checks apply); its
/// admittances join Y_aug's diagonal. Throws Error after prepare().
/// Implemented in simulator.cpp; not for product code, which builds its
/// stores from the case in System's builder.
struct SimulatorTestAccess {
  static void add_store(Simulator& sim, std::unique_ptr<DeviceStore> store,
                        std::span<const std::size_t> covered_generators);
  /// The run's network, so a test can read the values an event left on
  /// Y_aug (Network::current, Network::base) after each advance().
  [[nodiscard]] static const Network& network(const Simulator& sim);
  /// Factors the run's Jacobian at `pivot_threshold` instead of
  /// kJacobianPivotThreshold, so a test or a measurement can run KLU's
  /// default 0.001 against the engine's 1.0 in one build.
  /// Throws Error after prepare().
  static void set_pivot_threshold(Simulator& sim, double pivot_threshold);
  /// Makes every Jacobian the run factors Y_R alone, without the device
  /// blocks (NewtonWorkspace::device_blocks): the Picard iteration, one
  /// device map per iteration, whose iteration count the benchmarks measure
  /// against Newton's. A
  /// measurement seam, not a product option. Throws Error after prepare().
  static void hold_jacobian_to_network(Simulator& sim);
  /// Makes the run form a Jacobian at every iterate that takes an update
  /// and accept by the increment test alone, the solver as it was before the
  /// chord, bit for bit: the Newton row
  /// the benchmarks measure beside the chord in one run, and the reference of
  /// the chord's tests. A measurement seam, not a product option. Throws
  /// Error after prepare().
  static void refresh_jacobian_every_update(Simulator& sim);
  /// How the run's chord forms the Jacobian at V^0 of an unsettled or
  /// refused solve (src/rms/newton.hpp, HeldBlocks): AnalyticTransported,
  /// the product's, or Differences (the chord), Transported or Analytic,
  /// the rows the benchmarks measure beside it in one run. A measurement seam, not a product
  /// option. Throws Error after prepare().
  static void set_held_blocks(Simulator& sim, HeldBlocks blocks);
  /// Makes the injectors' breakpoints that fall on no network event step
  /// plain grid steps instead of control-only event steps:
  /// no stores' on_event, no input
  /// bump and no CDA half steps there, so each jump of a tap enters the
  /// trapezoid of the step that samples it, Delta / 2 late (O2(b)).
  /// The taps keep their snapped windows. It serves the comparison of O2(a)
  /// against (b); a measurement seam, not
  /// a product option. Throws Error after prepare().
  static void sample_breakpoints_plainly(Simulator& sim);
  /// The null test's comparison run:
  /// the network event steps of `sim` (and its damped breakpoint
  /// steps) take no right-limit refresh before CDA's half steps, as the
  /// engine did before that refresh was added.
  /// A measurement seam, not a product
  /// option. Throws Error after prepare().
  static void skip_network_step_refresh(Simulator& sim);
  /// Sets every GENROU store's stator DC cutoff tolerance
  /// (GenrouRmsStore::set_dc_cutoff_speed_pu; 0 keeps the DC for the
  /// whole run), the reference run of the cutoff's test.
  /// A measurement seam, not a product
  /// option. Throws Error after prepare().
  static void set_stator_dc_cutoff(Simulator& sim, double tol_pu);
  /// Turns every GENROU store's per-machine mode truncation on or off
  /// (GenrouRmsStore::set_dc_truncation; off, the cutoff keeps the whole
  /// tolerance), the comparison of the truncation's cost and test.
  /// A measurement seam, not a product
  /// option. Throws Error after prepare().
  static void set_stator_dc_truncation(Simulator& sim, bool on);
  /// The run's DC network, so a test can
  /// read its elements, its state after each event and its modes; null
  /// before prepare() and with rms::Options::stator_dc_terms off.
  [[nodiscard]] static const DcNetwork* dc_network(const Simulator& sim);
  /// What the run's solves did since prepare() (src/rms/newton.hpp,
  /// SolverCounters).
  [[nodiscard]] static SolverCounters solver_counters(const Simulator& sim);
  /// The run's input epoch: bumped by
  /// every public set-point setter and by every control-only breakpoint step,
  /// by nothing else. For the tests of the bump
  /// rule.
  [[nodiscard]] static std::uint64_t input_epoch(const Simulator& sim);
  /// The test fixtures of the handle_event invariant:
  /// a change of the run's network to the base plus
  /// `active` (Network::apply), and every store's on_event(`step`) (a trip
  /// whose step it is), each made here, between advance() calls, outside
  /// any event step. With rms::Options::stator_dc_terms the next step
  /// refuses the run. Not for product code. Throws Error before prepare().
  static void apply_outside_event(Simulator& sim, std::span<const Change> active);
  static void store_events_outside_event(Simulator& sim, std::size_t step);
  /// What a solve observer sees before each solve of the run: the network,
  /// the stores (their accepted states at t_n), the solve's instant, the
  /// previous solve's accepted voltages (`v_pu`), the solve's first iterate
  /// (`start_pu`: v_pu, or the extrapolation 2 V_k - V_{k-1} where its guard
  /// allows), and the previous solve's stats
  /// (null before the first solve of the run).
  struct SolveView {
    // A view for one observer call, which outlives no network.
    const Network& net;  // NOLINT(cppcoreguidelines-avoid-const-or-ref-data-members)
    std::span<const std::unique_ptr<DeviceStore>> stores;
    double t_s;
    double dt_s;
    control::wecc::Method m;
    std::span<const std::complex<double>> v_pu;
    std::span<const std::complex<double>> start_pu;
    const NewtonStats* previous;
  };
  /// Calls `observer` before every solve of the run (a test's reference
  /// solve from the same state: the stores' candidates are recomputed from
  /// their accepted states by every solve, so an observer that evaluates
  /// them and accepts nothing changes nothing). Throws Error after
  /// prepare().
  static void observe_solves(Simulator& sim, std::function<void(const SolveView&)> observer);
  /// The device stores of the run, in solve order.
  [[nodiscard]] static std::span<const std::unique_ptr<DeviceStore>> stores(const Simulator& sim);
  /// The event-time network of rms::Options::stator_dc_terms (its I_rem and
  /// dV of the last event step), or null without the model.
  [[nodiscard]] static const EventNetwork* event_network(const Simulator& sim);
  /// The index of `name` among the run's relayed devices (System::relayed),
  /// for trip(); Error for a device that is not relayed.
  [[nodiscard]] static std::size_t relayed_device(const Simulator& sim, std::string_view name);
  /// The control-only event steps of the prepared run:
  /// its injector breakpoints that
  /// are no network event step, under CDA.
  [[nodiscard]] static std::size_t control_only_steps(const Simulator& sim);
  /// A relay's decision: relayed device `r`
  /// trips at event step `k`, through the call the relays make
  /// inside the step loop; after prepare(), between advance() calls.
  static emt::detail::RunTimeTrip trip(Simulator& sim, std::size_t r, std::size_t k);
  /// The relays' input seam, as emt::detail::SimulatorTestAccess::
  /// set_relay_input.
  static void set_relay_input(Simulator& sim, std::string_view device, protection::Quantity q,
                              const double* x);
};

}  // namespace dommel::rms::detail
