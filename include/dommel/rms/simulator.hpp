#pragma once

#include "dommel/build/three_phase.hpp"
#include "dommel/cyber/params.hpp"
#include "dommel/emt/backend.hpp"
#include "dommel/emt/snapped_event.hpp"
#include "dommel/grid/case.hpp"
#include "dommel/grid/dynamics.hpp"
#include "dommel/live_feed.hpp"
#include "dommel/pf/power_flow.hpp"
#include "dommel/protection/params.hpp"
#include "dommel/result.hpp"
#include "dommel/stl/params.hpp"

#include <cstddef>
#include <memory>
#include <optional>
#include <span>
#include <string_view>
#include <vector>

namespace dommel::rms {

namespace detail {
struct SimulatorTestAccess;  // test hook for device stores (src/rms/device.hpp)
}  // namespace detail

/// Options of an RMS run.
struct Options {
  /// The step [s]. NetlistError if not positive and finite, or above
  /// kMaxRmsStepS.
  double dt_s = 0.0;
  /// The run length [s]; as emt::Options::t_end: finite and at least dt_s,
  /// the step count ceil(t_end / dt - 1e-9) (emt::detail::step_count).
  double t_end_s = 0.0;
  emt::Backend backend = emt::Backend::Auto;
  /// Two backward-Euler half steps after an event step (the EMT engine's
  /// critical damping adjustment, shared by the [simulation] table); false
  /// solves one trapezoidal step there instead.
  bool cda = true;
  /// Rows of the result, as emt::Options::record_every: 1 records every
  /// step, N >= 2 the steps 0, N, 2N, ..., 0 only row 0.
  std::size_t record_every = 1;
  /// The GENROU machines carry the stator DC offset that every switching
  /// event leaves and its torques on the shaft (the form whose shaft torque
  /// is the DC copper loss paid by the energy stored in X''); false is the
  /// solver without them, bit for bit.
  /// The default is true; a case turns the model off with
  /// `[rms] stator_dc_terms = false`.
  bool stator_dc_terms = true;
  /// The EMT step at which a GFL-AVG inverter's fast-loop probe evaluates its
  /// inner loop (fast_ok and the margins), the step of the run's EMT twin.
  /// The case reader sets the [simulation] dt; a case with an [[ibr_gfl]]
  /// record refuses 0 (no default).
  double gfl_probe_dt_s = 0.0;
};

/// The largest step [s] the solver accepts. The trapezoidal unity lag has the
/// pole (1 - a) / (1 + a), a = dt / (2 T), which is positive (no sign
/// alternation) for dt < 2 T. The fastest standard block of the supported
/// models has T = 0.02 s (REGC_A Tg, REEC_B Trv and Tiq, REPC_A Tfltr,
/// IEEEST T2), so dt = 0.02 s, a = 0.5 and a pole of 1/3, is the largest step
/// at which none of them alternates; the intended 4 to 10 ms sits inside.
inline constexpr double kMaxRmsStepS = 0.02;
/// Newton has converged when the update's infinity norm is at most this [pu
/// of voltage]; the KCL residual of the accepted iterate is then bounded by
/// ||J||_inf times it.
inline constexpr double kNewtonTolPu = 1e-10;
/// Iterations of one solve before a SolverError. Four to six are expected for
/// the machines; the cap is a guard, not a budget.
inline constexpr int kMaxNewtonIterations = 20;
/// The forward-difference step [pu] of the device Jacobian blocks. Truncation
/// (eps / 2) |d2I/dV2| is about 1e-7 for second derivatives of order 1,
/// rounding 2^-52 |I| / eps about 1e-9; the GENROU map's inner tolerance
/// 1e-12 / eps = 1e-5 dominates the block's accuracy.
inline constexpr double kFdStepPu = 1e-7;

/// The checks the Simulator constructor makes of `opt` before it builds
/// anything, for a caller that reads options ahead of a run (the grid case
/// reader's [rms] table): dt_s and t_end_s by the rule both engines share
/// (emt::detail::validate_step_options' texts), dt_s at most kMaxRmsStepS.
/// NetlistError otherwise.
void validate(const Options& opt);

/// Positive-sequence phasor (RMS) simulation of a solved grid case. The
/// network is the power flow's Y-bus with the constant-impedance loads and
/// the machines' stator admittances; every device is a discrete
/// map from its state at t_n and its terminal voltage at t_{n+1} to its state
/// and Norton injection; Newton solves the 2N real bus voltages with
/// the device Jacobian blocks by forward differences; the
/// integration is implicit trapezoidal on the smooth parts, with two
/// backward-Euler half steps after an event.
///
/// Lifecycle as the EMT engine's: construct (the case is built; every
/// refusal of build::three_phase for the same inputs is a NetlistError here
/// too; where both builders share the check, devices::check_genrou_params,
/// the WECC chain's checks, event resolution, the message is the EMT
/// engine's, and the RMS builder's own refusals name what they refuse, some
/// with an "rms:" prefix, so the message does not tell the fidelity), add
/// probes, then run(), or prepare() followed by advance() calls. prepare()
/// allocates everything and sets the initial state from the power flow
/// (row 0 is the power-flow voltages, no solve); advance() allocates
/// nothing with the KLU backend.
class Simulator {
 public:
  /// Builds the RMS system of `solved` with `sol` (pf::solve's result for
  /// it), the dynamics records `dyn` (null: none) and the builder options
  /// `build` (loads, events; with `build.loads_as_zip` every in-service
  /// load is a ZIP device with the EMT device's law and probes,
  /// instead of the constant-impedance admittance). The events are the
  /// EMT builder's, resolved by the shared rules and applied with the EMT
  /// engine's semantics: a `BusFault` adds 1 / r_pu to its
  /// bus's diagonal between its snapped on and off steps, a breaker event opens or recloses the
  /// breaker the EMT builder puts at the branch's from end (the to end keeps the open-ended branch),
  /// a `GenTrip` removes the machine's stator admittance and freezes it. Throws NetlistError
  /// for invalid `opt` (emt::detail::validate_step_options' texts, then kMaxRmsStepS), for every
  /// input build::three_phase refuses (a gen_trip of an inverter among them) and for a builder
  /// option this engine does not carry (externals). A fault whose on and off times snap to one step
  /// is a no-op, as in the EMT engine (toggle parity).
  Simulator(const grid::Case& solved, const pf::Solution& sol, const grid::Dynamics* dyn,
            const build::Options& build, Options opt);
  Simulator(const Simulator&) = delete;
  Simulator& operator=(const Simulator&) = delete;
  Simulator(Simulator&&) noexcept;
  Simulator& operator=(Simulator&&) noexcept;
  ~Simulator();

  /// Records a probe from a spec "<kind>(<name>)" (the EMT grammar,
  /// emt::Simulator::probe) as the column named by the string, with the EMT probe names so one
  /// signal map compares the two: `vt(<bus>)` is |V| of the built
  /// bus numbered `<bus>` [pu]; `inj(<name>)` and `inj_x(<name>)` are the perturbation `<name>`'s
  /// applied value and the signal before its tap (add_perturbation first);
  /// `vt_fund(<bus>)`, `vt_fund_min(<bus>)` and `vt_fund_max(<bus>)`
  /// are all the trailing one-cycle trapezoid mean of |V| on the common grid
  /// (the run's step, or set_paired_run's), and `f_meas(<name>)` the
  /// trailing six-cycle trapezoid mean of f0 speed of a machine or f0 freq of
  /// an inverter [Hz] (defined
  /// from row 0, the history before t = 0 being the steady state the run
  /// starts from; prepare() refuses a common step with a non-integer number
  /// of samples per cycle, naming the step, f0 and N); every other kind is
  /// a device probe (`speed(<machine>)`, `pe(<inverter>)`, ...). `v(<node>)`
  /// and `i(<element>)` are EMT probes and are refused by name. Throws
  /// NetlistError for a malformed spec, an unknown or unbuilt bus, an EMT
  /// kind, an inj probe of no perturbation, an f_meas of no machine or
  /// inverter, or a kind no device provides for `<name>`; Error after
  /// prepare().
  void probe(std::string_view spec);
  /// Adds a perturbation injector, the RMS half of
  /// emt::Simulator::add_perturbation: one of the six classes of
  /// cyber::Params on one signal of one GENROU machine or WECC inverter, or
  /// one field of an inverter's controls, over a window; every perturbation
  /// exists inside the simulation at control-signal level.
  /// prepare() snaps its window on the run's grid
  /// (the common step of set_paired_run(), else dt_s), makes each jump
  /// of its map an event step with the left-limit and CDA rules that
  /// is control-only when no network change falls on it (the stores'
  /// on_event, an input-epoch bump and the half steps, with no
  /// Network::apply and no switching, so the stator DC model's topology
  /// invariant holds and its modes are not re-formed), checks it against its
  /// device and sizes its history (the 128 MiB bound the
  /// EMT bank shares); an injector whose map is the identity installs
  /// nothing, so its run is the run without it bit for bit, every solver
  /// counter included. The bank writes each tap before every solve
  /// from the solve's target index, so every chord iterate and forward
  /// difference of a solve steps the same tapped map, and the
  /// histories take accepted full-step samples only. Throws
  /// `NetlistError` for a record cyber::validate refuses or a name already
  /// used; `Error` after prepare(), which sizes every ring and alternate
  /// model before the time loop. prepare() throws `NetlistError` for the
  /// refusals for a parameter that is not live, a tap that cannot be
  /// installed, a history over its bound and an unknown
  /// device. The RMS engine carries no external I/O (its constructor refuses
  /// externals), so a perturbation never meets a bridge to external I/O.
  void add_perturbation(cyber::Params p);
  /// Makes this run one half of a paired run on the common step
  /// `common_dt_s` (a case's [rms] dt, this run's own step in the usual
  /// pairing): perturbations snap on that grid, so both fidelities act on
  /// the same instants; prepare() refuses perturbations unless
  /// `common_dt_s` is an integer multiple of dt_s. A single-fidelity run
  /// (the default) snaps on its own dt_s. `NetlistError` for a step that is
  /// not positive and finite; `Error` after prepare().
  void set_paired_run(double common_dt_s);
  /// The perturbations' windows as prepare() snapped them, in the order
  /// added: the no-ops and off-grid times are reported here, not refused.
  /// Empty before prepare().
  [[nodiscard]] const std::vector<cyber::SnappedWindow>& snapped_perturbations() const;
  /// Adds a specification, scored online
  /// by a monitor after each accepted full step on the common grid (the
  /// step of set_paired_run(), else dt_s), reading the transducers
  /// (vt_fund*, f_meas: one evaluation path with their probes) and the
  /// machines' speed and the inverters' freq: emt::Simulator::
  /// add_specification's rules and refusals, but for set_paired_run() and
  /// the steady state, which an RMS run always has.
  void add_specification(stl::Params p);
  /// Each specification's robustness so far, in the order added.
  [[nodiscard]] std::vector<SpecificationScore> scores() const;
  /// The formulas scores() lists over all its specifications (0 before
  /// prepare()).
  [[nodiscard]] std::size_t formula_count() const;
  /// Each formula's score so far with whether its sign is final, as
  /// emt::Simulator::scores_into.
  /// Allocates nothing. Throws `Error` when `out` does not hold exactly
  /// formula_count() entries.
  void scores_into(std::span<LiveFormulaScore> out) const;
  /// Adds a relay, the RMS half of
  /// emt::Simulator::add_relay: decided at the common instants (the step of
  /// set_paired_run(), else dt_s) on the one-cycle |V| mean of its bus
  /// (vt_fund_min and vt_fund_max) and its device's f_meas, its
  /// trip entering handle_event at k = (j + n(T_b)) M as a scheduled
  /// gen_trip at t_j would, its rules and refusals those of the EMT engine
  /// but for the steady state and the external I/O, which an RMS run always
  /// has and never carries.
  void add_relay(protection::RelayParams p);
  /// Each relay as prepare() built it, in the order added.
  [[nodiscard]] std::vector<RelayReport> relays() const;
  /// The run's outcome (emt::Simulator::outcome).
  [[nodiscard]] OutcomeRecord outcome() const;
  /// Allocates the result rows (record_every's rule) and the Newton
  /// workspaces, runs the factorisation's symbolic analysis, initialises
  /// every device from the power-flow voltages, factors the
  /// Jacobian at those voltages once (the KLU backend allocates its numeric
  /// object on the first factor(), so the first advance() refactors into
  /// one that exists) and records row 0. Throws NetlistError for a case
  /// with no built generator (its network would have no source), for an
  /// in-service generator at a built bus that no device store represents,
  /// SolverError for a Jacobian singular at the power-flow voltages. May be
  /// called again to restart.
  void prepare();
  /// Advances by `steps` steps (clamped to the steps remaining): one Newton
  /// solve per step, and at an event step k, after row k (the left-limit
  /// rule: row k holds the pre-event solve), the changes due at k and
  /// then, with `cda`, two backward-Euler solves of dt / 2. Row 0
  /// is the initial state, so an event at t = 0 applies after it and
  /// before the first solve. Returns whether steps remain. Throws Error
  /// before prepare(), SolverError when a solve does not converge
  /// or a device map fails (naming the time), and, with KLU, when a value
  /// becomes exactly 0 at a pivot of the sequence chosen at prepare() (the
  /// Jacobian may be nonsingular; naming the time, the bus and that cause).
  bool advance(std::size_t steps);
  /// prepare(); advance() to the end; a copy of result().
  [[nodiscard]] Result run();
  /// The recorded rows: before prepare(), the probe columns with no row;
  /// the planned rows from it on.
  [[nodiscard]] const Result& result() const;
  /// The run's steps, ceil(t_end / dt - 1e-9) (emt::detail::step_count).
  [[nodiscard]] std::size_t total_steps() const;
  /// Options::record_every.
  [[nodiscard]] std::size_t record_every() const;
  /// The probe columns added so far (besides time): with total_steps() and
  /// record_every() what a memory plan counts before prepare() allocates
  /// the rows (rt::result_bytes; io::run_offline refuses a plan above the
  /// memory limit).
  [[nodiscard]] std::size_t probe_count() const;
  /// The bytes prepare() sizes for the stator DC model's buffers
  /// (the event-time network's, the DC
  /// network's and the machines', of order 16 N^2 + 152 n_s^2 for N buses
  /// and n_s DC inductors), 0 with Options::stator_dc_terms off: what a
  /// memory plan counts beside the rows (io::run_offline).
  [[nodiscard]] std::size_t stator_dc_bytes() const;
  /// Event times (a fault's on and off, a breaker toggle, a trip) inside
  /// the run that were off the step grid, with the grid time each snapped
  /// to (the EMT engine's rule). `element` is "bus_fault <bus>",
  /// "branch <from>-<to>#<id>" or "gen_trip <machine>". Fixed by the
  /// options, so it is available from construction (the EMT engine fills
  /// its at prepare()).
  [[nodiscard]] const std::vector<emt::SnappedEvent>& snapped_events() const;
  [[nodiscard]] std::string_view backend_name() const;
  /// Diagnostics, since prepare(): Newton iterations in total
  /// and the most in one solve; the largest |r|_inf of an accepted solve
  /// [pu] and the largest infinity norm (maximum absolute row sum) of a
  /// factored Jacobian [pu/pu], so a test can check that |r|_inf stays within
  /// eps_J ||J||_inf kNewtonTolPu plus the residual's own rounding.
  [[nodiscard]] std::size_t newton_iterations() const;
  [[nodiscard]] int max_newton_iterations_in_one_solve() const;
  [[nodiscard]] double max_kcl_residual_pu() const;
  [[nodiscard]] double max_jacobian_norm() const;
  /// The built buses, N: the unknowns are their 2N real voltage parts.
  [[nodiscard]] std::size_t bus_count() const;
  /// The built generators represented as GENROU machines (a machine
  /// record) and as WECC inverters (an [[ibr]] record); both 0 without
  /// dynamics records. Fixed at construction.
  [[nodiscard]] std::size_t machine_count() const;
  [[nodiscard]] std::size_t inverter_count() const;

  /// The set points of the run's devices by name (`<bus>_<id>`, the names
  /// the probes take): a machine's exciter reference Vref and governor
  /// reference Pref, an inverter's REPC_A references Plant_pref and Qref,
  /// and set_pref_hold, REEC_B's held Pref of an inverter without REPC_A.
  /// `Error` before prepare() (which sets every reference at its initial
  /// steady state), for a value that is not finite, and for a control the
  /// device lacks (no exciter, no governor, no REPC_A, or one where
  /// set_pref_hold needs none). A setter is a persistent reference change
  /// that takes effect from the next solve; it bumps the run's input epoch,
  /// so the chord refreshes its Jacobian at that solve.
  /// A windowed set-point perturbation is a
  /// reference tap instead (add_perturbation).
  /// `Error` "<hook>: no machine \"<name>\" in the run" (or "no inverter")
  /// when no store of that kind has the device. These public set points
  /// exist at the RMS only: emt::Simulator has none.
  [[nodiscard]] double vref(std::string_view machine) const;
  void set_vref(std::string_view machine, double vref_pu);
  [[nodiscard]] double pref(std::string_view machine) const;
  void set_pref(std::string_view machine, double pref_pu);
  void set_plant_pref(std::string_view inverter, double p_pu);
  void set_qref(std::string_view inverter, double q_pu);
  void set_pref_hold(std::string_view inverter, double p_pu);

 private:
  friend struct detail::SimulatorTestAccess;
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

}  // namespace dommel::rms
