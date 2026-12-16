#pragma once

// GENROU in RMS: the EMT device's rotor model (src/devices/genrou_rotor.hpp)
// and controls (src/devices/genrou_controls.hpp) behind the phasor stator
// equation E'' - V = (Ra + j X'') I, as one discrete map from the state at
// t_n and the terminal voltage at t_{n+1} to the state and Norton injection
// at t_{n+1}. The map solves its own implicit step by the bounded inner
// iteration with the controls at the step's end. Per unit on the machine base
// inside; injections and powers on the system base at the interface. Internal
// to src/rms.

#include "dommel/grid/case.hpp"
#include "dommel/grid/dynamics.hpp"
#include "dommel/netlist.hpp"
#include "dommel/pf/power_flow.hpp"

#include "build/case_topology.hpp"
#include "control/wecc_blocks.hpp"
#include "cyber/bank.hpp"
#include "cyber/injector.hpp"
#include "cyber/tap.hpp"
#include "cyber/tap_table.hpp"
#include "devices/genrou_controls.hpp"
#include "devices/genrou_rotor.hpp"
#include "devices/trip_steps.hpp"
#include "rms/dc_elements.hpp"
#include "rms/device.hpp"
#include "rms/stator_dc.hpp"

#include <array>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::rms::detail {

/// Passes of the inner iteration before a SolverError. Four to six are
/// expected; the cap is a guard, not a budget.
inline constexpr int kMaxInnerIterations = 20;
/// The inner iteration has converged when every change of w, delta [rad],
/// Efd, Pm and the saturation terms is at most this (absolute). About 4 500
/// ulp of a quantity of order 1: far above the rounding of one pass, far below
/// the smallest effect of a step.
inline constexpr double kInnerTolPu = 1e-12;
/// The inner iteration's contraction per pass, k^2 w_b |E''||V| / (X'' 2H) =
/// 1.4e-3 for the 9-bus data (H = 3 s, X'' = 0.2) at 1/240 s; machines with
/// more inertia contract faster. The noise bound of the acceptance floor takes
/// it; a machine that contracts slower makes the floor low, which only makes
/// the acceptance stricter.
inline constexpr double kInnerContraction = 1.4e-3;

/// The RMS-only GENROU probe kinds, bound after devices::kGenrouProbeKinds:
/// te_sw and pm_sw, the means over
/// the grid step that produced the state of the electrical torque the swing
/// step integrated (Te and the stator DC offset's torque J / dt) and of the
/// mechanical torque Pm / w - D (w - 1) [pu torque, system base], and
/// te_st, the DC offset's torque alone (0 without a DC). With them 2H_sys
/// (w_n+1 - w_n) = h (pm_sw - te_sw) at every step, an event step's two
/// half steps included, where the trapezoid of the te rows misses the
/// unrecorded half step. EMT has no such quantity (its rotor steps each CDA
/// half step trapezoidally) and refuses the kinds.
inline constexpr std::array<std::string_view, 3> kGenrouRmsStepMeanKinds = {"te_sw", "pm_sw",
                                                                            "te_st"};
/// idc, the magnitude of the machine's stator DC offset at the state [pu
/// current, machine base]; RMS only.
inline constexpr std::array<std::string_view, 1> kGenrouRmsDcKinds = {"idc"};

/// The stator DC model's buffers, the event-time network's
/// (EventNetwork::bytes, 16 N^2 + 112 N + B for N buses and B branches),
/// the DC network's (DcNetwork::bytes, 72 n_s^2 + 154 n_s + 41 N + 8 for
/// n_s inductors) and the machines' (GenrouRmsStore::dc_bytes, 80 n_s^2 +
/// 120 n_s + 20 n_m n_s + 40 n_m for n_m machines), are refused above this
/// together (check_stator_dc_bytes). A chosen policy limit, not a derived
/// one: 256 MiB, reached by the dense event-time matrix alone at N = 4096 (a
/// case of more than about 4 090 buses is refused with the model on, where
/// the model-off solver runs; a Kron reduction of the network would lift it)
/// and by the n_s^2 terms alone at about n_s = 1 300 inductors, picked as a
/// round bound far under the memory a job may hold and far above any planned
/// case, so a case's size cannot drive the allocation past the budget; the
/// model's O(N^3) and O(n_loop^3) work per event and its pair sums per solve
/// make far smaller cases the practical limit.
inline constexpr std::size_t kMaxStatorDcBytes = std::size_t{256} << 20U;

/// The constants of one RMS machine: the shared rotor constants, the stator
/// resistance (which the rotor model does not carry) and the base ratio.
struct GenrouRmsConstants {
  devices::genrou::RotorConstants rotor;
  /// Stator resistance [pu, machine base].
  double ra_pu = 0.0;
  /// S_b / S_sys: a machine-base current or power times this is on the
  /// system base.
  double base_ratio = 1.0;
  /// y_m = base_ratio / (Ra + j X'') [pu, system base], formed once
  /// in real arithmetic by genrou_rms_constants.
  std::complex<double> y_m_sys_pu;
};

[[nodiscard]] GenrouRmsConstants genrou_rms_constants(const GenrouParams& p, double sys_base_mva);

/// y_m = (S_b / S_sys) / (Ra + j X'') [pu, system base].
[[nodiscard]] std::complex<double> stator_admittance_sys_pu(const GenrouRmsConstants& k);

/// One machine's state at an accepted instant (or a candidate).
struct GenrouRmsState {
  devices::genrou::RotorState rotor;
  /// A value type: the map steps a copy per inner pass and keeps the one
  /// that converged.
  devices::GenrouControls controls;
  /// The controls' signals before their taps on the step that produced this
  /// state (the inj_x probe and the
  /// samples a delay reads); at rest after initialise().
  devices::GenrouControls::Signals x{};
  double vt_pu = 0.0;  // |V|, the exciter's input
  double vs_pu = 0.0;  // the stabiliser's output
  /// The stator current out of the machine [pu, machine base], network frame.
  std::complex<double> i_pu;
  double pe_pu = 0.0;      // Re{V conj(I)} [pu, system base]
  double qe_pu = 0.0;      // Im{V conj(I)} [pu, system base]
  double pm_sys_pu = 0.0;  // Pm [pu, system base]
  /// The electrical torque Te = psi''d iq - psi''q id the swing step
  /// integrated at this state's end point [pu torque, system base]; Pm at
  /// the initial state (Te = Pm there), 0 from a trip on.
  double te_sys_pu = 0.0;
  /// kGenrouRmsStepMeanKinds' values [pu torque, system base]: on a
  /// trapezoidal step the means of the two end points' torques; on the
  /// first backward-Euler half step of an event step the half step's
  /// end-point torques, on the second the mean of both half steps'. The
  /// initial state holds its own torques (Te = Pm at w = 1); a tripped
  /// machine 0 (it integrates nothing).
  double te_sw_sys_pu = 0.0;
  double pm_sw_sys_pu = 0.0;
  /// The stator DC offset's torque over the grid step, te_st [pu
  /// torque, system base], and |D| at the state [pu, machine base]; 0
  /// without a DC.
  double te_st_sys_pu = 0.0;
  double idc_pu = 0.0;
  /// True after the first of an event step's two backward-Euler half steps,
  /// until the second.
  bool half_step_open = false;
  bool tripped = false;
  /// Diagnostic: the inner passes the step that produced this state took
  /// (0 for the initial state and for a held, tripped state).
  int passes = 0;
};

/// The steady state of the machine delivering `s_pu_sys` (P + jQ on
/// the system base, generator convention) at terminal voltage `v_pu`:
/// I = conj(S / V) and E'' = V + (Ra + j X'') I on the machine base, the
/// rotor by rotor_steady_state and the controls by GenrouControls::
/// initialise, both prefixing their SolverErrors with `name`. SolverError
/// too for a zero terminal voltage (the rotor angle is undefined there).
[[nodiscard]] GenrouRmsState genrou_rms_initial_state(const GenrouRmsConstants& k,
                                                      const devices::GenrouControls& controls,
                                                      std::complex<double> v_pu,
                                                      std::complex<double> s_pu_sys,
                                                      std::string_view name);

/// One machine's step: its length `dt_s`, its rule `m`, the flux response
/// `beta` to a unit stator current (psi''d per unit id, psi''q per
/// unit iq), which depends on the rotor constants, dt_s and m and on
/// nothing an iterate carries, and `dc`, the coefficients of the stator DC
/// offset's torque over this step (inactive, adding nothing, while the
/// machine holds no DC). beta is formed once per machine and (dt_s, m)
/// by genrou_rms_step_rule, so the inner passes do not repeat it;
/// the store forms dc once per machine and step. A default rule has no step
/// (dt_s NaN), so genrou_rms_step refuses it rather than stepping with its
/// zero beta.
struct GenrouRmsStepRule {
  double dt_s = std::numeric_limits<double>::quiet_NaN();
  control::wecc::Method m = control::wecc::Method::Trapezoidal;
  devices::genrou::SubtransientFlux beta;
  DcStep dc;
};

/// The rule of a step of `dt_s` under `m` for the machine of `k`.
[[nodiscard]] GenrouRmsStepRule genrou_rms_step_rule(const GenrouRmsConstants& k, double dt_s,
                                                     control::wecc::Method m);

/// What one map evaluation gives: the state and its Norton injection,
/// formed with the one rotor-frame factor e^{j(delta - pi/2)} of the new
/// angle that the state's network-frame current takes too (one sine and
/// cosine for both).
struct GenrouRmsCandidate {
  GenrouRmsState state;
  /// norton_injection_sys_pu(k, state), bit for bit [pu, system base].
  std::complex<double> i_sys_pu;
  /// That factor, e^{j(delta - pi/2)} of the state's angle: the machine's
  /// frame unit of DeviceStore::frame_units.
  std::complex<double> frame;
};

/// The state at t_n + rule.dt_s from `s` at t_n and the terminal
/// voltage `v_pu` at the step's end under rule.m, with `rule` formed by
/// genrou_rms_step_rule from the same `k`, and its Norton injection. The
/// controls step with the signal taps `taps` (empty, or one per
/// cyber::MachineSignal) in every inner pass.
/// SolverError, prefixed with `name`, when the inner iteration has not
/// converged after kMaxInnerIterations passes; std::logic_error, prefixed
/// with `name`, for a rule whose dt_s is not positive and finite (a default
/// rule, or one formed for no step).
[[nodiscard]] GenrouRmsCandidate genrou_rms_step(const GenrouRmsConstants& k,
                                                 const GenrouRmsState& s, std::complex<double> v_pu,
                                                 const GenrouRmsStepRule& rule,
                                                 std::string_view name,
                                                 std::span<const cyber::Tap> taps = {});

/// The right limit of the accepted
/// state `s` under the signal taps `taps`: the controls' zero-length
/// trapezoidal step on the |V| and speed of the step that produced `s`, and,
/// when Efd or Pm moves, the rotor's start derivatives f with them (f[0]
/// and f[1] through the d axis's affine term, f[4] through Pm / w; no other
/// term reads either). Rotor states, current and powers are unchanged.
[[nodiscard]] GenrouRmsState genrou_rms_right_limit(const GenrouRmsConstants& k,
                                                    const GenrouRmsState& s,
                                                    std::span<const cyber::Tap> taps);

/// The partial analytic block with the stator DC offset's torque of rule.dc:
/// dI/dV [pu/pu, system base] of the machine's map at terminal voltage `v_pu`
/// under `rule`, with Efd, Pm and the saturation terms frozen at the
/// candidate `s` that genrou_rms_step returned there, `frame` its
/// e^{j(delta - pi/2)} (GenrouRmsCandidate::frame). Closed form of the stator
/// algebra, the affine flux with the rule's beta, Te and the swing
/// quadratic, with the angle following the speed. No control is differentiated.
/// Exact for a machine whose controls' outputs and saturation do not move
/// with V (external Efd and Pm, S10 = S12 = 0); otherwise it leaves out their
/// one-step sensitivities, the frozen term.
[[nodiscard]] DeviceStore::Block2x2 genrou_partial_block(const GenrouRmsConstants& k,
                                                         const GenrouRmsState& s,
                                                         std::complex<double> frame,
                                                         const GenrouRmsStepRule& rule,
                                                         std::complex<double> v_pu);

/// The Norton injection y_m E'' of state `s` [pu, system base],
/// E'' = (e''d + j e''q) e^{j(delta - pi/2)} with e''d = -w psi''q and
/// e''q = w psi''d; zero for a tripped machine.
[[nodiscard]] std::complex<double> norton_injection_sys_pu(const GenrouRmsConstants& k,
                                                           const GenrouRmsState& s);

/// What the builder reads out of a case for one machine.
struct GenrouRmsRecord {
  /// build::detail::generator_name, the EMT builder's machine name, so the
  /// probe names of the two fidelities coincide.
  std::string name;
  int slot = -1;
  GenrouParams params;
  build::detail::GeneratorControls controls;
  /// The power-flow P + jQ [pu, system base].
  std::complex<double> s_pf_pu_sys;
  double sys_base_mva = 0.0;
  /// The gen_trip time [s], when the scenario has one.
  std::optional<double> trip_time_s;
};

/// The record of generator `gi` of `c` at network slot `slot` from its
/// machine record and controls in `dyn` (build::detail::machine_record,
/// genrou_params with the case's f_hz and the bus's base kV, controls_of)
/// and its power-flow output in `sol`.
[[nodiscard]] GenrouRmsRecord genrou_rms_record(const grid::Case& c, const pf::Solution& sol,
                                                const grid::Dynamics& dyn, std::size_t gi, int slot,
                                                std::optional<double> trip_time_s);

/// Every GENROU machine of a case, a structure of arrays. Probe targets
/// point into the accepted states, which only initialise() and accept()
/// write; the candidates of step_candidates live in their own array.
class GenrouRmsStore final : public DeviceStore {
 public:
  /// Checks every record's machine parameters as the EMT netlist does
  /// (devices::check_genrou_params, the same NetlistErrors), then builds
  /// its controls (their parameter checks' NetlistErrors propagate).
  /// Allocates everything the store will hold.
  explicit GenrouRmsStore(std::vector<GenrouRmsRecord> records);

  void admittances(std::vector<std::pair<int, std::complex<double>>>& diag) const override;
  void initialise(std::span<const std::complex<double>> v_pu) override;
  void step_candidates(std::span<const std::complex<double>> v_pu, double dt_s,
                       control::wecc::Method m, std::span<std::complex<double>> i_pu) override;
  void jacobian_blocks(std::span<const std::complex<double>> v_pu, double dt_s,
                       control::wecc::Method m, std::span<Block2x2> blocks) const override;
  /// The unit of each machine's own frame for the transport of held blocks:
  /// e^{j(delta - pi/2)} of each candidate's
  /// angle (1 for a tripped machine, whose block is zero). The
  /// map sees V only through v = e^{-j(delta - pi/2)} V and returns I =
  /// y_m e^{j(delta - pi/2)} (e''d + j e''q), so the block in this frame
  /// holds rotor-frame quantities only: turned exactly by the angle. Stale
  /// in that frame between full refreshes: the swing coupling (the load
  /// angle, psi'' and i in its direction and its speed row), the controls'
  /// and saturation's one-step sensitivities (the exciter, IEEEST through
  /// the speed, the governor, a limiter's regime, Se's slope), the speed
  /// in the stator algebra, and the subtransient flux decay after each
  /// switching (T''q0 = 0.05 s on the validation cases, about 12 steps).
  void frame_units(std::span<const std::complex<double>> v_pu,
                   std::span<std::complex<double>> units) const override;
  /// genrou_partial_block of every candidate at its slot's voltage (0 for a
  /// tripped machine); std::logic_error, as jacobian_blocks, over another
  /// step than the step_candidates call before it. Returns true.
  bool partial_blocks(std::span<const std::complex<double>> v_pu, double dt_s,
                      control::wecc::Method m, std::span<Block2x2> blocks) const override;
  /// The map's noise, alpha / (1 - alpha) kInnerTolPu |I| per machine at its
  /// slot, alpha = kInnerContraction, |I| its candidate injection (|dI/d
  /// delta| = |y_m E''| = |I|); 0 for a tripped machine.
  void add_map_noise(std::span<double> noise_pu) const override;
  void accept() override;
  /// At a machine's trip step: from here on it injects nothing, its states
  /// hold, pe and qe read 0. Its y_m leaves Y_aug through the
  /// network's change list at the same step (system.cpp add_trip_changes;
  /// admittance_of gives the value).
  void on_event(std::size_t step) override;
  /// Each untripped machine with a
  /// tap takes genrou_rms_right_limit at its accepted state under the
  /// right-limit taps; the candidate is the refreshed state until the next
  /// step_candidates().
  void refresh_right_limit() override;
  /// A run-time trip: every machine is
  /// trippable; trip_at sets the trip step event_steps sets for a scheduled
  /// one, so on_event(k) freezes the machine in the same arithmetic.
  [[nodiscard]] std::optional<std::size_t> trip_index(std::string_view name) const override {
    return index_of(name);
  }
  void trip_at(std::size_t d, std::size_t k) override;
  [[nodiscard]] const std::size_t* trip_step(std::size_t d) const override {
    return trips_.step(d);
  }
  /// Refuses a machine whose rotor is not passive at w_b (Im H_d or
  /// Im H_q not positive, so c_dd would accelerate), a NetlistError naming
  /// it; keeps the grid step `dt_s` for the weights of h and h / 2; finds
  /// each machine's stator in `dc`; sizes the DC buffers for dc's n_s
  /// inductors (dc_bytes; the Simulator refuses them, with the event-time
  /// and DC networks', above kMaxStatorDcBytes before this call,
  /// check_stator_dc_bytes). Called only with the model on.
  void prepare_switching(double dt_s, const DcNetwork& dc) override;
  /// Each machine's stator, (Ra + j X'') / b from ground (its
  /// internal node) to its slot, tagged with this store and the machine.
  void dc_elements(DcElements& out) const override;
  /// A tripped machine's stator leaves the DC network.
  void dc_presence(std::span<std::uint8_t> present) const override;
  /// y_m E'' at the accepted state of every machine whose trip step
  /// is `step` (on_event froze it there; its rotor state still holds the
  /// accepted values), added at its slot.
  void removed_injections(std::size_t step, std::span<std::complex<double>> i_pu) const override;
  /// 1 at the slot of every machine not tripped, the in-service
  /// ports of the event-time network.
  void switching_ports(std::span<std::uint32_t> ports_per_slot) const override;
  /// I at t_k+ of every in-service machine from the
  /// frozen-source change dV, its amplitudes from the DC network after the
  /// jump (A_ik = W_{s_i k} c_k / b_i, the modes with a rounding-zero
  /// image left out), and the weights of h and h / 2 over the
  /// network's rates. Allocates nothing.
  void on_switching(const SwitchingView& view) override;
  /// The trips so far (on_event): the handle_event invariant's count.
  [[nodiscard]] std::uint64_t service_changes() const override {
    return service_changes_;
  }
  /// The trip steps (emt::detail::snap_step) of the machines with a trip
  /// time, below n_steps.
  std::vector<std::size_t> event_steps(double dt_s, std::size_t n_steps) override;
  /// devices::kGenrouProbeKinds of machine `name`, bound as the EMT store
  /// binds them, then the RMS-only kGenrouRmsStepMeanKinds and
  /// kGenrouRmsDcKinds.
  bool probe(std::string_view kind, std::string_view name, const double*& target) override;
  [[nodiscard]] std::size_t size() const override {
    return names_.size();
  }
  [[nodiscard]] int bus_of(std::size_t d) const override {
    return slots_.at(d);
  }
  /// The controls' taps: cyber::check_on_machine
  /// (an exciter for vt_exc, efd and vref, a governor for gov_pref); the EMT
  /// store's hooks in the same form.
  [[nodiscard]] std::optional<std::size_t> injector_bytes(const cyber::Params& p,
                                                          const cyber::Grid& g) const override;
  cyber::Binding bind_injector(const cyber::Params& p, bool install) override;
  void clear_injectors() override;

  [[nodiscard]] const GenrouRmsConstants& constants(std::size_t d) const {
    return constants_.at(d);
  }
  /// The accepted state of machine `d` (after initialise(), then every
  /// accept()).
  [[nodiscard]] const GenrouRmsState& state(std::size_t d) const {
    return states_.at(d);
  }
  /// The stator admittance of machine `d`, the value a trip removes from
  /// Y_aug.
  [[nodiscard]] std::complex<double> admittance_of(std::size_t d) const {
    return stator_admittance_sys_pu(constants_.at(d));
  }
  /// The device name of machine `d` (build::detail::generator_name).
  [[nodiscard]] const std::string& name(std::size_t d) const {
    return names_.at(d);
  }
  /// The gen_trip time of machine `d`, when the scenario has one.
  [[nodiscard]] std::optional<double> trip_time_s(std::size_t d) const {
    return trip_time_s_.at(d);
  }
  [[nodiscard]] std::optional<std::size_t> index_of(std::string_view name) const;
  /// Machine `d`'s stator DC phasor D at its accepted state (after a
  /// switching event, at t_k+) [pu, machine base, network frame]; 0 without
  /// a DC. For the tests of the model.
  [[nodiscard]] std::complex<double> dc_pu(std::size_t d) const;
  /// The start current I_n of machine `d`'s next DC step: I_post of
  /// the last switching event's frozen-source solve until a solve
  /// after it is accepted, the accepted current from then on [pu, machine
  /// base, network frame]. For the tests of the model.
  [[nodiscard]] std::complex<double> dc_start_current_pu(std::size_t d) const {
    return dc_switched_ ? dc_i_post_.at(d) : states_.at(d).i_pu;
  }
  /// The largest dc_speed_bound_pu over the machines at the
  /// accepted state, over the modes each keeps (0 without a DC). For the
  /// tests of the model.
  [[nodiscard]] double dc_speed_bound_pu() const;
  /// The modes machine `d` keeps now and S_i, the bounds it
  /// dropped since the last event. For the tests of the model.
  [[nodiscard]] std::size_t dc_modes_kept(std::size_t d) const {
    return dc_kept_.at(d);
  }
  [[nodiscard]] double dc_dropped_bound_pu(std::size_t d) const {
    return dc_dropped_pu_.at(d);
  }
  /// The largest B_i over the machines' kept modes at the accepted
  /// solve where the cutoff last fired (0 before it has fired), the other
  /// half of the bound S_i + B_i <= kDcCutoffSpeedPu. For the tests of the
  /// model.
  [[nodiscard]] double dc_bound_at_cutoff_pu() const {
    return dc_bound_at_cutoff_pu_;
  }
  /// The cutoff's speed tolerance, kDcCutoffSpeedPu unless a test
  /// sets it (0 keeps the DC for the whole run: the reference of the
  /// cutoff's test, SimulatorTestAccess::set_stator_dc_cutoff).
  void set_dc_cutoff_speed_pu(double tol_pu) {
    dc_cutoff_speed_pu_ = tol_pu;
  }
  /// Whether each machine truncates its modes (true unless a
  /// measurement turns it off, SimulatorTestAccess::
  /// set_stator_dc_truncation; off, the cutoff keeps the whole tolerance).
  void set_dc_truncation(bool on) {
    dc_truncation_ = on;
  }
  /// The bytes the stator DC model's buffers hold now (0 until
  /// prepare_switching sizes them, so 0 with the model off).
  [[nodiscard]] std::size_t dc_buffer_bytes() const;
  /// What prepare_switching sizes for `machines` machines and a DC network
  /// of `inductors` inductors (n_s, the bound on its mode count): the
  /// network's rates (8 n_s), the weights of h and h / 2 (40 n_s^2 + 48 n_s
  /// each), each machine's amplitudes and their modes (20 n_s), the
  /// truncation's work (16 n_s) and per machine its stator's element, its
  /// kept count, S_i and I at t_k+ (40): 80 n_s^2 + 120 n_s + 20 n_m n_s +
  /// 40 n_m bytes. The event-time and DC networks' buffers are counted
  /// beside them (check_stator_dc_bytes).
  [[nodiscard]] static std::size_t dc_bytes(std::size_t machines, std::size_t inductors);

  /// The SEXS reference Vref and the governor's Pref of machine `m` [pu,
  /// machine base] in its accepted state; the setters replace them from
  /// the next solve (a reference step), mirroring the EMT store's vref(),
  /// set_vref(), pref() and set_pref() with their refusals (no exciter, no
  /// governor: GenrouControls'), and, as the RMS inverter's setters do,
  /// refusing a call before initialise() (which sets both at the initial
  /// steady state) and a value that is not finite (devices::
  /// require_set_point). Tests reach them through rms::detail::SimulatorTestAccess; the
  /// perturbation injectors get the public form.
  [[nodiscard]] double vref(std::size_t m) const;
  void set_vref(std::size_t m, double vref_pu);
  [[nodiscard]] double pref(std::size_t m) const;
  void set_pref(std::size_t m, double pref_pu);

 private:
  std::vector<std::string> names_;
  std::vector<int> slots_;
  std::vector<GenrouRmsConstants> constants_;
  std::vector<devices::GenrouControls> controls0_;  // as built; initialise() starts from these
  std::vector<std::complex<double>> s_pf_pu_sys_;
  std::vector<std::optional<double>> trip_time_s_;
  devices::TripSteps trips_;                      // each machine's trip step, or none
  cyber::TapTable<cyber::kMachineSignals> taps_;  // per machine
  std::vector<GenrouRmsState> states_;
  std::vector<GenrouRmsState> candidates_;
  std::vector<std::complex<double>> candidate_i_sys_pu_;  // the injection of each candidate
  std::vector<std::complex<double>> candidate_frame_;     // the frame unit of each candidate
  /// Each machine's rule of the last step_candidates call, re-formed there
  /// when (dt_s, m) changes (an event step's half steps and the step
  /// after); its dt_s is NaN before the first call, so the first forms it.
  std::vector<GenrouRmsStepRule> rules_;
  bool initialised_ = false;

  /// The stator DC offset: each machine's
  /// constants, its stator's element in the DC network, the network's
  /// rates at the last event and their weights, each machine's
  /// network-frame amplitudes (machine x n_s, machine base) of the modes it
  /// keeps at the accepted state, with their modes and count, the sum S_i of
  /// the bounds of the modes dropped and the truncation's work. Sized by prepare_switching only
  /// with the model on (dc_bytes); empty otherwise.
  static constexpr std::uint64_t kNoEpoch = std::numeric_limits<std::uint64_t>::max();
  /// The weights of a solve of `dt_s` (h or h / 2; std::logic_error else).
  [[nodiscard]] const DcWeights& dc_weights(double dt_s) const;
  /// The DC step of machine `d` from its accepted state over a solve of
  /// `dt_s`.
  [[nodiscard]] DcStep machine_dc_step(std::size_t d, double dt_s) const;
  /// The bracket of the speed bound for machine `d` at its accepted state.
  [[nodiscard]] DcBoundTerms machine_bound_terms(std::size_t d) const;
  /// Machine `d`'s amplitudes from the DC network after the jump.
  void take_dc_modes(std::size_t d, const DcNetwork& dc);
  /// Carries every kept amplitude over the last solve.
  void advance_dc();
  /// Truncates the modes of every machine, then sets idc.
  void truncate_dc();
  /// Switches the DC off once the bound on the speed it can still move is below
  /// the cutoff tolerance.
  void cutoff_dc();
  std::vector<DcConstants> dc_constants_;
  std::vector<std::size_t> dc_element_;          // per machine, its stator's DC element
  std::vector<double> dc_lambda_;                // the network's rates at the last event
  DcWeights dc_full_, dc_half_;                  // over h and h / 2
  std::vector<std::complex<double>> dc_amp_;     // machine x n_s: kept amplitudes
  std::vector<std::uint32_t> dc_mode_;           // machine x n_s: their modes
  std::vector<std::size_t> dc_kept_;             // per machine, the kept count
  std::vector<double> dc_dropped_pu_;            // per machine, the sum S_i of the dropped bounds
  std::vector<DcModeBound> dc_sort_;             // n_s, truncate_modes' work
  std::vector<std::complex<double>> dc_i_post_;  // per machine, I at t_k+ [machine base]
  std::size_t dc_modes_max_ = 0;                 // n_s
  double dc_grid_dt_s_ = 0.0;
  double dc_last_dt_s_ = 0.0;  // the step of the last step_candidates call
  bool dc_present_ = false;    // some machine keeps a mode
  double dc_cutoff_speed_pu_ = kDcCutoffSpeedPu;
  double dc_bound_at_cutoff_pu_ = 0.0;  // dc_bound_at_cutoff_pu
  bool dc_truncation_ = true;           // set_dc_truncation
  bool dc_switched_ = false;            // no solve accepted since the last switching event
  std::uint64_t service_changes_ = 0;   // trips so far, service_changes()
  /// Bumped by every accept() and switching event; rules_[d].dc is formed
  /// at most once per value and step length.
  std::uint64_t dc_epoch_ = 0;
  std::vector<std::uint64_t> dc_formed_epoch_;
};

}  // namespace dommel::rms::detail
