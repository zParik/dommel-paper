#pragma once

// GENROU: the PSS/E round-rotor synchronous machine (Xq'' = Xd''), as a
// Norton-injection device (src/emt/device.hpp).
//
// Rotor model (the code: src/devices/genrou_rotor.hpp, shared with the RMS
// machine), per unit on the machine base: PSS/E GENROU, term by term as
// in OpenIPSL's GENROU (the two-axis model with subtransient dynamics of
// Sauer & Pai, "Power System Dynamics and Stability", with PSS/E's sign of
// psi_kq). States E'q, E'd, psi_kd, psi_kq, speed w (pu) and rotor angle
// delta (rad, against the synchronous frame of f_hz); inputs Efd and Pm
// (constant unless a controller sets them). With a = X'd - Xl,
// b = X'q - Xl, X'' = Xd'' = Xq'':
//   psi''d = E'q (X'' - Xl)/a + psi_kd (X'd - X'')/a
//   psi''q = -E'd (X'' - Xl)/b - psi_kq (X'q - X'')/b
//   T'd0  dE'q/dt   = Efd - XadIfd
//   T''d0 dpsi_kd/dt = E'q - psi_kd - a id
//   T'q0  dE'd/dt   = -XaqIlq
//   T''q0 dpsi_kq/dt = E'd - psi_kq + b iq
//   XadIfd = E'q + (Xd - X'd) (id + (X'd - X'')/a^2 (E'q - psi_kd - a id))
//            + psi''d Se(|psi''|)
//   XaqIlq = E'd - (Xq - X'q) (iq - (X'q - X'')/b^2 (E'd - psi_kq + b iq))
//            - psi''q Se(|psi''|) (Xq - Xl)/(Xd - Xl)
//   2H dw/dt = Pm / w - Te - D (w - 1),  Te = psi''d iq - psi''q id
//   (PSS/E's and ParaEMT's form: mechanical torque Tm = Pm / w)
//   d delta/dt = w_b (w - 1),        w_b = 2 pi f_hz
// with id, iq the stator current (out of the machine) in the rotor frame
// (generator convention: positive id demagnetises) and Se(psi) =
// B (psi - A)^2 / psi for psi > A, else 0, fitted to S(1.0) and S(1.2).
//
// Network interface (voltage behind subtransient reactance): the stator is
// the EMF e'' behind Ra and a constant 3x3 coupled inductance -- self
// (2L'' + L0)/3, mutual (L0 - L'')/3, L'' = X'' Zb / w_b, L0 = Xl Zb / w_b --
// from the grounded neutral to the phase nodes; because Xd'' = Xq'' that
// inductance does not depend on the rotor position, so its trapezoidal
// companion conductance G = (Ra + 2L/h)^-1 is stamped once. The EMF is
//   e''d = -w psi''q + (1/w_b) d psi''d/dt,
//   e''q =  w psi''d + (1/w_b) d psi''q/dt,
// PSS/E's speed voltage (psi'' times speed; the network reactance stays X'')
// plus the transformer voltage of the subtransient flux. PSS/E drops the
// latter together with the stator transients, but here the network keeps
// the stator's L'' di/dt, and with those transients the model is only
// consistent (the Park machine with stator flux psi = psi'' - X'' i) with the
// d psi''/dt term: without it, the stator DC-offset mode of a shorted machine
// with the ParaEMT 9/39-bus data grows at +10.9/s instead of decaying at
// -9.4/s = -1/Ta. In steady state
// and in slow dynamics d psi''/dt ~ 0 and the EMF is PSS/E's. The EMF is
// turned into phase quantities by the inverse Park transform at
// theta = w_b t + delta - pi/2 (ParaEMT's convention: the phasor
// x_a = (xd + j xq) e^{j(delta - pi/2)}, x_k = xd cos(theta_k) -
// xq sin(theta_k), theta_k = theta - k 2pi/3).
// Each solve injects the Norton current G e''(t) + I_hist, e'' from psi''d,
// psi''q, their derivatives, w and delta predicted by linear extrapolation
// of the last two solves; after the solve the stator current is
// Park-transformed (at the same theta) and the rotor advances by one
// implicit trapezoidal step (linear flux dynamics exact; saturation from the
// predicted psi''; the swing equation solved for the new w, a quadratic
// through Pm / w), over the
// solve's own step (h, or h/2 for the CDA half steps -- the stator companion
// follows the rule like any coupled inductance: trapezoidal, backward Euler
// h/2, Rule::Initial).
//
// Initial state (initialise()), from the terminal phasors V_abc of the
// initial steady state and the machine's own current:
//  - set_steady_state(): phasor_stamp() adds the machine as its Norton
//    admittance (Ra + s L)^-1, s = j (2/h) tan(w h / 2), and the injection
//    of the EMF phasor E'' = V_pf + (Ra + s L'') conj(S_pf / (3/2 V_pf))
//    fixed from the record's power-flow terminal voltage and power
//    (GenrouMachine::v_init_pu, s_init_pu_sys); the solved network then
//    gives the terminal voltage, and the machine's current is what that
//    admittance carries. The state is the exact steady state of the
//    discretised system (it starts flat to rounding); its P, Q differ from
//    the power flow's by the trapezoidal frequency warping, O((w h)^2).
//  - set_initial_phasors(): the terminal phasor V is given and the current
//    is conj(S_pf / (3/2 V)).
//  - zero-state start: a de-energised machine at synchronous speed (all
//    fluxes 0, w = 1, delta = 0, Efd = Pm = 0).
// From the positive-sequence E'' and I (pu): with Se from |psi''| = |E''|,
// Xq_sat = X'' + (Xq - X'')/(1 + Se (Xq - Xl)/(Xd - Xl)), delta =
// arg(E'' + j (Xq_sat - X'') I) (the E_Q-axis construction; Xq_sat = Xq
// without saturation), then id, iq, psi'' and E'd, psi_kq, E'q, psi_kd,
// Efd = E'q + (Xd - X'd) id + psi''d Se and Pm = Te (w = 1) in closed form.
// `SolverError` if Efd < 0.
//
// Probes (Simulator::probe): speed(<m>) w [pu], angle(<m>) delta [rad],
// pe(<m>) and qe(<m>) the instantaneous terminal power sum_k v_k i_k and
// reactive power ((vb - vc) ia + (vc - va) ib + (va - vb) ic)/sqrt(3)
// [pu on sys_base_mva], efd(<m>) the field voltage input Efd [pu], pm(<m>)
// the mechanical power input Pm (not the torque Pm / w) [pu on
// sys_base_mva], vterm(<m>) the exciter's input Vt [pu] (below; at t = 0 the
// Vt the controls initialise from), vs(<m>) the stabiliser's output Vs
// [pu] (0 without a stabiliser, and at t = 0) and te(<m>) the electrical
// torque Te = psi''d iq - psi''q id of the swing equation at the end of the
// solve's rotor step (the torque that step integrates there; at t = 0 the
// initial state's, Pm for a steady state and 0 for a zero state; 0 from a
// trip on) [pu torque on sys_base_mva, base S_sys / w_sm: at w = 1 the
// air-gap power]. vterm is computed as the exciter computes it, so an
// external exciter fed with it reproduces the in-process one bit for bit;
// vt(<bus>) of the same node scales by the bus
// base in another order and differs by rounding, except at an event row
// under the four-stage event step, whose last solve the exciter does not
// see.
//
// Controls (Netlist::add_sexs, add_gast, add_tgov1, add_hygov,
// add_ieeest): each machine may have a SEXS exciter, a GAST, TGOV1 or HYGOV
// governor and an IEEEST stabiliser (src/control/; one GenrouControls per machine,
// src/devices/genrou_controls.hpp). They run inside update(), after the
// machine's own rotor step, on this solve's values: the stabiliser reads the
// speed deviation w - 1 (and the terminal voltage for VCU/VCL), the exciter
// the terminal voltage Vt (the abc space-vector magnitude
// sqrt(2/3 (va^2 + vb^2 + vc^2)) over the peak phase base, the Simulator's
// vt(<bus>) formula) and the stabiliser's output Vs (SEXS error Vref - Vt +
// Vs), the governor the speed deviation. Their outputs Efd and Pm, held at
// t_n, are the inputs of the rotor step over [t_n, t_n+1]:
// its start derivative is
// moved to them (the derivatives are affine in Efd and Pm), and its end
// point takes them extrapolated linearly over the last step's change, so
// the coupling is second order in h; a right-limit refresh's jump moves the
// extrapolation's base with it. A CDA half step (Rule::BackwardEulerHalf)
// steps the controls with control::Rule::BackwardEulerHalf (backward Euler
// over h/2: the control blocks take the full step h and halve it
// themselves, src/control/blocks.hpp). initialise() initialises every
// control from the machine's initial Efd, Pm (speed deviation 0) and Vt, so
// its outputs hold them exactly; a control that cannot (SEXS: Efd0 outside
// [EMIN, EMAX]; GAST: Pm0 outside [VMIN, VMAX] or above AT; TGOV1: Pm0
// outside [VMIN, VMAX]; HYGOV: its rest gate outside [GMIN, GMAX])
// throws SolverError naming the machine. With an
// exciter (governor) attached, set_efd() (set_pm()) is overwritten by the
// control's output at the next solve, unless the input is external
// (set_input_external(), the external I/O device of src/devices/
// external_io.hpp): its control is then initialised, and checks its
// initial state, but is no longer stepped.
//
// Perturbation injectors (the bank of
// src/cyber/bank.hpp): each machine has a tap span of
// cyber::kMachineSignals taps (vt_exc, efd, vref, gov_pref), passed to its
// controls once an injector is installed on it.
//
// Trip (Netlist::trip_genrou, GenrouMachine::trip_time): the trip snaps to
// grid step k = round(t / h) like a switch toggle and is one of the store's
// event steps. At on_event(k) the machine is tripped: from the solve after
// row k on it injects nothing (no Norton current, no history), its stator
// current and pe, qe read exactly 0, and every rotor and control state
// (speed, angle, fluxes, Efd, Pm) is frozen at its row-k value. Its constant
// stator conductance stays stamped (devices never refactor), so a tripped
// machine is a dead winding impedance at its terminal nodes: disconnecting
// it from the network is the job of a breaker between those nodes and the
// bus that opens at the same time (build::three_phase inserts one for a
// gen_trip event), which leaves only that breaker's R_off leakage.

#include "dommel/cyber/params.hpp"
#include "dommel/netlist.hpp"

#include "cyber/bank.hpp"
#include "cyber/injector.hpp"
#include "cyber/tap.hpp"
#include "cyber/tap_table.hpp"
#include "devices/genrou_controls.hpp"
#include "devices/genrou_rotor.hpp"
#include "devices/trip_steps.hpp"
#include "emt/circuit.hpp"
#include "emt/device.hpp"

#include <array>
#include <complex>
#include <cstddef>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::devices {

/// The control records of a store's machines (Netlist's, by machine name).
struct GenrouControlRecords {
  std::vector<SexsExciter> sexs;
  std::vector<GastGovernor> gast;
  std::vector<Tgov1Governor> tgov1;
  std::vector<HygovGovernor> hygov;
  std::vector<IeeestStabiliser> ieeest;
};

/// Every GENROU machine of a netlist (one DeviceStore kind).
class GenrouStore final : public emt::detail::DeviceStore, public emt::detail::LoopModel {
 public:
  /// Throws `NetlistError` if a control names a machine not in `machines`
  /// or a machine has two controls of one role (Netlist::add_* already
  /// rules both out).
  GenrouStore(std::vector<GenrouMachine> machines, double h,
              const GenrouControlRecords& controls = {});

  void collect_pattern(emt::detail::PatternBuilder& pb) override;
  void stamp(emt::detail::Circuit& c) override;
  /// The stator constants and the
  /// controls' step at h_s; the rotor integrates over t - t_last whatever
  /// the step.
  void set_step(double h_s) override;
  /// The stator companion's constants at
  /// h_c_s (only the stator's 2 L'' / h and 2 L_0 / h read the step).
  void set_companion_step(double h_c_s) override;
  void connect_dc_paths(emt::detail::NodeUnionFind& uf) const override;
  void phasor_stamp(emt::detail::PhasorSystem& sys) override;
  [[nodiscard]] emt::detail::LoopModel* loop_model() override {
    return this;
  }
  [[nodiscard]] std::string_view loop_noun() const override {
    return device_noun();
  }
  /// Each machine's Norton form as
  /// phasor_stamp() adds it, and whether its SEXS reads |v|.
  [[nodiscard]] std::vector<emt::detail::MachineTerminal> machine_terminals(
      double tan_half) const override;
  void loop_stamp(emt::detail::LoopStamp& s) const override;
  /// Three per machine stator.
  [[nodiscard]] std::size_t loop_states() const override {
    return 3 * machines_.size();
  }
  /// Per machine the stator's y_1 pole
  /// (residue rank 2, the circulant block's two positive- and negative-
  /// sequence directions) and its y_0 pole (rank 1).
  void loop_poles(double h_s, std::vector<emt::detail::RealPole>& out) const override;
  void initialise(const emt::detail::Circuit& c, const emt::detail::NodePhasors& p) override;
  void inject(std::span<double> rhs, double t, emt::detail::Rule rule) override;
  void update(std::span<const double> x, double t, emt::detail::Rule rule) override;
  bool probe(std::string_view kind, std::string_view name,
             emt::detail::ProbeTarget& target) override;
  [[nodiscard]] bool has_probe_kind(std::string_view kind) const override;
  [[nodiscard]] std::string_view device_noun() const override {
    return "machine";
  }
  /// Refuses a run whose end takes
  /// a device's frame angle past util::sincos's range.
  void require_frame_range(double t_end_s) const override;
  /// The trip steps of machines with a trip time (see the header comment).
  std::vector<std::size_t> event_steps(double h, std::size_t n_steps) override;
  /// At every event step (a discontinuity: a fault, a breaker): the next two
  /// predictions hold d psi''/dt at its last value instead of extrapolating
  /// it linearly across the discontinuity, whose slope jumps there. At a
  /// machine's trip step, trips it.
  void on_event(std::size_t step) override;
  /// The four-stage event step moves the
  /// stator companion only. Its state is the current i (the backward-Euler
  /// h/2 history is kb i); a re-solve at t = t_last takes the EMF of the
  /// rotor's own state there (the predictor's extrapolation is zero) and
  /// updates i, the winding voltage and pe, qe; rotor, controls and the
  /// te probe keep the pair's second solve.
  [[nodiscard]] bool takes_restage() const override {
    return true;
  }
  void save_stage(std::size_t slot) override;
  void restage(const emt::detail::StageWeights& w) override;
  void inject_restage(std::span<double> rhs, double t) override;
  void update_restage(std::span<const double> x, double t) override;
  /// Each untripped machine with a
  /// tap takes its controls' zero-length trapezoidal step on the terminal
  /// voltage and speed of its last update, under the right-limit taps; the
  /// outputs Efd and Pm it gives start the next rotor step, and their jump
  /// moves the end input's slope base.
  void refresh_right_limit() override;
  [[nodiscard]] StepHooks step_hooks() const override {
    return emt::detail::step_hooks_of<GenrouStore>();
  }
  /// A run-time trip: every machine is
  /// trippable; trip_at sets the trip step event_steps sets for a scheduled
  /// one, so on_event(k) freezes the machine in the same arithmetic.
  [[nodiscard]] std::optional<std::size_t> trip_index(std::string_view name) const override {
    return index_of(name);
  }
  void trip_at(std::size_t m, std::size_t k) override;
  [[nodiscard]] const std::size_t* trip_step(std::size_t d) const override {
    return trips_.step(d);
  }
  /// The controls' taps: cyber::check_on_machine
  /// (an exciter for vt_exc, efd and vref, a governor for gov_pref).
  [[nodiscard]] std::optional<std::size_t> injector_bytes(const cyber::Params& p,
                                                          const cyber::Grid& g) const override;
  cyber::Binding bind_injector(const cyber::Params& p, bool install) override;
  void clear_injectors() override;

  [[nodiscard]] std::size_t size() const {
    return machines_.size();
  }
  /// A machine input an external controller can drive.
  using Input = GenrouControls::Input;
  /// Index of machine `name`, or nullopt.
  [[nodiscard]] std::optional<std::size_t> index_of(std::string_view name) const;
  /// Input `in` of machine `m` comes from outside the store from now on:
  /// its in-process control (SEXS for Efd; GAST or TGOV1 for Pm) is still
  /// initialised (and still checks its initial state) but no longer
  /// stepped, so set_efd()/set_pm() alone set the input. Before prepare().
  /// Throws `Error` if `m` is out of range.
  void set_input_external(std::size_t m, Input in);
  /// Current inputs [pu, machine base].
  [[nodiscard]] double efd(std::size_t m) const {
    return s_.at(m).rotor.efd;
  }
  [[nodiscard]] double pm(std::size_t m) const {
    return s_.at(m).rotor.pm;
  }
  /// Mechanical power input of machine `m` [pu on its mbase]; applies from
  /// the next solve. For controllers and tests; allocation-free.
  void set_pm(std::size_t m, double pm_pu);
  /// Field voltage input of machine `m` [pu]; applies from the next solve.
  void set_efd(std::size_t m, double efd_pu);
  /// Voltage reference of machine `m`'s SEXS exciter [pu] (solved by
  /// initialise()); set_vref() replaces it from the next solve (a Vref
  /// step). Both throw `Error` if the machine has no exciter; set_vref()
  /// also if its field voltage is external (set_input_external), whose
  /// exciter is no longer stepped.
  [[nodiscard]] double vref(std::size_t m) const;
  void set_vref(std::size_t m, double vref_pu);
  /// Reference Pref of machine `m`'s governor (GAST or TGOV1) [pu on its
  /// mbase] (solved by initialise()); set_pref() replaces it from the next
  /// solve (a Pref step). Both throw `Error` if the machine has no
  /// governor; set_pref() also if its mechanical power is external
  /// (set_input_external), whose governor is no longer stepped.
  /// set_vref() and set_pref() also throw `Error`, as the RMS machine
  /// store's do (devices::require_set_point), before initialise() (which
  /// solves both at the initial steady state, so a value set earlier would
  /// be lost) and for a value that is not finite.
  [[nodiscard]] double pref(std::size_t m) const;
  void set_pref(std::size_t m, double pref_pu);
  /// Diagnostic: |E''_pred - E''| [pu] of the last solve of machine `m`,
  /// the EMF phasor the solve used (predicted states) against the one of the
  /// corrected states at the same time, E'' = (e''d + j e''q) e^{j delta}.
  [[nodiscard]] double prediction_error(std::size_t m) const {
    return s_.at(m).pred_err;
  }

 private:
  /// Constants of one machine (SI network side, pu rotor side).
  struct Constants {
    double vpk = 0.0;     // peak phase base voltage [V]
    double ipk = 0.0;     // peak phase base current [A]
    double s_sys = 0.0;   // system base [VA]
    double s_mach = 0.0;  // machine base [VA]
    double ra = 0.0;      // stator resistance [ohm]
    double l1 = 0.0;      // positive-sequence inductance L'' [H]
    double l0 = 0.0;      // zero-sequence inductance L0 [H]
    // Stator companion (circulant 3x3: self, mutual): G = (Ra + 2L/h)^-1,
    // trapezoidal history G (2L/h - Ra), backward-Euler h/2 history G 2L/h.
    double g_self = 0.0, g_mut = 0.0;
    double kt_self = 0.0, kt_mut = 0.0;
    double kb_self = 0.0, kb_mut = 0.0;
    genrou::RotorConstants rotor;  // pu, with the base angular frequency wb
  };

  /// State of one machine.
  struct State {
    // Rotor states, inputs and derivatives at the last solve (t_last), and
    // the flux/speed/angle one solve before.
    genrou::RotorState rotor;
    double psid_prev = 0.0, psiq_prev = 0.0, w_prev = 1.0, delta_prev = 0.0;
    // d psi''/dt at t_last and one solve before.
    double dpsid = 0.0, dpsiq = 0.0, dpsid_prev = 0.0, dpsiq_prev = 0.0;
    double t_last = 0.0, t_prev = 0.0;
    // The inputs rotor.f was formed with
    // (the last rotor step's extrapolated end inputs), and the slope base of
    // the next extrapolation (the last step's start inputs, moved by a
    // right-limit refresh's jump).
    double efd_f_pu = 0.0, pm_f_pu = 0.0, efd_b_pu = 0.0, pm_b_pu = 0.0;
    // Pending solve: predicted psi'', and the Park angle used.
    double psid_p = 0.0, psiq_p = 0.0, cos_t = 1.0, sin_t = 0.0;
    double ed_p = 0.0, eq_p = 0.0, delta_p = 0.0;  // predicted EMF (pu) and angle
    double pred_err = 0.0;                         // see prediction_error()
    bool event_hold = false;                       // after an event: hold d psi''/dt once more
    bool tripped = false;                          // see the header comment
    // Stator companion [SI]: current out of the machine, winding voltage
    // e'' - v, history source and EMF at the pending/last solve.
    std::array<double, 3> i{}, wv{}, ih{}, e{};
    // i at x_n and at the stages of a four-stage event step.
    std::array<std::array<double, 3>, emt::detail::kEventSlots> i_stage{};
    // Probe values; te_sys the electrical torque Te of the last rotor step's
    // end point on the system base (see the header comment, "Probes").
    double pe = 0.0, qe = 0.0, pm_sys = 0.0, te_sys = 0.0;
    double vt = 0.0, vs = 0.0;    // the exciter's input Vt, the stabiliser output Vs [pu]
    GenrouControls::Signals x{};  // the control signals before their taps
  };

  /// The control records of one machine, gathered from the store's.
  struct ControlRecords {
    std::optional<control::SexsParams> exciter;
    std::optional<control::GovernorParams> governor;
    std::optional<control::IeeestParams> stabiliser;
  };

  [[nodiscard]] static Constants constants_of(const GenrouMachine& g, double h);
  /// Machine m's EMF E'' behind the stator (a-phase, peak V) that its
  /// power-flow terminal state fixes at tan_half; NetlistError without it.
  [[nodiscard]] std::complex<double> stamp_emf(std::size_t m, std::complex<double> y1) const;
  /// Index of the machine a control record names; NetlistError otherwise.
  [[nodiscard]] std::size_t control_machine(const std::string& machine,
                                            std::string_view role) const;
  /// Throws NetlistError: machine `m` already has a control of `role`.
  [[noreturn]] void second_control(std::size_t m, std::string_view role) const;
  void attach_exciters_and_governors(const GenrouControlRecords& controls,
                                     std::vector<ControlRecords>& per_machine) const;
  void attach_stabilisers(const GenrouControlRecords& controls,
                          std::vector<ControlRecords>& per_machine) const;
  void set_rotor_steady_state(std::size_t m, std::complex<double> e_pu, std::complex<double> i_pu);
  /// A rotor step's inputs: the end
  /// inputs Efd and Pm extrapolated from the start ones, and the start
  /// derivatives of E'q and w moved to the start inputs.
  struct StepInputs {
    double efd_end_pu;
    double pm_end_pu;
    double f_eqp_pu_s;
    double f_w_pu_s;
  };
  /// The inputs of machine m's rotor step of length dt from t_last.
  /// `SolverError` if the last step's length is not positive (the slope
  /// needs one).
  [[nodiscard]] StepInputs step_inputs(std::size_t m, double dt) const;
  void update_rotor(std::size_t m, double dt, double id, double iq);
  [[nodiscard]] double named_radius(std::size_t m, const char* what, double d, double q) const;
  void set_probes_from_terminal(std::size_t m, const std::array<double, 3>& v);
  void initialise_controls(std::size_t m, double vt0);
  void step_controls(std::size_t m, double vt, double h_s, control::Rule rule);

  std::vector<GenrouMachine> machines_;
  std::vector<Constants> c_;
  std::vector<State> s_;
  std::vector<GenrouControls> controls_;          // per machine; allocation-free to step
  cyber::TapTable<cyber::kMachineSignals> taps_;  // per machine
  TripSteps trips_;                               // each machine's trip step, or none
  std::vector<std::complex<double>> e_stamped_;   // E'' (a-phase, peak V) of phasor_stamp()
  bool stamped_ = false;                          // phasor_stamp() ran for the pending initialise()
  bool initialised_ = false;                      // initialise() ran to the end: set points hold
  double h_ = 0.0;
  double hc_ = 0.0;  // the stator companion's step: h_, or prewarped
};

/// The GENROU store for `net`'s machines at step `h`, or null if it has none.
[[nodiscard]] std::unique_ptr<emt::detail::DeviceStore> make_genrou_store(const Netlist& net,
                                                                          double h);

}  // namespace dommel::devices
