#pragma once

// The WECC inverter in RMS: the EMT device's block chain
// (devices/wecc_chain.hpp: the measurement lag, REPC_A, REEC_B, REGC_A) and its
// PLL (control/pll.hpp) stepped on
// the algebraic network, as one discrete map from the state at t_n and the
// terminal voltage at t_{n+1} to the state and injection at t_{n+1}.
// The frame is the PLL's:
// the injection is (Ip_out - j Iq_out)
// e^{j delta_1} and the measurement v_dq = V e^{-j delta_1}, delta_1 the PLL's
// end-of-step angle, the root of the end-angle equation solved inside the map:
// The trapezoid of the PLL's angle update with v_q taken at the angle
// it produces, A-stable at the RMS
// step for every gain, and a frame that is a state of the solve, so the solve
// has a root for every state. REPC_A reads
// the PLL's frequency. The P and Q the
// blocks see are those of the EMT device, on the PLL frame with the command of
// the previous accepted solve. No
// conductance at RMS. Per unit on the
// inverter base inside; injections and powers on the system base at the
// interface. Internal to src/rms.
//
// Perturbation injectors (the bank of
// src/cyber/bank.hpp, as the EMT store holds them): each inverter has a tap
// span of control::kChainSignals taps, stepped with the chain once an
// injector is installed on it, in every iterate and forward difference of a
// solve; a parameter change builds an alternate WeccChain at prepare() that
// steps the same state on the solves of its window.

#include "dommel/control/params.hpp"
#include "dommel/cyber/params.hpp"
#include "dommel/grid/case.hpp"
#include "dommel/grid/dynamics.hpp"
#include "dommel/pf/power_flow.hpp"

#include "control/pll.hpp"
#include "control/wecc_blocks.hpp"
#include "control/wecc_liveness.hpp"
#include "cyber/bank.hpp"
#include "cyber/injector.hpp"
#include "cyber/tap.hpp"
#include "cyber/tap_table.hpp"
#include "devices/trip_steps.hpp"
#include "devices/wecc_chain.hpp"
#include "rms/device.hpp"

#include <array>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::rms::detail {

/// The scalar solve for the end-of-step angle stops when a step is at most
/// this [rad]. Newton converges quadratically there (g'' / g' is
/// below k |V| / (1 - k V_eff,cap), order 1), so the angle accepted after
/// such a step is exact to rounding; the bound is what the map reports as
/// its noise when a bisection step ended the solve.
inline constexpr double kPllAngleTolRad = 1e-12;
/// A guard on the scalar solve, not a budget. Bisection alone halves the
/// bracket 2 k |V| (at most 2 below the bound k V_eff,cap < 1) to
/// kPllAngleTolRad in 41 steps; Newton takes two to four.
inline constexpr int kMaxPllAngleIterations = 64;

/// The constants of one RMS inverter.
struct WeccIbrRmsConstants {
  /// S_b / S_sys: an inverter-base current or power times this is on
  /// the system base.
  double base_ratio = 1.0;
  /// The inverter's name, for the map's SolverErrors.
  std::string name;
};

/// The constants of the inverter `name` with parameters `p` on a case of
/// `sys_base_mva`.
[[nodiscard]] WeccIbrRmsConstants wecc_ibr_rms_constants(const control::WeccIbrParams& p,
                                                         double sys_base_mva,
                                                         std::string_view name);

/// The largest V_eff the PLL loop of the
/// inverter with parameters `p` can meet at prepare(), Volim + |Z_th,0|
/// 2^(1/2) max(Imax, |Iolim|) [pu] (with REEC_D, Imax widened by any VDLq
/// point below -Imax), with |Z_th,0| the driving-point
/// impedance at its bus on its own base [pu].
[[nodiscard]] double pll_v_eff_cap_pu(const control::WeccIbrParams& p, double z_th_pu);

/// The end-of-step angle delta_1 of `pll` from `s` over
/// `dt_s` under method `m` at the terminal voltage `v_pu`, the root of g =
/// delta - c - k Im(V e^{-j delta}) (control::Pll::end_angle's c and k) in
/// the bracket [c - k |V|, c + k |V|], by Newton from the predicted angle
/// (the PLL's angle update) with a bisection step whenever a Newton step leaves the bracket or
/// g' = 1 + k v_d is not positive; `last_step_rad` is the step that ended
/// it. SolverError naming the inverter `name`, before the solve, when k |V|
/// is not below 1: g may then have several roots, two of them with g' > 0
/// (outside the region that prepare() checks). Below it g' >= 1 - k |V|
/// > 0 everywhere and the root is unique; a root with g' not positive
/// (rounding at that edge) and the guard (a non-finite state) are
/// SolverErrors too.
struct EndAngleRoot {
  double delta_rad;
  double last_step_rad;
};
[[nodiscard]] EndAngleRoot pll_end_angle(const control::Pll& pll, const control::Pll::State& s,
                                         std::complex<double> v_pu, double dt_s,
                                         control::wecc::Method m, std::string_view name);

/// One inverter's state at an accepted instant (or a candidate). The probe
/// values pe, qe are the power of the injected current at this instant, S =
/// V conj(I) = v_dq (Ip_out + j Iq_out) S_b / S_sys; pe_cmd and qe_cmd are
/// the P and Q REEC_B and REPC_A saw at this step, v_dq (Ip_out,n + j
/// Iq_out,n) with the previous accepted command (the EMT store's pe_cmd).
/// The fields pref and qext are
/// chain.pref_pu and chain.qext_pu, as in the EMT store.
struct WeccIbrRmsState {
  devices::WeccChain::State chain;
  /// The inputs the chain stepped on to reach this state (the rest's at the
  /// initial state): a right-limit refresh steps on them.
  devices::WeccChain::Inputs chain_in;
  control::Pll::State pll;  // the PLL at this instant
  /// e^{j delta} of the angle the injection and the measurement used at
  /// this instant, the frame unit of the transport of held blocks.
  std::complex<double> unit{1.0, 0.0};
  /// The measurement v_d + j v_q = V e^{-j delta} [pu].
  std::complex<double> v_dq_pu{};
  /// The last step of the end-angle solve [rad], a bound on the angle's error.
  double angle_step_rad = 0.0;
  /// The injected current [pu, inverter base], network frame.
  std::complex<double> i_pu;
  double vt_pu = 0.0;      // |V|
  double pe_pu = 0.0;      // Re{V conj(I)} [pu, system base]
  double qe_pu = 0.0;      // Im{V conj(I)} [pu, system base]
  double pe_cmd_pu = 0.0;  // P with Ip_out,n, Iq_out,n [pu, system base]
  double qe_cmd_pu = 0.0;  // Q with Ip_out,n, Iq_out,n [pu, system base]
  double freq_pu = 1.0;    // the PLL's frequency, the plant controller's input
  double ip_pu = 0.0;      // REGC_A's output currents [pu, inverter base]
  double iq_pu = 0.0;
  double ipcmd_pu = 0.0;  // REEC_B's commands [pu, inverter base]
  double iqcmd_pu = 0.0;
  double ip_lag_pu = 0.0;  // REGC_A's lag states s1, s0 [pu, inverter base]
  double iq_lag_pu = 0.0;
  double vterm_filt_pu = 0.0;  // REGC_A's Tfltr state s2 [pu]
  double vterm_meas_pu = 0.0;  // Vt_m, Vt without a lag [pu]
  double vd_pu = 0.0;          // v_dq_pu's parts, the vd and vq probes [pu]
  double vq_pu = 0.0;
  double pll_x_pu = 0.0;         // the PLL's integral state x [pu] (the EMT store's pll_x)
  double pll_kp = 0.0;           // the Kp the PLL stepped with (pll_kp)
  double vang_rad = 0.0;         // arg V, unwrapped: the frame angle plus arg v_dq [rad] (vang)
  devices::LimitFlags limits{};  // devices::limit_flags of chain
};

/// The state at rest at the power-flow voltage `v_pu` delivering `s_pu_sys`
/// (P + jQ on the system base): the PLL locked at delta_0 = arg V0 (as the
/// EMT device's), v_dq on that frame, Vt0 = |V0|, Ip0 = P0 / Vt0, Iq0 = Q0 /
/// Vt0 on S_b, the chain through WeccChain::initialise (its SolverErrors
/// name the inverter).
/// SolverError naming the inverter for a zero terminal
/// voltage (the terminal angle is undefined there).
[[nodiscard]] WeccIbrRmsState wecc_ibr_rms_initial_state(
    const devices::WeccChain& chain, const control::Pll& pll, const WeccIbrRmsConstants& k,
    std::complex<double> v_pu, std::complex<double> s_pu_sys, std::string_view name);

/// The state at t_n + dt_s from `s` at t_n and the terminal
/// voltage `v_pu` at the step's end under method `m`: the frame at the
/// end-of-step angle delta_1 of the PLL `pll` (pll_end_angle), v_dq = V
/// e^{-j delta_1}, the PLL stepped with v_q (control::Pll::step), P and Q
/// from v_dq and the previous command, the chain with {|V|, v_dq, P, Q,
/// Freq} and the signal taps `taps` (empty, or one per control::ChainSignal);
/// I = (Ip_out - j Iq_out) e^{j delta_1}.
[[nodiscard]] WeccIbrRmsState wecc_ibr_rms_step(
    const devices::WeccChain& chain, const control::Pll& pll, const WeccIbrRmsConstants& k,
    const WeccIbrRmsState& s, std::complex<double> v_pu, control::ReecD::Clock at, double dt_s,
    control::wecc::Method m, std::span<const cyber::Tap> taps = {});

/// What the builder reads out of a case for one inverter.
struct WeccIbrRmsRecord {
  /// build::detail::generator_name, the EMT builder's inverter name, so the
  /// probe names of the two fidelities coincide.
  std::string name;
  int slot = -1;
  control::WeccIbrParams params;
  /// The power-flow P + jQ [pu, system base].
  std::complex<double> s_pf_pu_sys;
  double sys_base_mva = 0.0;
  /// The gen_trip time [s], when the scenario has one.
  std::optional<double> trip_time_s = std::nullopt;
};

/// The record of generator `gi` of `c` at network slot `slot` from its
/// [[ibr]] record `rec` (build::detail::wecc_ibr_params with the case's f_hz
/// and the bus's base kV), its power-flow output in `sol` and its gen_trip
/// time `trip_time_s`.
[[nodiscard]] WeccIbrRmsRecord wecc_ibr_rms_record(const grid::Case& c, const pf::Solution& sol,
                                                   const grid::IbrDynamics& rec, std::size_t gi,
                                                   int slot, std::optional<double> trip_time_s);

/// Every WECC inverter of a case, a structure of arrays. No admittance: the
/// whole current is an injection. Probe targets point into
/// the accepted states, which only initialise(), accept() and a trip write;
/// the candidates of step_candidates live in their own array.
///
/// Trip (a gen_trip, or a relay's run-time trip):
/// the trip snaps to step k with snap_step and is an event step of
/// the store. The trip changes no admittance, so it is a network event step
/// with the active set unchanged (no slot in schedule.changes). At on_event(k) the store keeps the
/// inverter's accepted injection on the system base, takes it out of service (one service change),
/// zeroes its injection and its pe, qe, pe_cmd, qe_cmd probes, and freezes its chain, its PLL and
/// so its taps' signals; from then on step_candidates adds nothing for it, its blocks are zero, its
/// frame unit is 1 and accept() keeps the frozen state. The kept injection
/// is removed_injections(k)'s, so the stator DC model's event-time solve
/// sees the network lose it; it is kept because on_event(k) runs
/// before removed_injections(k) and has already zeroed the state. The
/// delivered current after the trip is exactly 0.
class WeccIbrRmsStore final : public DeviceStore {
 public:
  /// Builds every record's chain (devices::WeccChain's NetlistErrors naming
  /// the inverter: control::check_wecc_chain's refusals, then the models'
  /// own) and its constants (wecc_ibr_rms_constants' NetlistErrors).
  /// Allocates everything the store will hold.
  explicit WeccIbrRmsStore(std::vector<WeccIbrRmsRecord> records);

  void initialise(std::span<const std::complex<double>> v_pu) override;
  /// Refuses, with a NetlistError naming the inverter, its gains, the step,
  /// k and V_eff,cap, a record whose end-of-step angle gain k at the run's
  /// step `dt_s` reaches 1 / V_eff,cap, so that the end-angle equation could
  /// have several roots or a fold at a terminal voltage the inverter can meet;
  /// V_eff,cap from the
  /// driving-point impedance of its bus (`z_th`, on the system base, taken
  /// to the inverter's base). Keeps `dt_s` and each V_eff,cap, against
  /// which injector_bytes checks a PLL gain change.
  void check_step(double dt_s, DrivingPointImpedance& z_th) override;
  void step_candidates(std::span<const std::complex<double>> v_pu, double dt_s,
                       control::wecc::Method m, std::span<std::complex<double>> i_pu) override;
  void jacobian_blocks(std::span<const std::complex<double>> v_pu, double dt_s,
                       control::wecc::Method m, std::span<Block2x2> blocks) const override;
  /// The unit e^{j delta_1} of each candidate's PLL frame, for the transport
  /// of held blocks. The map is covariant under a turn of V
  /// and of the PLL's angle together, so its block's conjugate-linear part turns with that unit.
  /// Stale between full refreshes: the command's sensitivities to v_dq through the chain's lags,
  /// limits and deadbands.
  void frame_units(std::span<const std::complex<double>> v_pu,
                   std::span<std::complex<double>> units) const override;
  /// Each inverter's frame term at `v_pu` from its candidate, the derivative of
  /// I = b c e^{j delta_1(V)} with the command c held, dI = j I d(delta_1)
  /// with d(delta_1) = k Im(conj(w) dV) / (1 + k v_d) (w the frame unit,
  /// v_d the candidate's), in the real form of the frame term of a
  /// unit-angle derivative with 1 / |V| replaced by k / (1 + k v_d) and V /
  /// |V| by w: bounded as |V| tends to 0 (k is a
  /// constant and 1 + k v_d > 0 at every root the map accepts). Basic
  /// operations only.
  [[nodiscard]] bool partial_blocks(std::span<const std::complex<double>> v_pu, double dt_s,
                                    control::wecc::Method m,
                                    std::span<Block2x2> blocks) const override;
  /// The end-angle solve leaves at most |I| times its last step in the
  /// candidate injection.
  void add_map_noise(std::span<double> noise_pu) const override;
  void accept() override;
  /// At an inverter's trip step, trips it (see the class comment).
  void on_event(std::size_t step) override;
  /// Each untripped inverter with
  /// an injector takes the PLL's and the chain's zero-length trapezoidal
  /// step at its accepted state, on the PLL's last v_q and the chain's last
  /// inputs, under the right-limit taps and alternates; the candidate is
  /// the refreshed state until the next step_candidates().
  void refresh_right_limit() override;
  [[nodiscard]] bool breakpoint_reaches_network(const cyber::Params& p) const override;
  /// The injection on_event kept, at the slot of every inverter whose
  /// trip step is `step`.
  void removed_injections(std::size_t step, std::span<std::complex<double>> i_pu) const override;
  /// The trips so far (on_event): the handle_event invariant's count.
  [[nodiscard]] std::uint64_t service_changes() const override {
    return service_changes_;
  }
  /// The trip steps of the inverters with a gen_trip time.
  std::vector<std::size_t> event_steps(double dt_s, std::size_t n_steps) override;
  /// A run-time trip: every inverter is
  /// trippable; trip_at sets the trip step event_steps sets for a scheduled
  /// one, so on_event(k) trips it in the same arithmetic.
  [[nodiscard]] std::optional<std::size_t> trip_index(std::string_view name) const override {
    return index_of(name);
  }
  void trip_at(std::size_t d, std::size_t k) override;
  [[nodiscard]] const std::size_t* trip_step(std::size_t d) const override {
    return trips_.step(d);
  }
  /// devices::kWeccIbrProbeKinds of inverter `name`, bound as the EMT store
  /// binds them.
  bool probe(std::string_view kind, std::string_view name, const double*& target) override;
  [[nodiscard]] std::size_t size() const override {
    return names_.size();
  }
  [[nodiscard]] int bus_of(std::size_t d) const override {
    return slots_.at(d);
  }
  /// The chain's taps: cyber::check_on_inverter
  /// at the initial state; a parameter change builds its alternate chain
  /// and PLL, which step the inverter's state on the solves the bank
  /// switches them on. The EMT store's hooks in the same form, and
  /// one RMS check more: a `pll.kp` or `pll.ki` change whose gains leave the
  /// region of the end-angle bound at the run's step (k V_eff,cap >= 1)
  /// is refused with
  /// check_step's NetlistError text, the perturbation named.
  [[nodiscard]] std::optional<std::size_t> injector_bytes(const cyber::Params& p,
                                                          const cyber::Grid& g) const override;
  cyber::Binding bind_injector(const cyber::Params& p, bool install) override;
  void clear_injectors() override;

  [[nodiscard]] const WeccIbrRmsConstants& constants(std::size_t d) const {
    return constants_.at(d);
  }
  /// Inverter d's own PLL (not a parameter change's alternate).
  [[nodiscard]] const control::Pll& pll(std::size_t d) const {
    return plls_.at(d);
  }
  /// Inverter d's own chain (not a parameter change's alternate).
  [[nodiscard]] const devices::WeccChain& chain(std::size_t d) const {
    return chains_.at(d);
  }
  /// The accepted state of inverter `d` (after initialise(), then every
  /// accept()).
  [[nodiscard]] const WeccIbrRmsState& state(std::size_t d) const {
    return states_.at(d);
  }
  [[nodiscard]] std::optional<std::size_t> index_of(std::string_view name) const;
  [[nodiscard]] const std::string& name(std::size_t d) const {
    return names_.at(d);
  }

  /// REPC_A's Plant_pref (P) or Qref (Q) of inverter m [pu of its base] from
  /// the next solve, and REEC_B's held Pref of an inverter without REPC_A:
  /// the EMT store's setters with its checks and messages (devices::
  /// require_inverter_index, WeccChain::require_plant_controller or
  /// require_no_plant_controller, devices::require_set_point). Their
  /// callers are the consistency tests (a Pref step at both fidelities,
  /// through rms::detail::SimulatorTestAccess) and the set-point injectors.
  void set_plant_pref(std::size_t m, double p_pu);
  void set_qref(std::size_t m, double q_pu);
  void set_pref_hold(std::size_t m, double p_pu);

 private:
  void require_set_point(std::size_t m, std::string_view what, double v_pu,
                         std::string_view holder) const;
  /// The chain inverter d steps now (its own, or a parameter change's
  /// alternate the bank has switched on), and its PLL likewise.
  [[nodiscard]] const devices::WeccChain& chain_now(std::size_t d) const;
  [[nodiscard]] control::Pll pll_now(std::size_t d) const;
  /// The region check of the end-angle bound for the gains `p` of inverter d
  /// at the checked step and V_eff,cap: the refusal's text, or nothing.
  /// The solve time of a step of dt_s after the accepted time, with the
  /// RMS step of record; REEC_B reads no time, so a store
  /// without REEC_D returns {0, 0}. `Error` for a step that is neither the
  /// checked step, its half, nor 0 (a right-limit refresh).
  [[nodiscard]] control::ReecD::Clock clock_after(double dt_s) const;
  [[nodiscard]] std::size_t half_steps_of(double dt_s) const;
  [[nodiscard]] std::optional<std::string> outside_region(std::size_t d,
                                                          const control::WeccIbrParams& p) const;

  std::vector<std::string> names_;
  std::vector<int> slots_;
  std::vector<control::WeccIbrParams>
      params_;  // the records' parameters: the checks, the alternates
  std::vector<devices::WeccChain> chains_;
  std::vector<control::Pll> plls_;  // each record's own PLL (control::named_pll)
  std::vector<WeccIbrRmsConstants> constants_;
  std::vector<double> v_eff_cap_pu_;  // check_step's V_eff,cap per inverter
  double checked_dt_s_ = 0.0;         // the step check_step read, 0 before it
  // The accepted time in half steps of the
  // checked step (a full step counts 2, a CDA half step 1), so REEC_D's
  // deadlines compare solve times on the RMS grid without a running sum.
  bool any_reec_d_ = false;
  std::size_t half_steps_ = 0;
  std::size_t candidate_half_steps_ = 0;
  std::vector<std::complex<double>> s_pf_pu_sys_;
  std::vector<WeccIbrRmsState> states_;
  std::vector<WeccIbrRmsState> candidates_;
  std::vector<std::complex<double>> candidate_i_sys_pu_;  // the injection of each candidate
  cyber::TapTable<control::kChainSignals> taps_;          // per inverter
  devices::AlternateChains alt_;                          // the parameter changes' chains
  std::vector<std::optional<double>> trip_time_s_;
  devices::TripSteps trips_;                            // each inverter's trip step, or none
  std::vector<std::uint8_t> tripped_;                   // 1 from the trip step on
  std::vector<std::complex<double>> removed_i_sys_pu_;  // the injection on_event kept
  std::uint64_t service_changes_ = 0;                   // trips so far, service_changes()
  bool initialised_ = false;
};

}  // namespace dommel::rms::detail
