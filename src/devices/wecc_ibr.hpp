#pragma once

// The WECC generic inverter (REGC_A + REEC_B + optional REPC_A, with the
// synchronous-reference-frame PLL) as a current injection with no stamp
// (src/emt/device.hpp). The network interface and the initial state follow the
// derivation notes
// ("Initialisation").
//
// The inverter stamps nothing into the network matrix (k = 0; no Norton stamp).
// Every solve
// injects into phase node k the current i_inj,k = i_pk Re{u e^{-j 2 pi k/3}}
// of the space vector u that NyquistNullInjection forms from the command
// I = Ip - j Iq at the PLL's predicted angle theta = w_b t + delta_hat:
// on a trapezoidal solve the mean of two consecutive samples of
// kappa E e^{j theta}, on a CDA half step the sample I e^{j theta}
// itself, and after the half steps the pairing. On a
// trapezoidal solve the Nyquist damper adds G_d times the fourth difference
// of the terminal's solved voltages
// (NyquistDamper), which damps the terminal's z = -1 mode. The network
// receives the injected current. After the solve the store measures
// v_dq and Vt at the solve's angle, forms the command-based P and Q
// that REEC_B and REPC_A see from the sample the solve injected,
// steps the terminal-voltage
// measurement lag Vt_m when the record gives one, and steps the PLL,
// REPC_A, REEC_B and REGC_A in that order, the three blocks on Vt_m;
// REGC_A's current limits act on its filtered voltage
// state s2, or on Vt_m with a measurement lag. Before the next solve
// a copy of the chain is stepped to that solve's time on inputs
// extrapolated from the last two updates, and its output is the solve's
// command; the sample's frame leads
// by half a step. A CDA half step integrates every block by
// backward Euler over h/2.
//
// Initial state: set_steady_state() injects I1, the
// power-flow current at the power-flow terminal voltage; initialise() takes
// it as the command and puts every block at rest at the solved terminal
// voltage V1 (exact for a balanced terminal). With set_initial_phasors(),
// the command is the power-flow current at the given V1. A zero-state start
// is a SolverError: the PLL has no voltage to lock to.
//
// Probes (Simulator::probe), all at the probe's time: pe(<i>), qe(<i>) the
// instantaneous power and reactive power of the delivered current (what a
// meter at the terminal reads) and pe_cmd(<i>), qe_cmd(<i>) the
// command-based P and Q the controls see, all four in pu of sys_base_mva;
// vterm(<i>) Vt [pu]; ip(<i>), iq(<i>) REGC_A's command currents and
// ipcmd(<i>), iqcmd(<i>) REEC_B's commands [pu of the inverter base];
// freq(<i>) the PLL frequency [pu]; pref(<i>), qext(<i>) REEC_B's references
// [pu of the inverter base]; ip_lag(<i>), iq_lag(<i>) REGC_A's lag states s1
// and s0 [pu of the inverter base], before the low-voltage gain G(s2)
// and the high-voltage reduction and Iolim floor that form ip and iq;
// vterm_filt(<i>) REGC_A's Tfltr-filtered terminal voltage s2 [pu];
// vterm_meas(<i>) the measured terminal voltage Vt_m the blocks take [pu],
// equal to vterm without a measurement lag; vd(<i>), vq(<i>) the
// measurement v_dq on the PLL frame [pu], v_q the PLL's error and a
// negative v_d the voltage pointing against the frame (the reversed state
// of the RMS frame options); pll_x(<i>) the
// PLL's integral state x [pu] of dw = Kp v_q + x, x' = Ki v_q, so x / Ki is the
// integral of v_q and x = dw at lock; pll_kp(<i>) the Kp the PLL stepped
// with at this solve (a PLL-gain trapezoid's K0 + w (K1 - K0));
// vang(<i>) the terminal voltage's angle
// against w_b t [rad]: the measurement's frame angle plus the angle of (v_d, v_q),
// the angle of the space vector (2/3) sum v_k e^{j 2 pi k / 3}, which is
// the RMS terminal phasor's angle on the same rotating reference, unwrapped
// against the previous row by util::unwrapped (the angle jumps by 2 pi where v_d
// < 0 and v_q changes sign, the reversed state above), so it is continuous
// while it moves by less than pi per step. The angle is util::full_angle,
// Dommel's own arctangent with the quadrant from the signs, so its bits
// are the same on every platform;
// no scored quantity, specification or control reads it; ilim(<i>), reec_lim(<i>), regc_lim(<i>),
// repc_lim(<i>) the limiter flags of devices::limit_flags (wecc_chain.hpp), 1 or 0;
// pll_delta(<i>) the PLL's angle offset delta [rad], its frame turning at w_b t
// + delta, delta' = w_b dw, never wrapped; reec_dip(<i>), reec_blk(<i>),
// reec_hold(<i>) the electrical controls' dip, blocking and hold flags of
// devices::limit_flags, 1 or 0 (the last two stay 0 with REEC_B).
//
// The blocks other than the PLL are one WeccChain (wecc_chain.hpp), the
// component the RMS inverter steps too; this store adds the PLL, the frame,
// the network interface and the probes.
//
// Set points: set_plant_pref() and set_qref() replace REPC_A's Plant_pref
// and Qref from the next solve, and set_pref_hold() the held Pref of an
// inverter without REPC_A; all three are allocation-free and
// persistent. A windowed set-point perturbation goes through the chain's
// reference taps instead.
//
// Trip (Netlist::trip_wecc_ibr, WeccIbr::trip_time, or a relay's run-time
// trip): the trip snaps to grid step k =
// round(t / h) like a switch toggle and is one of the store's event steps.
// At on_event(k) the inverter is tripped: from the solve after row k on it
// injects nothing (i_inj = 0), its pe, qe, pe_cmd and qe_cmd read exactly 0,
// and its PLL, blocks and other probes are frozen at their row-k values.
// The breaker the builder inserts for a gen_trip or a relay opens at the
// same step, so the terminal nodes float behind R_off and the network
// receives only the breaker's leakage.
//
// Perturbation injectors (the bank of
// src/cyber/bank.hpp): each inverter has a tap span of
// control::kChainSignals taps, stepped with the chain once an injector is
// installed on it; a parameter change builds an alternate WeccChain at
// prepare() that steps the same state on the solves of its window.

#include "dommel/cyber/params.hpp"
#include "dommel/netlist.hpp"

#include "control/pll.hpp"
#include "control/wecc_blocks.hpp"
#include "control/wecc_liveness.hpp"
#include "cyber/bank.hpp"
#include "cyber/injector.hpp"
#include "cyber/tap.hpp"
#include "cyber/tap_table.hpp"
#include "devices/damper_certificate.hpp"
#include "devices/nyquist_damper.hpp"
#include "devices/nyquist_null.hpp"
#include "devices/passive_cover.hpp"
#include "devices/three_phase_math.hpp"
#include "devices/trip_steps.hpp"
#include "devices/wecc_chain.hpp"
#include "emt/circuit.hpp"
#include "emt/device.hpp"

#include <array>
#include <cassert>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <span>
#include <string_view>
#include <vector>

namespace dommel::devices {

class WeccIbrStore final : public emt::detail::DeviceStore, public emt::detail::LoopModel {
 public:
  /// Constructs every inverter's chain (WeccChain's NetlistErrors:
  /// control::check_wecc_chain's refusals: a chain with no voltage lag, the
  /// measurement lag's rules; then the models' parameter
  /// checks) and its PLL, each NetlistError naming the inverter.
  explicit WeccIbrStore(std::vector<WeccIbr> ibrs);

  void collect_pattern(emt::detail::PatternBuilder& pb) override;
  void stamp(emt::detail::Circuit& c) override;
  /// The run's step in force.
  void set_step(double h_s) override;
  /// nothing; the injection has no
  /// companion and the cover's stamp a_0 G_d does not depend on the step.
  void set_companion_step(double /*h_c_s*/) override {}
  /// A window's step change restarts the frame lead's taper from
  /// the old step's lead.
  void step_changed(double from_h_s) override;
  void connect_dc_paths(emt::detail::NodeUnionFind& uf) const override;
  /// Each in-loop damped inverter's plane stamp G (I - J/3) joins
  /// its three phases at z = -1, where y_e = G.
  void connect_nyquist_paths(emt::detail::NodeUnionFind& uf) const override;
  void phasor_stamp(emt::detail::PhasorSystem& sys) override;
  void initialise(const emt::detail::Circuit& c, const emt::detail::NodePhasors& p) override;
  void inject(std::span<double> rhs, double t, emt::detail::Rule rule) override;
  void update(std::span<const double> x, double t, emt::detail::Rule rule) override;
  /// An inverter's injection is explicit (a
  /// function of its states) and it has no companion state, so the
  /// four-stage event step's re-solves inject the pair's second solve's
  /// current again, and no chain, PLL, damper or cover state moves; a
  /// re-solve updates the probes that are functions of the terminal voltage
  /// and the injected command and feed no control (pe, qe, pe_cmd, qe_cmd,
  /// vang) at the new terminal voltage, in the pair's frame; vterm, vd and
  /// vq, the chain's and the PLL's inputs, keep the pair's sample.
  [[nodiscard]] bool takes_restage() const override {
    return true;
  }
  void save_stage(std::size_t /*slot*/) override {}
  void restage(const emt::detail::StageWeights& /*w*/) override {}
  void inject_restage(std::span<double> rhs, double t) override;
  void update_restage(std::span<const double> x, double t) override;
  bool probe(std::string_view kind, std::string_view name,
             emt::detail::ProbeTarget& target) override;
  [[nodiscard]] bool has_probe_kind(std::string_view kind) const override;
  [[nodiscard]] std::string_view device_noun() const override {
    return "inverter";
  }
  /// Refuses a run whose end takes
  /// a device's frame angle past util::sincos's range.
  void require_frame_range(double t_end_s) const override;
  /// The chain's taps: cyber::check_on_inverter
  /// at the initial state; a parameter change builds its alternate chain,
  /// which steps the inverter's state on the solves the bank switches it
  /// on.
  [[nodiscard]] std::optional<std::size_t> injector_bytes(const cyber::Params& p,
                                                          const cyber::Grid& g) const override;
  cyber::Binding bind_injector(const cyber::Params& p, bool install) override;
  void clear_injectors() override;
  /// The trip steps of inverters with a trip time (see the header comment).
  std::vector<std::size_t> event_steps(double h, std::size_t n_steps) override;
  /// At an inverter's trip step, trips it (see the header comment).
  void on_event(std::size_t step) override;
  /// A tripped inverter on the cover
  /// leaves the network with its stamped tap; after_event sets the
  /// correction on the step's matrix, correct_solution applies it.
  void after_event(std::size_t k, const std::function<void(std::span<double>)>& solve) override;
  void correct_solution(std::span<double> x) const override;
  /// Each untripped inverter with
  /// an injector (a tap or a parameter change's alternate) takes the PLL's
  /// and the chain's zero-length trapezoidal step on the inputs of its last
  /// update, the PLL's v_q and the chain's Inputs, under the right-limit
  /// taps and alternates; the frequency the chain reads is the refreshed
  /// PLL's.
  void refresh_right_limit() override;
  [[nodiscard]] StepHooks step_hooks() const override {
    return emt::detail::step_hooks_of<WeccIbrStore>();
  }
  [[nodiscard]] bool breakpoint_reaches_network(const cyber::Params& p) const override;
  /// A run-time trip: every inverter is
  /// trippable; trip_at sets the trip step event_steps sets for a scheduled
  /// one, so on_event(k) trips it in the same arithmetic.
  [[nodiscard]] std::optional<std::size_t> trip_index(std::string_view name) const override {
    return index_of(name);
  }
  void trip_at(std::size_t m, std::size_t k) override;
  [[nodiscard]] const std::size_t* trip_step(std::size_t d) const override {
    return trips_.step(d);
  }

  /// Each inverter's step-scale node impedance c:
  /// three solves per inverter
  /// with the unit currents into its terminal's phase nodes, the 3 x 3 block
  /// projected on the zero-sequence-free plane, c the larger eigenvalue of
  /// its symmetric part. c sets the size c dI of the terminal's inductive
  /// spike at a jump of the command, and the Nyquist damper's gain
  /// G_d = 16 beta* / c, kept here.
  [[nodiscard]] std::vector<InterfaceReport> measure_interfaces(
      const std::function<void(std::span<double>)>& solve, std::size_t n) override;
  /// The damper's gain as a multiple of 16 beta* / c (1 by default): the
  /// gain-margin measurement and the
  /// tests' breaks set it. Throws `Error` once prepare() has measured the
  /// terminals, or for a scale that is not finite or is negative.
  void set_damper_gain_scale(double scale);
  /// Test seam: scales the window gain G_d(c(h / r)) the window's
  /// certificate starts from, so a test can plant a failure at h / r alone.
  void set_window_gain_scale(double scale) {
    window_scale_ = scale;
  }
  /// Test seam modes of the cover's compensation: as the count
  /// decides, kept following although the count fails, or held from the
  /// rest on (the behaviour of the cover's rest outside the chain).
  enum class CompSeam : std::uint8_t { kDecide, kKeep, kHold };
  /// Test seam: the cover's
  /// compensation scaled by `scale` (the rest's included, so the start is
  /// off its steady state by (scale - 1) of the rated draw) in `mode`, so a
  /// test can run the uncertified loop the certificate refused or a held
  /// compensation. Call before prepare().
  void set_cover_comp_seam(double scale, CompSeam mode) {
    comp_scale_ = scale;
    comp_seam_ = mode;
  }
  /// Whether inverter m's cover compensation follows its terminal (it
  /// is held after a failing count; false off the cover).
  [[nodiscard]] bool cover_compensation_follows(std::size_t m) const {
    return on_cover_.at(m) != 0 && comp_live_.at(m) != 0;
  }
  /// The verdict of the loop that runs on the initial
  /// topology at inverter m's node, from the last certificate pass; null
  /// when no pass certified it there (or before prepare()).
  [[nodiscard]] const CertificateVerdict* initial_loop(std::size_t m) const {
    if (initial_loops_.empty()) {
      return nullptr;
    }
    const std::optional<CertificateVerdict>& v = initial_loops_.at(lead_.at(m));
    return v ? &*v : nullptr;
  }

  /// The 3 x 3 block of each inverter
  /// whose terminal is on the passive cover (its stamped tap; decided before
  /// the pattern is built) and, for the loop network only, of
  /// every damped inverter.
  void collect_loop_pattern(emt::detail::PatternBuilder& pb) const override;
  [[nodiscard]] emt::detail::LoopModel* loop_model() override {
    return this;
  }
  [[nodiscard]] std::string_view loop_noun() const override {
    return device_noun();
  }
  void loop_stamp(emt::detail::LoopStamp& s) const override;
  /// The states of the damped inverters'
  /// loop stamps, the damper's five delays per phase and the cover's taps.
  /// Counted per inverter, so the count bounds the mode table from above
  /// when inverters share a terminal (their stamps add to one).
  [[nodiscard]] std::size_t loop_states() const override;
  /// none; the damper's and the cover's
  /// loop admittances are polynomials in w.
  void loop_poles(double /*h_s*/, std::vector<emt::detail::RealPole>& /*out*/) const override {}
  [[nodiscard]] PllTerms pll_terms(std::size_t local, std::complex<double> w) const override;
  [[nodiscard]] ContinuousPll pll_continuous(std::size_t local,
                                             std::complex<double> s) const override;
  [[nodiscard]] std::array<std::complex<double>, 4> pll_poles(std::size_t local) const override;
  [[nodiscard]] std::array<std::complex<double>, 3> pll_pole_points(
      std::size_t local) const override;
  [[nodiscard]] std::vector<double> loop_gains() const override;
  void set_loop_gains(std::span<const double> gains) override;
  [[nodiscard]] std::vector<double> replay_gains(std::size_t event_step) const override;
  std::vector<double> certify_window(emt::detail::LoopNetwork& net, std::size_t first,
                                     std::size_t event_step, unsigned r) override;
  void window_gains(std::size_t k, unsigned r) override;
  /// The window gains certified for (event_step, r) by inverter
  /// (0 for one without a damper), or none.
  [[nodiscard]] const std::vector<double>* window_gains_at(std::size_t event_step,
                                                           unsigned r) const;
  /// Inverter m's damper gain [S] for a damped terminal of step-scale
  /// impedance `c_ohm`; SolverError naming the terminal when c is not finite
  /// and positive.
  [[nodiscard]] double damped_gain_s(std::size_t m, double c_ohm) const;
  /// Inverter m's damper gain [S] in the solves now: the window's inside a
  /// window, else damper_gain_s(m). Unchecked in a release build: the
  /// per-inverter vectors it reads (on_cover_, window_g_s_, damper_g_s_) are
  /// all sized ibrs_.size() by the constructor and never resized, and its
  /// one caller (set_damper_currents) takes m from a loop over
  /// ibrs_.size() or from initialise_one's.
  [[nodiscard]] double gain_in_force_s(std::size_t m) const {
    assert(m < on_cover_.size() && m < window_g_s_.size() && m < damper_g_s_.size());
    return in_window_ && on_cover_[m] == 0 ? window_g_s_[m] : damper_g_s_[m];
  }
  /// The index in the store of the local-th damped inverter (the order of
  /// certified_terminals()).
  [[nodiscard]] std::size_t damped_inverter(std::size_t local) const;
  /// The terminals of the inverters with a damper (G_d > 0); one on
  /// the cover is certified for the report and decides nothing.
  [[nodiscard]] std::vector<std::array<int, 3>> certified_terminals() const override;
  bool certify_topology(emt::detail::LoopNetwork& net, std::size_t first, std::size_t event_step,
                        std::size_t topology) override;
  void time_damper() override;
  [[nodiscard]] double damper_step_wall_s() const override;
  /// The scheduled trip steps of the damped inverters, and the replay
  /// state from them (an inverter scheduled to trip by step k leaves the
  /// loop network at k).
  [[nodiscard]] std::vector<std::size_t> loop_event_steps() const override;
  void set_loop_replay_step(std::optional<std::size_t> k) override;
  void append_loop_state(std::size_t k, std::vector<char>& out) const override;
  [[nodiscard]] bool loop_state_matches(std::size_t k) const override;
  [[nodiscard]] bool loop_changed_at(std::size_t k) const override;
  /// InterfaceReport::unstable_at_rest and its counts (U_0 = N(D_0) + 2 p
  /// and its parts) from the verdict of the loop that runs
  /// on the initial topology, when that verdict found
  /// zeros outside the contour with the damper and without it on proven
  /// counts, and the labels. First throws
  /// `NetlistError` (control::check_lvacm_loop) for an inverter whose
  /// record's low-voltage gain loop bound is at or above 1 at its
  /// terminal's c, then `SolverError` for a covered node whose count does
  /// not prove its loop (check_cover_verdicts).
  void finish_interfaces(std::vector<InterfaceReport>& reports) const override;
  void topology_event(emt::detail::LoopNetwork& net, std::size_t first, std::size_t k,
                      bool scheduled, const std::function<void(std::span<double>)>& solve) override;
  /// One certificate's outcome (prepare() and run-time topologies), for the
  /// tests and the run's report.
  struct CertificateRecord {
    std::size_t inverter;    // index in the store
    std::size_t event_step;  // 0: the initial topology
    double gain_s;           // the gain it was certified with
    bool cover;              // certified with the passive cover
    CertificateVerdict verdict;
    unsigned ratio = 1;  // certified at h / ratio
  };
  [[nodiscard]] const std::vector<CertificateRecord>& certificates() const {
    return certificates_;
  }
  /// Whether inverter m runs on the passive cover.
  [[nodiscard]] bool on_cover(std::size_t m) const {
    return on_cover_.at(m) != 0;
  }
  /// The Nyquist damper's current [A] in inverter m's pending or last
  /// solve's injection.
  [[nodiscard]] const three_phase::Vec3& damper_current_a(std::size_t m) const {
    return s_.at(m).damper_a;
  }
  /// The REGC_A command (Ip, Iq in the frame [pu]) that inverter m's pending
  /// or last solve injects: the pre-step's, the rest's on row 0. The
  /// committed update of the same solve outputs `ip`, `iq` of the probes.
  [[nodiscard]] const control::RegcA::Output& injected_command(std::size_t m) const {
    return s_.at(m).out_injected;
  }
  /// Inverter m's damper gain G_d [S] in force.
  [[nodiscard]] double damper_gain_s(std::size_t m) const {
    return damper_g_s_.at(m);
  }

  [[nodiscard]] std::optional<std::size_t> index_of(std::string_view name) const;
  /// REPC_A's Plant_pref (P) or Qref (Q) of inverter m [pu of its base] from
  /// the next solve. Throws `Error` if m is out of range, the inverter has no
  /// REPC_A, the store is not initialised yet (prepare() sets both to the
  /// initial P0 and Q0, so a value set before it would be lost), or the value
  /// is not finite (naming the inverter and the value).
  void set_plant_pref(std::size_t m, double p_pu);
  void set_qref(std::size_t m, double q_pu);
  /// REEC_B's held Pref of inverter m [pu of its base] from the next solve,
  /// for an inverter without REPC_A (whose Pref is the plant controller's).
  /// Throws `Error` as set_plant_pref() does, except that it refuses an
  /// inverter with REPC_A instead of one without.
  void set_pref_hold(std::size_t m, double p_pu);

 private:
  struct Constants {
    double vpk_v = 0.0;     // peak phase base voltage
    double ipk_a = 0.0;     // peak phase base current
    double s_b_va = 0.0;    // inverter base S_b
    double s_sys_va = 0.0;  // system base of the probes pe, qe, pe_cmd, qe_cmd
    double wb_rad_s = 0.0;  // rated angular frequency
  };
  /// The measured voltages and the command-based powers at one
  /// solve [pu of the inverter base].
  struct Measured {
    double vd_pu = 0.0;
    double vq_pu = 0.0;
    double vt_pu = 0.0;
    double p_cmd_pu = 0.0;
    double q_cmd_pu = 0.0;
    double ip_pu = 0.0;  // the injected command Ip, Iq in the frame (REEC_D's It)
    double iq_pu = 0.0;
  };
  struct State {
    WeccChain::State chain;               // the blocks after the last update
    control::RegcA::Output out_injected;  // the pre-step command the pending solve injects
    WeccChain::Inputs chain_in;           // what the chain stepped on at the last update
    double ip_meas_pu = 0.0;              // the command measure() read at the last update
    double iq_meas_pu = 0.0;
    // The inputs of the update before the last, and the last update's step
    // [s], 0 until an update has run: the pre-step's extrapolation.
    WeccChain::Inputs chain_in_prev;
    double dt_in_s = 0.0;
    control::Pll::State pll;
    double t_last_s = 0.0;
    double cos_t = 1.0;  // cos and sin of the pending solve's angle theta
    double sin_t = 0.0;
    NyquistNullInjection injection;  // the pending solve's samples
    NyquistDamper damper;            // the explicit damper
    three_phase::Vec3 i_inj_a{};     // the currents the pending solve injects
    three_phase::Vec3 damper_a{};    // the Nyquist damper's part of them
    three_phase::Vec3 v_solved_v{};  // the terminal voltages of the last update [V]
    // On the cover, the compensation of the damper's rated draw the pending
    // solve injects beside the command [pu of i_pk, the frame's Ip - j Iq]:
    // the draw at the last measured terminal voltage;
    // zero off the cover.
    std::complex<double> cover_comp_u{};
    // f v_dq [pu] of the last solve the compensation followed; held
    // after a failing count and inside a refine window.
    std::complex<double> cover_fv{};
    // Probe values (pref and qext read chain.pref_pu and chain.qext_pu).
    double pe_pu = 0.0, qe_pu = 0.0, pe_cmd_pu = 0.0, qe_cmd_pu = 0.0;
    double vt_pu = 0.0, freq_pu = 1.0;
    double ip_pu = 0.0, iq_pu = 0.0, ipcmd_pu = 0.0, iqcmd_pu = 0.0;
    double ip_lag_pu = 0.0, iq_lag_pu = 0.0, vterm_filt_pu = 0.0, vterm_meas_pu = 0.0;
    double vd_pu = 0.0, vq_pu = 0.0;
    double frame_rad = 0.0;  // the pending solve's frame angle theta - w_b t [rad]
    // The PLL's frequency deviation one solve before its last [pu].
    double dw_prev_pu = 0.0;
    // Trapezoidal solves since the last CDA pair, saturated at the taper's
    // length.
    std::size_t solves_since_pair = kFrameLeadTaper;
    // The step of the frame lead in force
    // before the last step change, while the taper moves from it; 0 after a
    // CDA pair and once the taper is through.
    double lead_from_s = 0.0;
    double pll_x_pu = 0.0, pll_kp = 0.0, vang_rad = 0.0;
    LimitFlags limits{};
    bool tripped = false;  // see the header comment
  };

  [[nodiscard]] static Constants constants_of(const WeccIbr& g);
  [[nodiscard]] std::complex<double> network_current(std::size_t m, std::complex<double> v1_v,
                                                     bool from_steady_state) const;
  /// Inverter m's damper admittance [S] at the rated frequency on the
  /// zero-sequence-free plane: G y_e, plus G Y_p on the cover.
  [[nodiscard]] std::complex<double> rated_damper_admittance_s(std::size_t m,
                                                               double tan_half) const;
  /// The command's space vector `cmd` [pu of i_pk, Ip - j Iq] plus, on the
  /// cover, the pending solve's compensation of the damper's draw;
  /// off the cover `cmd` unchanged.
  [[nodiscard]] std::complex<double> with_cover_comp(std::size_t m, std::complex<double> cmd) const;
  /// Inverter m at rest at its terminal's phasors v_v [V, peak] with the
  /// command from i_net_a, at the step's tan_half (src/emt/device.hpp
  /// NodePhasors).
  void initialise_one(std::size_t m, std::complex<double> i_net_a,
                      const std::array<std::complex<double>, 3>& v_v, double tan_half);
  /// The pending solve's angle and theta-turned command at time t_s after a
  /// solve of length dt_s.
  [[nodiscard]] std::complex<double> set_angle(std::size_t m, double t_s, double dt_s);
  /// The pending solve's injection from the command; adds the damper's and
  /// the cover's currents set_damper_currents() set.
  void set_injection(std::size_t m, double t_s, double dt_s, emt::detail::Rule rule);
  /// The currents inverter m's damper and, on the cover, its
  /// explicit taps draw in the pending solve: st.damper_a and
  /// cover_drawn_a_[m]. Reads only the damper's and the cover's own state, so
  /// inject() runs it for every inverter before the injections, as one
  /// timed block (time_damper()).
  void set_damper_currents(std::size_t m, emt::detail::Rule rule);
  /// Inverter m's damper and cover after the solve that update() read at
  /// st.v_solved_v: the cover's update and compensation and the
  /// damper's sample. update() runs it for every inverter after
  /// their controls, as one timed block.
  void damper_after_solve(std::size_t m, double t, emt::detail::Rule rule);
  /// Runs `work`; with time_damper() on, adds its wall time to
  /// damper_step_wall_s_.
  template <class Work>
  void damper_work(Work&& work);
  /// The chain's output
  /// at the pending solve, a copy of the committed state stepped over dt_s
  /// with the solve's rule, taps and alternate chain, on the inputs
  /// extrapolated from the last two updates (held on a half step and before
  /// the first update). The committed state does not change.
  /// `t_s` is the pending solve's end time, held or not.
  [[nodiscard]] control::RegcA::Output pre_step(std::size_t m, double t_s, double dt_s,
                                                emt::detail::Rule rule) const;
  /// Inverter m's chain stepped from `from` on `in` over dt_s to t_s by `method`,
  /// with the chain of the parameter change in force and the taps:
  /// the one step that both the pre-step and the committed update take.
  [[nodiscard]] WeccChain::State chain_step(std::size_t m, const WeccChain::State& from,
                                            const WeccChain::Inputs& in, double t_s, double dt_s,
                                            control::wecc::Method method) const;
  /// The spectral norm of J_F, the pre-step's one-step
  /// Jacobian of (Ip, Iq) on v_dq [pu], for inverter m at its rest `rest`
  /// over the run's step.
  [[nodiscard]] double feedthrough_at_rest(std::size_t m, const Measured& rest) const;
  [[nodiscard]] Measured measure(std::size_t m, const three_phase::Vec3& v_v) const;
  /// Vt and the command-based P and Q of the voltage v_dq and
  /// the injected current Ip, Iq in the frame [pu of the inverter base].
  [[nodiscard]] static Measured measured_from(double vd_pu, double vq_pu, double ip_pu,
                                              double iq_pu);
  void step_controls(std::size_t m, const Measured& meas, double t_s, double dt_s,
                     control::wecc::Method method);
  /// The chain's inputs from a measurement and the PLL's frequency.
  [[nodiscard]] static WeccChain::Inputs chain_inputs(const Measured& meas, double freq_pu);
  void step_pll(std::size_t m, double vq_pu, double dt_s, control::wecc::Method method);
  void step_chain(std::size_t m, double t_s, double dt_s, control::wecc::Method method);
  void set_probes(std::size_t m, const three_phase::Vec3& v_v, const Measured& meas);
  /// The checks every reference setter shares, in order: inverter m exists,
  /// it has (`plant_controller`) or lacks a REPC_A, and devices::require_set_point
  /// accepts `v_pu` (`holder` names what holds the value).
  void check_reference_setter(std::size_t m, std::string_view what, double v_pu,
                              std::string_view holder, bool plant_controller) const;
  /// The probes of set_probes that are functions of the terminal voltage and
  /// the measured command and that no control reads (pe, qe, pe_cmd,
  /// qe_cmd, vang).
  void set_terminal_probes(std::size_t m, const three_phase::Vec3& v_v, const Measured& meas);
  /// measure()'s terminal d and q at v_v in the solve's frame, with the
  /// command ip, iq given.
  [[nodiscard]] Measured measured_at(std::size_t m, const three_phase::Vec3& v_v, double ip_pu,
                                     double iq_pu) const;
  /// Inverter m's injection of the pending solve, i_inj_a, into `rhs`.
  void inject_current(std::size_t m, std::span<double> rhs) const;
  /// The delivered pe and qe probes at terminal voltages v_v (set_probes).
  void set_power_probes(std::size_t m, const three_phase::Vec3& v_v);
  [[nodiscard]] std::size_t injector_target(const cyber::Params& p) const;

  std::vector<WeccIbr> ibrs_;
  // Each inverter's lead (the first
  // inverter on its terminal), and for each lead the inverters on its
  // terminal (empty for the others).
  std::vector<std::size_t> lead_;
  std::vector<std::vector<std::size_t>> units_;
  /// The number of inverters on inverter m's terminal, the share's divisor.
  [[nodiscard]] double units_on_terminal(std::size_t m) const {
    return static_cast<double>(units_[lead_[m]].size());
  }
  /// Whether inverter m is the lead of a terminal with a damper (G_d > 0; false
  /// for NaN): the one inverter per node the certificate treats as the terminal.
  [[nodiscard]] bool is_damped_lead(std::size_t m) const {
    return lead_[m] == m && damper_g_s_[m] > 0.0;
  }
  /// The inverters of lead m's terminal in the loop now, and
  /// their total gain of loop_g_s_ (or damper_g_s_ with `in_force`).
  [[nodiscard]] std::size_t units_in_loop(std::size_t m) const;
  [[nodiscard]] double node_gain_s(std::size_t m, bool in_force) const;
  /// Sets the gain of every inverter of lead m's terminal in the loop to an
  /// equal share of the node's gain `g_s` (loop_g_s_, and damper_g_s_ too
  /// with `in_force`).
  void split_node_gain(std::size_t m, double g_s, bool in_force);
  /// The PLL path for lead m's terminal: that of its inverters in the
  /// loop, summed; pll_loop(m) itself for a lone inverter.
  [[nodiscard]] PllLoop node_pll_loop(std::size_t m, double h_s) const;
  /// Sets each damped unit's entry of `g_s` (by inverter) that is not its
  /// terminal's lead, and not on the cover, to its lead's share: the node's
  /// gain is the lead's entry, split equally. Allocates
  /// nothing.
  void fan_out_node_gains(std::span<double> g_s) const;
  std::vector<Constants> c_;
  std::vector<WeccChain> chain_;
  cyber::TapTable<control::kChainSignals> taps_;  // per inverter
  AlternateChains alt_;                           // the parameter changes' chains
  std::vector<control::Pll> pll_;
  std::vector<State> s_;
  std::vector<std::complex<double>> i_pf_a_;  // a-phase phasor phasor_stamp() injected
  std::vector<double> feedthrough_;           // |J_F| per inverter at its rest
  FrameLeadTaper taper_;                      // the frame lead's taper weights
  TripSteps trips_;                           // each inverter's trip step, or none
  bool stamped_ = false;
  bool initialised_ = false;
  // Each inverter's damper gain G_d [S],
  // set by measure_interfaces() from the terminal's c, and its scale.
  std::vector<double> damper_g_s_;
  double damper_scale_ = 1.0;
  bool interfaces_measured_ = false;
  // The certificate's grid and table
  // (built at the first certify_topology), what it found, the gains the
  // loop network stamps (those of the scheduled replay at prepare(), else
  // the gains in force), the scheduled events' re-measures, and the cover.
  // A scheduled re-measure the replay found: the gain it
  // measured and the step it measured at, which a run inside a refinement
  // window takes in place of its fine factorisation's.
  struct Remeasure {
    std::size_t step;
    std::size_t inverter;
    double gain_s;
    double h_s;
  };
  struct Certified {
    std::size_t topology;
    std::vector<double> gains_s;
  };
  std::unique_ptr<DamperCertificate> cert_;
  // The explicit damper's gain the loop
  // network stamps at each terminal (sized at prepare()).
  std::vector<double> term_g_s_;
  std::vector<CertificateRecord> certificates_;
  // Per node lead, the verdict of the loop that runs on
  // the initial topology, from the last certificate pass (the explicit
  // damper's, or the cover's after its compensation was decided); empty for
  // a node no pass certified there. The interface line's rest count is read
  // from it.
  std::vector<std::optional<CertificateVerdict>> initial_loops_;
  double window_scale_ = 1.0;  // set_window_gain_scale
  // Each certified window's gains by inverter, keyed by its event
  // step and ratio; the run's window gains in force and whether a window is.
  struct WindowGains {
    std::size_t step;
    unsigned r;
    std::vector<double> gains_s;
  };
  std::vector<WindowGains> windows_;
  std::vector<double> window_g_s_;
  bool in_window_ = false;
  std::vector<double> loop_g_s_;
  // The stamps cert_ last sampled
  // (loop_g_s_ and on_cover_ then), and per inverter within one topology's
  // certificate: a re-measured gain or a cover decided in a round, stamped
  // after it (NaN and 0: none), and whether the node was re-measured there.
  // Sized by the constructor.
  std::vector<double> sampled_g_s_;
  std::vector<char> sampled_cover_;
  std::vector<double> pending_g_s_;
  std::vector<char> pending_cover_;
  std::vector<char> remeasured_here_;
  std::vector<Remeasure> remeasures_;
  // Each replayed event step's gains in force after
  // its certificate at h, by step; a window at h / r starts its gains from
  // the terminals that hold one there.
  std::vector<std::pair<std::size_t, std::vector<double>>> gains_in_force_;
  std::vector<Certified> certified_;
  std::vector<char> on_cover_;
  // Per node lead, in the last certificate pass: its pin (WeccIbr::cover_pin)
  // kept the explicit damper where the certificate failed, or kept the cover
  // where its count does not prove the loop.
  std::vector<char> pin_overrode_;
  // In the last certificate pass: each covered node whose count does not
  // prove its loop and is not the operating point's own instability (a
  // SolverError at the end of prepare()), and per node lead whether the scalar
  // loop does not hold its covered terminal (unbalanced, reported on the
  // interface line).
  struct CoverFailure {
    std::size_t node;
    std::size_t event_step;
    CertificateVerdict verdict;
    bool comp_follows;  // the running loop's compensation follows the terminal
  };
  std::vector<CoverFailure> cover_failures_;
  std::vector<char> cover_unbalanced_;
  // Per node lead in the last certificate pass: a balanced covered terminal
  // whose proof other terminals' unbalance blocks, at the first topology where
  // it did; `count` 0 for none.
  struct UnbalancedElsewhere {
    std::size_t first_terminal = 0;  // the loop network's terminal index
    std::size_t count = 0;           // the unbalanced terminals there
  };
  std::vector<UnbalancedElsewhere> cover_blocked_;
  std::vector<double> c_ohm_;  // each terminal's c without the cover
  std::vector<PassiveCover> cover_;
  std::vector<three_phase::Vec3> cover_drawn_a_;  // the cover's explicit current in the last solve
  // On the cover, the damper's rated admittance G (y_e + Y_p)(z_0) in pu of
  // i_pk / v_pk, fixed at the rest; zero off the cover.
  std::vector<std::complex<double>> cover_comp_pu_;
  // The compensation's admittance at the step in force (cover_comp_pu_
  // at the run's step, the window's rated draw inside a refine window), and
  // whether it follows the terminal (1) or is held (0, a failing count).
  std::vector<std::complex<double>> cover_comp_now_pu_;
  std::vector<char> comp_live_;
  // The nodes whose compensation a later scheduled
  // topology held after the initial one left it following. The run holds it
  // from the rest, so every later pass starts with it held and certifies
  // that loop. Kept for the whole of prepare() (monotone, which bounds the
  // passes).
  std::vector<char> held_from_rest_;
  CompSeam comp_seam_ = CompSeam::kDecide;  // the test seam's mode
  double comp_scale_ = 1.0;                 // the test seam's scale
  double h_run_s_ = 0.0;                    // the run's step at initialise()
  std::vector<double> solve_buffer_;        // a re-measure's right-hand side, sized at prepare()
  // Per inverter, W = A^-1 U (two columns of n, sized at prepare()),
  // M = (I/g - U^T W)^-1, and whether the correction is in force.
  std::vector<std::vector<double>> trip_w_;
  std::vector<std::array<double, 4>> trip_m_;
  std::vector<char> trip_ready_;
  // Each inverter's scheduled trip step (TripSteps::kNoTrip for
  // none), copied when event_steps() snaps them, before any run-time trip;
  // and the replay's step while prepare() replays the schedule.
  std::vector<std::size_t> scheduled_trip_;
  std::optional<std::size_t> replay_step_;
  [[nodiscard]] bool in_loop(std::size_t m) const;
  double h_s_ = 0.0;  // the run's step, from stamp()
  /// The damper's time unit, the run's step
  /// over kDamperStepUnits, fixed at initialise().
  double damper_unit_s_ = 0.0;
  // Options::time_damper (time_damper()): whether the per-solve damper work
  // is timed, and its sum [s].
  bool time_damper_ = false;
  double damper_step_wall_s_ = 0.0;
  [[nodiscard]] static std::complex<double> cover_admittance(double tan_half);
  [[nodiscard]] PllLoop pll_loop(std::size_t m, double h_s) const;
  /// node_pll_loop with the node's
  /// linearised chains at h_s; Error when ensure_chain_set(h_s) did not build
  /// them. Does not allocate.
  [[nodiscard]] PllLoop certified_pll_loop(std::size_t m, double h_s) const;
  /// Every damped node's units' chains linearised at their rest at
  /// h_s, built once per certificate pass and step (prepare() only).
  void ensure_chain_set(double h_s);
  /// Inverter m's chain at its rest at h_s, with the states its
  /// inputs reach and its command reads.
  [[nodiscard]] ChainLoop chain_loop_of(std::size_t m, double h_s) const;
  struct ChainSet {
    double h_s;
    std::vector<std::vector<ChainLoop>> by_lead;  // each lead's units, in units_ order
  };
  std::vector<ChainSet> chain_sets_;
  /// The flag a unit of node `lead` rests on the edge of, in
  /// the chain sets of the last pass; empty when every rest is inside its
  /// limits and bands.
  [[nodiscard]] std::string_view rest_edge_of(std::size_t lead) const;
  [[nodiscard]] double c_ohm_from(const std::function<void(std::span<double>)>& solve,
                                  std::span<double> b, std::size_t m) const;
  [[nodiscard]] double gain_for(double c_ohm) const;
  /// Inverter m's c in pu of its base: Z_b = v_pk / i_pk.
  [[nodiscard]] double c_pu(std::size_t m) const;
  /// control::check_lvacm_loop of record `p` on inverter m's terminal, at
  /// the c measure_interfaces() kept and the run's step.
  void check_lvacm_loop(std::size_t m, const control::WeccIbrParams& p) const;
  /// NetlistError for a shared terminal whose inverters' summed low-voltage
  /// gain reaches the bound.
  void check_shared_lvacm_loops() const;
  [[nodiscard]] bool certify_replay(emt::detail::LoopNetwork& net, std::size_t first,
                                    std::size_t event_step);
  /// One round of certify_replay on one sample of the network: every node's
  /// verdict, its re-measured gain and its cover left pending. Whether a
  /// cover or a held compensation restarts the pass.
  [[nodiscard]] bool replay_round(emt::detail::LoopNetwork& net, std::size_t first,
                                  std::size_t event_step);
  /// cert_ sampled on `net` at the gains in force, and the
  /// stamps it sampled kept for certify_sampled(). Does not allocate.
  void sample_certificate(const emt::detail::LoopNetwork& net, std::size_t first,
                          bool fresh_allowed);
  /// cert_->certify(), after an Error when the store re-stamped
  /// the loop network since cert_'s last sample(). Does not allocate.
  [[nodiscard]] CertificateVerdict certify_sampled(std::size_t t, const PllLoop& pll,
                                                   double own_g_s, double extra_g_s, bool cover,
                                                   bool fresh_allowed);
  /// Stamps the round's pending re-measured gains (in force when
  /// `in_force`, the run-time path's) and returns how many it stamped.
  std::size_t stamp_pending_gains(std::size_t event_step, double h_s, bool in_force);
  /// The damped nodes with a unit in the loop.
  [[nodiscard]] std::size_t nodes_in_loop() const;
  /// The run-time path's round: every node certified on
  /// one sample (taken on the first node that needs it), a re-measured gain
  /// left pending, and the first node that fails. Does not allocate.
  struct RunTimeFailure {
    std::size_t node;
    CertificateVerdict verdict;
    bool cover;         // failed on the passive cover
    bool comp_follows;  // its running loop's compensation follows the terminal
  };
  [[nodiscard]] std::optional<RunTimeFailure> certify_in_loop_round(
      emt::detail::LoopNetwork& net, std::size_t first,
      const std::function<void(std::span<double>)>& solve);
  /// The SolverError for a node that fails at run-time topology k.
  [[noreturn]] void refuse_run_time(const RunTimeFailure& f, std::size_t k) const;
  /// Node m's units take the passive cover.
  void take_cover(std::size_t m);
  /// Node m's units hold the cover's compensation from the rest on:
  /// the pass starts again.
  void hold_from_rest(std::size_t m);
  /// certify_replay's part for a covered node: files the verdict of the
  /// loop that runs and returns whether a held compensation restarts the
  /// pass.
  [[nodiscard]] bool replay_cover_node(std::size_t t, std::size_t m, std::size_t event_step,
                                       const PllLoop& pll, double own_g_s,
                                       const CertificateVerdict& v);
  /// certify_replay's part for a node with a cover pin (WeccIbr::cover_pin):
  /// null when m has none, else whether the pin moved a node onto the cover.
  [[nodiscard]] std::optional<bool> apply_cover_pin(std::size_t m, bool cover,
                                                    const CertificateVerdict& v);
  /// Whether lead m's node is certified in a window: a damped lead off the
  /// cover with a unit in the loop.
  [[nodiscard]] bool window_active(std::size_t m) const;
  /// Stamps `gains` into loop_g_s_ with the node shares fanned out and
  /// samples `cert` on `net` at them.
  void sample_window_gains(DamperCertificate& cert, const emt::detail::LoopNetwork& net,
                           std::size_t first, std::span<const double> gains, bool fresh_allowed);
  /// certify_window's start: each node's window gain G_d(c(h / r)) from the
  /// admittances `y` into `g`, and each lead's loop slot into `slot`.
  void seed_window_gains(std::size_t first, const std::vector<std::complex<double>>& y,
                         std::vector<double>& g, std::vector<std::size_t>& slot) const;
  /// decides covered node m's compensation from `v`,
  /// its count on `counted`, and returns the count of the loop that then
  /// runs (certified again when the compensation was held here). The
  /// compensation keeps following only where it moves no zero and the loop
  /// is proven stable.
  [[nodiscard]] CertificateVerdict running_cover_verdict(std::size_t t, std::size_t m,
                                                         const PllLoop& counted, double own_g_s,
                                                         const CertificateVerdict& v,
                                                         bool fresh_allowed);
  /// Files a covered node's outcome on its running verdict `v` at prepare().
  void note_cover_verdict(std::size_t m, std::size_t event_step, CoverVerdict outcome,
                          const CertificateVerdict& v, bool comp_follows);
  /// The name of the node lead that holds loop terminal t (prepare()'s
  /// numbering: every damped lead in store order from 0).
  [[nodiscard]] const std::string& terminal_name(std::size_t t) const;
  /// The running loop of node m holds a following compensation.
  [[nodiscard]] bool node_comp_follows(std::size_t m, double h_s) const;
  /// SolverError naming the first covered node of the last pass whose
  /// count does not prove its loop.
  void check_initial_loops() const;
  void check_cover_verdicts() const;
  /// term_g_s_ filled with the y_e
  /// coefficient loop_stamp() puts at each of `net`'s terminals (the loop
  /// gains of the node's units in the loop); Error when `net` holds
  /// terminals this store does not own. Does not allocate.
  [[nodiscard]] std::span<const double> stamped_terminal_gains(const emt::detail::LoopNetwork& net,
                                                               std::size_t first);
  /// The pin of node lead m's units (WeccIbr::cover_pin), which must agree.
  [[nodiscard]] std::optional<bool> node_cover_pin(std::size_t m) const;
  /// Node m's gain re-measured from this topology's c and its
  /// verdict with it; a passing gain is left pending.
  [[nodiscard]] CertificateVerdict remeasured(emt::detail::LoopNetwork& net, std::size_t t,
                                              std::size_t m, std::size_t event_step,
                                              const PllLoop& pll);
  void certify_window_in_loop(emt::detail::LoopNetwork& net, std::size_t first, std::size_t k);
  void certify_in_loop(emt::detail::LoopNetwork& net, std::size_t first, std::size_t k,
                       const std::function<void(std::span<double>)>& solve);
  void cover_stamp_values(emt::detail::Circuit& c) const;
  void cover_after_solve(std::size_t m, const three_phase::Vec3& v_v, emt::detail::Rule rule);
  /// The node of inverter m, on the cover, failed the count with its
  /// compensation: every unit's compensation is held from here on (unless the
  /// test seam keeps it following).
  void hold_cover_comp(std::size_t m);
  /// The compensation's admittance of inverter m at the warped frequency
  /// tan_half = tan(w h / 2): the rated draw G (y_e + Y_p) scaled by
  /// comp_scale_, in pu of i_pk per pu of v_pk.
  [[nodiscard]] std::complex<double> cover_comp(std::size_t m, double tan_half) const;
  /// The compensation's admittance [pu of i_pk per pu of v_pk] of
  /// inverter m on the cover at a step h_s: the rated draw G (y_e + Y_p) at
  /// w_b h_s.
  [[nodiscard]] std::complex<double> cover_comp_at(std::size_t m, double h_s) const;
};

/// The inverter store for `net`'s inverters, or null if it has none.
[[nodiscard]] std::unique_ptr<emt::detail::DeviceStore> make_wecc_ibr_store(const Netlist& net);

}  // namespace dommel::devices
