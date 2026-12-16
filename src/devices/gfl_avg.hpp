#pragma once

// The GFL-AVG averaged grid-following inverter as an
// EMT device: the LCL filter's converter side R_f, L_f and its shunt R_d,
// C_f at the terminal f, the converter's transport delay on the Bergeron
// line's ring (src/emt/delay_ring.hpp), the PLL (control::Pll) and the
// controller chain with the DC link (control::GflChain).
//
// Stamp and source: with T_d >= h the converter voltage of solve n is
// read from ring samples written before it, so the device is a Norton pair
// at f on the zero-sequence-free plane (a three-wire device):
// (g_L + g_C)(I - 1 1^T / 3) in the matrix, constant for the run, and the
// source g_L v_conv(n) + eta_L(n) - eta_C(n), with g_L = 1 / (2 L_s / h +
// R_f) and g_C = 1 / (R_d + h / (2 C_s)) [pu] over the peak bases.
// Every branch quantity is an amplitude-invariant space vector in pu.
//
// The step: inject() reads the delayed index m_d at t - T_d,
// clamps |m_d| at M_max (the physical clamp), forms v_conv = m_d
// sqrt(u_hat) and the branch histories of the solve's rule; update() forms
// i(n) and i_C(n) from the solved terminal voltage, advances the capacitor,
// and then runs the controller: the frame theta = w_b t + the PLL's
// predicted angle, the chain's step on the dq quantities, the PLL's step on
// v_q, and the index m(n) written into the ring at slot n.
//
// The controller is a sampled controller: it runs at every grid solve, on
// the step h it was built with, and holds everywhere else:
// - a CDA event step: both half steps take the branches'
//   backward-Euler companions over h/2, whose g_L and g_C equal the
//   trapezoid's at h, so nothing restamps; the first half step (off grid)
//   reads the ring at t - T_d and writes nothing, and the controller holds
//   there; the second ends on the grid at t_{k+1}, where the controller
//   takes its step of h and writes the ring, as for a line;
// - a zero-length right-limit refresh
// (  dt = 0): no step, refresh_right_limit() does nothing. A sampled
//   controller has no sample at a zero-length step; stepping the chain at
//   dt = 0 would also count a sample in the ride-through release
//   (protection::Element counts samples) that never happened.
//
// The ring holds the index's two stationary components, ceil(T_d / h) + 2
// slots each (as fill_line_store sizes a line's), sized at
// construction for the run's step h: h is the finest step that writes the
// ring on this engine (a CDA half step reads only). It is sized for the
// record's T_d; a parameter change of converter.td_s to a larger T_d' grows
// it to ceil(T_d' / h) + 2 when it is bound at prepare() and prefills it again,
// which changes no value a read takes.
//
// Start: set_steady_state() injects I1, the power-flow
// current at the power-flow voltage (the device is a current source at its
// rest, so its steady-state admittance is none); initialise() takes the
// solved terminal phasor V_f and forms, at the trapezoid's s = j (2/h)
// tan(w h / 2): I_C = Y_C V_f, I = I1 + I_C, V_conv = V_f + Z_RL I, the PLL
// locked on V_f, v_cmd0 = V_conv / D (D the ring's delay operator,
// emt::detail::delay_phasor), the ring prefilled with the past of that
// 60 Hz index, and the chain at rest. A zero-state start is a SolverError.
//
// Errors: the chain's SolverErrors (a collapsing DC link) and a
// non-finite terminal voltage are rethrown as SolverErrors that begin with
// the inverter's name and the time.
//
// Trip (Netlist::trip_gfl_avg, or a relay's run-time trip): at on_event(k)
// the inverter injects no source from the solve after row k on, its states
// and probes freeze, and pe and qe read 0. Its stamp stays (a device never
// restamps): Netlist::trip_gfl_avg requires the breaker that opens at the
// same step (the builder adds it for a gen_trip and for a relayed device),
// so the stamp is left behind an open breaker.
//
// Probes, at the probe's time (pu of the inverter base unless named):
// pe(<i>), qe(<i>) the instantaneous power and reactive power delivered at
// the terminal [pu of sys_base_mva]; vterm(<i>) |v_f|; ip(<i>), iq(<i>) the
// converter current in the PLL frame, i = Ip - j Iq; ipcmd(<i>), iqcmd(<i>)
// the limited commands Ip*, Iq* (the current limiter); freq(<i>) the PLL frequency;
// pll_delta(<i>) the PLL's angle offset [rad]; vd(<i>), vq(<i>) v_f in the
// frame; vdc(<i>) sqrt(u) = v_dc / V_dc0; pconv(<i>) Re(v_conv conj(i));
// md(<i>), mq(<i>) the index m written into the ring; rt_mode(<i>) the
// ride-through state, 0 normal, 1 dip, 2 recover. The controller's probes
// change at grid solves only. dc_trip(<i>) is 1 from the DC undervoltage
// trip's decision on.
//
// Injectors: one tap per control::GflSignal per inverter, stepped
// with the chain once an injector is installed on it (gfl_pll_vq at the
// PLL's input here); a parameter change builds an alternate controller (its
// chain, PLL and T_d) at prepare(), which the bank switches on for its
// window's solves. No controller value enters the stamp, so no window
// restamps, and each window's edges are control-only breakpoints.
//
// DC undervoltage trip (mode "power"): when the chain's element
// completes its count the store asks the engine for a run-time trip
// (internal_trip), which opens the relayed inverter's breaker at the next
// event step; an inverter that is not relayed has no breaker to open, and
// its trip decision is a SolverError naming it.

#include "dommel/cyber/params.hpp"
#include "dommel/errors.hpp"
#include "dommel/netlist.hpp"

#include "control/gfl_chain.hpp"
#include "control/gfl_liveness.hpp"
#include "control/pll.hpp"
#include "cyber/bank.hpp"
#include "cyber/injector.hpp"
#include "cyber/tap_table.hpp"
#include "devices/alternate_list.hpp"
#include "devices/three_phase_math.hpp"
#include "devices/trip_steps.hpp"
#include "emt/circuit.hpp"
#include "emt/device.hpp"
#include "emt/probe_spec.hpp"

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

inline constexpr auto kGflAvgProbeKinds = std::to_array<std::string_view>(
    {"pe", "qe", "vterm", "ip", "iq", "ipcmd", "iqcmd", "freq", "pll_delta", "vd", "vq", "vdc",
     "pconv", "md", "mq", "rt_mode", "dc_trip"});

/// One inverter's controller as a parameter change switches it:
/// the chain and the converter delay in steps, q = T_d / h, that the
/// ring is read at.
struct GflController {
  control::GflChain chain;
  double q_steps = 0.0;
};

/// The alternate controllers of a GFL-AVG store's parameter changes.
class GflAlternates : public AlternateList<GflController> {
 public:
  /// The bytes one parameter change of inverter `inverter` adds through
  /// bind(): its controller, its PLL and, for a T_d change, the ring
  /// of `ring_slots` slots per component it grows to (0 otherwise).
  [[nodiscard]] static std::size_t bytes(std::string_view inverter, std::size_t ring_slots);
  /// The binding of parameter change `p` on inverter `m` (record `gfl`, name
  /// `inverter`, rated frequency `f_hz`, step `h_s`): the changed field's
  /// base value, which inj_x reports, and with `install` the alternate
  /// controller of the changed record (cyber::changed_gfl_params), listed
  /// under `m`, with its switch. `p` passed cyber::check_on_gfl.
  [[nodiscard]] cyber::Binding bind(std::size_t m, const control::GflParams& gfl,
                                    std::string_view inverter, double f_hz, double h_s,
                                    const cyber::Params& p, bool install);
};

class GflAvgStore final : public emt::detail::DeviceStore {
 public:
  /// Every inverter's chain and PLL for the run's step `h_s`; NetlistError
  /// naming the inverter for T_d < h (control::check_gfl_delay) and
  /// for a PLL the record's gains refuse. `relayed` lists the devices whose
  /// breaker a run-time trip opens (Netlist::relayed_devices): the DC
  /// undervoltage trip acts only through it.
  GflAvgStore(std::vector<GflAvg> gfls, double h_s, std::span<const RelayedDevice> relayed);

  void collect_pattern(emt::detail::PatternBuilder& pb) override;
  void stamp(emt::detail::Circuit& c) override;
  void connect_dc_paths(emt::detail::NodeUnionFind& uf) const override;
  void phasor_stamp(emt::detail::PhasorSystem& sys) override;
  void initialise(const emt::detail::Circuit& c, const emt::detail::NodePhasors& p) override;
  void inject(std::span<double> rhs, double t, emt::detail::Rule rule) override;
  void update(std::span<const double> x, double t, emt::detail::Rule rule) override;
  /// The four-stage event step moves the
  /// filter's companion states only, the converter current i and the C_f
  /// voltage v_cap (the backward-Euler h/2 histories read only them).
  /// The converter voltage keeps the pair's second solve's value
  /// (explicit, from the modulation ring and the DC link), and the sampled
  /// controller does not step; a re-solve updates the branches and the
  /// network probes.
  [[nodiscard]] bool takes_restage() const override {
    return true;
  }
  void save_stage(std::size_t slot) override;
  void restage(const emt::detail::StageWeights& w) override;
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
  [[nodiscard]] StepHooks step_hooks() const override {
    return emt::detail::step_hooks_of<GflAvgStore>();
  }
  /// The store has no loop model
  /// at z (its own certificate runs in report mode only), so a network
  /// holding a WECC inverter's explicit damper is refused, naming the
  /// inverter. The converter delay ring is
  /// sized for the run's step h only, so
  /// the refinement's sizing refuses the store too. The loop poles keep the
  /// default refusal.
  [[nodiscard]] std::optional<std::string> loop_refusal(emt::detail::LoopUse use) const override;
  std::vector<std::size_t> event_steps(double h, std::size_t n_steps) override;
  void on_event(std::size_t step) override;
  [[nodiscard]] std::optional<std::size_t> trip_index(std::string_view name) const override {
    return index_of(name);
  }
  void trip_at(std::size_t m, std::size_t k) override;
  [[nodiscard]] const std::size_t* trip_step(std::size_t d) const override {
    return trips_.step(d);
  }
  /// Inverter d's DC undervoltage element completed its count at
  /// the last grid solve and the inverter has not tripped yet.
  [[nodiscard]] std::optional<emt::detail::InternalTrip> internal_trip(
      std::size_t d) const override;
  /// Only DC mode "power" holds the DC undervoltage element.
  [[nodiscard]] bool has_internal_trip(std::size_t d) const override {
    return gfls_.at(d).p.dc.power.has_value();
  }

  /// The perturbation injectors: cyber::check_on_gfl at the initial state; a
  /// parameter change builds its alternate controller, a tap its slot.
  [[nodiscard]] std::optional<std::size_t> injector_bytes(const cyber::Params& p,
                                                          const cyber::Grid& g) const override;
  cyber::Binding bind_injector(const cyber::Params& p, bool install) override;
  void clear_injectors() override;

  [[nodiscard]] std::optional<std::size_t> index_of(std::string_view name) const;
  /// The outer loops' references P_ref (mode "p") and Q_ref (mode "q") of
  /// inverter m [pu of its base] from the next grid solve, and the DC
  /// source's available power P_av (mode "power"; p_dc = eta P_av).
  /// Error for m out of range, before initialise(), or a value that
  /// is not finite. Allocation-free.
  void set_p_ref(std::size_t m, double p_pu);
  void set_q_ref(std::size_t m, double q_pu);
  void set_available_power(std::size_t m, double p_pu);

 private:
  using Phasor = std::complex<double>;
  struct Constants {
    double vpk_v = 0.0;     // peak phase base voltage
    double ipk_a = 0.0;     // peak phase base current
    double s_b_va = 0.0;    // inverter base S_b
    double s_sys_va = 0.0;  // system base of pe and qe
    double wb_rad_s = 0.0;  // rated angular frequency
    double ls = 0.0;        // L_s = X_f / w_b [pu s]
    double cs = 0.0;        // C_s = B_f / w_b [pu s]
    double g_l = 0.0;       // 1 / (2 L_s / h + R_f) [pu]
    double g_c = 0.0;       // 1 / (R_d + h / (2 C_s)) [pu]
    double k_l = 0.0;       // 2 L_s / h - R_f, the trapezoid's history factor
    double two_l_h = 0.0;   // 2 L_s / h, backward Euler's over h/2
    double k_c = 0.0;       // h / (2 C_s)
  };
  /// The branches at the last solve, stationary space vectors [pu].
  struct Branches {
    Phasor i;       // converter current, c to f
    Phasor i_c;     // R_d-C_f branch current, f to the floating star
    Phasor v_cap;   // C_f voltage
    Phasor v_f;     // terminal voltage
    Phasor v_conv;  // converter voltage applied at the solve
  };
  /// What inject() set for the pending solve.
  struct Pending {
    Phasor v_conv;
    Phasor eta_l;
    Phasor eta_c;
    bool physical_bound = false;
  };
  struct State {
    Branches b;
    Pending pend;
    // i and v_cap at x_n and at a four-stage step's stages.
    std::array<Phasor, emt::detail::kEventSlots> i_stage{}, v_cap_stage{};
    control::GflChainState chain;
    control::Pll::State pll;
    bool tripped = false;
    bool trip_asked = false;   // the DC undervoltage element decided
    double trip_vdc_pu = 0.0;  // the measured sqrt(u_m) the element completed on
    // Probe values.
    double pe_pu = 0.0, qe_pu = 0.0, vterm_pu = 0.0, ip_pu = 0.0, iq_pu = 0.0;
    double ipcmd_pu = 0.0, iqcmd_pu = 0.0, freq_pu = 1.0, vd_pu = 0.0, vq_pu = 0.0;
    double vdc_pu = 1.0, pconv_pu = 0.0, md_pu = 0.0, mq_pu = 0.0, rt_mode = 0.0;
    double dc_trip = 0.0;
    // Switch flags, in emt::detail::kGflTraceFlagKinds' order.
    std::array<double, emt::detail::kGflTraceFlagKinds.size()> flags{};
  };
  /// The ring of the index's stationary components.
  struct Ring {
    std::vector<double> a, b;
  };

  [[nodiscard]] static Constants constants_of(const GflAvg& g, double h_s);
  [[nodiscard]] Phasor network_current(std::size_t m, Phasor v1_v, bool from_steady_state) const;
  void initialise_one(std::size_t m, Phasor i_net_a, const std::array<Phasor, 3>& v_v,
                      const emt::detail::NodePhasors& p);
  void prefill_ring(std::size_t m);
  /// Inverter m's ring holds at least ceil(q) + 2 slots per
  /// component, prefilled again when it grows. prepare() only.
  void grow_ring(std::size_t m, double q_steps);
  void set_pending(std::size_t m, double t_s, emt::detail::Rule rule);
  void step_branches(std::size_t m, Phasor v_f, emt::detail::Rule rule);
  /// The pending solve's histories under backward Euler over h/2 from the
  /// branch states.
  void set_half_step_histories(std::size_t m);
  /// The Norton current of inverter m's pending solve into `rhs`.
  void inject_pending(std::size_t m, std::span<double> rhs) const;
  void step_controller(std::size_t m, double t_s);
  /// The chain's DC undervoltage decision of inverter m at t_s.
  void ask_trip(std::size_t m, double t_s, double vdc_m_pu);
  /// The switch flags of inverter m after the step that produced `o`.
  void set_flags(std::size_t m, const control::GflChainOutput& o);
  [[nodiscard]] std::size_t injector_target(const cyber::Params& p) const;
  void set_network_probes(std::size_t m, const three_phase::Vec3& v_v);
  void require_set_point(std::size_t m, std::string_view what, double v_pu) const;
  [[noreturn]] void rethrow_named(std::size_t m, double t_s, const SolverError& e) const;

  std::vector<GflAvg> gfls_;
  double h_s_;
  std::vector<Constants> c_;
  std::vector<GflController> ctl_;  // the record's controllers
  std::vector<control::Pll> pll_;
  std::vector<Ring> ring_;
  std::vector<Phasor> m_s0_;   // the start's 60 Hz index, the ring's prefill
  double omega_h_ = 0.0;       // its phase advance per step
  std::vector<char> breaker_;  // per inverter: relayed, so a run-time trip opens its breaker
  cyber::TapTable<control::kGflSignals> taps_;  // per inverter
  GflAlternates alt_;                           // the parameter changes' controllers
  std::vector<State> s_;
  std::vector<Phasor> i_pf_a_;  // a-phase phasor phasor_stamp() injected
  TripSteps trips_;
  bool stamped_ = false;
  bool initialised_ = false;
};

/// The GFL-AVG store for `net`'s inverters at step `h_s`, or null if it has
/// none.
[[nodiscard]] std::unique_ptr<emt::detail::DeviceStore> make_gfl_avg_store(const Netlist& net,
                                                                           double h_s);

}  // namespace dommel::devices
