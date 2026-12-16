#pragma once

// ZIP / constant-power load: a Norton-injection device (src/emt/device.hpp)
// that draws current from the instantaneous space-vector of its three
// terminal voltages.
//
// Per unit on ZipLoadParams::base_mva, at v = 1 pu (the rated peak phase
// voltage v0 = sqrt(2/3) vbase_kv 1e3):
//   S(v) = P0 (pz v^2 + pi v + pp) + j Q0 (qz v^2 + qi v + qp),  v < v_break:
//          [value at v_break] * (v / v_break)^2  (constant impedance,
//          value-continuous at the break, PSS/E PQBRAK convention)
// `v` is the filtered magnitude of the space vector
//   Vsv(t) = (2/3) (va(t) + a vb(t) + a^2 vc(t)),  a = e^{j 2pi/3},
// a first-order lag T = 1/f_hz (PSS/E's usual assumption: within one cycle),
// discretised by the trapezoidal rule with dt = t - t_last (so a CDA half
// step, whose dt is h/2, still integrates correctly -- there is no
// consistency requirement forcing backward Euler, because unlike an
// inductor or capacitor this filter state is not tied to any conductance
// stamped in the network matrix; the GENROU rotor states are the same way).
// The target current -- the current the load actually draws, node to
// ground -- is the space vector
//   Isv(t) = ipk * conj(S(v)) / v * e^{j theta(t)},  ipk = 2 base_mva 1e6 /
//            (3 v0),
// theta(t) the instantaneous angle of Vsv(t), mapped to abc by the inverse
// transform ia = Re(Isv), ib = Re(Isv a^2), ic = Re(Isv a). Below the
// filter's smallest useful magnitude (zip_law.hpp kZipMinPu) the target current is 0
// (avoids a division by ~0 during a de-energised start).
//
// Prediction: inject() runs before its solve, so theta(t) is predicted from
// the last known terminal voltages (at t_last), rotated forward by the
// load's own nominal angular frequency omega = 2 pi f_hz: Vsv_pred(t) =
// Vsv(t_last) * e^{j omega (t - t_last)}. Zero-order hold (no rotation)
// would leave a *persistent* phase lag of omega * dt at every step -- not a
// transient that settles, since the terminal keeps rotating -- large enough
// (about 1 degree at 60 Hz and 50 us) to miss the "at nominal voltage,
// within 1e-6 pu" gate by several orders of magnitude (the resulting power
// error is of order Q0 * omega * dt). Rotating by the exact nominal omega
// instead makes the prediction exact (to rounding) whenever the terminal
// truly rotates at f_hz, which every gate test here drives it at; a genuine
// frequency excursion (unmodelled here) would leave a residual error of
// order (df/f) * omega * dt, the same order the zero-order-hold error was,
// but only during the excursion rather than always.
//
// Network interface (a real-only helper conductance plus a plain current
// correction would inject the correction with the wrong sign -- rhs holds
// current *into* the node, so a drawn (consumed) current must enter rhs
// negated; the wrong sign makes the device a net source instead of a load,
// invisible to a test that pins the terminal voltage with an ideal source,
// which absorbs the sign error without changing v -- and that interface
// would also settle slowly (tens of ms) through an inductive line even for
// a pure constant-Z split, because a *real-only* companion cannot represent
// a lagging or leading load's reactive part at all, leaving the whole of Q
// to a one-step-old predicted correction). The companion is the load's own
// rated admittance Y0 = conj(P0 + j Q0) * ipk / v0, split as:
//  - a real conductance g0 = Re(Y0) = P0 * ipk / v0, stamped directly
//    (frequency-independent, like a plain resistor);
//  - if Q0 != 0, a parallel reactive branch -- an inductor for Q0 > 0
//    (lagging, negative susceptance), a capacitor for Q0 < 0 (leading,
//    positive susceptance) -- with its own trapezoidal companion exactly
//    like the netlist's own InductorStore/CapacitorStore (conductance g_x
//    in parallel with a history source, Rule-dependent history, unchanged
//    conductance on a CDA half step), sized so *its discrete steady-state
//    admittance at f_hz* equals Im(Y0) exactly: g_x = tan(omega h / 2) * Q0
//    * ipk / v0 for an inductor, g_x = -Q0 * ipk / v0 / tan(omega h / 2)
//    for a capacitor (the same s = j (2/h) tan(omega h / 2) warping every
//    other companion in this engine uses).
// A series R-L Norton equivalent (matching Y0 as an impedance rather than
// two parallel branches) was tried and rejected: it has a resonance at the
// Nyquist frequency that the parallel form does not.
// This pair reproduces the rated (v = 1, any ZIP split whose coefficients
// sum to 1 -- the conventional case) operating point *exactly*, with no
// correction current at all: only the departure of the actual ZIP law from
// that rated admittance needs a correction,
//   dI(t) = ipk [conj(S(v))/v - conj(S0) v] e^{j theta(t)},
// zero at v = 1 in the conventional case, mapped to abc and entered into
// rhs *negated* (rhs holds current sourced into the node; the load draws
// dI, so it contributes -dI). The correction does not depend on the
// solve's Rule (unlike the reactive branch's own history): it is not
// itself an energy-storage state, so it needs no Rule-dependent history.
//
// Consequence of the reactive branch for P- and I-type splits: unlike a pure constant-impedance
// split, where the correction is 0 for every v and the reactive branch alone is exactly the load, a
// P- or I-type load's correction current is genuinely nonzero away from v = 1, so the *physical*
// parallel inductor (Q0 > 0) still has to carry whatever DC (non-oscillating) component the
// correction's own transient leaves behind after a disturbance -- an inductor's current cannot
// jump, so any such DC offset decays only with the time constant of the loop it is part of, tau ~=
// (X_load + X_line) / (omega R_line).
// This is expected, not a bug:
// it is a direct consequence of representing the load's reactive part as a
// real inductor rather than an idealised, instantaneous admittance, and it
// means a real (non-pure-Z) ZIP load can show a multi-second DC current
// offset after a fault or switching event on a weakly resistive feeder.
//
// phasor_stamp() (set_steady_state() only) does *not* stamp this same
// companion. It instead stamps a plain (undiscretised --
// this is a linear phasor solve, not a real-time companion, so no
// s = j (2/h) tan(wh/2) warping applies) admittance
//   Y_pf = ipk conj(S(v_pf)) / (v0 v_pf^2),
// linearised at the load's power-flow terminal voltage magnitude
// ZipLoadParams::v_pf_pu (default 1, reproducing the rated-point Y0 above
// when the coefficients sum to 1) instead of always at v = 1, with *no*
// extra injection: Y_pf alone reproduces S(v_pf) exactly whenever the
// network's own solved magnitude at this bus comes out to v_pf (the same
// linearise-at-the-known-operating-point technique the constant-impedance
// load builder already uses, Z = |V0|^2/conj(S0) from the power flow).
// initialise()/inject() are unchanged: they already reconstruct the exact
// ZIP target current from *whatever* terminal phasor phasor_stamp's solve
// produces (the correction formula above is, by construction, the exact
// target minus Y0's own response, for any v -- it does not know or care
// how that v was obtained), so improving the phasor solve's own accuracy
// is the whole point. Stamping Y0 plus a fixed-angle-reference residual
// ("evaluated at v = 1 pu, a-phase reference angle 0") would start the 9-bus
// ZIP flat-start case at the *rated* operating point rather than its actual
// power-flow one, leaving a 5e-4 pu speed offset the governors' droop then
// holds indefinitely; using v_pf_pu removes that.
//
// Probes (Simulator::probe): ia(<L>)/ib(<L>)/ic(<L>) the phase currents
// (drawn, node to ground) [A]; pe(<L>)/qe(<L>) the instantaneous terminal
// power and reactive power drawn (pq theory: sum_k v_k i_k and
// ((vb - vc) ia + (vc - va) ib + (va - vb) ic)/sqrt(3)) [pu on base_mva];
// vf(<L>) the filtered |Vsv| [pu].

#include "dommel/netlist.hpp"

#include "emt/circuit.hpp"
#include "emt/device.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::devices {

/// Every ZIP load of a netlist (one DeviceStore kind).
class ZipLoadStore final : public emt::detail::DeviceStore {
 public:
  /// `h` sizes the reactive branch's discrete-exact companion (it needs
  /// tan(omega h / 2)); the |V| filter itself integrates with
  /// dt = t - t_last (see update()), not a fixed h.
  ZipLoadStore(std::vector<ZipLoad> loads, double h);

  void collect_pattern(emt::detail::PatternBuilder& pb) override;
  void stamp(emt::detail::Circuit& c) override;
  void connect_dc_paths(emt::detail::NodeUnionFind& uf) const override;
  void phasor_stamp(emt::detail::PhasorSystem& sys) override;
  void initialise(const emt::detail::Circuit& c, const emt::detail::NodePhasors& p) override;
  void inject(std::span<double> rhs, double t, emt::detail::Rule rule) override;
  void update(std::span<const double> x, double t, emt::detail::Rule rule) override;
  /// The four-stage event step moves the
  /// reactive branch's companion state only (an inductor's current ix, a
  /// capacitor's voltage, the terminal's); the constant-power correction
  /// keeps the pair's second solve's value, and so do the |V| filter and
  /// t_last. A re-solve updates ix, i, pe, qe and the last voltage.
  /// nothing; the reactive branch's gx is
  /// set from its susceptance at w0 with tan(w0 h / 2), so it is exact at
  /// w0 already.
  void set_companion_step(double /*h_c_s*/) override {}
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
  /// A constant-power or constant-current
  /// load has no loop model at z; the sizing refuses it by name.
  [[nodiscard]] std::optional<std::string> loop_refusal(emt::detail::LoopUse use) const override {
    if (use == emt::detail::LoopUse::States) {
      return "refine = \"auto\": ZIP load '" + loads_.front().name +
             "' has no loop model, so its network cannot be sized";
    }
    return DeviceStore::loop_refusal(use);
  }
  [[nodiscard]] std::string_view device_noun() const override {
    return "load";
  }
  [[nodiscard]] StepHooks step_hooks() const override {
    return emt::detail::step_hooks_of<ZipLoadStore>();
  }

  [[nodiscard]] std::size_t size() const {
    return loads_.size();
  }

 private:
  /// The rated companion's reactive branch, if any (Q0 == 0: None).
  enum class Reactive : std::uint8_t { None, Inductor, Capacitor };

  /// Constants of one load (SI network side; the ZIP shares and v_break stay
  /// in ZipLoadParams, read from `loads_` directly since the per-step loop
  /// only touches them once each).
  struct Constants {
    double v0 = 0.0;      // rated peak phase (line-to-neutral) voltage [V]
    double ipk = 0.0;     // 2 base_mva 1e6 / (3 v0) [A]
    double s_base = 0.0;  // base_mva 1e6 [VA], for the pe/qe probes
    double tau = 0.0;     // |V| filter time constant T = 1 / f_hz [s]
    double omega = 0.0;   // 2 pi f_hz [rad/s], for the rotating prediction
    double g0 = 0.0;      // Re(Y0) = P0 ipk / v0 [S], stamped directly
    Reactive reactive = Reactive::None;
    double gx = 0.0;  // the reactive branch's own trapezoidal companion conductance [S]
  };

  /// State of one load.
  struct State {
    double va = 0.0, vb = 0.0, vc = 0.0;  // last known/solved terminal voltages [V]
    double vf = 0.0, m_prev = 0.0;        // filtered |Vsv| and previous sample [pu]
    double t_last = 0.0;                  // time of the last update() (0 at initialise())
    std::array<double, 3> ix{};           // reactive branch's own current (node to ground) [A]
    std::array<double, 3> ihx{};          // reactive branch's history source [A]
    std::array<double, 3> corr{};         // non-rated-Y0 correction current from inject() [A]
    std::array<double, 3> i{};            // reported/actual phase current drawn [A]
    double pe = 0.0, qe = 0.0;            // instantaneous power probes [pu on base_mva]
    // (va, vb, vc) and ix at x_n and at a four-stage step's stages.
    std::array<std::array<double, 3>, emt::detail::kEventSlots> v_stage{}, ix_stage{};
  };

  /// i, pe and qe from the solved terminal voltages v (and ix from the
  /// reactive branch's history), as update() sets them.
  void set_currents(std::size_t d, const std::array<double, 3>& v);

  std::vector<ZipLoad> loads_;
  std::vector<Constants> c_;
  std::vector<State> s_;
  // Each phase's conductance-to-ground slots (a,a),(a,gnd),(gnd,a),(gnd,gnd)
  // from conductance_slots(); the ground entries are -1 and skipped by
  // add_conductance()/add_value().
  std::vector<std::array<emt::detail::Slots, 3>> slot_;
};

/// The ZIP load store for `net`'s loads at step `h`, or null if it has none.
[[nodiscard]] std::unique_ptr<emt::detail::DeviceStore> make_zip_load_store(const Netlist& net,
                                                                            double h);

}  // namespace dommel::devices
