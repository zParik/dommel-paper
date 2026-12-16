#pragma once

// The controller of the GFL-AVG inverter and its DC side:
// the outer control,
// the current limiter, the ride-through block, the DC link, the inner
// current loop and the modulator's index with its clamp, stepped once per
// grid solve after the solve. The PLL, the delay ring and the branch
// companions are the device store's. GflChain holds the
// parameters and the step functions (const); GflChainState holds every
// state, so a store keeps one of each per inverter in arrays. Every block
// is a primitive of control/wecc_blocks.hpp. Nothing here allocates after
// construction, and the only elementary functions per step are sqrt
// (correctly rounded by IEEE 754) through util::magnitude and of u; sin and
// cos run at construction only (tan A_min and tan A_max).
//
// Signal taps: step() takes one tap per control::GflSignal,
// or none, and applies each where control/gfl_liveness.hpp's table names
// (gfl_pll_vq is the store's, at the PLL). GflChainState::x keeps every
// signal before its tap: the inj_x probe and the samples a delay or a
// replay reads.

#include "dommel/control/params.hpp"

#include "control/gfl_liveness.hpp"
#include "control/wecc_blocks.hpp"
#include "cyber/tap.hpp"
#include "protection/element.hpp"

#include <array>
#include <complex>
#include <cstdint>
#include <optional>
#include <span>
#include <string_view>

namespace dommel::control {

using Phasor = std::complex<double>;

/// `m` with its magnitude clamped at `limit`, its direction kept, and
/// whether the clamp bound (the controller's M_set before the ring,
/// the physical M_max at the read).
struct ClampedIndex {
  Phasor m;
  bool bound = false;
};
[[nodiscard]] ClampedIndex clamp_magnitude(Phasor m, double limit);

/// The limited current commands and whether a limit bound.
struct CurrentCommands {
  double ip = 0.0;
  double iq = 0.0;
  bool bound = false;
};

/// per-axis bounds, then I_max with `priority`.
[[nodiscard]] CurrentCommands limit_currents(const GflLimiterParams& l, double ip_free,
                                             double iq_free, GflPriority priority);

/// The inner current loop and the modulator.
class GflInnerLoop {
 public:
  struct State {
    wecc::LagState im_d, im_q;  ///< the current measurement lag T_im, per axis
    wecc::LagState ff_d, ff_q;  ///< the feedforward lag T_ff, per axis
    wecc::PiState x_d, x_q;     ///< the PI, per axis
  };
  struct Output {
    Phasor m;                 ///< the modulation index into the ring
    bool mset_bound = false;  ///< the M_set clamp bound on the step's command
    bool held = false;        ///< the integrator held (conditional integration)
  };

  /// Parameters as control::check_gfl_params accepts them; `h_s` > 0.
  GflInnerLoop(const GflCurrentParams& p, double m_set, double h_s);

  /// At rest at the converter current `i0`, terminal voltage `v0` and
  /// command `v_cmd0` (dq): the lags at their inputs and x such that e = 0
  /// gives v_cmd0.
  [[nodiscard]] State at_rest(Phasor i0, Phasor v0, Phasor v_cmd0) const;

  /// One step: reference `i_ref`, converter current `i`, terminal voltage
  /// `v` (dq), sqrt of the measured u, and whether the physical clamp bound
  /// at this step's read.
  [[nodiscard]] Output step(State& s, Phasor i_ref, Phasor i, Phasor v, double sqrt_um,
                            bool physical_bound) const;

 private:
  [[nodiscard]] Phasor command(Phasor e, Phasor x, Phasor ff, Phasor i) const;

  GflCurrentParams p_;
  double m_set_;
  double h_s_;
};

/// The ride-through block's state.
enum class RideThroughMode : std::uint8_t { Normal, Dip, Recover };

/// The operating point a start needs, in the PLL frame: the
/// terminal voltage, the converter current, the terminal current into the
/// grid, the command v_cmd0 = V_conv0 / H_d and p_conv0 = Re(V_conv0
/// conj(i0)).
struct GflRest {
  Phasor v0;
  Phasor i0;
  Phasor it0;
  Phasor v_cmd0;
  double p_conv0 = 0.0;
};

/// The outer control's limits that bound at the last step, for the fidelity
/// trace's switch flags: the d and q
/// outer PIs' output limits (wecc::pi_limited; in a dip the q axis's is the
/// dip's own Iq* clamp, because the ride-through rule replaces the PI's
/// output) and the [tan A_min, tan A_max] clamp
/// of mode "pf".
struct GflOuterLimits {
  bool d = false;
  bool q = false;
  bool tan = false;
};

/// Every state of one inverter's chain.
struct GflChainState {
  GflInnerLoop::State inner;
  wecc::LagState p_m, q_m;   ///< the P_m and Q_m lags
  wecc::LagState vdc_m;      ///< the v_dc,m lag (mode "vdc")
  wecc::PiState pi_d, pi_q;  ///< the outer PIs
  double u = 1.0;            ///< (v_dc / V_dc0)^2 at the last step
  double u_prev = 1.0;       ///< u one step earlier
  double p_av = 0.0;         ///< the DC source's available power P_av
  double dp_prev = 0.0;      ///< p_dc - p_conv at the last step
  /// The chopper's switch, decided at the last step and held over the
  /// next; false at rest and without a chopper.
  bool chopper_on = false;
  double e_ch = 0.0;  ///< The energy the chopper dissipated since rest [pu s on S_b]
  double p_ref = 0.0, q_ref = 0.0, vdc_ref = 1.0;
  double tan_a = 0.0;  ///< Q* / P_m in mode "pf", before the [A_min, A_max] clamp
  /// Which outer limits bound at the last step.
  GflOuterLimits outer_bound;
  RideThroughMode mode = RideThroughMode::Normal;
  std::optional<protection::Element> release;  ///< V_m > V_rt2 for T_hold
  std::optional<protection::Element> dc_uv;    ///< sqrt(u_m) < V_uv for T_uv
  double v_pre = 0.0, iq_pre = 0.0;            ///< latched at a dip's entry
  double vm_prev = 0.0;                        ///< V_m one step earlier
  double ip_prev = 0.0, iq_prev = 0.0;         ///< the limited commands one step earlier
  /// Every signal of control::GflSignal before its tap at the last step (at
  /// rest after at_rest()); gfl_pll_vq's is the store's to write.
  std::array<double, kGflSignals> x{};
};

/// The inputs of one step after solve n, dq in the PLL frame.
struct GflChainInputs {
  Phasor i;                     ///< the converter current
  Phasor v;                     ///< the terminal voltage at f
  Phasor it;                    ///< the terminal current into the grid
  double p_conv;                ///< Re(v_conv conj(i)) with the applied v_conv
  bool physical_bound = false;  ///< the M_max clamp bound at this step's read
};

/// The slow part of one step: what the outer control,
/// the limiter, the ride-through and the DC link give, before the inner loop.
struct GflSlowOutput {
  Phasor i_ref;       ///< Ip* - j Iq* after the gfl_ipcmd and gfl_iqcmd taps
  CurrentCommands c;  ///< the limiter's Ip*, Iq* before those taps
  RideThroughMode mode = RideThroughMode::Normal;
  bool dc_trip = false;  ///< the DC undervoltage element completed its count
  double vdc_m = 1.0;    ///< the measured sqrt(u_m) after its tap
};

struct GflChainOutput {
  Phasor m;  ///< the modulation index into the ring, after its tap
  CurrentCommands i_ref;
  GflInnerLoop::Output inner;
  RideThroughMode mode = RideThroughMode::Normal;
  bool dc_trip = false;  ///< the DC undervoltage element completed its count
  double vdc_m = 1.0;    ///< the measured sqrt(u_m) the element sampled, after its tap
};

class GflChain {
 public:
  /// `p` as control::check_gfl_params accepts it; `h_s` > 0, the step the
  /// chain runs at.
  GflChain(const GflParams& p, double h_s);

  /// The rest state at `r`; SolverError beginning with `who` for a
  /// point the limiter or a clamp would change, or mode "pf" at p0 <= 0 or
  /// an angle outside [A_min, A_max].
  [[nodiscard]] GflChainState at_rest(const GflRest& r, std::string_view who) const;

  /// One step after the solve. `taps`: empty, or one per
  /// control::GflSignal (`Error` otherwise), applied at the tap points.
  [[nodiscard]] GflChainOutput step(GflChainState& s, const GflChainInputs& in,
                                    std::span<const cyber::Tap> taps = {}) const;

  /// The step of the RMS form, the slow part of step() alone.
  /// The fast subsystem (the inner loop, T_im, T_ff, T_d, the modulator) is at
  /// its quasi-steady state i = i*, so its states and taps are not stepped;
  /// `in.i` and `in.physical_bound` are not read.
  [[nodiscard]] GflSlowOutput step_qss(GflChainState& s, const GflChainInputs& in,
                                       std::span<const cyber::Tap> taps = {}) const;

  /// The store's sqrt(u_hat) for the next solve: sqrt(2 u(n) - u(n-1)) in
  /// mode "power", 1 in mode "ideal".
  [[nodiscard]] double predicted_sqrt_u(const GflChainState& s) const;

  [[nodiscard]] const GflParams& params() const {
    return p_;
  }

 private:
  /// The step's measurements after their taps.
  struct Seen {
    double vm = 0.0;
    double sqrt_um = 1.0;
  };
  /// The DC link.
  void step_dc(GflChainState& s, double p_conv) const;
  /// The chopper's hysteresis on the measured sqrt(u_m) of this step.
  void step_chopper(GflChainState& s, double sqrt_um) const;
  /// The first five parts of the step: measurements, the DC link, its element,
  /// the ride-through, the outer control and the limiter, with their taps.
  [[nodiscard]] GflSlowOutput step_slow(GflChainState& s, const GflChainInputs& in,
                                        std::span<const cyber::Tap> taps) const;
  void step_ride_through(GflChainState& s, double vm) const;
  [[nodiscard]] double d_free(GflChainState& s, bool frozen, double sqrt_um,
                              std::span<const cyber::Tap> taps) const;
  [[nodiscard]] double q_free(GflChainState& s, bool frozen,
                              std::span<const cyber::Tap> taps) const;
  [[nodiscard]] CurrentCommands outer(GflChainState& s, Seen seen,
                                      std::span<const cyber::Tap> taps) const;
  /// The P and Q lags on the tapped instantaneous P and Q, and V_m.
  void measure(GflChainState& s, const GflChainInputs& in, std::span<const cyber::Tap> taps) const;
  void check_rest(const GflRest& r, std::string_view who) const;

  GflParams p_;
  double h_s_;
  wecc::Limits d_bounds_, q_bounds_;
  GflInnerLoop inner_;
  std::size_t release_samples_ = 1;
  std::size_t dc_uv_samples_ = 1;
  double tan_min_ = 0.0, tan_max_ = 0.0;  ///< tan A_min, tan A_max in mode "pf"
};

}  // namespace dommel::control
