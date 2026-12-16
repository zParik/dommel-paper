#pragma once

// The refinement policy: from each mode a
// switching excites, the ratio r and the window an event needs, the
// routing of a mode the rule cannot afford, and the windows a schedule of
// events produces. Pure but for the levels of an entry the PLL paths move:
// multiplications, comparisons and repeated
// squaring only, so every platform takes the same decision.

#include "dommel/emt/event_step.hpp"
#include "dommel/emt/refine.hpp"

#include "emt/mode_finder.hpp"

#include <complex>
#include <cstddef>
#include <functional>
#include <span>
#include <utility>
#include <vector>

namespace dommel::emt::detail {

/// The policy constants of the refinement sizing, each with its derivation.
struct PolicyConstants {
  // Admissible drift, a factor 2.58 below the score's first failure.
  double phi_a_rad = 2.5;
  double eta = 0.1;                  // negligibility fraction of b_acc
  double beta = 0.5;                 // the ring peak's share of b_acc
  unsigned r_cap = kMaxRefineRatio;  // the largest ratio the run takes
  /// Options::refine_r_cap: every window's ratio after the replay is at most
  /// this (1 runs every window at h through the refined path).
  unsigned window_cap = kMaxRefineRatio;
  double kappa = 2.0;          // extra solves at most kappa times the run's steps
  int m_max = 4;               // the finest level of the fidelity score
  double b_acc = 1.0 / 480.0;  // the refinement's accuracy tolerance [Hz or pu]
  /// The run's event step (Options::event_step, set by prepare()): it sizes a
  /// rectified ring with that step's birth and stretch terms.
  EventStep event_step = EventStep::FourStage;
};

/// One ring of an entry the PLL paths
/// move: its root of the run's loop D_h at h and its limit s_inf on the
/// plant without dampers [1/s].
struct LoopRing {
  std::complex<double> s_h;
  std::complex<double> s_inf;
};

/// A moved entry's rings at h / r [1/s], one per LoopRing in
/// its order, for r a power of two from 2 to r_cap. It reads the run's loop
/// at h / r (prepare() work, which may allocate), so size_event() is pure
/// only for entries without it.
using RingLevels = std::function<std::vector<std::complex<double>>(unsigned)>;

/// One counted mode of an event's post-event topology, with its excitation.
struct ExcitedMode {
  Mode mode;                   // at the run's step h
  double ga_over_b = 0.0;      // max over scored probes of G_p a_k,p / b_acc
  std::size_t read_steps = 0;  // the longest read window N_p of the probes it reaches [h steps]
  /// The centre of inertia's angle error per unit relative error of
  /// the ring's energy, summed over the rectified inputs, over b_acc [rad /
  /// rad]; 0 without rectified inputs.
  double bias_coeff_over_b = 0.0;
  /// With a pair in the convolution form, bias_coeff_over_b is P =
  /// sum_i C_i alpha_i^2 / (V_i b_acc) and this is S = sum_i C_i beta_i^2 /
  /// (V_i b_acc) [1 / s^2], the secular tail's; 0 without a pair.
  double bias_secular_over_b = 0.0;
  /// The rings of an entry the PLL paths move and their levels;
  /// empty for one they do not move, which is sized on its lumped mode.
  std::vector<LoopRing> rings{};
  RingLevels levels{};
  /// G b / b_acc of the secular term b t_n rho^n of the earlier
  /// rings in the convolution form [1/s], and their near members s_n; 0
  /// and empty when no earlier ring takes that form on this mode.
  double gt_over_b = 0.0;
  std::vector<std::complex<double>> convolved{};
};

/// An event class's policy.
struct EventPolicy {
  unsigned r = 1;                // the ratio the run uses
  unsigned r_need = 1;           // the ratio the drift and phase bounds ask for
  std::size_t window_steps = 0;  // T_r in h steps (0: no window)
  int m_star = 0;                // the score's level at which r 2^m reaches r_need
  bool undamped = false;         // a mode with |z| >= 1: its probes are marked to the run's end
  std::size_t unrefined = 0;     // counted modes left unrefined (the prefix)
  bool decidable = true;         // m* + 2 <= m_max and nothing undamped
};

/// x^n by repeated squaring (no pow, so the bytes do not depend on libm).
[[nodiscard]] double power_by_squaring(double x, std::size_t n);

/// The smallest N with |z|^N gamma <= 1, by doubling and bisection with
/// repeated squaring; SIZE_MAX when none below 2^40 exists (|z| at or
/// near 1).
[[nodiscard]] std::size_t steps_to_decay(double z_abs, double gamma);

/// The trapezoid's phase drift bound over n_steps steps of h at ratio r:
/// eps(w h / r) w n h with eps(x) <= x^2 / 12.
[[nodiscard]] double drift_rad(double w_rad_s, double h_s, std::size_t n_steps, unsigned r);

/// The peak over time of a mode's ring envelope per b_acc, G a /
/// b_acc plus the secular term's G b / b_acc times max over the ratios of
/// h / (e (1 - zeta_r) rho_r); G a / b_acc exactly without that term.
[[nodiscard]] double peak_over_b(const ExcitedMode& m, double h_s);

/// The largest angular frequency among the mode and the near members
/// of its earlier rings in the convolution form [rad/s].
[[nodiscard]] double convolved_frequency_rad_s(const Mode& m,
                                               std::span<const std::complex<double>> near);

/// The smallest N from which A zeta^N + B N zeta^N / rho <= 1 for
/// every later N' (A, B the pure and secular terms over eta, B per h step),
/// at most 2 steps above the smallest; 0 when the supremum bound passes;
/// SIZE_MAX when none below 2^41 exists.
[[nodiscard]] std::size_t steps_to_decay_secular(double zeta, double rho, double gamma_a,
                                                 double gamma_b);

/// The policy of one event from its counted modes. `run_steps` is the
/// run's length in h steps (for kappa). The modes' order does not matter.
[[nodiscard]] EventPolicy size_event(std::span<const ExcitedMode> modes, double h_s,
                                     std::size_t run_steps, const PolicyConstants& k);

/// Mode m's rectified-bias error at h with no window, over b_acc:
/// bias_coeff_over_b times the magnitude of `step`'s birth term at r = 1;
/// with a pair in the convolution form, times x^2 at its w* under
/// either step.
[[nodiscard]] double bias_over_b(const ExcitedMode& m, double h_s, EventStep step);

/// Whether the sizing excites mode table entry m at all:
/// it is not the mirror of a
/// listed entry and has f > 0. The finder sets f = 0 on a zero it
/// cannot tell from the real axis, so such a zero is never excited; the
/// PLL-shift check runs on exactly these entries.
[[nodiscard]] bool excited_by_sizing(const Mode& m);

/// Whether mode m can fail the drift bound at all on a run of run_steps
/// steps of h: its drift over the whole run at r = 1 exceeds phi_A.
[[nodiscard]] bool needs_sizing(const Mode& m, double h_s, std::size_t run_steps,
                                const PolicyConstants& k);

/// The same test at angular frequency w (the mode's w*).
[[nodiscard]] bool needs_sizing_rad(double w_rad_s, double h_s, std::size_t run_steps,
                                    const PolicyConstants& k);

/// The lowest frequency the search must reach for a run of `run_steps`
/// steps of h: below it, eps w T_run <= phi_A / 100.
[[nodiscard]] double low_frequency_bound_hz(double h_s, std::size_t run_steps,
                                            const PolicyConstants& k);

/// One event's place in the schedule for the window replay.
struct ScheduledPolicy {
  std::size_t step = 0;      // the event step
  std::size_t topology = 0;  // its post-event topology's index
  EventPolicy policy;
};

/// The schedule's windows after the replay.
struct ScheduleWindows {
  std::vector<RefineWindow> windows;
  std::vector<unsigned> r_at_event;  // the ratio in force at each event (1 outside windows)
  std::vector<int> m_star;           // each event's m* against r_at_event
  std::vector<char> decidable;       // m* + 2 <= m_max and nothing undamped
  /// Every (topology, r') that can be in force inside a window, sorted and
  /// unique (the certificate set).
  std::vector<std::pair<std::size_t, unsigned>> in_force;
};

/// replays `events` (sorted by step) into windows: an event inside
/// an open window extends its end and raises its ratio, never lowering it;
/// above kappa run_steps extra solves every ratio is capped at the largest
/// power of two that fits; each event's m* and decidability then follow the
/// ratio in force at its step. Ends are clamped to run_steps.
[[nodiscard]] ScheduleWindows merge_windows(std::span<const ScheduledPolicy> events,
                                            std::size_t run_steps, const PolicyConstants& k);

}  // namespace dommel::emt::detail
