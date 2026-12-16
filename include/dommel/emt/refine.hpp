#pragma once

// Event-local step refinement: the option and what prepare() sized.

#include <array>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::emt {

/// Options::refine. Off: no sizing, the run as before. Auto: prepare()
/// sizes every scheduled event's ratio and window,
/// reports them in Simulator::refine_policy(), and the time loop runs
/// each window at its ratio. Fixed: every scheduled switch event
/// opens a window of Options::refine_window_s at Options::refine_ratio, with
/// no sizing and no mode search; the caller checks the ratio by
/// doubling it.
enum class Refine : std::uint8_t { Off, Auto, Fixed };

/// The case file's word for `refine`.
[[nodiscard]] constexpr std::string_view refine_name(Refine refine) {
  return refine == Refine::Auto ? "auto" : refine == Refine::Fixed ? "fixed" : "off";
}

/// The largest ratio h / h_f a window takes (r_cap; a power of two, so every
/// fine instant is a binary fraction of h).
inline constexpr unsigned kMaxRefineRatio = 64;

/// A mode the search found, at the run's step;
/// a conjugate mirror of the Nyquist band is not listed.
struct RefineMode {
  double f_hz = 0.0;
  double sigma_1_s = 0.0;
  double z_abs = 0.0;    // |z| of its discrete zero at h
  int multiplicity = 1;  // 2 for a balanced network's positive-sequence mode
  /// The inverters' first-order PLL shift of the mode over its decay
  /// rate, the larger of the mode's and its mirror's; 0 with no inverter.
  double pll_shift_over_sigma = 0.0;
  /// Above 1 % on a mode the sizing excites (f > 0; a real
  /// mode is exempt), f_hz and sigma_1_s are those of
  /// the run's loop D_h (the slowest decay and the highest frequency of its
  /// roots in the two clusters) and these are the network mode's.
  bool pll_moved = false;
  double network_f_hz = 0.0;
  double network_sigma_1_s = 0.0;
  /// D_h's own roots, from z_k and from conj z_k (the second
  /// mirrored to the upper half plane), mapped by T at h [1/s]; zero when the
  /// mode was not moved.
  std::array<std::complex<double>, 2> loop_roots_1_s{};
  /// The distinct roots of D_h in the mode's cluster, the larger of
  /// the two directions' (2 for a lone mode and its image, 0 when not moved).
  std::size_t loop_cluster_roots = 0;
  /// The plant's continuous rings s_inf of the two own roots
  /// [1/s], the second mirrored as loop_roots_1_s; zero when not moved.
  std::array<std::complex<double>, 2> plant_roots_1_s{};
  /// The entry is made by the terminal's own damper (Y_1 without
  /// it has no zero on the entry's sector), so it is not moved.
  bool stamp_made = false;
};

/// The mode search on one post-event topology: what it found and what it cost.
struct RefineTopology {
  std::size_t modes = 0;              // entries found (a cluster counts once)
  std::size_t zeros = 0;              // zeros with multiplicity
  std::size_t clustered = 0;          // entries of multiplicity 2 or more
  std::size_t newton_failures = 0;    // count-1 pieces whose Newton failed and were cut again
  std::size_t factorisations = 0;     // loop-network factorisations of the search
  std::size_t mode_table = 0;         // the table's bound
  std::size_t nyquist_order = 0;      // the alternation's zero at z = -1 taken out
  std::size_t multi_evaluations = 0;  // count evaluations on pieces of two or more zeros
  std::size_t recounts = 0;           // pieces whose count a finer recount revised
  bool sequence_split = false;        // searched on A_1 and A_0, n / 3 unknowns each
  std::size_t audit_evaluations = 0;  // evaluations of the audit recount
  std::size_t pivot_fallbacks = 0;    // kept pivots refactorised and replaced
  std::vector<RefineMode> mode_list;  // the entries, conjugate mirrors left out
  double wall_s = 0.0;                // the search's wall time
};

/// One scheduled event's policy.
struct RefineEventPolicy {
  std::size_t step = 0;      // the event step
  std::size_t topology = 0;  // index into RefinePolicy::topologies
  std::size_t ports = 0;     // switches it toggles
  /// The run's regulator inputs that
  /// rectify a ring into a bias (a SEXS reading |v|).
  std::size_t rectified = 0;
  unsigned r = 1;       // the ratio in force at its step after the replay
  unsigned r_need = 1;  // the ratio the drift and phase-error bounds ask for
  std::size_t window_steps = 0;
  int m_star = 0;
  bool decidable = true;  // m* + 2 <= m_max and nothing undamped
  bool undamped = false;
  std::size_t sized = 0;          // modes that can drift or carry a rectified bias
  std::size_t unrefined = 0;      // of those, the prefix left unrefined
  std::size_t earlier_rings = 0;  // A_j terms from the previous event, over its ports
  double ga_over_b = 0.0;         // the largest G a / b_acc over its modes and probes
  double inner_over_b = 0.0;      // the inner part's phasor bound over b_acc
  /// The bound on the centre of inertia's angle error [rad] at h
  /// with no window, over b_acc, summed over the modes that carry a bias.
  double bias_over_b = 0.0;
  std::size_t inner_steps = 0;     // steps until rho^n M falls below eta b_acc
  std::size_t factorisations = 0;  // residues and the inner circle
  double wall_s = 0.0;
  /// Each certified terminal's damper gain [S] in the window this
  /// event puts in force at h / r (empty at r = 1), in the stores' order.
  std::vector<double> window_gains_s{};
  /// The levels h / r the sizing read D_{h/r} at for this event's
  /// moved modes, and their loop-network factorisations and wall time.
  std::size_t levels = 0;
  std::size_t level_factorisations = 0;
  double level_wall_s = 0.0;
};

/// A refinement window [start, end) in steps of h, at ratio r (the largest
/// its events reach; 1 when the cap allows no more).
struct RefineWindow {
  std::size_t start = 0;
  std::size_t end = 0;
  unsigned r = 1;
};

/// What prepare() sized with Refine::Auto, or set with Refine::Fixed.
struct RefinePolicy {
  /// Refine::Fixed: the events and windows are Options::refine_ratio and
  /// refine_window_s, nothing was sized, and only step, ports, r,
  /// window_steps and window_gains_s of an event are set.
  bool fixed = false;
  std::vector<RefineTopology> topologies;
  std::vector<RefineEventPolicy> events;
  std::vector<RefineWindow> windows;
  /// Every (topology, r') a window can hold (the certificate set).
  std::vector<std::pair<std::size_t, unsigned>> in_force;
  std::size_t scored_probes = 0;  // buses whose vt_fund a specification reads
  double f_lo_hz = 0.0;           // the search's low edge
};

}  // namespace dommel::emt
