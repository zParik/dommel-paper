#pragma once

// The clearance criterion of a bus-rocof record:
// the forward-cubic residual d(tau) of the bus-frequency transducer's
// angle (protection::AngleTrend)
// evaluated at every sample of each fault's search span (t_c + T_c, t_c + T_c +
// T_f] and on the common grid elsewhere; the clearance's end T_x it gives per
// fault; the counts of e = |d| above e_tol, split into the search spans, the
// common-grid nodes whose criterion reads the input a perturbation window's
// edge changes (the edge class), and the rest; and the right side of the leak
// identity at the scored instants whose
// four nodes it evaluated. Magnitudes and instants only: no score, no sign.
// reset() sizes everything; sample() allocates nothing.

#include "protection/angle_trend.hpp"
#include "protection/transducer.hpp"
#include "stl/specification.hpp"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::stl {

/// The RoCoF error limit the tolerance e_tol is anchored to [Hz/s]: the
/// ramp-test ROCOF error limit of IEEE C37.118.1-2011 for the P and M
/// classes as Roscoe 2013, Table VI tabulates it (the only value read, the
/// strictest of the stated range [0.1, 0.4] Hz/s).
inline constexpr double kRfeLimitHzPerS = 0.1;

/// The clearance's unit H per cycle of f0: T_x is a positive multiple of H, the
/// common grid of 1/240 s at 60 Hz, and
/// the window is W = 6 H = 1.5 T_c, so H = T_c / 4, which is N_c / 4 samples of
/// the monitor's grid at every run class (100 at h, 1 at RMS H, 4 at RMS H/4),
/// including an RMS run at H/4, whose own common step is not H.
inline constexpr std::size_t kClearanceUnitsPerCycle = 4;

/// The cap of T_x = T_f in units of H: kFrequencyWindowCycles cycles of
/// kClearanceUnitsPerCycle units.
inline constexpr std::size_t kMaxClearanceUnits =
    protection::kFrequencyWindowCycles * kClearanceUnitsPerCycle;

/// T_x of a record in samples of the grid and in units of H.
struct ClearanceUnits {
  std::size_t n_x = 0;
  std::size_t units = 0;
};

/// `clearance_s` as a positive multiple of H = `per_h` samples of the grid of
/// `h_s`, or nothing when it is not one (or `per_h` is 0). The test the rocof
/// record's and the f_bus relay's clearance share; each caller words its own
/// refusal and applies kMaxClearanceUnits.
[[nodiscard]] std::optional<ClearanceUnits> clearance_units(double clearance_s, double h_s,
                                                            std::size_t per_h);

/// One fault on the monitor's grid s: its onset and clearing samples, and
/// whether it clears before the run's last sample.
struct ClearanceFault {
  std::size_t k_on = 0;
  std::size_t k_c = 0;
  bool cleared = false;
};

/// What a Clearance reads, on the monitor's grid s: f0, s [s], N_c, n_f,
/// n_r, the window n_W, the samples of s per step of the run's common grid
/// (the late nodes' stride), the samples of s per H = T_c / 4 (T_x's unit),
/// the record's range [first, last] and its exclusion (the samples a scored
/// r is not read at), the faults and the perturbation windows' edges.
struct ClearanceSetup {
  double f0_hz = 0.0;
  double step_s = 0.0;
  std::size_t n_c = 0;
  std::size_t n_f = 0;
  std::size_t n_r = 0;
  std::size_t n_w = 0;
  std::size_t stride = 1;
  std::size_t samples_per_h = 1;
  std::size_t first = 0;
  std::size_t last = 0;
  std::vector<Tree::Interval> excluded;
  std::vector<ClearanceFault> faults;
  std::vector<std::size_t> attack_edges;
};

/// The leak identity at one scored
/// instant: its right side sum_n |d(tau_n)| / (2 pi T_f T_r) and the signed sum
/// sum_n c_n d(tau_n) / (2 pi T_f T_r), c = (1, -1, -1, 1) at the nodes t, t -
/// T_f, t - T_r, t - T_f - T_r [Hz/s].
struct LeakBound {
  std::size_t instant = 0;
  double bound_hz_per_s = 0.0;
  double signed_hz_per_s = 0.0;
};

/// One fault's search: the last node above e_tol, and the nodes of its span
/// that could not be evaluated (a masked or ambiguous increment in the
/// window, or a node within W of the run's end).
struct ClearanceSearch {
  std::optional<std::size_t> tau_last;
  std::size_t not_evaluated = 0;
  double e_max_rad = 0.0;
  std::size_t e_max_at = 0;
};

class Clearance {
 public:
  /// The bytes reset() sizes: the filter, the residuals of the last n_f +
  /// n_r + 1 nodes and the scored flags of the last n_W + 1 samples.
  [[nodiscard]] static std::size_t bytes(std::size_t n_w, std::size_t n_f, std::size_t n_r);
  /// Everything sized for `setup` (allocates: prepare() only).
  void reset(ClearanceSetup setup);
  /// Sample j (consecutive from 0) of the transducer: its newest increment
  /// and whether it was formed (at j = 0, the history's), and whether r_j
  /// was formed. Evaluates the node j - n_W.
  void sample(std::size_t j, double d_psi_rad, bool formed, bool r_formed);
  /// The node d of the last sample, when it was evaluated (tests).
  [[nodiscard]] std::optional<double> last_residual() const {
    return last_residual_;
  }
  /// The leak identity at the last
  /// sample's instant j - n_W, when it is scored and its four nodes were
  /// evaluated (tests).
  [[nodiscard]] std::optional<LeakBound> last_bound() const {
    return last_bound_;
  }
  [[nodiscard]] double e_tol_rad() const {
    return e_tol_;
  }
  /// e_tol = pi T_f T_r RFE_lim / 2 [rad], T_f = 6 / f0 and T_r =
  /// n_r s.
  [[nodiscard]] static double tolerance_rad(double f0_hz, double t_r_s);
  /// Fault `i`'s search, with the span's nodes past the last sample counted
  /// as not evaluated.
  [[nodiscard]] ClearanceSearch search(std::size_t i) const;
  /// T_x of fault `i` in units of H = T_c / 4 (max(1, floor((tau_last - t_c -
  /// T_c) / H) + 1)); none when a node of
  /// its span was not evaluated or the fault does not clear.
  [[nodiscard]] std::optional<std::size_t> clearance_steps(std::size_t i) const;
  /// Whether `node` is in the edge class of a perturbation window's edge e:
  /// the nodes whose criterion reads the first input sample the edge
  /// changes, e + 1 (the row of an edge at k_on
  /// is the left limit and the row at k_off still carries the perturbation),
  /// that is [e + 1 - n_W, e + 1 + N_c], since node k reads the input
  /// samples k - N_c .. k + n_W.
  [[nodiscard]] bool in_edge_class(std::size_t node) const;
  /// The exceedance counts: in the search spans, in the edge class, and at
  /// the other common-grid nodes of the range, which leave out each fault's
  /// own (t_on - W, t_c + T_c].
  struct Counts {
    std::size_t span = 0;
    std::size_t edge = 0;
    std::size_t rest = 0;
  };
  [[nodiscard]] Counts counts() const {
    return counts_;
  }
  /// The record's notes for the bus `label` (allocates: after the run).
  [[nodiscard]] std::vector<std::string> notes(std::string_view label) const;

 private:
  [[nodiscard]] bool scored(std::size_t j) const;
  [[nodiscard]] std::optional<std::size_t> span_of(std::size_t node) const;
  [[nodiscard]] bool counted_elsewhere(std::size_t node) const;
  void evaluate(std::size_t node);
  void count(double e, std::size_t node, bool in_span);
  void bound(std::size_t instant);
  [[nodiscard]] std::string fault_note(std::string_view label, std::size_t i) const;

  static constexpr double kNotEvaluated = std::numeric_limits<double>::quiet_NaN();

  ClearanceSetup setup_;
  protection::AngleTrend trend_;
  double e_tol_ = 0.0;
  double scale_ = 0.0;                // 1 / (2 pi T_f T_r), as hz_per_rad / (n_r s)
  std::vector<double> d_;             // d of the last n_f + n_r + 1 nodes, by node mod size
  std::vector<std::uint8_t> scored_;  // whether r_j is scored, the last n_W + 1 samples
  std::vector<ClearanceSearch> searches_;
  std::size_t last_j_ = 0;
  bool started_ = false;
  std::optional<double> last_residual_;
  std::optional<LeakBound> last_bound_;
  Counts counts_;
  double e_max_rest_rad_ = 0.0;
  std::size_t e_max_rest_at_ = 0;
  std::size_t rest_not_evaluated_ = 0;
  LeakBound largest_;
  std::size_t bounded_ = 0;
  std::size_t not_bounded_ = 0;
};

}  // namespace dommel::stl
