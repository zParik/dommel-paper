#pragma once

// The formula as a fixed tree, its outer
// range, the defaults of the four templates with their tags, and the
// trip-condition form. A tree is built once (prepare()); evaluating it
// at each common-grid sample allocates nothing.
//
// Streaming form. Every
// node consumes one arrival per sample k and carries a lag L: the value it
// holds after arrival k is its robustness at instant j = k - L. A predicate has
// L = 0. G[a, b] or F[a, b] (0 <= a <= b) over a child of lag L' holds, after
// arrival k, the minimum (maximum) of the child's last b - a + 1 arrivals,
// which are the child's instants j + a .. j + b for j = k - L' - b, so its lag
// is L' + b: the window closes when instant j + b arrives. Its queue is the
// sliding-window extremum queue of capacity b - a + 1, or none for a window of
// one sample. A masked operand is the neutral element:
// it is left
// out of a min or a max, and an operator with no unmasked operand is masked
// itself, so a mask never yields an infinite robustness. The children of an
// "and" or an "or" must share one lag (every template's do).

#include "dommel/stl/params.hpp"

#include "stl/operators.hpp"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::stl {

namespace detail {
/// "<origin>: specification '<name>': <rule>" as a NetlistError: every
/// refusal of a record, the one format the reader's and the monitors'
/// messages share.
[[noreturn]] void refuse(const Params& p, std::string_view rule);
}  // namespace detail

/// The note's defaults, each with its source.
/// PRC-029-1 Attachment 2 Table 3, the cell "<= 61.2 and >= 58.8 | Continuous".
inline constexpr double kFLoHz = 58.8;
inline constexpr double kFHiHz = 61.2;
/// PRC-029-1 Requirement R3: "less than or equal to 5 Hz/second".
inline constexpr double kRocofMaxHzPerS = 5.0;
/// PRC-029-1 footnote 9: "greater than or equal to 0.1 second" (its minimum).
inline constexpr double kTrS = 0.1;
/// PRC-029-1 Attachment 1 Table 2 (all other IBR), the Mandatory Operation
/// rows < 0.90 / 6.00, < 0.70 / 3.00, < 0.50 / 1.20, < 0.25 / 0.32, and the
/// rows > 1.10 / 1.0 and > 1.20 (footnote 17, "may Ride-through", T = 0).
inline constexpr double kUnderPu[] = {0.90, 0.70, 0.50, 0.25};
inline constexpr double kUnderS[] = {6.00, 3.00, 1.20, 0.32};
inline constexpr double kOverPu[] = {1.10, 1.20};
inline constexpr double kOverS[] = {1.0, 0.0};
/// The damping template's constants (table):
/// zeta_min a placeholder (conjecture); f_m measured on the reference waveform
/// (a mode estimate of its first seconds); T_w = 1 / f_m (derived); eps_hz and
/// eps_pu conjectures above the derived floor (1 + kappa) L H.
inline constexpr double kZetaMin = 0.05;
inline constexpr double kFmHz = 0.5;
inline constexpr double kTwS = 2.0;
inline constexpr double kEpsHz = 0.010;
inline constexpr double kEpsPu = 0.01;

/// The sigma_min, delta and kappa from zeta_min and f_m:
/// delta = 2 pi zeta / sqrt(1 -
/// zeta^2), sigma_min = delta f_m, kappa = 2 / (e^{-delta/2} + e^{-delta})
/// (libm: prepare() only).
struct DampingConstants {
  double delta = 0.0;
  double sigma_per_s = 0.0;
  double kappa = 0.0;
};
[[nodiscard]] DampingConstants damping_constants(double zeta_min, double f_m_hz);

/// A predicate's sense: mu(x) = x - c for x >= c (AtLeast), c - x for x <= c
/// (AtMost).
enum class Side : std::uint8_t { AtLeast, AtMost };

/// The robustness of one formula over its outer range, one double, with the
/// instant that attains it (the first, at a tie) and its sample: the predicate
/// sample whose value is rho (the binding sample). For a formula with no window
/// inside its range the sample is the instant; for an F or a G over a window it
/// is where in the instant's window the extremum is attained, the earliest at a
/// tie.
struct RangeValue {
  bool scored = false;
  double rho = 0.0;
  std::size_t instant = 0;
  std::size_t sample = 0;
};

/// The values of the signals a tree's predicates read, at one sample: each
/// signal's value and whether it is present (not masked).
struct SignalView {
  std::span<const double> value;
  std::span<const std::uint8_t> present;
  /// The upper end of each signal's interval, `value` its lower end, for a
  /// tree evaluated in a bounded form (Tree::set_bound); empty otherwise.
  std::span<const double> upper = {};
};

/// How a tree's predicates read their signals:
/// the value (Value), or the end of the signal's interval [value,
/// upper] that gives the predicate's lower end (Lower: x - c on the lower
/// end, c - x on the upper end) or its upper end (Upper). Every operator but
/// "not" is monotone, so a tree without one evaluated on the predicates'
/// lower ends bounds its robustness from below on every signal path inside
/// the intervals, and on their upper ends from above.
enum class Bound : std::uint8_t { Value, Lower, Upper };

/// The fixed tree: nodes in an order where every child precedes its parent,
/// built by the add_* calls (before reset), evaluated by step().
class Tree {
 public:
  static constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();

  std::size_t add_predicate(std::size_t signal, Side side, double c);
  std::size_t add_not(std::size_t child);
  std::size_t add_and(std::span<const std::size_t> children);
  std::size_t add_or(std::span<const std::size_t> children);
  /// G[a, b] (Min) or F[a, b] (Max) of `child`, 0 <= a <= b samples.
  std::size_t add_temporal(Extremum kind, std::size_t a, std::size_t b, std::size_t child);
  /// An outer range: G (Min) or F (Max) of node `root` over its instants
  /// first .. last, leaving out the instants of `excluded` (sorted, disjoint
  /// closed intervals [lo, hi]). `label` names it in the summary.
  struct Interval {
    std::size_t lo = 0;
    std::size_t hi = 0;
  };
  std::size_t add_range(Extremum kind, std::size_t root, std::size_t first, std::size_t last,
                        std::vector<Interval> excluded, std::string label);

  /// The last sample any operator of range `r` reads: last + the root's lag.
  [[nodiscard]] std::size_t horizon(std::size_t r) const;
  /// The signals the predicates under range `r`'s root read, each once, in
  /// the order a depth-first walk meets them (allocates; for a display after
  /// prepare()).
  [[nodiscard]] std::vector<std::size_t> signals_of(std::size_t r) const;
  /// The nesting depth of temporal operators of range `r`, the outer one
  /// included, the depth d.
  [[nodiscard]] int depth(std::size_t r) const;
  /// The queues' capacity in entries over every node (the memory of the
  /// monitor).
  [[nodiscard]] std::size_t queue_entries() const;
  /// The bytes of the sample rings of the windows over a lagged child
  /// (nested windows; none in the templates), one sample per slot.
  [[nodiscard]] std::size_t sample_ring_bytes() const;
  /// Sizes every queue (allocates: prepare() only) and clears the values.
  void reset();
  /// The form step() evaluates in (Value until set). Error for a bound
  /// other than Value on a tree that holds a "not", which is antitone.
  void set_bound(Bound b);
  [[nodiscard]] Bound bound() const {
    return bound_;
  }
  /// Arrival `k` with the signals' values at sample k. In a bounded form
  /// `s.upper` holds the upper ends (Error when its size differs from
  /// `s.value`'s).
  void step(std::size_t k, const SignalView& s);
  /// The outer range `r` ends at its instant `last` from now on (a device's
  /// trip disarms its elements).
  void end_range_at(std::size_t r, std::size_t last);
  [[nodiscard]] RangeValue value(std::size_t r) const;
  [[nodiscard]] const std::string& label(std::size_t r) const;
  [[nodiscard]] std::size_t ranges() const {
    return ranges_.size();
  }
  /// The node's current value, presence and sample (tests).
  [[nodiscard]] bool present(std::size_t node) const;
  [[nodiscard]] double node_value(std::size_t node) const;
  [[nodiscard]] std::size_t node_sample(std::size_t node) const;

 private:
  enum class Kind : std::uint8_t { Predicate, Not, And, Or, Temporal };
  struct Node {
    Kind kind = Kind::Predicate;
    std::size_t signal = 0;
    Side side = Side::AtLeast;
    double c = 0.0;
    std::size_t first = 0;  // children in children_
    std::size_t count = 0;
    Extremum extremum = Extremum::Min;
    std::size_t window = 1;
    std::size_t lag = 0;
    std::size_t queue = kNone;  // index into queues_ for a window >= 2
    // First slot in sample_ring_ of a queue over a lagged child: the
    // child's sample at arrival i sits at slot i mod window, which holds
    // every entry the queue keeps (their indices lie in one window).
    std::size_t ring = kNone;
    int depth = 0;
  };
  struct Range {
    std::size_t root = 0;
    std::size_t first = 0;
    std::size_t last = 0;
    std::vector<Interval> excluded;
    std::size_t cursor = 0;
    RunningExtremum acc;
    Extremum kind = Extremum::Min;
    std::string label;
  };

  std::size_t add_node(Node n);
  /// Whether `n` is a window over a lagged child, whose entries' samples
  /// need a ring (a lag-0 child's sample is the entry's own index).
  [[nodiscard]] bool keeps_samples(const Node& n) const;
  std::size_t add_junction(Kind kind, std::span<const std::size_t> children);
  [[nodiscard]] double read(const Node& n, const SignalView& s) const;
  void step_node(std::size_t i, std::size_t k, const SignalView& s);
  void step_junction(std::size_t i);
  void step_temporal(std::size_t i, std::size_t k);
  void step_range(Range& r, std::size_t k);

  std::vector<Node> nodes_;
  std::vector<std::size_t> children_;
  std::vector<Range> ranges_;
  std::vector<ExtremumQueue> queues_;
  std::vector<double> value_;
  std::vector<std::uint8_t> present_;
  // Per node, the predicate sample its value comes from: a predicate's is
  // its arrival; a node over children reads the chosen child's.
  std::vector<std::size_t> sample_;
  std::vector<std::size_t> sample_ring_;
  Bound bound_ = Bound::Value;
};

/// A definite-time element's comparison x ▷ p, taken from its standard's
/// table cell (Notation): < (Below), <=
/// (AtOrBelow), > (Above), >= (AtOrAbove).
enum class Direction : std::uint8_t { Below, AtOrBelow, Above, AtOrAbove };

/// mu_e: p - x for < and <=, x - p for > and
/// >=.
[[nodiscard]] double element_mu(Direction d, double pickup, double x);
/// Whether a predicate value mu (mu_e, or a robustness rho(psi_e)) says "past
/// pickup": mu > 0 for a strict direction, mu >= 0 for a non-strict one. The
/// one comparison the relays' elements (src/protection/element.hpp) and the
/// sign of rho(psi_e) share, so the sign invariant
/// rests on one definition. For finite x and p, fl(p - x) > 0 iff p > x
/// and fl(p - x) = 0 iff p = x (IEEE 754 subtraction, gradual underflow), so
/// this equals x ▷ p exactly.
[[nodiscard]] bool past_pickup(Direction d, double mu);

/// The trip condition psi_e = F[0, t_last -
/// n(T_e) H] G[0, n(T_e) H] mu_e of a definite-time element on its own samples,
/// built on the tree: the max over the windows of N_e = n(T_e) + 1 consecutive
/// samples of the armed range of the window's minimum of mu_e. mu_e = p - x for
/// the directions < and <=, x - p for > and >=. On the element's samples a
/// strict element completes its count iff rho > 0 and a non-strict one iff rho
/// >= 0 (the sign invariant);
/// at rho = 0 the direction decides and the monitor reports a tie. Allocates in
/// its constructor only.
class TripCondition {
 public:
  using Direction = stl::Direction;
  TripCondition(Direction d, double pickup, std::size_t n_e_minus_one, std::size_t max_samples);
  /// Sample j (consecutive from 0) of the element's signal.
  void sample(double x);
  /// Sample j is masked (left out of the formula, the neutral element):
  /// for the RoCoF element outside its
  /// domain D_r. Only for a window of one sample
  /// (N_e = 1), where masking a sample and resetting the element's timer there
  /// agree; Error otherwise, naming that invariant.
  void skip();
  /// The bytes the constructor sizes for a window of `n_e_minus_one` + 1
  /// samples (its queue ring; none for one sample).
  [[nodiscard]] static std::size_t bytes(std::size_t n_e_minus_one);
  /// The device tripped at the last sample: the armed range ends there.
  void disarm();
  [[nodiscard]] RangeValue robustness() const;
  /// Whether the sign of robustness() says the element completes its count.
  [[nodiscard]] bool trips() const;
  [[nodiscard]] bool tie() const;

 private:
  Direction direction_;
  std::size_t window_ = 1;
  Tree tree_;
  std::size_t range_ = 0;
  std::size_t next_ = 0;
  bool armed_ = true;
  std::vector<double> value_{0.0};
  std::vector<std::uint8_t> present_{1};
};

}  // namespace dommel::stl
