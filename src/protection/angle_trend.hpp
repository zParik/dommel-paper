#pragma once

// The clearance criterion's filter: the
// departure d(tau) = psi(tau) - p(tau) of the bus-frequency transducer's angle
// from its forward least-squares cubic p over [tau, tau + W], one fixed FIR on
// the transducer's own angle increments, the same at both fidelities. It reads
// the angle increments after the node
// only, so the input it reads at tau is the input from tau - T_c on, exactly
// what a scored RoCoF reads at its oldest node.

#include <cstddef>
#include <optional>
#include <span>
#include <vector>

namespace dommel::protection {

/// The window's intervals on a step of N_c = `samples_per_cycle` samples per
/// cycle: n_W = 3 N_c / 2, W = 1.5 T_c
/// (the rule of W: the largest multiple of H = T_c / 4 whose end-point quartic
/// residual W^4 / 70 does not exceed the centred quadratic's 3 T_c^4 / 35, 6 H;
/// written in T_c so that every step dividing H gives the same W).
/// `NetlistError` for N_c odd or below 4 (the window then is no whole number of
/// samples, or holds a cubic exactly), or for a window above
/// counted_moments_window().
[[nodiscard]] std::size_t trend_window(std::size_t samples_per_cycle);

/// The longest window n_W whose moments' integer factors (the weights in closed
/// form) are all below 2^53, so exact in
/// double, computed from the factors as the product forms them; (n + 1)(n +
/// 2)(N^2 (3 N^2 - 18) + 31), about 3 N^6, sets it.
[[nodiscard]] std::size_t exact_moments_window();
/// The longest window at which the rounding count holds:
/// the factors it takes as exact are
/// below 2^53 (21 n^3, the largest, sets it). trend_window refuses a longer
/// window with a NetlistError.
[[nodiscard]] std::size_t counted_moments_window();

class AngleTrend {
 public:
  /// The bytes reset(n_w) sizes: the n_w + 1 weights, their n_w tail sums
  /// and the n_w increments.
  [[nodiscard]] static double bytes(std::size_t n_w);
  /// The filter over n_w >= 4 intervals of the run's step (allocates: prepare()
  /// only): the end-point weights w_j of the least-squares cubic through n_w +
  /// 1 equally spaced samples, from the closed form,
  /// and their tail sums W_m = sum_{j
  /// >= m} w_j, m = 1 .. n_w. `Error` for fewer than 4 intervals (a cubic
  /// through four or fewer samples leaves no residual).
  void reset(std::size_t n_w);
  /// The history before t = 0, a constant phasor: every increment 0, clear
  /// when the start's phasor is above the guard.
  void fill(bool clear);
  /// The run's next increment [rad] and whether it was formed
  /// (a masked or ambiguous increment is not).
  void push(double d_psi_rad, bool clear);
  /// d at the node n_w samples before the newest, -sum_{m = 1}^{n_w} W_m
  /// d_psi_{node + m}, summed from m = 1 up; none while one of those
  /// increments was not formed.
  [[nodiscard]] std::optional<double> residual() const;
  [[nodiscard]] std::size_t window() const {
    return n_w_;
  }
  /// The end-point weights w_0 .. w_n_w (tests and the rounding bound).
  [[nodiscard]] std::span<const double> weights() const {
    return weight_;
  }
  /// The tail sums W_1 .. W_n_w.
  [[nodiscard]] std::span<const double> tail() const {
    return tail_;
  }

 private:
  std::size_t n_w_ = 0;
  std::vector<double> weight_;
  std::vector<double> tail_;
  std::vector<double> ring_;  // the newest n_w increments, the oldest at next_
  std::size_t next_ = 0;
  std::size_t clear_ = 0;  // formed increments in a row, at most n_w
};

}  // namespace dommel::protection
