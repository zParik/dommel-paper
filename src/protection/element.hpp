#pragma once

// The definite-time element: a timer that counts
// the consecutive common-grid samples whose signal x is past the pickup p in
// the direction of its standard's cell, resets to 0 on a sample that is not
// (instantaneous reset, no dropout ratio), and completes at the first sample
// whose count reaches N_e = n(T_e) + 1, n the count rule.
// One definition, fed the same
// common-grid samples by both engines' relays (src/protection/relay.hpp). Not
// built: a dropout ratio, a reset time,
// inverse-time curves. Nothing here allocates.

#include "stl/specification.hpp"

#include <cstddef>

namespace dommel::protection {

/// N_e = n(T_e) + 1 for a delay `delay_s` >= 0 on the common grid `h_s`
/// (n by stl::duration_samples):
/// an instantaneous element (T_e = 0) has
/// N_e = 1. The excursion has lasted at least n(T_e) H >= T_e and less than T_e
/// + 2 H when the element completes.
[[nodiscard]] std::size_t element_samples(double delay_s, double h_s);

class Element {
 public:
  /// `samples` = N_e >= 1; Error otherwise.
  Element(stl::Direction direction, double pickup, std::size_t samples);
  /// The next sample of the element's signal: c_j = (c_{j-1} + 1) [x_j ▷ p]
  /// (stl::past_pickup of stl::element_mu, the comparison the sign of
  /// rho(psi_e) shares). Returns whether this sample completes the count,
  /// c_j >= N_e. Nothing changes once the element is disarmed.
  bool sample(double x);
  /// A sample outside the element's domain (the RoCoF element outside D_r):
  /// it counts as not past pickup, so the timer resets.
  void reset_timer();
  /// The element's settings changed (a parameter change of the GFL-AVG
  /// ride-through block's V_rt2 or T_hold):
  /// the count so far is kept and the rule continues on the new pickup
  /// and N_e. `samples` = N_e >= 1; Error otherwise.
  void retune(double pickup, std::size_t samples);
  /// The device tripped: the element is evaluated no more.
  void disarm() {
    armed_ = false;
  }
  [[nodiscard]] bool armed() const {
    return armed_;
  }
  [[nodiscard]] std::size_t samples() const {
    return samples_;
  }
  [[nodiscard]] std::size_t count() const {
    return count_;
  }
  [[nodiscard]] stl::Direction direction() const {
    return direction_;
  }
  [[nodiscard]] double pickup() const {
    return pickup_;
  }

 private:
  stl::Direction direction_;
  double pickup_;
  std::size_t samples_;
  std::size_t count_ = 0;
  bool armed_ = true;
};

}  // namespace dommel::protection
