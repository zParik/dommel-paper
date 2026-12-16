#pragma once

// The passive cover, the fallback of an inverter terminal that fails the
// damper certificate at prepare().
// Y_p = G_d sum_{k=0}^{23} a_k
// z^-k on the zero-sequence-free plane, beside the explicit damper: the tap
// a_0 is stamped into the time-step matrix, the others are injected from the
// window of past grid samples. At a CDA pair the window is refilled from the
// restart's grid sample turned back at the rated frequency, and the pair's
// X takes the cover's own current into the pairing.

#include "devices/three_phase_math.hpp"

#include <array>
#include <complex>
#include <cstddef>
#include <optional>

namespace dommel::devices {

inline constexpr std::size_t kCoverTaps = 24;

/// The cover's taps a_k over G_d: the linear programme
/// at mu = 0.05, 24 taps, with a
/// passivity shift between its grid points.
extern const std::array<double, kCoverTaps> kCoverTapsA;

class PassiveCover {
 public:
  /// The rest: the window holds the steady state's grid samples t = 0, -h,
  /// ..., from the phase phasors `v_v` at w h with tan(w h / 2) = tan_half.
  void rest(const std::array<std::complex<double>, 3>& v_v, double tan_half);
  /// The current [A] the explicit taps draw in the pending solve at gain
  /// g_s: tap k reads the sample k steps before the solve's target time
  /// (`initial`: the row-0 solve, which reproduces t = 0 from the rest).
  [[nodiscard]] three_phase::Vec3 explicit_current_a(double g_s, bool initial) const;
  /// After a solve with terminal voltages v_v [V] that drew `explicit_a`
  /// from the explicit taps: pushes a trapezoidal solve's sample; at a CDA
  /// pair keeps the first half step's current and, at the second, pushes its
  /// grid sample, refills the window and returns the change of the
  /// pair's X [A, phases] that removes the cover's own remainder in the
  /// pairing. phi_b = w_b h.
  [[nodiscard]] std::optional<three_phase::Vec3> update(const three_phase::Vec3& v_v,
                                                        const three_phase::Vec3& explicit_a,
                                                        double g_s, bool half_step, double phi_b);
  /// Y_p / G_d at the delay w: sum_k a_k w^k.
  [[nodiscard]] static std::complex<double> admittance_at_delay(std::complex<double> w);

 private:
  void push(const three_phase::Vec3& v_v);
  void refill(double phi_b);
  [[nodiscard]] three_phase::Vec3 pairing_term(double g_s) const;

  std::array<three_phase::Vec3, kCoverTaps> w_{};  // w_[0]: the latest grid sample
  three_phase::Vec3 s1_a_{};                       // the first half step's current
  bool half_open_ = false;
};

}  // namespace dommel::devices
