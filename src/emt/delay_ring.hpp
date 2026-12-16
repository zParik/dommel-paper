#pragma once

// The delay ring of the Bergeron line (elements/line.cpp) and of the GFL-AVG
// converter's transport delay: one signal's
// samples at grid steps in `cap` slots, sample m at slot m mod cap
// (non-negative for m < 0), read at a step position p (time / h) by linear
// interpolation between the two bracketing samples. One operator for both,
// so a line and an inverter delay a signal the same way, and its phasor
// form (delay_phasor) is the one init_lines and line_phasor_admittance use.
// Nothing here allocates.

#include "util/elementary.hpp"

#include <cmath>
#include <complex>
#include <cstddef>
#include <span>

namespace dommel::emt::detail {

/// Slot of grid step `k` (possibly negative) in a ring of `cap` slots:
/// k mod cap, taken non-negative.
[[nodiscard]] inline std::size_t ring_slot(std::size_t cap, std::ptrdiff_t k) {
  const auto c = static_cast<std::ptrdiff_t>(cap);
  return static_cast<std::size_t>(((k % c) + c) % c);
}

/// Sample `m` (a grid step index, an integral value, possibly negative) of
/// `ring`, one signal's cap = ring.size() slots. A step before t = 0 lives in
/// the slot (m mod cap) that a later step would reuse; with cap = ceil(tau/h)
/// + 2 no read ever reaches a slot already overwritten by a step after m (the
/// newest step s written before a read at position p satisfies s < floor(p) +
/// cap), so negative steps read what the owner stored there before the run
/// (zeros, or the steady-state past).
[[nodiscard]] inline double ring_sample(std::span<const double> ring, double m) {
  // NOLINTNEXTLINE(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
  return ring[ring_slot(ring.size(), static_cast<std::ptrdiff_t>(m))];
}

/// The value of `ring` at step position `p`, linearly interpolated; `p`
/// never exceeds the latest written sample.
[[nodiscard]] inline double delayed(std::span<const double> ring, double p) {
  const double m0 = std::floor(p);
  const double frac = p - m0;
  const double lo = ring_sample(ring, m0);
  if (frac < 1e-12) {
    return lo;
  }
  return lo + frac * (ring_sample(ring, m0 + 1.0) - lo);
}

/// The operator delayed() realises for a delay of q = tau / h >= 1 steps, at
/// omega h [rad]: at position p = n - q the read interpolates steps m0 = n +
/// floor(-q) and m0 + 1 with weight f = -q - floor(-q) on the later one, so a
/// sampled sinusoid X z^m reads back X z^n D, D = z^floor(-q) ((1 - f) + f z),
/// z = e^{j omega h} (e^{-j omega tau} up to O((omega h)^2)).
[[nodiscard]] inline std::complex<double> delay_phasor(double q, double omega_h) {
  const std::complex<double> z = util::polar(1.0, omega_h);  // one step forward
  const double m0 = std::floor(-q);
  const double f = -q - m0;
  return util::polar(1.0, omega_h * m0) * ((1.0 - f) + (f * z));
}

}  // namespace dommel::emt::detail
