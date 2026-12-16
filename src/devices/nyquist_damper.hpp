#pragma once

// The Nyquist damper of an explicit-injection device's terminal.
// Per phase, after
// trapezoidal solve n - 1 the device holds the alternation estimate
//
//     a_n-1 = (1 - z^-1)^4 v |_(n-1) / 16,
//
// the fourth backward difference of the solved terminal voltages over 16,
// projected on the zero-sequence-free plane, and solve n adds
// d_n = G_d a_n-1 to its injection, G_d = 16 beta* / c (c the terminal's
// step-scale impedance). On v = A (-1)^n, a_n-1 = v_n-1 = -v_n, so
// d_n = -G_d v_n: a conductance G_d at z = -1. On smooth content at w the
// injection is G_d sin^4(w h / 2) |v|.
//
// The damper holds only samples of trapezoidal solves since its last reset;
// a CDA half step makes it forget them and drop the first two trapezoidal
// samples after the pair, and it injects nothing until it holds five.
// It also injects nothing while its five samples are not equally spaced in
// time: around a refinement window's step
// change no single step's z = -1 exists for the stencil to damp.
// Allocation-free.

#include "devices/three_phase_math.hpp"

#include <array>
#include <complex>
#include <cstddef>
#include <cstdint>

namespace dommel::devices {

/// The difference order m of the damper's injection.
inline constexpr std::size_t kNyquistDamperOrder = 4;
/// beta* for m = 4: the gain that minimises the spectral radius of a
/// lone current-fed inductor with the damper, P(z) = z^5 (z + 1) - beta
/// (z - 1)^5 (NyquistDamper.RootLocus derives it and checks this value to
/// seven digits).
inline constexpr double kNyquistDamperBeta = 3.617421e-3;
/// Solve instants are integers in u = h / kDamperStepUnits, h the run's step
/// (2 r_cap, so every fine instant of a
/// refinement window, CDA half steps included, is a whole number of u).
inline constexpr std::int64_t kDamperStepUnits = 128;

class NyquistDamper {
 public:
  /// The trapezoidal samples a restart drops.
  static constexpr std::size_t kRestartSamples = 2;

  /// Forgets every sample (a start with no steady state).
  void reset();
  /// The rest at a steady state of peak phase phasors `v_v` [V] at the
  /// step's warped frequency, tan_half = tan(w h / 2) (src/emt/device.hpp
  /// NodePhasors): the window holds the samples of t = 0, -h, ..., -4h, so
  /// the first solve after row 0 continues the steady state, and the row-0
  /// solve injects rest_current_a(), the steady state's own value at t = 0
  /// (from the samples of -h to -5h). Exact for the discrete system with
  /// the admittance of admittance_per_siemens() in the steady-state solve.
  void rest(const std::array<std::complex<double>, 3>& v_v, double tan_half);
  /// The damper's admittance over G_d at the steady frequency,
  /// -z^-1 (1 - z^-1)^4 / 16 with z = e^{j w h} = (1 + j t) / (1 - j t):
  /// the current it draws from the terminal per volt and per siemens of
  /// gain, on the zero-sequence-free plane.
  [[nodiscard]] static std::complex<double> admittance_per_siemens(double tan_half);
  /// The same at any delay w = z^-1: -w (1 - w)^4 / 16.
  [[nodiscard]] static std::complex<double> admittance_at_delay(std::complex<double> w);
  /// Forgets every sample and drops the next kRestartSamples pushes: a CDA
  /// half step, after which the first two trapezoidal solves carry the
  /// restart's own non-smooth part.
  void restart();
  /// The terminal's phase voltages [V] after a trapezoidal solve at the
  /// instant t_u (in units of h / kDamperStepUnits). A push a restart drops
  /// still enters the window, but is not counted as held.
  void push(const three_phase::Vec3& v_v, std::int64_t t_u);
  /// The phase currents [A] the pending solve adds to the injection at gain
  /// g_s [S]: zero while the damper holds fewer than five samples or
  /// while its five samples' four gaps are not equal.
  [[nodiscard]] three_phase::Vec3 current_a(double g_s) const;
  /// The phase currents [A] of the row-0 solve at gain g_s after rest().
  [[nodiscard]] three_phase::Vec3 rest_current_a(double g_s) const;
  /// The current [A] of the pending solve: none on a CDA half
  /// step, the rest's own value on the row-0 solve (`initial`), otherwise
  /// current_a().
  [[nodiscard]] three_phase::Vec3 current_for_solve(double g_s, bool half_step, bool initial) const;

 private:
  std::array<three_phase::Vec3, kNyquistDamperOrder + 1> v_{};  // v_[0] the newest
  std::size_t held_ = 0;
  std::size_t skip_ = 0;                                   // pushes still to drop after a restart
  std::array<std::int64_t, kNyquistDamperOrder + 1> t_{};  // t_[k] the instant of v_[k] [u]

  /// Whether the five samples' four gaps are equal.
  [[nodiscard]] bool equally_spaced() const;
  three_phase::Vec3 rest_{};  // rest(): the alternation estimate at t = 0
};

}  // namespace dommel::devices
