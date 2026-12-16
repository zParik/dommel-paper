#pragma once

// Three-phase helpers of the device stores (genrou.cpp, wecc_ibr.cpp): the
// positive sequence of a phasor set, the phase rotation, the angles of the
// three phases, the instantaneous power and reactive power, an inverter's
// power-flow current, and the rated frequency check. Allocation-free except
// check_rated_frequency's throw. The magnitude of a phasor is
// util::magnitude (util/magnitude.hpp), which the control models share.

#include "dommel/errors.hpp"

#include "emt/circuit.hpp"
#include "util/elementary.hpp"
#include "util/magnitude.hpp"

#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <format>
#include <numbers>
#include <span>
#include <string>
#include <string_view>

namespace dommel::devices::three_phase {

using cd = std::complex<double>;
using Vec3 = std::array<double, 3>;

inline constexpr double kHalfSqrt3 = std::numbers::sqrt3 / 2.0;
inline constexpr cd kA{-0.5, kHalfSqrt3};  // e^{j 2pi/3}

// Per-step code indexes three-element arrays with operator[] (fixed size 3,
// loop bounds 0..2), as the engine's own kernels do.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access,cppcoreguidelines-pro-bounds-constant-array-index)

/// g times x's projection on the zero-sequence-free plane, x - mean(x)
/// (the Nyquist damper's and the passive cover's currents per volt).
[[nodiscard]] inline Vec3 plane_scaled(Vec3 x, double g) {
  const double mean = (x.at(0) + x.at(1) + x.at(2)) / 3.0;
  for (double& e : x) {
    e = g * (e - mean);
  }
  return x;
}

/// Entry (j, l) of the projector I - J / 3 onto that plane, the factor of a
/// stamp g (I - J / 3) at the phase nodes.
[[nodiscard]] inline double plane_factor(std::size_t j, std::size_t l) {
  return (j == l ? 1.0 : 0.0) - (1.0 / 3.0);
}

/// Phase k of a positive-sequence set: e^{-j k 2pi/3} (a, b, c = 1, a^2, a).
[[nodiscard]] inline cd phase_rotation(std::size_t k) {
  return util::polar(1.0, -2.0 * std::numbers::pi / 3.0 * static_cast<double>(k));
}

/// e^{-j w h} from t = tan(w h / 2), without a complex division, whose rounding
/// differs between platforms: (1 - j t) / (1 + j t) = ((1 - t^2) - 2 j t) / (1 + t^2).
[[nodiscard]] inline cd back_turn(double tan_half) {
  const double den = 1.0 + (tan_half * tan_half);
  return {(1.0 - (tan_half * tan_half)) / den, -2.0 * tan_half / den};
}

/// The phasors at the three phase nodes `nodes` of the initial phasor set `v`
/// (ground reads 0).
[[nodiscard]] inline std::array<cd, 3> gather_phasors(std::span<const cd> v,
                                                      const std::array<int, 3>& nodes) {
  std::array<cd, 3> out{};
  for (std::size_t j = 0; j < out.size(); ++j) {
    out.at(j) = emt::detail::phasor_at(v, nodes.at(j));
  }
  return out;
}

/// The voltages at the three phase nodes `nodes` of the solution `x`, a
/// `SolverError` naming `name` and `t_s` when one is not finite.
[[nodiscard]] inline Vec3 gather_terminal_v(std::span<const double> x,
                                            const std::array<int, 3>& nodes,
                                            const std::string& name, double t_s) {
  Vec3 v{};
  for (std::size_t j = 0; j < v.size(); ++j) {
    v.at(j) = emt::detail::at(x, nodes.at(j));
  }
  if (!(std::isfinite(v.at(0)) && std::isfinite(v.at(1)) && std::isfinite(v.at(2)))) {
    throw SolverError(std::format(
        "{}: the terminal voltage is not finite at t = {} s (the network solution diverged)", name,
        t_s));
  }
  return v;
}

/// Positive-sequence component (x_a + a x_b + a^2 x_c) / 3.
[[nodiscard]] inline cd positive_sequence(const std::array<cd, 3>& x) {
  return (x[0] + util::multiply(kA, x[1]) + util::multiply(util::multiply(kA, kA), x[2])) / 3.0;
}

/// cos and sin of theta_k = theta - k 2pi/3 (k = 0, 1, 2) from cos/sin theta.
struct PhaseAngles {
  Vec3 cos;
  Vec3 sin;
};
[[nodiscard]] inline PhaseAngles phase_angles(double c, double s) {
  return {.cos = {c, (-0.5 * c) + (kHalfSqrt3 * s), (-0.5 * c) - (kHalfSqrt3 * s)},
          .sin = {s, (-0.5 * s) - (kHalfSqrt3 * c), (-0.5 * s) + (kHalfSqrt3 * c)}};
}

/// Instantaneous power sum v_k i_k and reactive power ((vb - vc) ia + (vc -
/// va) ib + (va - vb) ic) / sqrt(3) of currents `i` [A] out of the device at
/// voltages `v` [V], both divided by `s_base_va`.
struct InstantPower {
  double p;
  double q;
};
[[nodiscard]] inline InstantPower instantaneous_pq(const Vec3& v, const Vec3& i, double s_base_va) {
  const double inv = 1.0 / s_base_va;
  return {.p = ((v[0] * i[0]) + (v[1] * i[1]) + (v[2] * i[2])) * inv,
          .q = (((v[1] - v[2]) * i[0]) + ((v[2] - v[0]) * i[1]) + ((v[0] - v[1]) * i[2])) /
               std::numbers::sqrt3 * inv};
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access,cppcoreguidelines-pro-bounds-constant-array-index)

/// S = (3/2) V conj(I) for peak phase phasors.
inline constexpr double kPeakPowerFactor = 1.5;

/// I = conj(S / (1.5 V)) = conj(S) V / (1.5 |V|^2) [peak A] at peak phasor V
/// [V], written without a complex division (the bytes are then the same on
/// every platform): the power-flow current an inverter store injects at its
/// start.
[[nodiscard]] inline cd power_flow_current_a(cd s_va, cd v_v) {
  const double v_mag_v = util::magnitude(v_v);
  return std::conj(s_va) * v_v / (kPeakPowerFactor * v_mag_v * v_mag_v);
}

/// Throws `NetlistError` naming inverter `name` unless set_steady_state() has
/// its power-flow terminal voltage (`has_v_pf`); `adder` is the netlist call
/// that takes it.
inline void require_pf_voltage(const std::string& name, bool has_v_pf, std::string_view adder) {
  if (!has_v_pf) {
    throw NetlistError(name +
                       ": set_steady_state() needs the inverter's power-flow terminal voltage (" +
                       std::string(adder) + " v_pf_pu) to fix its current");
  }
}

/// Throws `SolverError` naming inverter `name` when the initial phasor set is
/// empty: the zero state has no voltage for its PLL.
inline void require_initial_state(const std::string& name, bool phasors_empty) {
  if (phasors_empty) {
    throw SolverError(name +
                      ": an inverter needs an initial steady state (set_steady_state or "
                      "set_initial_phasors); the zero state has no voltage for its PLL");
  }
}

/// The bound of a PLL frame's offset at t = 0 [rad]: delta0 is a
/// util::full_angle, in [-pi, pi].
inline constexpr double kPllOffsetBoundRad = std::numbers::pi;

/// The current an inverter delivers into the network at the initial steady
/// state: `i_pf_a` when it starts from set_steady_state()'s injection, else
/// the power-flow current of `s_va` at the terminal's positive-sequence
/// phasor `v1_v`. `SolverError` when `v1_v` is zero (no angle for the PLL).
[[nodiscard]] inline cd inverter_network_current_a(const std::string& name, cd v1_v,
                                                   bool from_steady_state, cd i_pf_a, cd s_va) {
  if (util::magnitude(v1_v) == 0.0) {
    throw SolverError(name +
                      ": zero terminal voltage at the initial steady state (no angle for the "
                      "PLL to lock to)");
  }
  return from_steady_state ? i_pf_a : power_flow_current_a(s_va, v1_v);
}

/// Relative tolerance of check_rated_frequency. Chosen, not derived: far above
/// the rounding of a frequency read from a case file (about 1e-16) and far
/// below any real mismatch (50 Hz against 60 Hz is 0.17).
inline constexpr double kRatedFrequencyRelTol = 1e-9;

/// Throws `NetlistError` unless the initial steady state runs at the
/// device's rated frequency within kRatedFrequencyRelTol.
inline void check_rated_frequency(const std::string& name, std::string_view noun, double rated_hz,
                                  double f_hz) {
  if (std::abs(f_hz - rated_hz) > kRatedFrequencyRelTol * rated_hz) {
    throw NetlistError(name + ": the initial steady state is at " + std::to_string(f_hz) +
                       " Hz but the " + std::string(noun) + "'s rated frequency f_hz is " +
                       std::to_string(rated_hz) + " Hz");
  }
}

}  // namespace dommel::devices::three_phase
