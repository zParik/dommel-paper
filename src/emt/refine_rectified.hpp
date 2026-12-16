#pragma once

// The refinement's rectified inputs: the
// bias a ring puts on a regulator that reads the instantaneous |v| of its
// terminal, and what the integral of that bias does to the angle of the
// centre of inertia. prepare() only; every function may allocate.

#include "dommel/emt/event_step.hpp"

#include "emt/circuit.hpp"
#include "emt/device.hpp"

#include <complex>
#include <memory>
#include <span>
#include <vector>

namespace dommel::emt::detail {

/// v[node], ground (-1) reading 0.
[[nodiscard]] inline std::complex<double> node_value(std::span<const std::complex<double>> v,
                                                     int node) {
  return node < 0 ? std::complex<double>{} : v[static_cast<std::size_t>(node)];
}

/// The bound on the integral over [0, inf) of the bias
/// |r_perp|^2 / (2 V) that a ring of mode s = -sigma + j w with per-phase
/// amplitude at most a_pu puts on |v| at a terminal of fundamental magnitude
/// v_pu: a^2 (1 + sigma / |s|) / (4 sigma V) [pu s]. Error for sigma <= 0 or
/// v_pu <= 0.
[[nodiscard]] double bias_integral_bound(double a_pu, std::complex<double> s, double v_pu);

/// The relative error of a ring's sampled energy (and so
/// of its bias's integral) when the event step `step` runs at h / r, the
/// window runs N more steps of h at h / r and the run continues at h:
/// [B (1 + x_r^2) - 1] + B Q (x^2 - x_r^2), x = w h / 2, x_r = x / r, B the
/// event step's energy factor |R(2 j x_r)|^2 and Q the discrete ring's
/// energy left at the window's end. CDA: B = (1 + x_r^2)^-2, the birth term
/// -x_r^2 / (1 + x_r^2). Four stages:
/// B = (1 + 4 x_r^2) / (1 + x_r^2)^4, the birth term (x_r^2 - 3 x_r^4 -
/// x_r^6) / (1 + x_r^2)^3. birth_term() is the first term with its sign,
/// birth_error() its magnitude, stretch_coefficient() B (x^2 - x_r^2), the
/// factor of Q in the second.
[[nodiscard]] double birth_term(double w_rad_s, double h_s, unsigned r, EventStep step);
[[nodiscard]] double birth_error(double w_rad_s, double h_s, unsigned r, EventStep step);
[[nodiscard]] double stretch_coefficient(double w_rad_s, double h_s, unsigned r, EventStep step);

/// One phase's ring of mode s_k when earlier rings take the convolution form
/// on it, with near members `near` (not empty),
/// a_pu the amplitude of its ring and regular parts and b_pu_s the
/// coefficient of its secular part [pu / s]: its L2 norm on [0, inf) is at
/// most alpha, and after time T at most e^{-sigma* T} (alpha + beta T).
/// Error when sigma* <= 0.
struct ConfluentNorm {
  double alpha = 0.0;  // [pu s^(1/2)]
  double beta = 0.0;   // [pu s^(-1/2)]
};
[[nodiscard]] ConfluentNorm confluent_norm(double a_pu, double b_pu_s, std::complex<double> s_k,
                                           std::span<const std::complex<double>> near);

/// The convolution form's energy error at ratio r: x_r^2 for the
/// window (and the event step) and x^2 - x_r^2, the factor of the tail
/// after it, x = w h / 2, x_r = x / r. Both bound the event step's own terms
/// under either event step, so they take no step.
[[nodiscard]] double convolved_birth_error(double w_rad_s, double h_s, unsigned r);
[[nodiscard]] double convolved_stretch_coefficient(double w_rad_s, double h_s, unsigned r);

/// Every synchronous machine of `devices` (DeviceStore::machine_terminals at
/// tan_half), in store order.
[[nodiscard]] std::vector<MachineTerminal> run_machines(
    std::span<const std::unique_ptr<DeviceStore>> devices, double tan_half);

/// On one topology: per machine, |S_i| = |dP_tot / d|V1_i|| [pu
/// power per pu voltage] with every other machine's EMF and every rotor
/// angle held (0 for a machine with no rectified input), and |V1_i| [pu],
/// both on the discrete steady state at f0_hz of `c` with its switches at
/// `closed` and every device at `stamps`.
struct BiasSensitivity {
  std::vector<double> s_pu;
  std::vector<double> v1_pu;
};
[[nodiscard]] BiasSensitivity bias_sensitivity(const Circuit& c, const Netlist& net, double f0_hz,
                                               std::span<const PhasorStamp> stamps,
                                               std::span<const char> closed,
                                               std::span<const MachineTerminal> machines);

}  // namespace dommel::emt::detail
