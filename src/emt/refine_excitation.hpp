#pragma once

// How much a switching excites a mode at a scored probe, and how much of
// it the probe reads: the residue of the
// probe's transfer from the switch's port at the mode, the bound on what
// the switching injects, and the probe's gain on a ring.

#include <complex>
#include <functional>
#include <span>
#include <utility>

namespace dommel::emt::detail {

/// Z(z): a probe's discrete transfer from a port, at z.
using TransferFn = std::function<std::complex<double>(std::complex<double>)>;
/// Every observable of one solve at z into its span.
using VectorTransferFn = std::function<void(std::complex<double>, std::span<std::complex<double>>)>;

/// The residue of Z at its simple pole z_k, from eight evaluations on the
/// circle |z - z_k| = radius (the trapezoid rule on a circle). The caller
/// keeps every other pole and zero at least four radii away.
[[nodiscard]] std::complex<double> residue_z(const TransferFn& z_fn, std::complex<double> z_k,
                                             double radius);

/// Several transfers at one point: writes each one's value at z into the
/// span (one entry per transfer).
using VectorFn = std::function<void(std::complex<double>, std::span<std::complex<double>>)>;

/// The residues of every transfer `sample` evaluates at their common simple
/// pole z_k, by residue_z's rule (eight points, one call each).
void residues_z(const VectorFn& sample, std::complex<double> z_k, double radius,
                std::span<std::complex<double>> r_z);

/// residues_z, and at each point z_k + radius w_i (|w_i| <= 1/2) the value
/// of every transfer less its pole, Z - R_z / (z - z_k), by Cauchy's formula
/// on the same eight samples: regular[i * r_z.size() + o].
void residues_and_regular_z(const VectorFn& sample, std::complex<double> z_k, double radius,
                            std::span<const std::complex<double>> w,
                            std::span<std::complex<double>> r_z,
                            std::span<std::complex<double>> regular);

/// The same residue in s, R_z ds/dz at z_k, s = (2/h) (z - 1) / (z + 1).
[[nodiscard]] std::complex<double> residue_s(std::complex<double> r_z, std::complex<double> z_k,
                                             double h_s);

/// What a switching injects at its port: the 60 Hz
/// part's amplitude, the offset's and the rings already present.
struct PortBound {
  double i_sym = 0.0;  // the symmetrical 60 Hz amplitude (peak)
  double i_dc = 0.0;   // the offset's initial value
  /// (s_j, A_j): each earlier ring's mode and amplitude at the port.
  std::span<const std::pair<std::complex<double>, double>> rings;
};

/// |U_e(s_k)| <= I_sym (|s_k| + w0) / (|s_k - j w0| |s_k + j w0|) + I_dc / |Im s_k|
/// + sum_j A_j / min(|s_k - s_j|, |s_k - conj s_j|) (each earlier ring a real
/// pair, s_j from either half plane). A ring flagged in `convolved` (one
/// flag per ring, or none) is in the convolution form and adds
/// only its far member, A_j / (2 |s_k - conj s_n|). SolverError at s_k =
/// +-j w0, on the real axis, or on an unflagged earlier ring's mode.
[[nodiscard]] double port_bound(const PortBound& q, std::complex<double> s_k, double w0_rad_s,
                                std::span<const char> convolved = {});

/// The member of the real ring {s_j, conj s_j} nearer s_k.
[[nodiscard]] std::complex<double> nearer_member(std::complex<double> s_k,
                                                 std::complex<double> s_j);

/// Whether an earlier ring whose nearer member is s_n takes the
/// convolution form on mode s_k: |w| <= 1/2, w its zero's offset from z_k
/// in residue radii, and |s_k - s_n| < e min(sigma_k, -Re s_n).
[[nodiscard]] bool convolution_form(std::complex<double> s_k, std::complex<double> s_n,
                                    double w_abs);

/// The real ring's amplitude, 2 |R_s| |U|, the conjugate pair counted once.
[[nodiscard]] double ring_amplitude(std::complex<double> r_s, double u_bound);

/// f (1 - x^2 / 12), x = 2 pi f h: a lower bound on the frequency at which
/// the trapezoid at step h runs a mode of frequency f
/// (the warped frequency).
[[nodiscard]] double warped_frequency_hz(double f_hz, double h_s);

/// The one-cycle phasor's gain on a ring of frequency f over every start
/// time and phase, 1 / (pi |f - f0| T0) + 1 / (pi (f + f0) T0), T0 = 1 / f0.
/// SolverError at f = f0.
[[nodiscard]] double phasor_gain(double f_hz, double f0_hz);

/// The PLL constants an inverter's f_meas gain needs.
struct PllRingGain {
  double kp = 0.0;        // proportional gain [pu]
  double ki = 0.0;        // integral gain [pu/s]
  double wb_rad_s = 0.0;  // rated angular frequency
  double t_f_s = 0.0;     // the frequency mean's window T_f
  double vt0_pu = 0.0;    // rest terminal voltage, the loop gain's factor
};

/// An inverter's f_meas (the angle form over T_f) per unit phase-voltage
/// ring at its terminal, closed loop: 2 w_b (K_p + K_i / w) / (pi w T_f (1 -
/// v_t0 w_b K_i / w^2)) Hz per pu, w = 2 pi |f - f0|.
/// SolverError at f = f0 or where the sensitivity bound has no finite value.
[[nodiscard]] double pll_angle_mean_gain(const PllRingGain& p, double f_hz, double f0_hz);

/// For several observables of one transfer at once: a bound
/// M >= max |X| on the circle |z| = rho, X = Z_p,e U_e, from `samples` points
/// refined by the cell rule (accept |X_b - X_a| <= eta min(|X_a|, |X_b|),
/// eta = 1/2) and M = (1 + eta) max |X_i|. Then every mode inside |z| < rho
/// together moves sample n by at most rho^n M. One evaluation per circle
/// sample gives every observable, a cell is accepted when the cell rule holds
/// for each, and bounds[k] is (1 + eta) times observable k's largest sample.
/// SolverError when a floor cell fails or above 2^16 samples.
void inner_ring_bounds(const VectorTransferFn& x_fn, double rho, std::size_t samples,
                       std::span<double> bounds);

/// The one-cycle phasor of the inner part over a read window whose largest
/// per-sample weight is 2 / n_w (n_w = N_p for an integer cycle, N / max a_m
/// otherwise):
/// (2 / n_w) sum rho^n M <= 2 M rho / (n_w (1 - rho)).
[[nodiscard]] double inner_phasor_bound(double m_bound, double rho, double n_w);

/// The offset's pole rho_d = e^{-h / tau} is taken at or above 3/4
/// (tau >= 3.48 h), a stated assumption.
inline constexpr double kOffsetPoleMin = 0.75;

/// max over |z| = rho of the injection's transform, I_sym rho / (1 -
/// rho) + I_dc rho / (rho_d - rho) + sum_j A_j rho / (|z_j| - rho), each ring's
/// zero z_j = (1 + s_j h / 2) / (1 - s_j h / 2) at step h_s, for every phase.
/// Error for rho outside (0, kOffsetPoleMin); SolverError for a ring with
/// |z_j| <= rho.
[[nodiscard]] double inner_injection_bound(const PortBound& q, double rho, double h_s);

}  // namespace dommel::emt::detail
