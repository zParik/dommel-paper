#pragma once

// The stator DC offset of the RMS GENROU:
// the axis transfer and the machine's DC constants, the
// weights of the exact per-step integral, the modes of the DC
// network's eigenproblem, the per-step coefficients of the DC
// torque, the cutoff's bound and the per-machine mode truncation,
// as pure functions over caller-owned storage. Machine base
// unless a name says otherwise; complex arithmetic without complex
// division or magnitude, which are not the same on every platform. Internal to
// src/rms.

#include "devices/genrou_rotor.hpp"
#include "util/magnitude.hpp"

#include <complex>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string_view>
#include <vector>

namespace dommel::rms::detail {

/// The transfers H_d, H_q from axis current to subtransient flux
/// at j omega, Efd constant, no saturation.
struct AxisTransfers {
  std::complex<double> hd, hq;

  [[nodiscard]] std::complex<double> mean() const {
    return 0.5 * (hd + hq);
  }
  [[nodiscard]] std::complex<double> diff() const {
    return hd - hq;
  }
  /// c_dd = Im Hbar, the DC offset's braking coefficient [pu torque per
  /// pu current squared].
  [[nodiscard]] double c_dd() const {
    return mean().imag();
  }
};

/// The axis transfers at j `omega_rad_s` for the rotor of `k`, in real
/// arithmetic (the 2 x 2 inverse by its adjugate).
[[nodiscard]] AxisTransfers axis_transfers(const devices::genrou::RotorConstants& k,
                                           double omega_rad_s);

/// What the torque terms need of one machine, from its transfers at
/// j w_b: Hbar, dH / 2 and c_dd.
struct DcConstants {
  std::complex<double> hbar;
  std::complex<double> dh_half;
  double c_dd_pu = 0.0;
};

[[nodiscard]] DcConstants dc_constants(const AxisTransfers& t);

/// W0 and W1 of the rate `s_per_s` over a solve of `dt_s`.
struct RateWeights {
  std::complex<double> w0;
  std::complex<double> w1;
};

/// The series below |s dt| = kSeriesBelow, the closed forms above.
inline constexpr double kSeriesBelow = 0.5;
/// Terms of the series; the tail is below 0.5^21 / 21! relative.
inline constexpr int kSeriesTerms = 20;

[[nodiscard]] RateWeights rate_weights(std::complex<double> s_per_s, double dt_s);

/// e^{-s dt} in real arithmetic (std::exp, std::cos, std::sin).
[[nodiscard]] std::complex<double> decay_factor(std::complex<double> s_per_s, double dt_s);

/// Cyclic Jacobi sweeps before a SolverError (a symmetric matrix of
/// the order of the mode count converges in under ten; the cap is a guard).
inline constexpr int kMaxJacobiSweeps = 50;

/// The modes of (M_X / w_b) dy/dt + M_R y = 0 for the symmetric
/// M_X (positive definite) and M_R (positive semidefinite) of at most
/// `n_max` loop coordinates, with every buffer sized at construction, so
/// solve() allocates nothing.
class DcModes {
 public:
  explicit DcModes(std::size_t n_max);

  /// The inputs of solve(), n_max x n_max row-major each: the caller writes
  /// the leading n x n blocks of M_X and M_R [pu, system base] before
  /// every solve() (solve() overwrites neither's leading block).
  [[nodiscard]] std::span<double> reactance() {
    return x_;
  }
  [[nodiscard]] std::span<double> resistance() {
    return r_;
  }
  /// The modes of the leading n x n blocks of reactance() and
  /// resistance(), both symmetrised: M_X = C C^T by Cholesky, then cyclic
  /// Jacobi on C^{-1} M_R C^{-T} = Q M Q^T, V = C^{-T} Q (so V^T M_X V =
  /// I) and lambda = w_b diag(M). SolverError, prefixed with `where`, when
  /// M_X is not positive definite, a mode grows (mu below
  /// -kNegativeModeTol of the largest) or Jacobi does not converge.
  void solve(std::size_t n, double wb_rad_s, std::string_view where);

  [[nodiscard]] std::size_t size() const {
    return n_;
  }
  /// lambda_k [1/s].
  [[nodiscard]] double lambda(std::size_t k) const {
    return lambda_.at(k);
  }
  /// The first size() rates.
  [[nodiscard]] std::span<const double> lambdas() const {
    return std::span<const double>(lambda_).first(n_);
  }
  /// V_ik (coordinate i, mode k).
  [[nodiscard]] double v(std::size_t i, std::size_t k) const {
    return v_.at((i * n_max_) + k);
  }
  /// The bytes its buffers hold (their capacities).
  [[nodiscard]] std::size_t bytes() const;
  /// What a DcModes of `n_max` holds: seven real n_max x n_max matrices
  /// and the rates.
  [[nodiscard]] static std::size_t bytes_for(std::size_t n_max);

 private:
  void symmetrise();
  void cholesky(std::string_view where);
  void reduce();
  void jacobi(std::string_view where);
  [[nodiscard]] bool jacobi_converged() const;
  void rotate(std::size_t p, std::size_t q);
  void modes(double wb_rad_s, std::string_view where);

  std::size_t n_max_;
  std::size_t n_ = 0;
  std::vector<double> r_, x_, c_, s_, q_, w_;
  std::vector<double> lambda_, v_;
};

/// mu below -kNegativeModeTol times the largest |mu| is a growing
/// mode, refused; above it, rounding of a zero eigenvalue, kept as computed
/// (the cutoff then never switches that DC off).
/// R_t is positive semidefinite for a
/// passive network, so no physical mode is negative and the test only separates rounding from an
/// R_t that is not passive (a negative resistance or conductance in the data). Rounding side:
/// Jacobi's eigenvalues carry about n eps max|mu| of error, the reduction C^{-1} R C^{-T} about eps
/// cond(M_X) max|mu| (a lossless mode then computes as a small mu of either sign), far below 1e-9
/// for cond(M_X) up to about 1e6. Physics side: a kept mode of mu in [-1e-9, 0) max|mu| grows at
/// most at 1e-9 lambda_max (2.3e-6 /s at 2 262 /s), a factor of 1 + 2.3e-5 over a 10 s run.
inline constexpr double kNegativeModeTol = 1e-9;

/// The weights of the network's rates over a solve of `dt_s`: per
/// mode k the rate s_k = lambda_k + j w_b and its decay factor e^{-s_k dt},
/// per pair (k, l) W0 at lambda_k + lambda_l (real) and W0, W1 at s_k + s_l.
struct DcWeights {
  explicit DcWeights(std::size_t n_max);
  /// The weights of the rates `lambda` (at most n_max) [1/s].
  void form(std::span<const double> lambda, double wb_rad_s, double dt_s);
  /// The bytes its buffers hold (their capacities).
  [[nodiscard]] std::size_t bytes() const;
  /// What a DcWeights of `n_max` holds: 48 n_max + 40 n_max^2 bytes.
  [[nodiscard]] static std::size_t bytes_for(std::size_t n_max);

  std::size_t n_max;
  double dt_s = 0.0;
  std::vector<RateWeights> single;          // n
  std::vector<std::complex<double>> decay;  // n
  std::vector<double> pair_real;            // n x n
  std::vector<RateWeights> pair;            // n x n
};

/// What one machine's step needs of its DC. Inactive (all zero) when
/// the machine holds no DC: then genrou_rms_step adds nothing.
struct DcStep {
  bool active = false;
  double j0_pu_s = 0.0;  // J0 [pu torque s, machine base]
  std::complex<double> p1, r1;
  std::complex<double> hbar, dh_half;
};

/// The start-point quantities of the step at t_n:
/// Psi_n, I_n (I_post on the
/// first solve after a switching event), and the machine's frame unit F =
/// e^{j(delta - pi/2)} at its angle (the one the store already formed for
/// Psi_n, so the step path forms no second sine and cosine).
struct DcStart {
  std::complex<double> psi_pu;
  std::complex<double> i_pu;
  std::complex<double> frame;
};

/// The terms P0, P1, R0, R1, Q0 and J0 of a machine whose network-frame
/// amplitudes at t_n are `amp`, amp[j] that of mode `mode[j]` (the modes it
/// keeps), under the weights `w`.
[[nodiscard]] DcStep dc_step(std::span<const std::complex<double>> amp,
                             std::span<const std::uint32_t> mode, const DcWeights& w,
                             const DcConstants& c, const DcStart& start);

/// J over the step for the end point with network-frame flux
/// `psi_pu`, current `i_pu` and frame unit `frame` = e^{j(delta - pi/2)}.
[[nodiscard]] double dc_torque_integral(const DcStep& dc, std::complex<double> psi_pu,
                                        std::complex<double> i_pu, std::complex<double> frame);

/// The stator DC's speed tolerance [pu speed], two orders below the 1e-8 pu
/// speed threshold of the run, so the bound may grow a hundredfold after
/// the cutoff (|Psi''| and |I| of a machine between events stay well inside
/// that: a fault, which raises |I| most, is a new event that forms a new DC)
/// and the run still holds that threshold against the run without the cutoff.
/// The per-machine truncation spends kDcTruncationShare of it and the final
/// cutoff the rest.
inline constexpr double kDcCutoffSpeedPu = 1e-10;
/// The share of kDcCutoffSpeedPu each machine's truncation may spend; the
/// final cutoff fires at the other share. Any share in (0, 1) keeps the sum
/// within the tolerance; one half leaves the cutoff's timing as close to
/// the untruncated one as the truncation's saving allows.
inline constexpr double kDcTruncationShare = 0.5;

/// The bracket of the speed bound for a machine:
/// |Psi| + (|Hbar| + |dH/2|) |I| and c_dd + |dH/2|, and 2H [machine
/// base].
struct DcBoundTerms {
  double fixed_pu = 0.0;
  double per_dc = 0.0;
  double two_h_s = 0.0;
};

[[nodiscard]] DcBoundTerms dc_bound_terms(const DcConstants& c, double psi_pu, double i_pu,
                                          double two_h_s);

/// An upper bound on |w(inf) - w(t)| that the DC torques of
/// a machine with bound terms `b` can still cause from its network-frame
/// amplitudes `amp` (amp[j] of mode `mode[j]`, rate lambda[mode[j]]) at t,
/// |Psi''| and |I| held at their values at t:
///   (L / 2H) (fixed + per_dc sum_j |A_j|),  L = sum_j |A_j| / lambda_j,
/// from |Te_dc| <= that bracket times |D| and int_t^inf |D| <= L. Infinite
/// when an amplitude's mode has lambda <= 0 (no decay); 0 without a DC.
[[nodiscard]] double dc_speed_bound_pu(std::span<const std::complex<double>> amp,
                                       std::span<const std::uint32_t> mode,
                                       std::span<const double> lambda, const DcBoundTerms& b);

/// A mode whose image at a machine's stator is at most this times
/// the sum of all its images' magnitudes is a rounding zero (4 u, u =
/// 2^-53: the image W_{s k} c_k of a mode whose loops cancel at the stator
/// is a sum of products that cancel to a few roundings of the largest),
/// left out so no 0 / 0 enters the truncation's bound.
inline constexpr double kDcZeroImage = 4.0 * 0x1p-53;

/// A machine's amplitudes A_k = share(k) / `base_ratio` of
/// the `n` modes whose image share(k) (its stator's W_{s k} c_k, system
/// base) exceeds kDcZeroImage times the sum of all images' magnitudes, into
/// `amp` and their modes into `mode`, in mode order. Returns their count.
// amp and mode hold n entries (the caller's buffers of n_s).
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
template <class Share>
[[nodiscard]] std::size_t keep_images(std::size_t n, const Share& share, double base_ratio,
                                      std::span<std::complex<double>> amp,
                                      std::span<std::uint32_t> mode) {
  double sum = 0.0;
  for (std::size_t k = 0; k < n; ++k) {
    sum += util::magnitude(share(k));
  }
  std::size_t kept = 0;
  for (std::size_t k = 0; k < n; ++k) {
    const std::complex<double> a = share(k);
    if (util::magnitude(a) > kDcZeroImage * sum) {
      amp[kept] = a / base_ratio;
      mode[kept] = static_cast<std::uint32_t>(k);
      ++kept;
    }
  }
  return kept;
}
// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

/// One entry of a machine's truncation, its bound and its place.
struct DcModeBound {
  double bound_pu;
  std::uint32_t slot;
};

/// Drops from the first `count` entries of a machine's `amp` and
/// `mode` the longest run of the smallest bounds b_j = (|A_j| / lambda_j)
/// (fixed + 2 per_dc sum_l |A_l|) / 2H (ties by slot) whose sum, added to
/// `dropped_pu`, stays at most `budget_pu`; adds their sum to `dropped_pu`
/// and compacts the kept entries in their order. `work` holds `count`
/// entries. Returns the kept count. A mode of lambda <= 0 has an infinite
/// bound and is never dropped.
[[nodiscard]] std::size_t truncate_modes(std::span<std::complex<double>> amp,
                                         std::span<std::uint32_t> mode, std::size_t count,
                                         std::span<const double> lambda, const DcBoundTerms& b,
                                         double budget_pu, double& dropped_pu,
                                         std::span<DcModeBound> work);

/// J's derivative at the end point of dc_torque_integral with
/// rotor-frame current `i_rot` = id + j iq and flux `psi_rot` = psi''d + j
/// psi''q = alpha + diag(beta) i (alpha fixed, beta = (`beta_d`,
/// `beta_q`)), frame unit `frame`: dJ = t_id did + t_iq diq + u_delta
/// d delta, the rotor-frame flux and current held under d delta [pu torque
/// s per pu current, per rad].
struct DcGradient {
  double t_id_pu_s = 0.0;
  double t_iq_pu_s = 0.0;
  double u_delta_pu_s = 0.0;
};

[[nodiscard]] DcGradient dc_torque_gradient(const DcStep& dc, std::complex<double> psi_rot,
                                            std::complex<double> i_rot, double beta_d,
                                            double beta_q, std::complex<double> frame);

}  // namespace dommel::rms::detail
