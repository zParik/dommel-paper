#pragma once

// The acceptance test's floor and residual bound of a held Jacobian: the
// componentwise rounding weights g of the residual's rows, the estimate of ||J^{-1} diag(s)||_inf
// that carries them to the update, and the residual bound at the Jacobian in use. Pure functions on
// spans the caller sizes; allocation-free. Internal to src/rms.

#include "dommel/rms/simulator.hpp"

#include "emt/sparse_lu.hpp"
#include "rms/network.hpp"

#include <limits>
#include <span>

namespace dommel::rms::detail {

/// The device blocks' relative accuracy, the eps_J of the residual bound and
/// of the acceptance floor.
inline constexpr double kJacobianRelErr = 1e-5;

/// The unit roundoff u = 2^-53 of double precision.
inline constexpr double kUnitRoundoff = std::numeric_limits<double>::epsilon() / 2.0;

/// m = 2 n_i + 2, the rounded terms of the KCL row of `net`'s Y_aug
/// with the most complex entries n_i.
[[nodiscard]] double max_row_terms(const Network& net);

/// The row weights g of the 2N real residual rows at the iterate
/// `v_pu` (N), with the devices' injections `i_pu` (N) and their map noise
/// `noise_pu` (N, by slot), into `g` (2N, real rows then imaginary):
/// g_q = 2 m u (sum_k |Y_R,qk| |x_k| + |I_q|) + noise_i, m = `row_terms`,
/// x = (Re V; Im V), Y_R the network's real values.
void row_weights(const Network& net, std::span<const Complex> v_pu, std::span<const Complex> i_pu,
                 std::span<const double> noise_pu, double row_terms, std::span<double> g);

/// LAPACK DLACN2's estimate (Higham, ACM TOMS 14(4), 1988) of
/// ||diag(s) J^{-T}||_1 = ||J^{-1} diag(s)||_inf, J the matrix `lu` holds
/// factored, through lu.solve_transposed and lu.solve, with `x`, `v` and
/// `sign` (each the size of `s`) as its vectors. A lower bound; at most
/// kNormEstimateIterations iterations and the final alternating-sign test.
[[nodiscard]] double inverse_norm_estimate(emt::detail::SparseLu& lu, std::span<const double> s,
                                           std::span<double> x, std::span<double> v,
                                           std::span<double> sign);

/// The largest g_q / s_q over the rows with s_q > 0, the factor by which
/// ||J^{-1} diag(g)|| is at most ||J^{-1} diag(s)||; +inf when a row has
/// s_q = 0 < g_q, where no such factor exists.
[[nodiscard]] double weight_ratio(std::span<const double> g, std::span<const double> s);

/// eps_J ||J||_inf kNewtonTolPu + 2 m u ||J||_inf v_max, with
/// `jacobian_norm` the Jacobian in use, m = `row_terms` and v_max the
/// largest |Re V_i|, |Im V_i| of `v_pu`.
[[nodiscard]] double residual_bound_pu(double jacobian_norm, double row_terms,
                                       std::span<const Complex> v_pu);

/// DLACN2's ITMAX: the iterations of inverse_norm_estimate.
inline constexpr int kNormEstimateIterations = 5;

/// The held floor's c_h is this factor times inverse_norm_estimate, a lower
/// bound (Hager and Higham's estimate is within a factor of about 3 in
/// practice; a measurement of the factored floor gave 1.4 to 24 times the
/// exact dense floor, never below it).
inline constexpr double kFloorSafety = 3.0;

}  // namespace dommel::rms::detail
