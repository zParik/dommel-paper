#pragma once

// One dense complex LU with partial pivoting over caller-owned storage:
// factor once, solve many right
// sides. The stator DC model's two eliminations use it: DcModes' inverse of
// the ports' internal-node admittance matrix (n_m x n_m) and the event-time
// network's matrix (N x N, src/rms/switching_network.hpp). Each caller
// passes its own refusal policy as the smallest pivot it admits. Real
// arithmetic for every reciprocal (no complex division), a fixed loop order
// and no threads, so the same bytes on every platform.
// Nothing here allocates. Internal to src/rms.

#include <complex>
#include <cstddef>
#include <optional>
#include <span>

namespace dommel::rms::detail {

/// Where dense_lu_factor stopped: the column whose pivot was refused and
/// that pivot's re^2 + im^2.
struct DenseLuRefusal {
  std::size_t column;
  double pivot_norm2;
};

/// Factors the n x n matrix in the first n rows of `a` (row-major, row k at
/// a[k * ld], ld >= n) in place as P A = L U, L unit lower triangular below
/// the diagonal, U on and above it. Partial pivoting: at column k the pivot
/// row is the first row at or below k whose entry has the largest re^2 +
/// im^2 (ties to the lowest index), recorded in perm[k] and swapped with row
/// k across the whole row. Stops at the first column whose pivot's re^2 +
/// im^2 is not above `min_pivot_norm2` and returns it, `a` and `perm` then
/// partly factored; std::nullopt when every pivot passed. Rows whose entry
/// in the pivot column is exactly zero are skipped (no work, no rounding),
/// so a block-diagonal or sparse matrix pays for its fill only. Cost (8/3)
/// n^3 real flops at most. std::logic_error for spans too short.
[[nodiscard]] std::optional<DenseLuRefusal> dense_lu_factor(std::span<std::complex<double>> a,
                                                            std::size_t n, std::size_t ld,
                                                            std::span<std::size_t> perm,
                                                            double min_pivot_norm2);

/// b <- A^{-1} b (n entries) with the factors `lu` and `perm` of a
/// dense_lu_factor call on (n, ld) that returned std::nullopt: the row swaps
/// in order, then forward and back substitution. 8 n^2 real flops.
/// std::logic_error for spans too short.
/// The same with a threshold per column: column k's pivot is refused when
/// its re^2 + im^2 is not above min_pivot_norm2[k] (n entries), so a caller
/// can scale each column's test by that column's own entries.
[[nodiscard]] std::optional<DenseLuRefusal> dense_lu_factor(
    std::span<std::complex<double>> a, std::size_t n, std::size_t ld, std::span<std::size_t> perm,
    std::span<const double> min_pivot_norm2);

void dense_lu_solve(std::span<const std::complex<double>> lu, std::size_t n, std::size_t ld,
                    std::span<const std::size_t> perm, std::span<std::complex<double>> b);

}  // namespace dommel::rms::detail
