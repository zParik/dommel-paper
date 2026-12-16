#pragma once

// The argument-principle count of an analytic function's zeros in an
// annular sector: the winding of F on the
// sector's boundary by the cell rule,
// read as the signed count of the polygon's crossings of the negative real
// axis (comparisons and products only).

#include "emt/scaled_complex.hpp"

#include <array>
#include <complex>
#include <cstddef>
#include <functional>

namespace dommel::emt::detail {

/// { z : r_in <= |z| <= r_out, theta_a <= arg z <= theta_b }.
struct Sector {
  double theta_a_rad = 0.0;
  double theta_b_rad = 0.0;
  double r_in = 0.0;
  double r_out = 0.0;
};

struct SectorCount {
  int zeros = 0;
  std::size_t evaluations = 0;  // calls of F
  /// The contour moment sum over the accepted cells of z_mid log(F_b / F_a),
  /// which tends to 2 pi j times the sum of the zeros inside
  /// (Delves and Lyness).
  std::complex<double> moment{};
};

/// log(q) for |q - 1| <= min(1, |q|) / 2, the ratio of an accepted cell, as
/// 2 atanh((q - 1) / (q + 1)) by its series: IEEE operations only.
[[nodiscard]] std::complex<double> log_near_one(std::complex<double> q);

/// The mean of the zeros a count saw, moment / (2 pi j zeros); zeros > 0.
[[nodiscard]] std::complex<double> zero_mean(const SectorCount& c);

/// F(z), analytic on the sector.
using AnalyticFn = std::function<ScaledComplex(std::complex<double>)>;

/// The zeros of `f` in `s`, from `samples_per_edge` (at least 2) initial
/// cells per edge, each bisected until it passes the cell rule. A cell at
/// the floor that still fails, a zero sample, or a negative winding (a
/// pole inside) is a SolverError naming the sector. Error for a sector
/// outside -pi < theta_a < theta_b < 2 pi with a width below pi (a sector may
/// straddle the negative real axis, or the positive one about z = 1),
/// or 0 < r_in < r_out.
[[nodiscard]] SectorCount count_zeros(const AnalyticFn& f, const Sector& s,
                                      std::size_t samples_per_edge);

/// z inside s: its modulus within [r_in, r_out] and z between the two rays
/// (the sector spans less than pi), by cross products.
[[nodiscard]] bool inside(const Sector& s, std::complex<double> z);

/// The signed winding count_zeros takes, without its refusal of a negative
/// one: the finder compares a piece's halves at a finer resolution instead.
[[nodiscard]] SectorCount winding_of(const AnalyticFn& f, const Sector& s,
                                     std::size_t samples_per_edge);

/// winding_of with its own initial cells on each edge, in the order the
/// boundary is traversed: the outer arc (theta_a to theta_b), the ray at
/// theta_b inwards, the inner arc, the ray at theta_a outwards (each at
/// least 2). The audit reads its rays finer than its arcs.
[[nodiscard]] SectorCount winding_of(const AnalyticFn& f, const Sector& s,
                                     const std::array<std::size_t, 4>& samples_per_edge);

/// Initial cells per edge of s, in
/// winding_of's order, that make no cell longer than s's shortest edge, at
/// least `samples_per_edge` on every edge. A square sector keeps
/// samples_per_edge everywhere; a thin one gets more cells on its long edges.
[[nodiscard]] std::array<std::size_t, 4> cells_no_longer_than_shortest_edge(
    const Sector& s, std::size_t samples_per_edge);

/// F times p^-j, for a factor p with one
/// simple zero inside the box it is read on and no other zero or pole there.
using DeflatedFn = std::function<ScaledComplex(std::complex<double>, int)>;

/// The order of F at the one point of a small sector where p vanishes, read
/// by the argument principle on F p^-j: winding(F) = j + winding(F p^-j) for
/// every j, so the order is the j at which F p^-j winds 0. The first j is
/// winding(F) on `samples_per_edge` cells; each round counts the deflated
/// function on `confirm_samples` cells and adds its winding to j. The cell
/// rule misreads a zero of high order (a cell whose turn is a whole number
/// of revolutions passes it), and the deflated function's order is the
/// misread, low, which the rule reads. SolverError when no round reads 0.
struct BoxOrder {
  int order = 0;
  int first = 0;  // the count of F itself, before any round
  int rounds = 0;
};
[[nodiscard]] BoxOrder box_order(const DeflatedFn& f, const Sector& s, std::size_t samples_per_edge,
                                 std::size_t confirm_samples);

/// A real pole of the counted function,
/// z = (lh - r) / (lh + r) for an entry 1 / (r + lh (1 - w) / (1 + w)) of
/// the loop network's matrix (a series RL branch, lh = 2 l / h), and `rank`,
/// an upper bound on its order in det A (the rank of the entry's residue).
struct RealPole {
  double z = 0.0;
  int rank = 0;
};

/// The place of the pole of 1 / (r + lh (1 - w) / (1 + w)), where
/// r (1 + w) + lh (1 - w) = 0, z = 1 / w.
[[nodiscard]] inline double series_rl_pole(double r_ohm, double lh_ohm) {
  return (lh_ohm - r_ohm) / (lh_ohm + r_ohm);
}

}  // namespace dommel::emt::detail
