#pragma once

// The count-driven mode finder: each
// sector's zero count comes first; a sector with zeros is bisected until
// each piece holds one, and Newton from the piece's centre locates it,
// accepted only inside its piece.

#include "emt/mode_count.hpp"

#include <complex>
#include <cstddef>
#include <span>
#include <vector>

namespace dommel::emt::detail {

/// A discrete zero z of the loop determinant and the continuous mode
/// s = T(z) = (2/h) (z - 1) / (z + 1) it realises.
struct Mode {
  std::complex<double> z;
  std::complex<double> s;
  double f_hz = 0.0;       // Im s / (2 pi)
  double sigma_1_s = 0.0;  // -Re s
  bool conjugate = false;  // Im z < 0: the mirror of a mode above the axis
  int multiplicity = 1;    // zeros this entry stands for
  /// The run's discrete mode at h: z, or T^-1 of the continuous mode the
  /// inverters' PLL paths make, whose
  /// decay the ring keeps to the next event.
  std::complex<double> z_run;
};

/// The half width of the sector about z = 1 on which the sizing
/// counts the counted function's order there before dividing it out.
inline constexpr double kUnitBoxHalfWidth = 0x1p-20;

struct FinderLimits {
  std::size_t max_modes = 0;  // the mode table's size (deg F at prepare)
  /// The half width of the box about z = 1 whose order was divided
  /// out of f (0: none was); up to max_modes zeros inside it pair with the
  /// order's residue there, a dipole the audit's bound carries.
  double unit_box_rad = 0.0;
  /// The order at z = 1 that the search's f keeps and the audit's
  /// f_audit has divided out (0: none was).
  int unit_order = 0;
  /// The real poles of f and f_audit (the series RL entries' and
  /// the machine stators'), each with a bound on its order: the low wedge's
  /// winding counts its zeros less these poles, so the audit charges both.
  std::vector<RealPole> real_poles{};
  /// The largest power of two by which an audit ray's initial cells
  /// may be cut finer than the audit's own when no cut of its sector clears
  /// the bound at the audit's cells (1: the rays keep the audit's cells).
  std::size_t max_ray_factor = 1;
  int newton_iterations = 6;  // n_N of the cost model
  int max_depth = 32;         // bisections below the first count-1 piece
  std::size_t samples_per_edge = 4;
};

/// What one search did, for the cost reports.
struct FinderStats {
  std::size_t newton_failures = 0;  // count-1 pieces whose Newton failed and were cut again
  std::size_t clusters = 0;         // entries taken as a cluster
  /// Evaluations of F spent on pieces holding two or more zeros (their
  /// cuts and the m-fold check): the cost a multiple zero adds.
  std::size_t multi_evaluations = 0;
  /// Pieces whose count a finer recount revised.
  std::size_t recounts = 0;
  /// Evaluations of the audit recount of every sector.
  std::size_t audit_evaluations = 0;
  /// Sectors the audit found short and searched again.
  std::size_t audit_repairs = 0;
  /// Sectors searched again out to the audit's arc because a piece on the
  /// outer arc had no settled count.
  std::size_t outer_arc_searches = 0;
  /// The audit's sectors, and those of them counted on the search's F rather
  /// than on F_a (counted_on_f).
  std::size_t audit_sectors = 0;
  std::size_t audit_on_f = 0;
  std::size_t audit_sector0_on_f = 0;  // audits whose sector 0 was on F
  /// The largest factor an audit ray's cells were cut finer by.
  std::size_t audit_ray_factor = 0;
};

/// The modes of `f` in `region`, one per zero. A count-1 piece whose
/// Newton does not converge inside it within the iterations is bisected
/// again, to max_depth; past it, or when the children's counts do not add
/// up to the parent's, or above max_modes, a SolverError names the piece.
[[nodiscard]] std::vector<Mode> find_modes(const AnalyticFn& f, std::span<const Sector> region,
                                           double h_s, const FinderLimits& lim,
                                           FinderStats* stats = nullptr);
/// The same search on f, its audit counted on f_audit, a function
/// with f's zeros in the region (the sizing's counted function with its
/// order at z = 1 divided out, which the audit's bound needs and the search
/// would pay for on every arc).
[[nodiscard]] std::vector<Mode> find_modes(const AnalyticFn& f, const AnalyticFn& f_audit,
                                           std::span<const Sector> region, double h_s,
                                           const FinderLimits& lim, FinderStats* stats = nullptr);

/// The search region: `sectors` equal cuts of theta from
/// the angle per step of f_lo_hz up to pi - pi/128, then the Nyquist sector
/// [pi - pi/128, pi + pi/128]; |z| from 1/2 to 1 + 1e-7.
[[nodiscard]] std::vector<Sector> search_region(double h_s, double f_lo_hz, std::size_t sectors);

/// The zero at step h_s of a lumped mode s: (1 + s h / 2) / (1 - s h / 2), the
/// inverse of T.
[[nodiscard]] std::complex<double> bilinear_zero(std::complex<double> s, double h_s);

/// T(z) = (2 / h) (z - 1) / (z + 1) [1/s] at step h_s, the inverse of
/// bilinear_zero.
[[nodiscard]] std::complex<double> bilinear_mode(std::complex<double> z, double h_s);

/// T(z) at step h_s.
[[nodiscard]] Mode mode_of(std::complex<double> z, double h_s);

/// Mode m (found at another step) located at step h_to_s by
/// Newton on f_to, the counted function at h_to_s, from the bilinear image
/// of m.s. SolverError when Newton does not converge within accept_radius
/// of that image (the caller passes half the distance to the nearest other
/// mode's image, so the result is this mode's zero).
[[nodiscard]] Mode track_mode(const AnalyticFn& f_to, const Mode& m, double h_to_s,
                              double accept_radius);

/// The continuous mode of a line topology from its discrete zeros at
/// h and h / 2, (4 s(h/2) - s(h)) / 3 (the leading error second order).
[[nodiscard]] std::complex<double> richardson_s(const Mode& at_h, const Mode& at_half);

}  // namespace dommel::emt::detail
