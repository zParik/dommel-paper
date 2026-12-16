#pragma once

// The quadrature of the fundamental phasor: the exact integral of a sampled
// signal's piecewise-linear interpolant over a window whose edges need not
// fall on samples.
// `fundamental_magnitude_pu` (compare.cpp) integrates the real and imaginary
// parts of its integrand with it. The partial-interval rule is checked
// against a grid that has the edges as samples.

#include <span>

namespace dommel::compare::detail {

/// The integral over [lo, hi] of the linear interpolant of the samples
/// (t_n, y_n): the trapezoid rule on every whole interval inside, and at an
/// edge x inside an interval [t_n, t_n+1] the interpolant's exact partial
/// integral from t_n to x, h (theta y_n + theta^2 / 2 (y_n+1 - y_n)) with
/// h = t_n+1 - t_n and theta = (x - t_n) / h. Preconditions, checked by the
/// caller: `t` strictly increasing with at least two samples, `y` as long
/// as `t`, t_0 <= lo <= hi <= t_back.
[[nodiscard]] double interpolant_integral(std::span<const double> t, std::span<const double> y,
                                          double lo, double hi);

}  // namespace dommel::compare::detail
