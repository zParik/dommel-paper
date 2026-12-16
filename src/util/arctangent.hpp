#pragma once

// Dommel's own arctangent, the same bits on every IEEE platform.
// C and C++ do not
// require libm's atan and atan2 to be correctly rounded, so their last
// bits may differ between C libraries; the bus-frequency transducer takes
// one arctangent per bus per step, and the inverters' vang probe one
// full-circle angle.

namespace dommel::util {

/// atan(x) [rad] for every double x, within 10.7 ulp of the exact value
/// (first order in the unit roundoff), from +, -, *, / and sqrt
/// in a fixed order: x itself below 2^-27, the reciprocal identity for
/// |x| > 1, two half-angle steps and the Taylor polynomial to x^23. Odd:
/// arctangent(-x) is -arctangent(x) bit for bit. NaN gives NaN.
[[nodiscard]] double arctangent(double x);

/// The angle [rad] of the vector (re, im) in (-pi, pi], the quadrant from
/// the signs of re and im alone: arctangent(im / re) for re > 0, that plus
/// or minus fl(pi) for re < 0 (the sign of im, including -0), and for
/// re = 0 (either zero) +-pi / 2 by the sign of im, 0 at the origin. It
/// agrees with std::atan2 within 15 * DBL_EPSILON: the 10.7 ulp of
/// arctangent's own bound, 0.5
/// ulp for fl(pi)'s error, 0.5 ulp for the
/// sum, and std::atan2's own ulp. A NaN in either argument gives NaN.
/// Infinite re and im together give NaN (their quotient does); an infinite
/// im or re alone gives the axis or zero angle as the quotient does.
[[nodiscard]] double full_angle(double im, double re);

}  // namespace dommel::util
