#pragma once

// Dommel's own sine, cosine, tangent, exponential and guarded vector length,
// the same bits on every IEEE platform.
// C and C++ do not require libm's sin,
// cos, exp or hypot to be correctly rounded, so their last bits may differ
// between C libraries (glibc, the macOS libm, the Windows UCRT); these are
// built from +, -, *, / and sqrt, which IEEE 754 rounds correctly, in a
// fixed order. util::arctangent (arctangent.hpp) is the inverse tangent.

#include <cmath>
#include <complex>
#include <string_view>

namespace dommel::util {

/// The sine and cosine of one argument.
struct SinCos {
  double sin = 0.0;
  double cos = 1.0;
};

/// The largest |x| sincos accepts [rad]: 2^24, about 1.7e7 rad, 44500 s of
/// a 60 Hz angle (the reduction's products stay exact below it).
inline constexpr double kMaxSinCosArgument = 0x1p+24;

/// sin x and cos x for |x| <= kMaxSinCosArgument, each within 4 ulp plus 2^-85
/// absolute of the exact value (the reduction's error near a multiple of
/// pi / 2), first order in the unit roundoff.
/// NaN gives NaN for both.
/// SolverError for a larger or infinite |x|, naming the bound. sin(-0) is -0.
[[nodiscard]] SinCos sincos(double x);
[[nodiscard]] double sine(double x);
[[nodiscard]] double cosine(double x);

/// An angle w t + offset that grows with the run's time t goes to sincos, so a
/// run must end before it leaves kMaxSinCosArgument.
/// `NetlistError` naming `who` and its `what` when
/// |w_rad_s| t_end_s + offset_bound_rad (the bound of |offset| at t = 0)
/// exceeds it, with the longest run that fits; prepare() calls it.
void require_angle_range(std::string_view who, std::string_view what, double w_rad_s,
                         double t_end_s, double offset_bound_rad);

/// The run-time side of that rule: `SolverError` for the angle theta_rad =
/// w_rad_s t_s + offset of `who` (its `what`) past kMaxSinCosArgument,
/// naming the cause: the offset (a rotor or PLL angle that slipped or
/// diverged) when w t is inside the range, else the run's length.
[[noreturn]] void throw_angle_range(std::string_view who, std::string_view what, double theta_rad,
                                    double w_rad_s, double t_s);

/// throw_angle_range when |theta_rad| > kMaxSinCosArgument; a compare on the
/// time loop's path otherwise.
inline void check_angle(std::string_view who, std::string_view what, double theta_rad,
                        double w_rad_s, double t_s) {
  if (!(std::abs(theta_rad) <= kMaxSinCosArgument)) {
    throw_angle_range(who, what, theta_rad, w_rad_s, t_s);
  }
}

/// sin x / cos x from sincos, within 9 ulp plus 2^-84 / cos^2 x.
/// Same domain as sincos.
[[nodiscard]] double tangent(double x);

/// e^x within 3 ulp, for x in [-708.39, 709.78] (normal results); +0 below
/// -745.14 (where the exact value rounds to 0), gradual underflow between
/// (bound weaker), +inf above 709.782712893384, NaN for NaN. e^0 is exactly 1.
[[nodiscard]] double exponential(double x);

/// ln x within 4 ulp, for finite x > 0 (subnormal x included); -inf for +-0,
/// NaN for x < 0 and for NaN, +inf for +inf.
[[nodiscard]] double logarithm(double x);

/// 10^y as exponential(y fl(ln 10)): within (3 + 4.7 |y|) ulp;
/// the relays' curves take it at
/// prepare.
[[nodiscard]] double power_of_ten(double y);

/// log10 x as logarithm(x) fl(1 / ln 10): within 5.2 ulp.
[[nodiscard]] double log_ten(double x);

/// r (cos theta + j sin theta) with sincos: the bits of std::polar's
/// formula on every platform.
[[nodiscard]] std::complex<double> polar(double r, double theta);

/// The bounds of radius's direct formula: below kRadiusMax the squares
/// cannot overflow, above kRadiusMin they cannot fall into the subnormal
/// range. Below kRadiusMin radius scales by a power of two first.
inline constexpr double kRadiusMax = 0x1p+500;
inline constexpr double kRadiusMin = 0x1p-500;

/// sqrt(a a + b b), the replacement of std::hypot, within 2 ulp,
/// subnormal arguments and results included. SolverError when the larger
/// of |a| and |b| is finite and above kRadiusMax (where the squares could
/// overflow). 0 for (0, 0); an infinity in either argument gives +inf and
/// a NaN (with no infinity) NaN, as hypot does.
[[nodiscard]] double radius(double a, double b);

}  // namespace dommel::util
