#include "util/arctangent.hpp"

#include <array>
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>

namespace dommel::util {

// The error bound of arctangent and its sameness across platforms need every
// operation below rounded once to double,
// which a wider evaluation format breaks.
static_assert(FLT_EVAL_METHOD == 0, "util::arctangent needs doubles evaluated as doubles");

namespace {

/// Below it atan x rounds to x: atan x lies within |x| u / 6 of x.
constexpr double kSmall = 0x1p-27;

/// fl(pi / 2) = 0x1.921fb54442d18p+0, 0.351 u (pi / 2) below pi / 2.
constexpr double kHalfPi = std::numbers::pi / 2.0;

/// The Taylor coefficients c_k = (-1)^k / (2 k + 1), k = 1 .. 11, each the
/// correctly rounded quotient (folded at compile time). After y^23 the
/// series leaves 0.0053 u at |y| <= tan(pi / 16) (truncation).
constexpr std::size_t kTerms = 11;
constexpr std::array<double, kTerms> kTaylor = [] {
  std::array<double, kTerms> c{};
  for (std::size_t k = 1; k <= kTerms; ++k) {
    c.at(k - 1) = (k % 2 == 1 ? -1.0 : 1.0) / static_cast<double>((2 * k) + 1);
  }
  return c;
}();

/// tan(theta / 2) from v = tan theta, |theta| < pi / 2.
double half_angle(double v) {
  return v / (1.0 + std::sqrt(1.0 + (v * v)));
}

/// atan y for |y| <= tan(pi / 16): y (1 + z (c_1 + z (c_2 + ... + z c_11))),
/// z = y y, by Horner from c_11 outward.
double taylor(double y) {
  const double z = y * y;
  double t = kTaylor.back();
  for (std::size_t i = kTerms - 1; i-- > 0;) {
    t = kTaylor.at(i) + (z * t);
  }
  return y * (1.0 + (z * t));
}

/// atan x for kSmall <= |x| <= 1: two half-angle steps take |x| to at most
/// tan(pi / 16), and the factor 4 is exact.
double reduced(double x) {
  return 4.0 * taylor(half_angle(half_angle(x)));
}

}  // namespace

double arctangent(double x) {
  const double m = std::abs(x);
  if (m < kSmall) {
    return x;
  }
  if (m > 1.0) {
    const double w = 1.0 / x;
    const double inner = std::abs(w) < kSmall ? w : reduced(w);
    return std::copysign(kHalfPi, x) - inner;
  }
  return reduced(x);
}

double full_angle(double im, double re) {
  if (std::isnan(im) || std::isnan(re)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  if (re == 0.0) {
    if (im == 0.0) {
      return 0.0;
    }
    return im > 0.0 ? kHalfPi : -kHalfPi;
  }
  const double a_rad = arctangent(im / re);
  if (re > 0.0) {
    return a_rad;
  }
  return a_rad + (std::signbit(im) ? -std::numbers::pi : std::numbers::pi);
}

}  // namespace dommel::util
