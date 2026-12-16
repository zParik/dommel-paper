#pragma once

// A complex value as a mantissa and a binary exponent, m 2^e, for products
// that leave double's range: the loop network's determinant.
// Renormalisation uses frexp and ldexp,
// which are exact, so a product rounds as the plain product would wherever
// that is finite, which keeps the results the same on every platform.

#include "dommel/errors.hpp"

#include "util/magnitude.hpp"

#include <algorithm>
#include <cmath>
#include <complex>

namespace dommel::emt::detail {

/// m 2^e with max(|Re m|, |Im m|) in [1/2, 1), or m = 0 (then e = 0).
struct ScaledComplex {
  std::complex<double> m;
  int e = 0;
};

/// `v` in scaled form. A non-finite part is an Error.
[[nodiscard]] inline ScaledComplex scaled(std::complex<double> v, int e = 0) {
  const double big = std::max(std::abs(v.real()), std::abs(v.imag()));
  if (!std::isfinite(big)) {
    throw Error("ScaledComplex: a non-finite factor");
  }
  if (big == 0.0) {
    return {};
  }
  int k = 0;
  (void)std::frexp(big, &k);
  return {{std::ldexp(v.real(), -k), std::ldexp(v.imag(), -k)}, e + k};
}

[[nodiscard]] inline bool is_zero(const ScaledComplex& a) {
  return a.m == std::complex<double>{};
}

[[nodiscard]] inline ScaledComplex operator*(const ScaledComplex& a, std::complex<double> b) {
  return scaled(util::multiply(a.m, b), a.e);
}

[[nodiscard]] inline ScaledComplex operator*(const ScaledComplex& a, const ScaledComplex& b) {
  return scaled(util::multiply(a.m, b.m), a.e + b.e);
}

/// a / b as an ordinary complex. Error when b is zero or when the quotient
/// leaves double's range (an exponent gap beyond the format's).
[[nodiscard]] inline std::complex<double> ratio(const ScaledComplex& a, const ScaledComplex& b) {
  if (is_zero(b)) {
    throw Error("ScaledComplex: a ratio by zero");
  }
  if (is_zero(a)) {
    return {};
  }
  const long gap = static_cast<long>(a.e) - static_cast<long>(b.e);
  constexpr long kMaxGap = 1000;  // below double's 1023, room for the mantissa quotient
  if (gap > kMaxGap || gap < -kMaxGap) {
    throw Error("ScaledComplex: a ratio outside double's range");
  }
  const std::complex<double> q = util::divide(a.m, b.m);
  return {std::ldexp(q.real(), static_cast<int>(gap)), std::ldexp(q.imag(), static_cast<int>(gap))};
}

}  // namespace dommel::emt::detail
