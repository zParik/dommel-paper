#pragma once

// The magnitude of a complex number with the same bytes on every platform.
// Shared by the control models (src/control/) and
// the device stores (src/devices/), so it lives below both.

#include <cmath>
#include <complex>

namespace dommel::util {

/// |z|^2 = re^2 + im^2: basic operations only, each correctly rounded.
[[nodiscard]] inline double norm2(std::complex<double> z) {
  return (z.real() * z.real()) + (z.imag() * z.imag());
}

/// |z| as sqrt(re^2 + im^2): IEEE 754 basic operations and sqrt only, each
/// correctly rounded, so the same bytes on every platform. std::abs of a
/// std::complex calls hypot, whose rounding the C library chooses.
[[nodiscard]] inline double magnitude(std::complex<double> z) {
  return std::sqrt(norm2(z));
}

/// a b written out in real arithmetic, (ar br - ai bi) + j (ar bi + ai br):
/// the formula the C++ libraries use for finite operands, without their
/// NaN recovery (__muldc3 under GCC, C99 Annex G), whose presence and rule
/// differ between libraries.
[[nodiscard]] inline std::complex<double> multiply(std::complex<double> a, std::complex<double> b) {
  return {(a.real() * b.real()) - (a.imag() * b.imag()),
          (a.real() * b.imag()) + (a.imag() * b.real())};
}

/// a / b as a conj(b) / |b|^2, its two parts divided in real arithmetic:
/// std::complex's operator/ may scale by a library-chosen rule (C99 Annex
/// G), so its rounding is not fixed across platforms.
[[nodiscard]] inline std::complex<double> divide(std::complex<double> a, std::complex<double> b) {
  const double d = norm2(b);
  const std::complex<double> n = multiply(a, std::conj(b));
  return {n.real() / d, n.imag() / d};
}

}  // namespace dommel::util
