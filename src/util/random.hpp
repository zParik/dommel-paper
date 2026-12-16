#pragma once

// Draws from a caller-owned std::mt19937_64.
// std:: distributions differ between standard libraries; these do not, so a
// seed gives the same numbers on every platform. mt19937_64's own output is
// fixed by the C++ standard ([rand.predef]: the 10000th draw of a
// default-constructed engine is 9981545732273789042).

#include "dommel/errors.hpp"

#include <cstdint>
#include <limits>
#include <random>

namespace dommel::util {

/// A uniform double in [lo, hi) from the top 53 bits of one draw. Every
/// draw in a statement of its own: argument evaluation order is
/// unspecified, and GCC and Clang differ.
inline double uniform(std::mt19937_64& rng, double lo, double hi) {
  constexpr int kMantissaBits = 53;
  constexpr int kDropBits = 64 - kMantissaBits;
  constexpr double kScale = 1.0 / static_cast<double>(std::uint64_t{1} << kMantissaBits);
  const double unit = static_cast<double>(rng() >> kDropBits) * kScale;
  return lo + ((hi - lo) * unit);
}

/// A uniform index in [0, n), n >= 1, without modulo bias: draws at or
/// above the largest multiple of n that fits in 64 bits are redrawn.
/// The rejection
/// probability is p <= n / 2^64 (equality iff n divides 2^64, i.e. n is a
/// power of two, including n = 1), so the loop's expected length 1/(1-p)
/// is at most 1/(1 - n/2^64), indistinguishable from 1 for any n used
/// here. Throws Error for n == 0.
inline std::uint64_t uniform_index(std::mt19937_64& rng, std::uint64_t n) {
  if (n == 0) {
    throw Error("uniform_index: n must be >= 1, got 0");
  }
  constexpr std::uint64_t kMax = std::numeric_limits<std::uint64_t>::max();
  const std::uint64_t limit = kMax - (kMax % n);
  std::uint64_t x = rng();
  while (x >= limit) {
    x = rng();
  }
  return x % n;
}

}  // namespace dommel::util
