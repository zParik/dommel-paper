#include "protection/angle_trend.hpp"

#include "dommel/errors.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <format>
#include <optional>

namespace dommel::protection {

namespace {

/// The fewest intervals a cubic fit leaves a residual on (five samples).
constexpr std::size_t kMinIntervals = 4;

/// Every integer below 2^53 is a double, so a sum or product of exact
/// integer doubles that stays below it is formed exactly.
constexpr std::uint64_t kExactBelow = std::uint64_t{1} << 53U;

/// The largest integer-valued factor moments() forms at a window of `n`
/// intervals, in exact arithmetic: every one when `every`; else only those the
/// rounding count takes as exact, n +
/// 1, n + 2, q = (n + 1)(n + 2), N^2, 3 N^2, 3 N^2 - 7, 3 N^2 - 18, 3 n, n^2,
/// n^3, 15 n^3 and 21 n^3 (it charges one rounding to each of q p4, N^2 (3 N^2
/// - 18), p6 = that + 31, q p6 and 21 n^3 n^2, and to each quotient). Fits
/// std::uint64_t up to the scan's ends below.
constexpr std::uint64_t largest_factor(std::uint64_t n, bool every) {
  const std::uint64_t big_n = n + 1;
  const std::uint64_t q = big_n * (n + 2);
  const std::uint64_t n2 = big_n * big_n;
  const std::uint64_t n3 = n * n * n;
  std::uint64_t out = std::max({n + 2, q, 3 * n2, 3 * n, n * n, 15 * n3, 21 * n3});
  if (every) {
    const std::uint64_t p4 = (3 * n2) - 7;
    const std::uint64_t p6 = (n2 * ((3 * n2) - 18)) + 31;
    out = std::max({out, p6, q * p4, q * p6, (21 * n3) * (n * n)});
  }
  return out;
}

/// The largest n in [kMinIntervals, top] with largest_factor(n, every)
/// below 2^53, by bisection (the factors increase with n; kMinIntervals
/// qualifies and `top` does not, both checked below).
constexpr std::uint64_t largest_exact(bool every, std::uint64_t top) {
  std::uint64_t lo = kMinIntervals;
  std::uint64_t hi = top;
  while (hi - lo > 1) {  // bounded: the interval halves, at most 64 times
    const std::uint64_t mid = lo + ((hi - lo) / 2);
    if (largest_factor(mid, every) < kExactBelow) {
      lo = mid;
    } else {
      hi = mid;
    }
  }
  return lo;
}

/// The scans' ends: a window where a factor already passes 2^53 while
/// every factor still fits std::uint64_t (3 N^6 at n = 1000 is 3e18; 21
/// n^3 at n = 200000 is 1.7e17).
constexpr std::uint64_t kEveryTop = 1000;
constexpr std::uint64_t kCountedTop = 200000;
static_assert(largest_factor(kMinIntervals, true) < kExactBelow);
static_assert(largest_factor(kEveryTop, true) >= kExactBelow);
static_assert(largest_factor(kCountedTop, false) >= kExactBelow);

constexpr std::uint64_t kExactWindow = largest_exact(true, kEveryTop);
constexpr std::uint64_t kCountedWindow = largest_exact(false, kCountedTop);

/// The moments M_p = sum_j z_j^p, p = 0, 2, 4, 6, of the abscissae z_j = (2 j
/// - n) / n, j = 0 .. n, from the central moments of the discrete uniform
/// set of N = n + 1 points: sum x^2 = N (N^2 - 1) / 12, sum x^4 =
/// N (N^2 - 1) (3 N^2 - 7) / 240, sum x^6 = N (N^2 - 1) (3 N^4 - 18 N^2 +
/// 31) / 1344, with z = 2 x / n and N^2 - 1 = n (n + 2). The integer
/// factors are exact in double up to n = kExactWindow; above it the rounding count
/// still holds up to n = kCountedWindow, which trend_window
/// enforces.
struct Moments {
  double m0 = 0.0;
  double m2 = 0.0;
  double m4 = 0.0;
  double m6 = 0.0;
};

Moments moments(std::size_t n_w) {
  const auto n = static_cast<double>(n_w);
  const double big_n = n + 1.0;
  const double q = (n + 1.0) * (n + 2.0);
  const double n2 = big_n * big_n;
  const double p4 = (3.0 * n2) - 7.0;
  const double p6 = (n2 * ((3.0 * n2) - 18.0)) + 31.0;
  const double n3 = n * n * n;
  return {.m0 = big_n,
          .m2 = q / (3.0 * n),
          .m4 = (q * p4) / (15.0 * n3),
          .m6 = (q * p6) / ((21.0 * n3) * (n * n))};
}

}  // namespace

std::size_t trend_window(std::size_t samples_per_cycle) {
  if (samples_per_cycle < kMinIntervals || samples_per_cycle % 2 != 0) {
    throw NetlistError(std::format(
        "the clearance criterion's window W = 1.5 T_c needs N_c = T_c / s even and at least {}, "
        "got N_c = {}",
        kMinIntervals, samples_per_cycle));
  }
  const std::size_t n_w = (3 * samples_per_cycle) / 2;
  if (n_w > kCountedWindow) {
    throw NetlistError(std::format(
        "the clearance criterion's window of {} intervals (N_c = {}) is above {}, where an integer "
        "factor of its weights' moments that the rounding count takes as exact would round",
        n_w, samples_per_cycle, kCountedWindow));
  }
  return n_w;
}

std::size_t exact_moments_window() {
  return kExactWindow;
}

std::size_t counted_moments_window() {
  return kCountedWindow;
}

double AngleTrend::bytes(std::size_t n_w) {
  constexpr double kDoubleBytes = sizeof(double);
  return static_cast<double>((3 * n_w) + 1) * kDoubleBytes;
}

// The end-point value of the least-squares cubic on z_j = (2 j - n) / n
// splits into its even and odd parts, each a 2 x 2 normal system:
// p(-1) = c0 + c2 - (c1 + c3), so w_j = a0 + a2 z_j^2 - b1 z_j - b3 z_j^3
// with [a0, a2] = [1, 1] E^-1, E = [[M0, M2], [M2, M4]], and [b1, b3] =
// [1, 1] O^-1, O = [[M2, M4], [M4, M6]].
void AngleTrend::reset(std::size_t n_w) {
  if (n_w < kMinIntervals) {
    throw Error(std::format(
        "AngleTrend: a cubic over {} intervals leaves no residual; the window needs at least {}",
        n_w, kMinIntervals));
  }
  n_w_ = n_w;
  const Moments m = moments(n_w);
  const double det_e = (m.m0 * m.m4) - (m.m2 * m.m2);
  const double det_o = (m.m2 * m.m6) - (m.m4 * m.m4);
  const double a0 = (m.m4 - m.m2) / det_e;
  const double a2 = (m.m0 - m.m2) / det_e;
  const double b1 = (m.m6 - m.m4) / det_o;
  const double b3 = (m.m2 - m.m4) / det_o;
  const auto n = static_cast<double>(n_w);
  weight_.assign(n_w + 1, 0.0);
  for (std::size_t j = 0; j <= n_w; ++j) {
    const double z = ((2.0 * static_cast<double>(j)) - n) / n;
    weight_.at(j) = a0 + (z * (-b1 + (z * (a2 - (b3 * z)))));
  }
  tail_.assign(n_w, 0.0);
  double sum = 0.0;
  for (std::size_t m_index = n_w; m_index >= 1; --m_index) {
    sum += weight_.at(m_index);
    tail_.at(m_index - 1) = sum;
  }
  ring_.assign(n_w, 0.0);
  next_ = 0;
  clear_ = 0;
}

void AngleTrend::fill(bool clear) {
  std::ranges::fill(ring_, 0.0);
  next_ = 0;
  clear_ = clear ? n_w_ : 0;
}

void AngleTrend::push(double d_psi_rad, bool clear) {
  ring_.at(next_) = d_psi_rad;
  next_ = next_ + 1 == n_w_ ? 0 : next_ + 1;
  clear_ = clear ? (clear_ < n_w_ ? clear_ + 1 : n_w_) : 0;
}

// The per-sample sum indexes with operator[]: m and slot stay below n_w_,
// the size reset() fixed.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
std::optional<double> AngleTrend::residual() const {
  if (clear_ < n_w_) {
    return std::nullopt;
  }
  // next_ is the oldest increment, d_psi_{node + 1}.
  double sum = 0.0;
  std::size_t slot = next_;
  for (std::size_t m = 0; m < n_w_; ++m) {
    sum += tail_[m] * ring_[slot];
    slot = slot + 1 == n_w_ ? 0 : slot + 1;
  }
  return -sum;
}
// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

}  // namespace dommel::protection
