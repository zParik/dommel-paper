#include "rms/dense_lu.hpp"

#include "util/magnitude.hpp"

#include <complex>
#include <cstddef>
#include <format>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>

namespace dommel::rms::detail {

namespace {

using cd = std::complex<double>;

void check_spans(std::size_t a_size, std::size_t n, std::size_t ld, std::size_t perm_size,
                 std::size_t b_size, const char* where) {
  if (ld < n || (n > 0 && a_size < ((n - 1) * ld) + n) || perm_size < n || b_size < n) {
    throw std::logic_error(
        std::format("{}: spans of {} (matrix), {} (pivots), {} (vector) for n = {}, ld = {}", where,
                    a_size, perm_size, b_size, n, ld));
  }
}

}  // namespace

// Every index below is under n rows of stride ld, checked on entry.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

namespace {

/// The first row at or below `k` with the largest |a(i, k)|^2.
std::size_t pivot_row(std::span<const cd> a, std::size_t n, std::size_t ld, std::size_t k) {
  std::size_t piv = k;
  double best = util::norm2(a[(k * ld) + k]);
  for (std::size_t i = k + 1; i < n; ++i) {
    const double m = util::norm2(a[(i * ld) + k]);
    if (m > best) {
      best = m;
      piv = i;
    }
  }
  return piv;
}

/// Rows k + 1 .. n - 1 less their multiple of row k, the multipliers
/// stored in column k; a row with a zero in column k is left as it is.
void eliminate_below(std::span<cd> a, std::size_t n, std::size_t ld, std::size_t k) {
  const cd p = a[(k * ld) + k];
  const double p2 = util::norm2(p);
  const cd inv_p{p.real() / p2, -p.imag() / p2};
  for (std::size_t i = k + 1; i < n; ++i) {
    const cd f = a[(i * ld) + k];
    if (f == cd{}) {
      continue;
    }
    const cd l = util::multiply(f, inv_p);
    a[(i * ld) + k] = l;
    for (std::size_t j = k + 1; j < n; ++j) {
      a[(i * ld) + j] -= util::multiply(l, a[(k * ld) + j]);
    }
  }
}

/// The elimination, column k's pivot refused when its |p|^2 is not above
/// min_of(k).
template <class MinOf>
std::optional<DenseLuRefusal> factor(std::span<cd> a, std::size_t n, std::size_t ld,
                                     std::span<std::size_t> perm, const MinOf& min_of) {
  for (std::size_t k = 0; k < n; ++k) {
    const std::size_t piv = pivot_row(a, n, ld, k);
    const double p2 = util::norm2(a[(piv * ld) + k]);
    if (!(p2 > min_of(k))) {
      return DenseLuRefusal{.column = k, .pivot_norm2 = p2};
    }
    perm[k] = piv;
    if (piv != k) {
      for (std::size_t j = 0; j < n; ++j) {
        std::swap(a[(k * ld) + j], a[(piv * ld) + j]);
      }
    }
    eliminate_below(a, n, ld, k);
  }
  return std::nullopt;
}

}  // namespace

std::optional<DenseLuRefusal> dense_lu_factor(std::span<cd> a, std::size_t n, std::size_t ld,
                                              std::span<std::size_t> perm, double min_pivot_norm2) {
  check_spans(a.size(), n, ld, perm.size(), n, "dense_lu_factor");
  return factor(a, n, ld, perm, [min_pivot_norm2](std::size_t) { return min_pivot_norm2; });
}

std::optional<DenseLuRefusal> dense_lu_factor(std::span<cd> a, std::size_t n, std::size_t ld,
                                              std::span<std::size_t> perm,
                                              std::span<const double> min_pivot_norm2) {
  check_spans(a.size(), n, ld, perm.size(), min_pivot_norm2.size(), "dense_lu_factor");
  return factor(a, n, ld, perm, [min_pivot_norm2](std::size_t k) { return min_pivot_norm2[k]; });
}

void dense_lu_solve(std::span<const cd> lu, std::size_t n, std::size_t ld,
                    std::span<const std::size_t> perm, std::span<cd> b) {
  check_spans(lu.size(), n, ld, perm.size(), b.size(), "dense_lu_solve");
  for (std::size_t k = 0; k < n; ++k) {
    if (perm[k] != k) {
      std::swap(b[k], b[perm[k]]);
    }
  }
  for (std::size_t i = 1; i < n; ++i) {  // L y = P b, L unit lower
    cd s = b[i];
    for (std::size_t j = 0; j < i; ++j) {
      s -= util::multiply(lu[(i * ld) + j], b[j]);
    }
    b[i] = s;
  }
  for (std::size_t i = n; i-- > 0;) {  // U x = y
    cd s = b[i];
    for (std::size_t j = i + 1; j < n; ++j) {
      s -= util::multiply(lu[(i * ld) + j], b[j]);
    }
    b[i] = util::divide(s, lu[(i * ld) + i]);
  }
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

}  // namespace dommel::rms::detail
