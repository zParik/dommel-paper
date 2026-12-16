#pragma once

// Exact duration histograms at 1 ns resolution.

#include <compare>
#include <cstdint>
#include <span>
#include <vector>

namespace dommel::rt {

/// A quantile level num/den in (0, 1].
struct Level {
  std::uint64_t num = 1;
  std::uint64_t den = 1;
};
inline constexpr Level kP50{.num = 1, .den = 2};
inline constexpr Level kP99{.num = 99, .den = 100};
inline constexpr Level kP999{.num = 999, .den = 1000};
inline constexpr Level kP9999{.num = 9999, .den = 10000};

/// ceil(num n / den) in integers: the nearest rank (1-based) of `level`
/// among n samples. Throws Error unless 0 < num <= den.
[[nodiscard]] std::uint64_t nearest_rank(Level level, std::uint64_t n);

/// A nearest-rank quantile: `ns` exactly, unless the rank falls among the
/// overflow samples (>= Histogram::kRangeNs); then `overflow` is true and
/// `ns` is the exact maximum, an upper bound. Ordered by (overflow, ns).
struct Quantile {
  std::int64_t ns = 0;
  bool overflow = false;
  friend bool operator==(const Quantile&, const Quantile&) = default;
  friend auto operator<=>(const Quantile& a, const Quantile& b) {
    return a.overflow != b.overflow ? a.overflow <=> b.overflow : a.ns <=> b.ns;
  }
};

class Histogram {
 public:
  /// Bins cover [0, kRangeNs) ns, one per ns (1.048576 ms).
  static constexpr std::int64_t kRangeNs = std::int64_t{1} << 20;

  /// Allocates and zeroes the 2^20 counters (8 MiB).
  Histogram();
  /// Counts one duration; a negative one (a clock that ran backwards) goes
  /// to negative() and is not binned. Allocation-free.
  void add(std::int64_t ns) noexcept;
  /// Adds `count` samples of `ns` (reading result files; tests).
  void add_count(std::int64_t ns, std::uint64_t count) noexcept;
  void merge(const Histogram& other) noexcept;
  /// Binned plus overflow samples (negative ones excluded).
  [[nodiscard]] std::uint64_t count() const noexcept {
    return count_;
  }
  [[nodiscard]] std::uint64_t overflow() const noexcept {
    return overflow_;
  }
  [[nodiscard]] std::uint64_t negative() const noexcept {
    return negative_;
  }
  /// The exact maximum; 0 when empty.
  [[nodiscard]] std::int64_t max_ns() const noexcept {
    return max_ns_;
  }
  /// Throws Error for an empty histogram.
  [[nodiscard]] Quantile quantile(Level level) const;
  [[nodiscard]] std::span<const std::uint64_t> bins() const noexcept {
    return bins_;
  }
  /// Writes every counter page once (prefault before t = 0).
  void prefault() noexcept;

 private:
  std::vector<std::uint64_t> bins_;
  std::uint64_t count_ = 0;
  std::uint64_t overflow_ = 0;
  std::uint64_t negative_ = 0;
  std::int64_t max_ns_ = 0;
};

}  // namespace dommel::rt
