#pragma once

// Bootstrap over whole runs and the zero-miss bound.

#include "rt/histogram.hpp"

#include <cstddef>
#include <cstdint>
#include <random>
#include <span>
#include <vector>

namespace dommel::rt {

/// Per-run cumulative counts for quantiles of pooled resamples.
class RunSet {
 public:
  /// Throws Error for no runs or an empty run. Keeps its own copy of the
  /// counts (8 MiB per run).
  explicit RunSet(std::span<const Histogram* const> runs);
  [[nodiscard]] std::size_t size() const noexcept {
    return totals_.size();
  }
  /// Nearest-rank quantile of the pool that holds run r `weights[r]` times.
  /// Throws Error unless `weights.size() == size()`, at least one weight is
  /// nonzero, and `level` satisfies 0 < num <= den (nearest_rank).
  [[nodiscard]] Quantile pooled(std::span<const std::uint32_t> weights, Level level) const;

 private:
  [[nodiscard]] std::uint64_t pooled_at_most(std::span<const std::uint32_t> weights,
                                             std::size_t bin) const;
  std::vector<std::vector<std::uint64_t>> cumulative_;  // samples <= bin, per run
  std::vector<std::uint64_t> totals_;                   // binned + overflow, per run
  std::vector<std::int64_t> max_ns_;
};

struct Interval {
  Quantile point;
  Quantile lo;
  Quantile hi;
};

/// Percentile bootstrap: `resamples` draws of size() run indices with
/// replacement (util::uniform_index on `rng`), the `level` quantile of each
/// pooled resample, then their nearest-rank 2.5th and 97.5th percentiles.
/// Throws Error for resamples == 0.
[[nodiscard]] Interval bootstrap_quantile(const RunSet& runs, Level level, std::size_t resamples,
                                          std::mt19937_64& rng);

/// One-sided 95% upper bound on a per-solve miss probability after zero
/// misses in `solves` solves: -expm1(ln(0.05) / solves). Throws Error for 0.
[[nodiscard]] double zero_miss_upper_bound(std::uint64_t solves);

}  // namespace dommel::rt
