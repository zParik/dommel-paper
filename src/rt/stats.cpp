#include "rt/stats.hpp"

#include "dommel/errors.hpp"

#include "util/random.hpp"

#include <algorithm>
#include <cmath>
#include <string>

namespace dommel::rt {

namespace {

// Percentile levels of the 95% interval.
constexpr Level kLower{.num = 1, .den = 40};
constexpr Level kUpper{.num = 39, .den = 40};
// Confidence of the zero-miss bound.
constexpr double kAlpha = 0.05;

}  // namespace

RunSet::RunSet(std::span<const Histogram* const> runs) {
  if (runs.empty()) {
    throw Error("bootstrap: no runs");
  }
  for (const Histogram* h : runs) {
    if (h->count() == 0) {
      throw Error("bootstrap: a run has no samples");
    }
    std::vector<std::uint64_t> c(h->bins().size());
    std::uint64_t sum = 0;
    // c and h->bins() are both sized h->bins().size(); the loop is bounded
    // by it.
    // NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
    for (std::size_t i = 0; i < c.size(); ++i) {
      sum += h->bins()[i];
      c[i] = sum;
    }
    // NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
    cumulative_.push_back(std::move(c));
    totals_.push_back(h->count());
    max_ns_.push_back(h->max_ns());
  }
}

// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
std::uint64_t RunSet::pooled_at_most(std::span<const std::uint32_t> weights,
                                     std::size_t bin) const {
  std::uint64_t n = 0;
  for (std::size_t r = 0; r < weights.size(); ++r) {
    n += weights[r] * cumulative_[r][bin];
  }
  return n;
}

Quantile RunSet::pooled(std::span<const std::uint32_t> weights, Level level) const {
  if (weights.size() != size()) {
    throw Error("RunSet::pooled: weights.size() must equal the run count (" +
                std::to_string(size()) + "), got " + std::to_string(weights.size()));
  }
  std::uint64_t total = 0;
  std::int64_t max_ns = 0;
  for (std::size_t r = 0; r < weights.size(); ++r) {
    total += weights[r] * totals_[r];
    max_ns = weights[r] > 0 ? std::max(max_ns, max_ns_[r]) : max_ns;
  }
  if (total == 0) {
    throw Error("RunSet::pooled: at least one weight must be nonzero");
  }
  const std::uint64_t rank = nearest_rank(level, total);
  const std::size_t last = cumulative_.front().size() - 1;
  if (pooled_at_most(weights, last) < rank) {
    return {.ns = max_ns, .overflow = true};
  }
  std::size_t lo = 0;
  std::size_t hi = last;
  while (lo < hi) {  // binary search: at most 20 probes over 2^20 bins
    const std::size_t mid = lo + ((hi - lo) / 2);
    if (pooled_at_most(weights, mid) >= rank) {
      hi = mid;
    } else {
      lo = mid + 1;
    }
  }
  return {.ns = static_cast<std::int64_t>(lo), .overflow = false};
}
// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

Interval bootstrap_quantile(const RunSet& runs, Level level, std::size_t resamples,
                            std::mt19937_64& rng) {
  if (resamples == 0) {
    throw Error("bootstrap_quantile: resamples must be >= 1, got 0");
  }
  const std::vector<std::uint32_t> all(runs.size(), 1);
  std::vector<Quantile> values(resamples);
  std::vector<std::uint32_t> weights(runs.size());
  for (Quantile& v : values) {
    std::ranges::fill(weights, 0U);
    for (std::size_t i = 0; i < runs.size(); ++i) {
      ++weights.at(util::uniform_index(rng, runs.size()));
    }
    v = runs.pooled(weights, level);
  }
  std::ranges::sort(values);
  return {.point = runs.pooled(all, level),
          .lo = values.at(nearest_rank(kLower, resamples) - 1),
          .hi = values.at(nearest_rank(kUpper, resamples) - 1)};
}

double zero_miss_upper_bound(std::uint64_t solves) {
  if (solves == 0) {
    throw Error("zero_miss_upper_bound: no solves");
  }
  return -std::expm1(std::log(kAlpha) / static_cast<double>(solves));
}

}  // namespace dommel::rt
