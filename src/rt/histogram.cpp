#include "rt/histogram.hpp"

#include "dommel/errors.hpp"

#include <algorithm>
#include <cstddef>
#include <string>

namespace dommel::rt {

namespace {

// A quantile level below the 0th or above the 100th percentile is not a
// quantile; den == 0 would also divide by zero below.
void validate_level(Level level) {
  if (level.num == 0 || level.num > level.den) {
    throw Error("nearest_rank: level must satisfy 0 < num <= den, got " +
                std::to_string(level.num) + "/" + std::to_string(level.den));
  }
}

}  // namespace

std::uint64_t nearest_rank(Level level, std::uint64_t n) {
  validate_level(level);
  return ((level.num * n) + level.den - 1) / level.den;
}

Histogram::Histogram() : bins_(static_cast<std::size_t>(kRangeNs), 0) {}

// Bins are indexed by a duration already checked to lie in [0, kRangeNs).
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
void Histogram::add(std::int64_t ns) noexcept {
  add_count(ns, 1);
}

void Histogram::add_count(std::int64_t ns, std::uint64_t count) noexcept {
  if (ns < 0) {
    negative_ += count;
    return;
  }
  if (ns < kRangeNs) {
    bins_[static_cast<std::size_t>(ns)] += count;
  } else {
    overflow_ += count;
  }
  count_ += count;
  max_ns_ = std::max(max_ns_, ns);
}

void Histogram::merge(const Histogram& other) noexcept {
  for (std::size_t i = 0; i < bins_.size(); ++i) {
    bins_[i] += other.bins_[i];
  }
  count_ += other.count_;
  overflow_ += other.overflow_;
  negative_ += other.negative_;
  max_ns_ = std::max(max_ns_, other.max_ns_);
}

Quantile Histogram::quantile(Level level) const {
  if (count_ == 0) {
    throw Error("quantile of an empty histogram");
  }
  const std::uint64_t rank = nearest_rank(level, count_);
  std::uint64_t cumulative = 0;
  for (std::size_t i = 0; i < bins_.size(); ++i) {  // bounded by kRangeNs bins
    cumulative += bins_[i];
    if (cumulative >= rank) {
      return {.ns = static_cast<std::int64_t>(i), .overflow = false};
    }
  }
  return {.ns = max_ns_, .overflow = true};
}
// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

void Histogram::prefault() noexcept {
  // Page size 4 KiB or larger: one volatile write per 512 counters touches
  // every page (the counters' value is left unchanged).
  constexpr std::size_t kPageBytes = 4096;
  constexpr std::size_t kCountersPerPage = kPageBytes / sizeof(std::uint64_t);
  for (std::size_t i = 0; i < bins_.size(); i += kCountersPerPage) {
    volatile std::uint64_t* p = &bins_.at(i);
    *p = *p;
  }
}

}  // namespace dommel::rt
