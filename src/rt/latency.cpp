#include "rt/latency.hpp"

#include <algorithm>
#include <cstddef>

namespace dommel::rt {

namespace {

std::int64_t response_ns(const TraceRecord& r) {
  return r.times.finish_ns - r.times.deadline_ns;
}

}  // namespace

LatencyRecorder::LatencyRecorder(std::uint64_t trace_solves)
    : trace_(static_cast<std::size_t>(trace_solves)) {}

// worst_ and trace_ are indexed below their checked sizes.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access,cppcoreguidelines-pro-bounds-constant-array-index)
void LatencyRecorder::record(const TraceRecord& r) noexcept {
  h_.compute.add(r.times.finish_ns - r.times.start_ns);
  h_.wake.add(r.times.start_ns - r.times.deadline_ns);
  h_.response.add(response_ns(r));
  if (recorded_ < trace_.size()) {
    trace_[static_cast<std::size_t>(recorded_)] = r;
  }
  ++recorded_;
  keep_if_worst(r);
}

void LatencyRecorder::keep_if_worst(const TraceRecord& r) noexcept {
  if (worst_count_ < kWorstKept) {
    worst_[worst_count_++] = r;
    if (worst_count_ == kWorstKept) {
      find_least_worst();
    }
    return;
  }
  if (response_ns(r) <= response_ns(worst_[least_index_])) {
    return;  // <=, not <: a tie keeps whichever record is already held.
  }
  worst_[least_index_] = r;
  find_least_worst();
}

void LatencyRecorder::find_least_worst() noexcept {
  least_index_ = 0;
  for (std::size_t i = 1; i < worst_count_; ++i) {
    if (response_ns(worst_[i]) < response_ns(worst_[least_index_])) {
      least_index_ = i;
    }
  }
}
// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access,cppcoreguidelines-pro-bounds-constant-array-index)

std::span<const TraceRecord> LatencyRecorder::trace() const noexcept {
  const auto n = static_cast<std::size_t>(std::min<std::uint64_t>(recorded_, trace_.size()));
  return std::span(trace_).first(n);
}

std::span<const TraceRecord> LatencyRecorder::worst() const noexcept {
  return std::span(worst_).first(worst_count_);
}

void LatencyRecorder::prefault() noexcept {
  h_.compute.prefault();
  h_.wake.prefault();
  h_.response.prefault();
  for (TraceRecord& r : trace_) {
    volatile std::uint64_t* p = &r.solve;
    *p = *p;
  }
}

}  // namespace dommel::rt
