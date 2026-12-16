#pragma once

// Per-solve latency record of a paced run:
// three exact histograms, the first `trace_solves` solves in full and the
// kWorstKept largest responses. Everything is allocated at construction;
// record() never allocates.

#include "rt/histogram.hpp"
#include "rt/solve_times.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace dommel::rt {

struct LatencyHistograms {
  Histogram compute;   // f - s
  Histogram wake;      // s - D
  Histogram response;  // f - D
};

inline constexpr std::uint8_t kComputeMiss = 1U << 0U;
inline constexpr std::uint8_t kInterfaceMiss = 1U << 1U;
inline constexpr std::uint8_t kHeldValue = 1U << 2U;

/// One closed solve.
struct TraceRecord {
  std::uint64_t solve = 0;
  std::uint64_t row = 0;
  double t_s = 0.0;
  std::uint8_t rule = 0;   // 0 trapezoidal, 1 backward Euler half step
  std::uint8_t flags = 0;  // kComputeMiss | kInterfaceMiss | kHeldValue
  SolveTimes times;
};

class LatencyRecorder {
 public:
  static constexpr std::size_t kWorstKept = 64;

  explicit LatencyRecorder(std::uint64_t trace_solves);
  void record(const TraceRecord& r) noexcept;
  [[nodiscard]] const LatencyHistograms& histograms() const noexcept {
    return h_;
  }
  /// The first min(trace_solves, recorded()) solves, in order.
  [[nodiscard]] std::span<const TraceRecord> trace() const noexcept;
  /// Up to kWorstKept solves with the largest response f - D, unordered.
  /// Ties keep whichever record arrived first: a new solve replaces the
  /// currently kept smallest-response record only if its own response is
  /// strictly greater, so a response already held is never displaced by an
  /// equal one (src/rt/latency.cpp).
  [[nodiscard]] std::span<const TraceRecord> worst() const noexcept;
  [[nodiscard]] std::uint64_t recorded() const noexcept {
    return recorded_;
  }
  /// Writes every page of the recorder's storage once.
  void prefault() noexcept;

 private:
  void keep_if_worst(const TraceRecord& r) noexcept;
  void find_least_worst() noexcept;

  LatencyHistograms h_;
  std::vector<TraceRecord> trace_;
  std::array<TraceRecord, kWorstKept> worst_{};
  std::size_t worst_count_ = 0;
  std::size_t least_index_ = 0;  // the kept solve with the smallest response
  std::uint64_t recorded_ = 0;
};

}  // namespace dommel::rt
