#include "rt/memory.hpp"

#include "dommel/errors.hpp"

#include "rt/histogram.hpp"
#include "rt/latency.hpp"

#include <format>
#include <limits>
#include <optional>
#include <string>
#include <string_view>

namespace dommel::rt {

namespace {

constexpr std::uint64_t kMiB = std::uint64_t{1} << 20U;
constexpr std::uint64_t kSaturated = std::numeric_limits<std::uint64_t>::max();
constexpr std::uint64_t kBytesPerValue = sizeof(double);
constexpr std::uint64_t kHistogramsPerRecorder = 3;  // compute, wake, response

std::uint64_t add_sat(std::uint64_t a, std::uint64_t b) noexcept {
  return a > kSaturated - b ? kSaturated : a + b;
}

std::uint64_t mul_sat(std::uint64_t a, std::uint64_t b) noexcept {
  return b != 0 && a > kSaturated / b ? kSaturated : a * b;
}

/// `bytes` rounded up to a whole MiB, the size the error suggests.
std::uint64_t round_up_mib(std::uint64_t bytes) noexcept {
  return mul_sat(add_sat(bytes / kMiB, 1), kMiB);
}

}  // namespace

std::uint64_t result_bytes(std::size_t total_steps, std::size_t record_every,
                           std::size_t probes) noexcept {
  const std::uint64_t rows = record_every == 0 ? 1 : add_sat(total_steps / record_every, 1);
  return mul_sat(mul_sat(rows, add_sat(probes, 1)), kBytesPerValue);
}

std::uint64_t recorder_bytes(std::uint64_t trace_solves) noexcept {
  const std::uint64_t histograms = kHistogramsPerRecorder *
                                   static_cast<std::uint64_t>(Histogram::kRangeNs) *
                                   sizeof(std::uint64_t);
  const std::uint64_t records = add_sat(trace_solves, LatencyRecorder::kWorstKept);
  return add_sat(histograms, mul_sat(records, sizeof(TraceRecord)));
}

std::uint64_t locked_total(const LockedMemoryPlan& plan) noexcept {
  return add_sat(add_sat(plan.vmsize_bytes, plan.recorder_bytes),
                 add_sat(plan.result_bytes, plan.ring_bytes));
}

void check_locked_memory(const LockedMemoryPlan& plan, std::uint64_t limit_bytes) {
  const std::uint64_t total = locked_total(plan);
  if (total <= limit_bytes) {
    return;
  }
  throw Error(std::format(
      "realtime: the run would lock about {} MiB (mapped {} MiB, latency record {} MiB, "
      "waveform rows {} MiB, rings {} MiB); RLIMIT_MEMLOCK is {} MiB (ulimit -l): raise it for "
      "this shell with `sudo prlimit --pid $$ --memlock={}` or raise [simulation] record_every or "
      "lower "
      "trace_solves",
      total / kMiB, plan.vmsize_bytes / kMiB, plan.recorder_bytes / kMiB, plan.result_bytes / kMiB,
      plan.ring_bytes / kMiB, limit_bytes / kMiB, round_up_mib(total)));
}

std::uint64_t run_total(const RunMemoryPlan& plan) noexcept {
  return add_sat(add_sat(add_sat(plan.resident_bytes, plan.result_bytes),
                         add_sat(plan.recorder_bytes, plan.ring_bytes)),
                 plan.model_bytes);
}

void check_run_memory(const RunMemoryPlan& plan, std::uint64_t limit_bytes,
                      std::string_view limit_source) {
  if (run_total(plan) > limit_bytes) {
    throw run_memory_error(plan, limit_bytes, limit_source);
  }
}

Error run_memory_error(const RunMemoryPlan& plan, std::optional<std::uint64_t> limit_bytes,
                       std::string_view limit_source) {
  const std::string limit = limit_bytes ? std::format("the memory limit is {} MiB ({})",
                                                      *limit_bytes / kMiB, limit_source)
                                        : std::string("an allocation failed (std::bad_alloc)");
  Error e(std::format(
      "memory: the run needs about {} MiB before its first step (the process now {} MiB, "
      "waveform rows {} MiB, latency record {} MiB, controller links and replay log {} MiB, model "
      "buffers {} MiB); {}: shorten t_end, record fewer probes, raise [simulation] record_every "
      "(0 keeps only the initial row), lower [realtime] trace_solves or set [rms] "
      "stator_dc_terms = false",
      run_total(plan) / kMiB, plan.resident_bytes / kMiB, plan.result_bytes / kMiB,
      plan.recorder_bytes / kMiB, plan.ring_bytes / kMiB, plan.model_bytes / kMiB, limit));
  return e;
}

Error locked_allocation_error(std::uint64_t plan_total_bytes, std::uint64_t vmsize_bytes,
                              std::uint64_t limit_bytes) {
  // Error's constructor is explicit (std::runtime_error's), so the braced
  // return modernize-return-braced-init-list suggests does not compile.
  Error e(std::format(
      "realtime: an allocation in prepare() was refused under the memory lock: the plan was {} "
      "MiB, the process maps {} MiB (VmSize) and the refused allocation is on top of that; "
      "RLIMIT_MEMLOCK is {} MiB (ulimit -l): raise it for this shell with `sudo prlimit --pid "
      "$$ --memlock=<bytes>` well above {} or raise [simulation] record_every or lower "
      "trace_solves",
      plan_total_bytes / kMiB, vmsize_bytes / kMiB, limit_bytes / kMiB,
      round_up_mib(vmsize_bytes)));
  return e;
}

}  // namespace dommel::rt
