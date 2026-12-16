#pragma once

// The locked-memory check of a paced run with lock_memory:
// what the run will lock is estimated before
// prepare() and a plan above RLIMIT_MEMLOCK fails naming both sizes, instead of
// a bad_alloc or an mlockall error later. mlockall(MCL_CURRENT) locks every
// mapping and is refused when the mapped size (VmSize, the kernel's total_vm;
// mm/mlock.c) exceeds the limit, so the plan starts from VmSize, not the
// resident set; what MCL_FUTURE then locks as it is mapped (the latency record,
// the waveform rows, the rings) is added. Pure: the sizes are measured by the
// caller (io::vm_size_bytes, io::memlock_limit_bytes). Every size saturates at
// 2^64 - 1 rather than wrapping, so an absurd request is refused, never
// mistaken for a small one.

#include "dommel/errors.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string_view>

namespace dommel::rt {

/// What a run of any mode holds once it is set up, by part [B] (final): checked against the memory
/// the process may use before any part is allocated (io::check_run_memory).
struct RunMemoryPlan {
  /// The process's resident set when the plan is made (VmRSS).
  std::uint64_t resident_bytes = 0;
  std::uint64_t result_bytes = 0;    // waveform rows prepare() will allocate
  std::uint64_t recorder_bytes = 0;  // the latency record of a paced run
  /// Controller links (rings, the I/O thread) and a replay log's ring or,
  /// replayed, its records.
  std::uint64_t ring_bytes = 0;
  /// A model's own buffers that prepare() sizes: the RMS stator DC model's
  /// (rms::Simulator::stator_dc_bytes).
  std::uint64_t model_bytes = 0;
};

/// The plan's sum, saturating at 2^64 - 1.
[[nodiscard]] std::uint64_t run_total(const RunMemoryPlan& plan) noexcept;

/// Throws run_memory_error(plan, limit_bytes, limit_source) when
/// run_total(plan) exceeds `limit_bytes`.
void check_run_memory(const RunMemoryPlan& plan, std::uint64_t limit_bytes,
                      std::string_view limit_source);

/// Error "memory: the run needs about X MiB before its first step (the
/// parts); the memory limit is Y MiB (<limit_source>): shorten t_end,
/// record fewer probes, raise [simulation] record_every ... or lower
/// [realtime] trace_solves". Without a limit (a platform where none is
/// read, an allocation that failed anyway) it says the allocation failed.
[[nodiscard]] Error run_memory_error(const RunMemoryPlan& plan,
                                     std::optional<std::uint64_t> limit_bytes,
                                     std::string_view limit_source);

/// The parts of the locked working set that the session can name [B].
struct LockedMemoryPlan {
  /// VmSize on the solve thread before the recorder exists: code, libraries,
  /// heap, every thread's whole stack, reserved malloc arenas.
  std::uint64_t vmsize_bytes = 0;
  std::uint64_t recorder_bytes = 0;  // the latency record (recorder_bytes())
  std::uint64_t result_bytes = 0;    // waveform rows prepare() will allocate
  std::uint64_t ring_bytes = 0;      // link rings and delay histograms
};

/// The plan's sum [B], saturating at 2^64 - 1.
[[nodiscard]] std::uint64_t locked_total(const LockedMemoryPlan& plan) noexcept;

/// Bytes of the time column and `probes` columns for a run of
/// `total_steps` steps at waveform stride `record_every` (Options::
/// record_every: 0 = row 0 only, N = rows 0, N, 2N, ... up to total_steps).
[[nodiscard]] std::uint64_t result_bytes(std::size_t total_steps, std::size_t record_every,
                                         std::size_t probes) noexcept;

/// Bytes of a LatencyRecorder(trace_solves): three 1 ns histograms of
/// Histogram::kRangeNs counters, `trace_solves` trace records and the
/// LatencyRecorder::kWorstKept worst ones, at sizeof(TraceRecord) each.
[[nodiscard]] std::uint64_t recorder_bytes(std::uint64_t trace_solves) noexcept;

/// Throws Error "realtime: the run would lock about X MiB (...); RLIMIT_MEMLOCK
/// is Y MiB (ulimit -l): raise it for this shell with `sudo prlimit --pid $$
/// --memlock=<bytes>` or raise [simulation] record_every or lower
/// trace_solves" when
/// locked_total(plan) exceeds `limit_bytes` (UINT64_MAX: unlimited). The sum
/// is a lower bound: prepare()'s factorisation and anything else mapped
/// after the measurement add to it, and a mapping that no longer fits under
/// MCL_FUTURE fails in prepare() as a std::bad_alloc, which the session
/// reports as locked_allocation_error (below).
void check_locked_memory(const LockedMemoryPlan& plan, std::uint64_t limit_bytes);

/// The Error for an allocation refused after mlockall(MCL_CURRENT |
/// MCL_FUTURE) succeeded (a std::bad_alloc in prepare(): a mapping that no
/// longer fits RLIMIT_MEMLOCK), naming the plan's total, the process's
/// VmSize now and the limit [B], with the prlimit command for this shell.
[[nodiscard]] Error locked_allocation_error(std::uint64_t plan_total_bytes,
                                            std::uint64_t vmsize_bytes, std::uint64_t limit_bytes);

}  // namespace dommel::rt
