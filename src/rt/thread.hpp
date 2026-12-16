#pragma once

// Solve-thread setup of a paced run: the
// RT-throttle check, CPU affinity (the I/O thread's too,
// rt::IoThread), SCHED_FIFO and memory locking, each an Error naming its
// fix when refused; and prefaulting, so no page fault happens after t = 0.
// The kernel files the check needs are read by io::read_rt_throttle_facts
// (src/io/rt_system.hpp); the check itself is pure.

#include "dommel/rt/config.hpp"

#include <cstddef>
#include <span>
#include <string>
#include <string_view>

namespace dommel::rt {

/// Stack touched by prefault_stack(). Measured: the deepest solve path of the
/// solve-path stack test, run on an owned, painted thread stack, reaches 32472
/// B below the stack's top (Eigen, the 39-bus case tiled 10 x 10, fault step)
/// and 6712 B on KLU, which agrees with the -fstack-usage frame sizes along the
/// same chain. 512 KiB is 16 times the deepest, above
/// the factor of four kept for inlining and frame-size differences between
/// builds; that test fails when a run reaches a quarter of it. KLU's depth does
/// not grow with the case; Eigen's does, up to two temporaries of
/// EIGEN_STACK_ALLOCATION_LIMIT (128 KiB) in one frame, about 260 KiB in all,
/// which 512 KiB covers by a factor of 1.97, not
/// four. The test's limit (a quarter, 128 KiB) is therefore below that ceiling:
/// an Eigen case with larger supernodes than the 3900-bus one can fail the test
/// while 512 KiB still covers it.
inline constexpr std::size_t kStackPrefaultBytes = std::size_t{512} * 1024;

/// The kernel facts the RT-throttle check reads, as their files hold them:
/// /proc/sys/kernel/sched_rt_runtime_us, /proc/sys/kernel/sched_rt_period_us
/// and /sys/devices/system/cpu/isolated (a CPU list, empty when none).
struct RtThrottleFacts {
  std::string runtime_us;
  std::string period_us;
  std::string isolated;
};

/// Whether `cpu` is in a kernel CPU list such as "0-3,8,10-11" (surrounding
/// whitespace ignored, empty = no CPU). Error "malformed CPU list '<list>'".
[[nodiscard]] bool cpu_in_list(std::string_view list, int cpu);

/// The RT-throttle check. For Scheduling::Fifo, throws Error explaining the risk
/// when the classic RT throttle is off (runtime -1, or runtime >= period;
/// cited: the kernel's sched-rt-group document, "Meaning of -1": "A run time
/// of -1 specifies runtime == period, ie. no limit", and the runtime "is
/// always less or equal to the period_us"), cfg.cpu is not isolated, and
/// cfg.allow_unthrottled_cpu is not true. Error when a fact cannot be
/// parsed. Does nothing for Scheduling::Normal.
void check_rt_throttle(const RtThrottleFacts& facts, const PacedConfig& cfg);

/// Pins the calling thread to `cpu`, `thread` naming it in the error
/// ("solve thread", "I/O thread"). The pin is tried, not checked against the mask the
/// thread inherited: sched_setaffinity(2) grants any online CPU of the
/// cgroup's effective cpuset (EINVAL otherwise), and the kernel's isolcpus
/// parameter moves a task onto an isolated CPU only through such a call, so
/// the mask a shell hands down need not hold the CPU a run is meant for.
/// Error when the kernel refuses it, `cpu` is negative or `cpu` >= CPU_SETSIZE:
/// "cannot pin the <thread> to cpu N (<reason>): the cgroup's
/// cpuset.cpus.effective is '<list>' and the thread's inherited CPU mask is
/// '<list>'; ..." (io::process_effective_cpuset). NetlistError on a
/// platform without paced mode.
void pin_calling_thread(int cpu, std::string_view thread);

/// check_rt_throttle, then cfg's affinity (always, pin_calling_thread),
/// SCHED_FIFO (Scheduling::Fifo) and mlockall(MCL_CURRENT | MCL_FUTURE)
/// (lock_memory) for the calling thread (affinity and priority are per
/// thread; mlockall is process-wide). Error: pin_calling_thread's;
/// "SCHED_FIFO priority P was refused: RLIMIT_RTPRIO is R (ulimit -r) and
/// the process lacks CAP_SYS_NICE; raise it for this shell with `sudo
/// prlimit --pid $$ --rtprio=95` ..."; "mlockall was refused: RLIMIT_MEMLOCK is K KiB (ulimit
/// -l) and the process lacks CAP_IPC_LOCK" (EPERM) or "mlockall failed: the
/// memory to lock exceeds RLIMIT_MEMLOCK of K KiB (ulimit -l): the process
/// maps V KiB (VmSize), all of which mlockall locks" (ENOMEM), each with the
/// prlimit command for this shell.
/// NetlistError on a platform without paced mode.
void setup_solve_thread(const PacedConfig& cfg, const RtThrottleFacts& facts);

/// munlockall(): ends the process-wide lock setup_solve_thread took for
/// lock_memory, so a library caller's process is not left locked after the
/// run. Error when munlockall fails; nothing on a platform without paced
/// mode.
void unlock_memory();

/// Writes one byte in every page `bytes` touches, including the tail page of a
/// span that does not start on a page boundary, leaving the values unchanged. A write, not a read:
/// a read of an untouched anonymous page maps the shared zero page and the first write still
/// faults.
void prefault(std::span<std::byte> bytes) noexcept;

/// Touches kStackPrefaultBytes of the calling thread's stack.
void prefault_stack() noexcept;

}  // namespace dommel::rt
