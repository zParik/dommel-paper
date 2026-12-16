#pragma once

#include "rt/thread.hpp"

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <limits>
#include <string>
#include <string_view>

namespace dommel::io {

/// What memlock_limit_bytes() returns for an unlimited RLIMIT_MEMLOCK.
inline constexpr std::uint64_t kNoMemlockLimit = std::numeric_limits<std::uint64_t>::max();

/// The value of the `key:` line of a /proc/<pid>/status text, in KiB: the
/// kernel prints memory fields as "VmRSS:\t   1234 kB" (proc(5)), and
/// /proc/meminfo the same way. Error naming `file` and the key when no line
/// starts with exactly `key:`, or its value is not a whole number followed
/// by " kB". Pure, so the parsing is tested on synthetic text.
[[nodiscard]] std::uint64_t status_field_kib(std::string_view status_text, std::string_view key,
                                             std::string_view file = "/proc/self/status");

/// RLIMIT_MEMLOCK's soft limit [B]; kNoMemlockLimit for RLIM_INFINITY and on
/// a platform without paced mode.
[[nodiscard]] std::uint64_t memlock_limit_bytes();
/// VmSize of this process [B] (/proc/self/status): every mapping, touched
/// or not, PROT_NONE included. mlockall(MCL_CURRENT) is refused when this
/// exceeds RLIMIT_MEMLOCK (mm/mlock.c checks total_vm, not the resident
/// set). Error if unreadable; 0 on a platform without paced mode.
[[nodiscard]] std::uint64_t vm_size_bytes();
/// What a new thread maps for its stack [B]: the default pthread stack
/// size plus its guard (pthread_getattr_default_np), measured as the
/// VmSize a new std::thread adds (8196 KiB here: 8 MiB and a 4 KiB guard).
/// A session's I/O thread starts after the locked-memory plan reads VmSize,
/// so the plan adds this. Error if it cannot be read; 0 on a platform
/// without paced mode.
[[nodiscard]] std::uint64_t default_thread_stack_bytes();
/// VmLck of this process [KiB] (/proc/self/status): what mlockall locked.
/// Error if unreadable; 0 on a platform without paced mode.
[[nodiscard]] std::uint64_t locked_kib();

#if defined(__linux__)
/// The most read_text_file returns: far above any /proc or /sys parameter file
/// the run reads (the longest is a CPU list of a few hundred bytes), so a
/// longer file is a wrong path or an endless one (/dev/zero), not data.
inline constexpr std::size_t kMaxTextFileBytes = std::size_t{64} * 1024;

/// The whole text of `path`, read with open(2) and read(2) until 0 (procfs
/// and sysfs files report size 0, and a stream's read error is not reported
/// the same way by every C++ library). Error "realtime: cannot read <path>:
/// <strerror>" when it cannot be opened or a read fails (a directory opens
/// and fails on the first read, EISDIR); EINTR is retried; Error when the text would pass
/// kMaxTextFileBytes. Linux only.
[[nodiscard]] std::string read_text_file(const std::filesystem::path& path);
#endif

/// What effective_cpuset returns when no cpuset can be read.
inline constexpr std::string_view kUnknownCpuset = "unknown";

#if defined(__linux__)
/// The CPU list in cpuset.cpus.effective of the cgroup at `path` (an
/// io::cgroup_v2_path) under the cgroup v2 mount `root`, trimmed: the CPUs
/// sched_setaffinity(2) may grant a task of that cgroup. The file exists
/// only where the cpuset controller is enabled, so the nearest directory of
/// io::cgroup_dirs that has it answers, up to `root` itself. kUnknownCpuset
/// when none has it, and for a path cgroup_dirs refuses (a cgroup outside
/// this namespace, whose cpuset cannot be seen). Error when a file that
/// exists cannot be read (read_text_file). Linux only.
[[nodiscard]] std::string effective_cpuset(const std::filesystem::path& root,
                                           std::string_view path);
#endif

/// effective_cpuset of this process (/proc/self/cgroup, the mount
/// /sys/fs/cgroup), for the error of a refused pin (rt::pin_calling_thread):
/// kUnknownCpuset without a cgroup v2 line or off Linux, and "unknown
/// (<reason>)" when a file cannot be read, so the pin's own error still
/// leaves: it throws nothing but std::bad_alloc.
[[nodiscard]] std::string process_effective_cpuset();

/// The kernel files of the RT-throttle check (rt::RtThrottleFacts), read
/// whole. On Linux an unreadable file is an Error naming it; elsewhere
/// every field is "unavailable" (paced mode does not run there). The run
/// manifests record the same three values through this function.
[[nodiscard]] rt::RtThrottleFacts read_rt_throttle_facts();

}  // namespace dommel::io
