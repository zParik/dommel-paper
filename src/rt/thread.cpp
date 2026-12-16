#include "rt/thread.hpp"

#include "dommel/errors.hpp"

#include "io/rt_system.hpp"
#include "util/text.hpp"

#include <array>
#include <bit>
#include <cstdint>
#include <format>
#include <string>
#include <utility>

#if defined(__linux__)
#include <pthread.h>
#include <sched.h>
#include <sys/mman.h>
#include <sys/resource.h>
#include <unistd.h>

#include <cerrno>
#include <optional>
#endif

namespace dommel::rt {

namespace {

long long parse_fact(std::string_view text, std::string_view name) {
  const std::string_view t = util::trim(text);
  const std::optional<long long> v = util::parse_whole<long long>(t);
  if (!v) {
    throw Error(std::format("realtime: cannot read {} ('{}')", name, text));
  }
  return *v;
}

/// One "a" or "a-b" entry of a CPU list: [lo, hi].
std::pair<int, int> cpu_range(std::string_view entry, std::string_view list) {
  const auto dash = entry.find('-');
  const std::string_view a = entry.substr(0, dash);
  const std::string_view b = dash == std::string_view::npos ? a : entry.substr(dash + 1);
  const std::optional<int> lo = util::parse_whole<int>(a);
  const std::optional<int> hi = util::parse_whole<int>(b);
  if (!lo || !hi || *lo > *hi) {
    throw Error(std::format("realtime: malformed CPU list '{}'", list));
  }
  return {*lo, *hi};
}

/// Classic RT throttling is off: the kernel's sched-rt-group document says
/// runtime -1 means runtime == period, "no limit", and that the runtime is
/// always at most the period, so runtime >= period is the same state. Any
/// other negative runtime is not documented; it counts as off, the reading
/// that refuses more runs.
bool throttle_off(const RtThrottleFacts& facts) {
  const long long runtime = parse_fact(facts.runtime_us, "sched_rt_runtime_us");
  const long long period = parse_fact(facts.period_us, "sched_rt_period_us");
  return runtime < 0 || runtime >= period;
}

#if defined(__linux__)
std::string limit_text(rlim_t v, rlim_t scale) {
  return v == RLIM_INFINITY ? std::string("unlimited") : std::to_string(v / scale);
}

/// CPU_SETSIZE as the unsigned type the CPU_* macros index with.
constexpr std::size_t kCpuSetSize = static_cast<std::size_t>(CPU_SETSIZE);

/// "0-27" style list of a CPU set.
std::string cpu_list(const cpu_set_t& set) {
  std::string out;
  std::size_t cpu = 0;
  while (cpu < kCpuSetSize) {  // bounded by CPU_SETSIZE
    if (!CPU_ISSET(cpu, &set)) {
      ++cpu;
      continue;
    }
    std::size_t last = cpu;
    while (last + 1 < kCpuSetSize && CPU_ISSET(last + 1, &set)) {
      ++last;
    }
    out += (out.empty() ? "" : ",") + std::to_string(cpu);
    out += last > cpu ? "-" + std::to_string(last) : std::string{};
    cpu = last + 1;
  }
  return out;
}

/// A refused pin, with the two sets that explain it: the cgroup's effective
/// cpuset, which bounds what sched_setaffinity(2) may grant, and the mask the
/// thread inherited, which isolcpus leaves without the isolated CPUs although
/// the cpuset holds them (so the mask alone does not decide).
[[noreturn]] void throw_pin_error(int cpu, std::string_view thread, std::string_view why) {
  cpu_set_t inherited;
  CPU_ZERO(&inherited);
  const std::string mask =
      sched_getaffinity(0, sizeof inherited, &inherited) == 0 ? cpu_list(inherited) : "unknown";
  throw Error(std::format(
      "realtime: cannot pin the {0} to cpu {1} ({2}): the cgroup's cpuset.cpus.effective is "
      "'{3}' and the thread's inherited CPU mask is '{4}'; choose a CPU of that cpuset, or run "
      "dommel in a cgroup whose cpuset holds cpu {1} (cpuset.cpus; Docker --cpuset-cpus; systemd "
      "AllowedCPUs=): taskset cannot pin past the cpuset",
      thread, cpu, why, io::process_effective_cpuset(), mask));
}

void set_fifo(int priority) {
  sched_param sp{};
  sp.sched_priority = priority;
  const int rc = pthread_setschedparam(pthread_self(), SCHED_FIFO, &sp);
  if (rc == EPERM) {
    rlimit rl{};
    getrlimit(RLIMIT_RTPRIO, &rl);
    throw Error("realtime: SCHED_FIFO priority " + std::to_string(priority) +
                " was refused: RLIMIT_RTPRIO is " + limit_text(rl.rlim_cur, 1) +
                " (ulimit -r) and the process lacks CAP_SYS_NICE; raise it for this shell with "
                "`sudo prlimit --pid $$ --rtprio=95` or use scheduling = \"normal\"");
  }
  if (rc != 0) {
    throw Error("realtime: SCHED_FIFO failed: " + std::system_category().message(rc));
  }
}

/// mlockall(2): EPERM is a zero RLIMIT_MEMLOCK without CAP_IPC_LOCK, ENOMEM
/// a nonzero limit the locked memory would exceed.
void lock_memory() {
  if (mlockall(MCL_CURRENT | MCL_FUTURE) == 0) {
    return;
  }
  const int err = errno;
  rlimit rl{};
  getrlimit(RLIMIT_MEMLOCK, &rl);
  constexpr rlim_t kKiB = 1024;
  const std::string fix =
      "; raise it for this shell with `sudo prlimit --pid $$ --memlock=2147483648` or set "
      "lock_memory = false";
  if (err == EPERM) {
    throw Error("realtime: mlockall was refused: RLIMIT_MEMLOCK is " +
                limit_text(rl.rlim_cur, kKiB) +
                " KiB (ulimit -l) and the process lacks CAP_IPC_LOCK" + fix);
  }
  if (err == ENOMEM) {
    throw Error("realtime: mlockall failed: the memory to lock exceeds RLIMIT_MEMLOCK of " +
                limit_text(rl.rlim_cur, kKiB) + " KiB (ulimit -l): the process maps " +
                std::to_string(io::vm_size_bytes() / kKiB) +
                " KiB (VmSize), all of which mlockall locks" + fix);
  }
  throw Error("realtime: mlockall failed: " + std::system_category().message(err));
}
#endif

std::size_t page_bytes() noexcept {
#if defined(__linux__)
  return static_cast<std::size_t>(sysconf(_SC_PAGESIZE));
#else
  return 4096;  // the smallest page of every supported platform
#endif
}

}  // namespace

void pin_calling_thread(int cpu, std::string_view thread) {
#if defined(__linux__)
  if (cpu < 0) {
    throw_pin_error(cpu, thread, "a CPU number is never negative");
  }
  // CPU_SET drops a CPU past the set silently (glibc bits/cpu-set.h), and
  // the kernel would then refuse the empty set with its own reason.
  if (std::cmp_greater_equal(cpu, kCpuSetSize)) {
    throw_pin_error(
        cpu, thread,
        std::format("a cpu_set_t holds CPUs 0 to {} only (CPU_SETSIZE)", kCpuSetSize - 1));
  }
  cpu_set_t one;
  CPU_ZERO(&one);
  CPU_SET(static_cast<std::size_t>(cpu), &one);
  // Tried, not checked against the inherited mask first: the kernel grants
  // any CPU of the cgroup's cpuset, which is what isolcpus needs.
  const int rc = pthread_setaffinity_np(pthread_self(), sizeof one, &one);
  if (rc != 0) {
    throw_pin_error(cpu, thread, "pthread_setaffinity_np: " + std::system_category().message(rc));
  }
#else
  static_cast<void>(cpu);
  throw NetlistError("realtime: pinning the " + std::string(thread) +
                     " to a CPU is supported on Linux only");
#endif
}

bool cpu_in_list(std::string_view list, int cpu) {
  std::string_view rest = util::trim(list);
  while (!rest.empty()) {  // one entry per pass; bounded by the list's length
    const auto comma = rest.find(',');
    const auto [lo, hi] = cpu_range(rest.substr(0, comma), list);
    if (cpu >= lo && cpu <= hi) {
      return true;
    }
    rest = comma == std::string_view::npos ? std::string_view{} : rest.substr(comma + 1);
  }
  return false;
}

void check_rt_throttle(const RtThrottleFacts& facts, const PacedConfig& cfg) {
  if (cfg.scheduling != Scheduling::Fifo || !throttle_off(facts) ||
      cpu_in_list(facts.isolated, cfg.cpu) || cfg.allow_unthrottled_cpu.value_or(false)) {
    return;
  }
  throw Error(std::format(
      "realtime: SCHED_FIFO on cpu {0} while the kernel's RT throttle is off "
      "(sched_rt_runtime_us = {1}, sched_rt_period_us = {2}) and cpu {0} is not isolated "
      "(isolated: '{3}'): a busy-waiting FIFO thread can starve that CPU's kernel threads "
      "(RCU, ksoftirqd, workqueues) and stall the machine. Isolate the CPU (isolcpus), restore "
      "the throttle (sudo sysctl kernel.sched_rt_runtime_us=950000), or set "
      "allow_unthrottled_cpu = true to accept the risk",
      cfg.cpu, util::trim(facts.runtime_us), util::trim(facts.period_us),
      util::trim(facts.isolated)));
}

void setup_solve_thread(const PacedConfig& cfg, const RtThrottleFacts& facts) {
#if defined(__linux__)
  check_rt_throttle(facts, cfg);
  pin_calling_thread(cfg.cpu, "solve thread");
  if (cfg.scheduling == Scheduling::Fifo) {
    set_fifo(cfg.priority);
  }
  if (cfg.lock_memory) {
    lock_memory();
  }
#else
  static_cast<void>(cfg);
  static_cast<void>(facts);
  throw NetlistError("realtime: mode = \"paced\" is supported on Linux only");
#endif
}

void unlock_memory() {
#if defined(__linux__)
  if (munlockall() != 0) {
    throw Error("realtime: munlockall failed: " + std::system_category().message(errno));
  }
#endif
}

void prefault(std::span<std::byte> bytes) noexcept {
  if (bytes.empty()) {
    return;
  }
  const std::size_t page = page_bytes();
  const auto base = std::bit_cast<std::uintptr_t>(bytes.data());
  // One write per page the span covers: its first byte, then the first byte of
  // each later page. Stepping by `page` from the span's start would skip the
  // tail page of a span that does not start on a page boundary.
  std::size_t i = 0;
  while (i < bytes.size()) {  // bounded by the span: i grows by at least one byte
    volatile std::byte* p = bytes.data() + i;
    *p = *p;
    i += page - ((base + i) % page);
  }
}

void prefault_stack() noexcept {
  std::array<std::byte, kStackPrefaultBytes> stack{};
  prefault(stack);
}

}  // namespace dommel::rt
