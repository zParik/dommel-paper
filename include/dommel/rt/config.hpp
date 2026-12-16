#pragma once

// Real-time run configuration: the [realtime] table of a grid case and the
// `dommel run` overrides. No setting has a default a
// run falls back to: io::read_grid_case requires every key the mode needs,
// and validate() rejects a combination that cannot run here.

#include <cstdint>
#include <optional>
#include <span>
#include <string>

namespace dommel::rt {

/// Lockstep: every solve waits for the external controllers' replies; no
/// wall clock. Paced: every solve is due at W0 + t.
enum class Mode : std::uint8_t { Lockstep, Paced };
/// The solve thread's scheduling class: the default time-sharing class, or
/// SCHED_FIFO at `PacedConfig::priority`.
enum class Scheduling : std::uint8_t { Normal, Fifo };
/// Busy: spin on the monotonic clock. Sleep: clock_nanosleep(TIMER_ABSTIME).
enum class WaitStrategy : std::uint8_t { Busy, Sleep };
/// What a miss does (spec "Miss policies"): Abort throws SolverError at the
/// first miss; CatchUp keeps the absolute deadlines and starts late solves
/// at once; Hold substitutes the last value on an interface miss and treats
/// a compute miss as CatchUp.
enum class MissPolicy : std::uint8_t { Abort, CatchUp, Hold };
/// How a run ended, as the end-of-run frame tells each controller:
/// every solve
/// done; ended early by an error (a miss under abort, a reply timeout, a
/// transport failure); or stopped on request (dommel::StopRequested).
enum class RunEnd : std::uint8_t { Completed, Aborted, Stopped };

/// Settings of a paced run.
struct PacedConfig {
  Scheduling scheduling = Scheduling::Normal;
  /// SCHED_FIFO priority in [1, 99] with Scheduling::Fifo; 0 with Normal.
  int priority = 0;
  /// The CPU the solve thread is pinned to.
  int cpu = 0;
  /// The CPU the I/O thread is pinned to before it first polls a transport.
  /// Absent: the I/O thread keeps the CPU mask of the thread that starts
  /// it, the process's. Never `cpu` (the I/O thread polls without
  /// sleeping), and only with a controller over shm or udp, which the I/O
  /// thread serves.
  std::optional<int> io_cpu;
  WaitStrategy wait = WaitStrategy::Busy;
  MissPolicy miss_policy = MissPolicy::Abort;
  /// Misses (compute plus interface) tolerated before SolverError; 0 under
  /// Abort, which stops at the first.
  std::uint64_t max_misses = 0;
  /// mlockall(MCL_CURRENT | MCL_FUTURE) and prefaulting before t = 0.
  bool lock_memory = false;
  /// Leading solves recorded in full in the latency trace.
  std::uint64_t trace_solves = 0;
  /// Acknowledges SCHED_FIFO on a CPU that is neither isolated nor
  /// protected by the kernel's RT throttle (see
  /// rt::check_rt_throttle). Absent means not acknowledged; only with
  /// Scheduling::Fifo.
  std::optional<bool> allow_unthrottled_cpu;
};

struct RealtimeConfig {
  Mode mode = Mode::Lockstep;
  /// Present iff mode == Paced.
  std::optional<PacedConfig> paced;
  /// How long Dommel waits for an external controller [s]: for its hello
  /// at the start of a UDP run, and for each reply when the run waits for
  /// replies (lockstep, or paced under CatchUp); SolverError after it. It
  /// also sizes a paced run's link rings.
  /// Required iff the case has [[external]] tables, checked by
  /// validate(cfg, externals).
  std::optional<double> reply_timeout_s;
};

/// How a case's external controller is reached: shared memory or UDP from
/// a case file; Loopback (rings handed to a controller thread of the same
/// process, rt::Session::loopback) through the C++ API only.
enum class Transport : std::uint8_t { Shm, Udp, Loopback };

/// The link of one [[external]] table.
struct ExternalSpec {
  std::string name;
  Transport transport = Transport::Shm;
  /// shm: "/<name>"; udp: the controller's address "a.b.c.d:port".
  std::string endpoint;
  /// udp only: Dommel's own address "a.b.c.d:port".
  std::string bind;
  /// udp only: opt-in for addresses outside 127.0.0.0/8; the default keeps the
  /// link on loopback.
  bool allow_non_loopback = false;
};

/// Whether this build runs paced mode (Linux only).
[[nodiscard]] bool paced_supported() noexcept;

/// Throws NetlistError "realtime: <reason>" unless `cfg` can run here:
/// paced settings present iff the mode is paced; paced only where
/// paced_supported(); priority in [1, 99] with Fifo and 0 with Normal;
/// allow_unthrottled_cpu only with Fifo; cpu >= 0; io_cpu >= 0 and not
/// cpu when set; max_misses == 0 under Abort; reply_timeout_s finite,
/// positive and at most rt::kMaxTimeout_s (1e9 s) when set.
void validate(const RealtimeConfig& cfg);

/// validate(cfg), then against the case's controllers: reply_timeout_s
/// required iff `externals` is non-empty; io_cpu only when one of them
/// is reached over shm or udp (a loopback link has no I/O thread);
/// transport "shm" only where paced_supported(). NetlistError "realtime:
/// ..." or "external '<name>': ..." otherwise.
void validate(const RealtimeConfig& cfg, std::span<const ExternalSpec> externals);

}  // namespace dommel::rt
