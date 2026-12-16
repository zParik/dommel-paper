#pragma once

// A real-time run of a Simulator.
// Every mode checks its memory plan
// (io::check_run_memory) before it allocates. Paced: the constructor checks the
// step limits, then starts the solve thread, which checks the locked-memory
// plan, runs the RT-throttle check and pins and schedules itself
// (setup_solve_thread), prepares the simulator, prefaults when lock_memory is
// set, records VmLck, and waits; run() releases it and joins. The lock is
// process-wide: mlockall locks every thread's memory, and the munlockall at the
// end of the run unlocks all of it, including memory another thread of the
// process locked by other means. Lockstep: the calling thread prepares and runs
// (with no [[external]] controller a lockstep run is an offline run).
//
// Controllers: before prepare() (on the solve thread
// of a paced run, after the memory plan and before its pinning and scheduling,
// so the I/O thread inherits neither) the session gives each external of the
// simulator's netlist two link rings sized by link_ring_slots and, unless its
// transport is Loopback, its transport: shm creates the segment; udp binds and
// waits up to reply_timeout_s for the controller's hello. One I/O thread serves
// every transported link. run() ends with the end-of-run frames and
// IoThread::finish().
//
// Stop requests (src/rt/stop.hpp): with SessionOptions::stop the session reads
// the flag in the hello and reply waits and before every solve (lockstep
// through a solve hook of its own, paced in PacedLoop), so a SIGINT or SIGTERM
// ends the run by an exception and its destructors release what it holds.
//
// Replay logs: with record_to, a record ring and the
// log's writer thread are made with the links (the plan counts them); the solve
// thread pushes every applied import, and a run that completes writes the end
// record with each controller's reported config hash. With replay_from
// (lockstep only), each external is served by io::ReplayTransport from the log,
// after the log is checked against the case: config hash, dt, externals and,
// after prepare(), the solve count.

#include "dommel/emt/simulator.hpp"
#include "dommel/rt/config.hpp"

#include "io/rt_transport.hpp"
#include "rt/frame.hpp"
#include "rt/histogram.hpp"
#include "rt/latency.hpp"
#include "rt/memory.hpp"
#include "rt/run_summary.hpp"
#include "rt/spsc_ring.hpp"
#include "rt/stop.hpp"

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <memory>
#include <optional>
#include <span>
#include <string_view>
#include <vector>

namespace dommel::rt {

/// What a session connects besides the simulator.
struct SessionOptions {
  /// The case's controllers (io::GridCase::externals): one per external of
  /// the simulator's netlist, matched by name.
  std::span<const ExternalSpec> externals = {};
  /// Write the replay log (src/io/replay_log.hpp) of this run here: every
  /// import applied, received or held. Needs externals; not with
  /// replay_from.
  std::optional<std::filesystem::path> record_to = std::nullopt;
  /// Replay this log instead of running the controllers: each external is
  /// served by io::ReplayTransport (no hello, no socket). Lockstep only.
  std::optional<std::filesystem::path> replay_from = std::nullopt;
  /// The case's config hash (io::config_hash of GridCase::source_files),
  /// written into a recorded log and compared with a replayed one.
  std::uint64_t config_hash = 0;
  /// The run's stop request (the CLI's SIGINT and SIGTERM handlers set it;
  /// src/rt/stop.hpp). Read while the session waits for a hello or a reply
  /// and before every solve, lockstep and paced; once it is set the session
  /// throws StopRequested naming the signal. Null: none. It must outlive
  /// the session.
  const StopFlag* stop = nullptr;
};

/// The rings of a Transport::Loopback link: a controller thread of this
/// process pops the requests and pushes the replies.
struct LoopbackEnds {
  SpscRing<Sample>* requests = nullptr;
  SpscRing<Sample>* replies = nullptr;
};

/// The delays of one transported link, read after run() (IoThread).
struct ExternalDelays {
  std::string_view name;
  const Histogram* round_trip = nullptr;
  const Histogram* outbound = nullptr;
  /// Replies with no delay sample (IoThread::unmatched).
  std::uint64_t unmatched = 0;
  /// Requests that got no reply (IoThread::unanswered).
  std::uint64_t unanswered = 0;
};

/// The config hash an external's controller reported (rt::Client's
/// config_files; rt::reported_config_hash), 0 when it reported none.
struct ControllerConfigHash {
  std::string_view name;
  std::uint64_t hash = 0;
};

/// The receive buffer of an external's UDP socket (both 0 for shm and
/// loopback links): what Dommel asked for (room for the link ring's
/// datagrams) and what the system granted.
struct ExternalReceiveBuffer {
  std::string_view name;
  io::ReceiveBuffer buffer;
};

/// The most slots a link ring may have: 2^24 samples of 152 B are 2.4 GiB
/// per ring, more than the 2 GiB locked-memory grant.
inline constexpr std::size_t kMaxLinkSlots = std::size_t{1} << 24U;

/// Slots of each link ring: 64 in
/// lockstep; paced, the next power of two >= ceil(2 reply_timeout_s / dt) +
/// 2. NetlistError naming both values when that exceeds kMaxLinkSlots.
[[nodiscard]] std::size_t link_ring_slots(Mode mode, double reply_timeout_s, double dt_s);

class Session {
 public:
  /// `sim`: constructed, probes added, initial state set, not prepared; its
  /// step (Simulator::dt) paces the run. It must outlive the session, whose
  /// destructor unbinds its external store: a later prepare() or advance()
  /// then throws the store's "is not connected" Error. Throws what rt::validate(cfg,
  /// options.externals), io::check_run_memory (every mode: rows, latency
  /// record, links and replay log against the memory limit, before any of
  /// them is allocated), check_locked_memory, setup_solve_thread, the
  /// transports, io::await_hello and prepare() throw; Error when the
  /// netlist's externals and options.externals differ in number or name;
  /// for a paced run, NetlistError for a step below rt::kMinPacedStep_s (4
  /// ns) or a closing deadline t_N + dt past rt::kMaxPacedTime_s.
  /// Replay logs:
  /// io::read_replay_log's and io::ReplayWriter's errors; NetlistError for
  /// a log without externals to record or replay, replay_from with
  /// record_to or with a paced table, and a replayed log whose config hash,
  /// dt, externals (names, order, import counts) or solve count differ from
  /// the case's. StopRequested when options.stop is set while it waits for
  /// a controller's hello. NetlistError, before anything else, for a
  /// simulator that holds a perturbation (no
  /// injected value may reach the controller-in-the-loop bridge).
  Session(emt::Simulator& sim, const RealtimeConfig& cfg, const SessionOptions& options = {});
  /// Stops a solve thread that is still waiting for run().
  ~Session();
  Session(const Session&) = delete;
  Session& operator=(const Session&) = delete;
  Session(Session&&) = delete;
  Session& operator=(Session&&) = delete;

  /// Runs every step. StopRequested once options.stop is set (read before
  /// every solve and in every wait for a reply). Allocation-free with KLU
  /// until an error, a recorded log included.
  /// Rethrows the solve thread's exception; Error with the log writer's
  /// message when it failed. Once only (Error after). A run that an Error
  /// ends, lockstep or paced, is kept (aborted()), its controllers get the
  /// end-of-run frame that says so, and its I/O thread is stopped before
  /// the error is rethrown.
  RunSummary run();
  /// After run() rethrew the Error that ended a run, lockstep or paced (a
  /// miss under abort or past max_misses, a reply timeout, the hold lag
  /// bound, a full request ring, a transport failure, StopRequested): its
  /// counters up to the abort and how it stopped; nothing otherwise. For a
  /// paced run latency() then holds every solve recorded, the one whose
  /// compute miss ended the run included.
  [[nodiscard]] const std::optional<AbortedRun>& aborted() const noexcept;
  /// The latency record of a paced run; Error in lockstep.
  [[nodiscard]] const LatencyRecorder& latency() const;
  /// The locked-memory plan of a paced run, measured whether
  /// or not lock_memory is set; Error in lockstep.
  [[nodiscard]] const LockedMemoryPlan& memory_plan() const;
  /// The rings of the Transport::Loopback external `name`, for an
  /// in-process controller thread. Error for another transport or an
  /// unknown name.
  [[nodiscard]] LoopbackEnds loopback(std::string_view name);
  /// One entry per transported link, in netlist order, after run()
  /// returned or aborted; Error before. Points into the session.
  [[nodiscard]] std::vector<ExternalDelays> delays() const;
  /// One entry per external, in netlist order, after run() returned or
  /// aborted; Error before. A Loopback link reports 0 (no controller
  /// process, no hello).
  [[nodiscard]] std::vector<ControllerConfigHash> controller_config_hashes() const;
  /// One entry per external, in netlist order, from construction on. A
  /// grant below the request (io::receive_buffer_shortfall) means a
  /// controller lagging further than the grant loses datagrams.
  [[nodiscard]] std::vector<ExternalReceiveBuffer> receive_buffers() const;

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

}  // namespace dommel::rt
