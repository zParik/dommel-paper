#include "rt/session.hpp"

#include "dommel/errors.hpp"

#include "devices/external_io.hpp"
#include "emt/device.hpp"
#include "io/memory_limit.hpp"
#include "io/replay_log.hpp"
#include "io/rt_shm_layout.hpp"
#include "io/rt_system.hpp"
#include "io/rt_transport.hpp"
#include "rt/clock.hpp"
#include "rt/io_thread.hpp"
#include "rt/memory.hpp"
#include "rt/paced_loop.hpp"
#include "rt/pacer.hpp"
#include "rt/replay_record.hpp"
#include "rt/thread.hpp"

#include <algorithm>
#include <atomic>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <format>
#include <new>
#include <optional>
#include <ranges>
#include <string>
#include <system_error>
#include <thread>
#include <utility>

namespace dommel::rt {

namespace {

/// The solve thread's life. The main thread waits while Starting (until
/// Ready or Failed); the solve thread waits while Ready (until Go or Stop).
/// Both waits block on the atomic (futex), never spin.
enum class Phase : std::uint8_t { Starting, Ready, Failed, Go, Stop };

/// Removes the hook however advance() ends.
class HookGuard {
 public:
  explicit HookGuard(emt::Simulator& sim) noexcept : sim_(&sim) {}
  HookGuard(const HookGuard&) = delete;
  HookGuard& operator=(const HookGuard&) = delete;
  HookGuard(HookGuard&&) = delete;
  HookGuard& operator=(HookGuard&&) = delete;
  ~HookGuard() {
    emt::detail::SimulatorRtAccess::set_solve_hook(*sim_, nullptr);
  }

 private:
  emt::Simulator* sim_;
};

/// The hook of a lockstep run: it reads the stop request before every
/// solve, so a stopped run ends between solves (StopRequested), and counts
/// the solves that finished, which an aborted run reports.
class LockstepHook final : public emt::detail::SolveHook {
 public:
  explicit LockstepHook(const StopFlag* stop) noexcept : stop_(stop) {}
  void before_solve(double /*t_s*/, emt::detail::Rule /*rule*/) override {
    check_stop(stop_);
  }
  void after_solve(double /*t_s*/, emt::detail::Rule /*rule*/) override {
    ++solves_;
  }
  [[nodiscard]] std::uint64_t solves() const noexcept {
    return solves_;
  }

 private:
  const StopFlag* stop_;
  std::uint64_t solves_ = 0;
};

/// A lockstep run's summary: its solves; it has no clock, so no misses.
RunSummary lockstep_summary(std::uint64_t solves) noexcept {
  return {.mode = Mode::Lockstep,
          .solves = solves,
          .compute_misses = 0,
          .interface_misses = 0,
          .held_values = 0,
          .max_backlog_ns = 0,
          .end_offset_ns = 0,
          .locked_kib = 0};
}

/// How a run that `e` ended ended: stopped on request, or aborted.
RunEnd ending_of(const Error& e) noexcept {
  return dynamic_cast<const StopRequested*>(&e) != nullptr ? RunEnd::Stopped : RunEnd::Aborted;
}

/// The paced settings of a paced config (rt::validate guarantees them).
const PacedConfig& paced_settings(const RealtimeConfig& cfg) {
  if (!cfg.paced) {
    throw Error("session: a paced run without paced settings");
  }
  return *cfg.paced;
}

/// deadlines are distinct above the 4 ns floor and
/// exact up to kMaxPacedTime_s, which must hold for the closing deadline
/// t_N + dt that PacedLoop::finish computes, computed the same way.
void check_step_limits(const emt::Simulator& sim, double dt_s) {
  if (!(dt_s >= kMinPacedStep_s)) {
    throw NetlistError(std::format(
        "realtime: dt = {} s is below rt::kMinPacedStep_s = {} s, the smallest step whose "
        "deadlines stay distinct",
        dt_s, kMinPacedStep_s));
  }
  const double t_close_s = (static_cast<double>(sim.total_steps()) * dt_s) + dt_s;
  if (!(t_close_s <= kMaxPacedTime_s)) {
    throw NetlistError(std::format(
        "realtime: the run's closing deadline t = {} s (the last solve plus one step) is past "
        "rt::kMaxPacedTime_s = {} s, the longest paced time",
        t_close_s, kMaxPacedTime_s));
  }
}

// Lockstep: a solve waits for the reply to the previous request before it
// sends its own, so at most two requests are ever queued (the last one and
// the end-of-run frame): 64 slots are
// ample.
constexpr std::size_t kLockstepLinkSlots = 64;
static_assert(sizeof(Sample) == 152, "kMaxLinkSlots' 2.4 GiB per ring assumes 152 B samples");

/// Slots of the replay record ring: at one external and 50 us, 3.3 s of
/// solves before a stalled log writer stops the run (derived).
constexpr std::size_t kReplayRecordSlots = std::size_t{1} << 16U;

/// What recording a replay log maps after the plan reads
/// VmSize: the record ring, the writer's stream buffer and thread stack.
std::uint64_t replay_log_bytes() {
  return sizeof(RingHeader) + (std::uint64_t{kReplayRecordSlots} * sizeof(ReplayRecord)) +
         io::ReplayWriter::kBufferBytes + io::default_thread_stack_bytes();
}

/// A replay has no clock and its inputs are the log's: it runs in lockstep
/// and is not recorded again.
void check_log_options(const RealtimeConfig& cfg, const SessionOptions& o) {
  if (o.replay_from && o.record_to) {
    throw NetlistError("session: a replay is not recorded again (record_to with replay_from)");
  }
  if (o.replay_from && cfg.mode != Mode::Lockstep) {
    throw NetlistError(
        "session: a replay runs in lockstep (it has no clock); the [realtime] table is paced");
  }
}

/// One controller link: its rings, sized before prepare(), and its
/// transport unless loopback. A full request ring is a SolverError naming
/// reply_timeout_s (ExternalIoStore::send).
struct Link {
  Link(ExternalSpec s, std::size_t slots) : spec(std::move(s)), requests(slots), replies(slots) {}
  ExternalSpec spec;
  OwnedRing<Sample> requests;
  OwnedRing<Sample> replies;
  std::unique_ptr<io::FrameTransport> transport;
  std::size_t route = 0;  // its IoThread route when transported
  /// The hash of the hello awaited at setup (UDP), if any.
  std::optional<std::uint64_t> hello_hash;
  /// UDP: the receive buffer asked for and granted.
  io::ReceiveBuffer receive_buffer;
};

/// The external store of `sim`, or null when its netlist has no externals.
devices::ExternalIoStore* find_external_store(emt::Simulator& sim) {
  for (const auto& s : emt::detail::SimulatorRtAccess::device_stores(sim)) {
    if (auto* e = dynamic_cast<devices::ExternalIoStore*>(s.get())) {
      return e;
    }
  }
  return nullptr;
}

/// Bytes of one link ring of `slots` samples, its header included.
std::uint64_t ring_bytes(std::size_t slots) noexcept {
  return sizeof(RingHeader) + (static_cast<std::uint64_t>(slots) * sizeof(Sample));
}

/// What connecting `externals` maps after the plan reads
/// VmSize: two rings and the store's request times per link; per transported link the I/O thread's
/// route and, for shm, the segment; once, the I/O thread's stack.
std::uint64_t link_bytes(std::span<const ExternalSpec> externals, std::size_t slots) {
  std::uint64_t bytes = 0;
  bool transported = false;
  for (const ExternalSpec& e : externals) {
    bytes += (2 * ring_bytes(slots)) + (slots * devices::ExternalIoStore::kBytesPerRequestTime);
    if (e.transport != Transport::Loopback) {
      transported = true;
      bytes += IoThread::route_bytes(slots);
    }
    if (e.transport == Transport::Shm) {
      bytes += sizeof(io::shm::Layout);
    }
  }
  return transported ? bytes + io::default_thread_stack_bytes() : bytes;
}

/// "external '<name>': " before a transport's own message, keeping its type.
template <class F>
auto named(const std::string& name, F&& open) {
  try {
    return std::forward<F>(open)();
  } catch (const NetlistError& e) {
    throw NetlistError("external '" + name + "': " + e.what());
  } catch (const Error& e) {
    throw Error("external '" + name + "': " + e.what());
  }
}

}  // namespace

std::size_t link_ring_slots(Mode mode, double reply_timeout_s, double dt_s) {
  if (mode == Mode::Lockstep) {
    return kLockstepLinkSlots;
  }
  // Solves are at least dt/2 apart, so a controller lagging by at most
  // reply_timeout_s leaves at most ceil(2 reply_timeout_s / dt) + 2 unread.
  const double needed = std::ceil(2.0 * reply_timeout_s / dt_s) + 2.0;
  if (!(needed <= static_cast<double>(kMaxLinkSlots))) {  // NaN fails too
    throw NetlistError(std::format(
        "realtime: reply_timeout_s = {:g} s at dt = {:g} s needs {:g} link-ring slots per "
        "controller, more than rt::kMaxLinkSlots = {}",
        reply_timeout_s, dt_s, needed, kMaxLinkSlots));
  }
  return std::bit_ceil(static_cast<std::size_t>(needed));
}

struct Session::Impl {
  Impl(emt::Simulator& s, const RealtimeConfig& c, const SessionOptions& o)
      : sim(&s),
        cfg(c),
        externals(o.externals.begin(), o.externals.end()),
        record_to(o.record_to),
        replay_from(o.replay_from),
        config_hash(o.config_hash),
        stop(o.stop),
        ledger(c.paced ? c.paced->miss_policy : MissPolicy::Abort,
               c.paced ? c.paced->max_misses : 0) {}
  Impl(const Impl&) = delete;
  Impl& operator=(const Impl&) = delete;
  Impl(Impl&&) = delete;
  Impl& operator=(Impl&&) = delete;
  /// The simulator's store keeps no pointer into the links, ledger and
  /// record ring freed next, also when the constructor
  /// failed after binding them. The solve thread is joined by then.
  ~Impl() {
    if (store != nullptr) {
      store->unbind();
    }
  }

  emt::Simulator* sim;
  RealtimeConfig cfg;
  std::vector<ExternalSpec> externals;
  std::optional<std::filesystem::path> record_to;
  std::optional<std::filesystem::path> replay_from;
  std::uint64_t config_hash;
  const StopFlag* stop;
  std::vector<std::uint64_t> replay_hashes;              // the replayed log's controller hashes
  std::vector<std::size_t> logged_solves;                // the replayed log's solves per external
  std::unique_ptr<OwnedRing<ReplayRecord>> record_ring;  // before writer, which drains it
  std::unique_ptr<io::ReplayWriter> writer;
  devices::ExternalIoStore* store = nullptr;
  std::vector<std::unique_ptr<Link>> links;  // before io: io uses their rings
  std::unique_ptr<IoThread> io;
  std::atomic<bool> no_failure{false};  // the failure report of loopback links: never set
  std::string no_error;
  MissLedger ledger;
  std::optional<LatencyRecorder> recorder;      // paced only
  std::optional<LockedMemoryPlan> memory_plan;  // paced only
  std::optional<RunMemoryPlan> run_plan;        // paced: set by plan_memory()
  std::thread solve_thread;
  std::atomic<Phase> phase{Phase::Starting};
  std::exception_ptr error;
  RunSummary summary;
  std::optional<AbortedRun> aborted;  // a paced run a SolverError ended
  std::uint64_t locked_kib = 0;
  bool locked = false;
  bool ran = false;
  bool completed = false;  // run() returned

  LatencyRecorder& rec();
  [[nodiscard]] std::size_t slots() const;
  void connect_externals();
  [[nodiscard]] devices::ImportRules import_rules();
  [[nodiscard]] const ExternalSpec& spec_named(const std::string& name) const;
  [[nodiscard]] std::unique_ptr<Link> open_link(const ExternalSpec& spec) const;
  [[nodiscard]] std::optional<io::ReplayLog> load_replay();
  void check_log_header(const io::ReplayHeader& h) const;
  void check_log_externals(const io::ReplayHeader& h) const;
  void check_log_run_options(const io::ReplayHeader& h) const;
  [[nodiscard]] std::unique_ptr<Link> replay_link(std::size_t e, io::ReplayLog& log) const;
  void check_replay_length() const;
  void start_log();
  void complete_log();
  [[nodiscard]] std::uint64_t controller_hash(std::size_t e) const;
  void start_io_thread();
  void bind_links();
  void finish_links();
  void end_links_after_error(RunEnd end);
  [[nodiscard]] RunMemoryPlan lockstep_plan() const;
  void plan_memory();
  void set_up();
  void prepare_simulator();
  void solve_main() noexcept;
  void paced_loop();
  RunSummary run_lockstep();
  [[nodiscard]] RunSummary paced_summary(const Pacer& pacer, std::int64_t end_offset_ns);
  void release_lock() noexcept;
  void set_phase(Phase p) noexcept;
  void await_ready();
};

LatencyRecorder& Session::Impl::rec() {
  if (!recorder) {
    throw Error("session: the latency recorder is not set up");
  }
  return *recorder;
}

std::size_t Session::Impl::slots() const {
  return link_ring_slots(cfg.mode, cfg.reply_timeout_s.value_or(0.0), sim->dt());
}

/// Links, transports and the I/O thread for every external of the
/// netlist; then the store is bound and told how to wait.
void Session::Impl::connect_externals() {
  store = find_external_store(*sim);
  const std::size_t n = store != nullptr ? store->size() : 0;
  if (n != externals.size()) {
    throw Error(std::format(
        "session: the netlist has {} external controllers, SessionOptions::externals {}", n,
        externals.size()));
  }
  if (store == nullptr) {
    if (record_to || replay_from) {
      throw NetlistError("session: a replay log needs [[external]] controllers");
    }
    return;
  }
  std::optional<io::ReplayLog> log = load_replay();
  for (std::size_t e = 0; e < n; ++e) {
    links.push_back(log ? replay_link(e, *log) : open_link(spec_named(store->record(e).name)));
  }
  start_io_thread();
  bind_links();
  start_log();
  store->set_import_rules(import_rules());
}

/// How the store takes its imports: the run's mode, timeout and ledger, and
/// the replay log's ring when one is recorded.
devices::ImportRules Session::Impl::import_rules() {
  // validate(cfg, externals) guarantees the timeout with controllers.
  return {.mode = cfg.mode,
          .reply_timeout_ns =
              std::llround(cfg.reply_timeout_s.value_or(0.0) * static_cast<double>(kNsPerS)),
          .ledger = cfg.mode == Mode::Paced ? &ledger : nullptr,
          .replay = record_ring ? &record_ring->ring() : nullptr,
          .replay_failed = writer ? &writer->failed_flag() : nullptr,
          .replay_error = writer ? &writer->error() : nullptr,
          .stop = stop};
}

/// The log to replay, checked against the case,
/// or nothing when the session runs its controllers.
std::optional<io::ReplayLog> Session::Impl::load_replay() {
  if (!replay_from) {
    return std::nullopt;
  }
  io::ReplayLog log = io::read_replay_log(*replay_from);
  check_log_header(log.header);
  replay_hashes = log.header.controller_hashes;
  for (const auto& records : log.by_external) {
    logged_solves.push_back(records.size());
  }
  return log;
}

void Session::Impl::check_log_header(const io::ReplayHeader& h) const {
  if (h.config_hash != config_hash) {
    throw NetlistError(std::format(
        "session: the replay log was recorded from a different case (config hash 0x{:016x} vs "
        "0x{:016x})",
        h.config_hash, config_hash));
  }
  if (h.dt_s != sim->dt()) {
    throw NetlistError(
        std::format("session: the replay log was recorded at dt = {:g} s; the case runs at dt = "
                    "{:g} s",
                    h.dt_s, sim->dt()));
  }
  if (h.t_end_s != sim->t_end()) {
    throw NetlistError(std::format(
        "session: the replay log was recorded to t_end = {:g} s; the case runs to t_end = {:g} s",
        h.t_end_s, sim->t_end()));
  }
  check_log_run_options(h);
  check_log_externals(h);
}

/// The solver, CDA and stride decide the recorded bytes as much as the case
/// does.
void Session::Impl::check_log_run_options(const io::ReplayHeader& h) const {
  const auto refuse = [](std::string_view what, const auto& logged, const auto& ours) {
    throw NetlistError(
        std::format("session: the replay log was recorded with {} = {}; the case runs with {} = {}",
                    what, logged, what, ours));
  };
  if (h.backend != sim->backend_name()) {
    refuse("backend", h.backend, sim->backend_name());
  }
  if (h.cda != sim->cda()) {
    refuse("cda", h.cda, sim->cda());
  }
  if (h.cda && h.event_step != sim->event_step()) {
    refuse("event_step", emt::event_step_name(h.event_step),
           emt::event_step_name(sim->event_step()));
  }
  if (h.record_every != sim->record_every()) {
    refuse("record_every", h.record_every, sim->record_every());
  }
}

/// The log's externals are the store's, in order, with the same import counts.
void Session::Impl::check_log_externals(const io::ReplayHeader& h) const {
  if (h.names.size() != store->size()) {
    throw NetlistError(std::format("session: the replay log has {} externals; the case has {}",
                                   h.names.size(), store->size()));
  }
  for (std::size_t e = 0; e < h.names.size(); ++e) {
    const ExternalIo& ours = store->record(e);
    if (h.names.at(e) != ours.name || h.import_counts.at(e) != ours.imports.size()) {
      throw NetlistError(std::format(
          "session: the replay log's external {} is '{}' with {} imports; the case's is '{}' "
          "with {}",
          e, h.names.at(e), h.import_counts.at(e), ours.name, ours.imports.size()));
    }
  }
}

/// External `e` served from the log: no hello, no socket.
std::unique_ptr<Link> Session::Impl::replay_link(std::size_t e, io::ReplayLog& log) const {
  auto link = std::make_unique<Link>(spec_named(store->record(e).name), slots());
  const auto request_count = static_cast<std::uint32_t>(1 + store->record(e).exports.size());
  link->transport =
      std::make_unique<io::ReplayTransport>(std::move(log.by_external.at(e)), request_count);
  return link;
}

/// After prepare() (which sets the solve count): the log covers every solve.
void Session::Impl::check_replay_length() const {
  for (const std::size_t logged : logged_solves) {
    if (logged != sim->total_solves()) {
      throw NetlistError(
          std::format("session: the replay log ends at solve {}; the case runs {} solves", logged,
                      sim->total_solves()));
    }
  }
}

/// The record ring and the log's writer thread, before prepare(): the
/// solve thread only pushes.
void Session::Impl::start_log() {
  if (!record_to) {
    return;
  }
  io::ReplayHeader h{.config_hash = config_hash,
                     .dt_s = sim->dt(),
                     .backend = std::string(sim->backend_name()),
                     .cda = sim->cda(),
                     .event_step = sim->event_step(),
                     .t_end_s = sim->t_end(),
                     .record_every = sim->record_every(),
                     .names = {},
                     .import_counts = {},
                     .controller_hashes = {}};
  for (std::size_t e = 0; e < store->size(); ++e) {
    h.names.push_back(store->record(e).name);
    h.import_counts.push_back(static_cast<std::uint32_t>(store->record(e).imports.size()));
    h.controller_hashes.push_back(links.at(e)->hello_hash.value_or(0));
  }
  record_ring = std::make_unique<OwnedRing<ReplayRecord>>(kReplayRecordSlots);
  writer = std::make_unique<io::ReplayWriter>(*record_to, std::move(h), record_ring->ring());
}

/// A completed run: the controllers' final hashes into the header, the end
/// record, and the writer's failure, if any, as the run's.
void Session::Impl::complete_log() {
  if (!writer) {
    return;
  }
  for (std::size_t e = 0; e < links.size(); ++e) {
    writer->set_controller_hash(e, controller_hash(e));
  }
  writer->stop();
  if (writer->failed()) {
    throw Error(writer->error());
  }
}

std::uint64_t Session::Impl::controller_hash(std::size_t e) const {
  if (replay_from) {
    return replay_hashes.at(e);
  }
  const Link& l = *links.at(e);
  return l.transport ? io->controller_config_hash(l.route) : 0;
}

const ExternalSpec& Session::Impl::spec_named(const std::string& name) const {
  const auto it = std::ranges::find(externals, name, &ExternalSpec::name);
  if (it == externals.end()) {
    throw Error("session: the netlist's external '" + name +
                "' is not in SessionOptions::externals");
  }
  return *it;
}

/// The rings and, unless loopback, the transport of `spec`: shm creates
/// the segment; udp binds and waits for the controller's hello (a datagram
/// sent before the controller binds is lost).
std::unique_ptr<Link> Session::Impl::open_link(const ExternalSpec& spec) const {
  auto link = std::make_unique<Link>(spec, slots());
  if (spec.transport == Transport::Shm) {
    link->transport = named(spec.name, [&] {
      return std::make_unique<io::ShmTransport>(spec.endpoint, io::ShmRole::Create, 0.0);
    });
  } else if (spec.transport == Transport::Udp) {
    link->transport = named(spec.name, [&] {
      auto udp = std::make_unique<io::UdpTransport>(io::parse_ipv4_endpoint(spec.bind),
                                                    io::parse_ipv4_endpoint(spec.endpoint),
                                                    spec.allow_non_loopback);
      link->receive_buffer.requested_bytes = io::udp_receive_buffer_bytes(slots());
      link->receive_buffer.granted_bytes =
          udp->set_receive_buffer(link->receive_buffer.requested_bytes);
      return udp;
    });
    link->hello_hash =
        io::await_hello(*link->transport, spec.name, cfg.reply_timeout_s.value_or(0.0), stop);
  }
  return link;
}

void Session::Impl::start_io_thread() {
  std::vector<IoRoute> routes;
  for (std::size_t e = 0; e < links.size(); ++e) {
    Link& l = *links[e];
    if (l.transport) {
      l.route = routes.size();
      routes.push_back({.name = l.spec.name,
                        .transport = l.transport.get(),
                        .requests = &l.requests.ring(),
                        .replies = &l.replies.ring(),
                        .reply_count = static_cast<std::uint32_t>(store->record(e).imports.size()),
                        .controller_hash = l.hello_hash});
    }
  }
  if (!routes.empty()) {
    io =
        std::make_unique<IoThread>(std::move(routes), cfg.paced ? cfg.paced->io_cpu : std::nullopt);
  }
}

void Session::Impl::bind_links() {
  for (std::size_t e = 0; e < links.size(); ++e) {
    Link& l = *links[e];
    const bool moved = l.transport != nullptr;
    store->bind(e, {.requests = &l.requests.ring(),
                    .replies = &l.replies.ring(),
                    .failed = moved ? &io->failed() : &no_failure,
                    .error = moved ? &io->error() : &no_error});
  }
}

/// After an error ended the run, on the rings' producer: each controller's
/// end-of-run frame saying `end` (the I/O thread sends what the rings hold,
/// and its stop() flushes them), so no controller waits out its own
/// timeout. The run's own error is the one that leaves; a frame that cannot
/// be queued (a ring full: that controller stopped reading) is added to the
/// kept abort's error.
void Session::Impl::end_links_after_error(RunEnd end) {
  if (store == nullptr) {
    return;
  }
  try {
    store->finish(end);
  } catch (const Error& e) {
    if (aborted) {
      aborted->abort.error += std::string("; ") + e.what();
    }
  }
}

/// The end-of-run frames, then the I/O thread's flush; a flush or
/// transport failure fails the run (IoThread::finish).
void Session::Impl::finish_links() {
  if (store != nullptr) {
    store->finish(RunEnd::Completed);
  }
  if (io) {
    io->finish();
  }
}

namespace {

/// `sim` itself, after refusing one that holds a perturbation or a
/// relay (a relay's run-time event steps
/// break the session's count of solves fixed at prepare()).
emt::Simulator& off_the_bridge(emt::Simulator& sim) {
  if (emt::detail::SimulatorRtAccess::holds_perturbations(sim)) {
    throw NetlistError(
        "real-time session: the simulator holds a perturbation, which may not share a run with "
        "the controller-in-the-loop bridge");
  }
  if (emt::detail::SimulatorRtAccess::holds_relays(sim)) {
    throw NetlistError(
        "real-time session: the simulator holds a relay, which may not share a run with the "
        "controller-in-the-loop bridge");
  }
  return sim;
}

/// Maps the calling thread's malloc arena now. glibc creates a thread's
/// arena (64 MiB reserved on x86-64) lazily, at the thread's first malloc,
/// so VmSize read before it misses the arena that mlockall would then lock:
/// measured on a fresh thread, 15604 kB before its first malloc and 81140 kB
/// after. The pointer is volatile because
/// compilers may elide a malloc/free pair (measured: GCC at -O2 did).
void map_thread_arena() {
  // NOLINTNEXTLINE(cppcoreguidelines-no-malloc,cppcoreguidelines-owning-memory)
  void* volatile p = std::malloc(1);
  // NOLINTNEXTLINE(cppcoreguidelines-no-malloc,cppcoreguidelines-owning-memory)
  std::free(p);
}

}  // namespace

/// What a lockstep run holds once it is set up, computed
/// before any of it exists.
RunMemoryPlan Session::Impl::lockstep_plan() const {
  std::uint64_t rings = link_bytes(externals, slots());
  if (record_to) {
    rings += replay_log_bytes();
  }
  if (replay_from) {
    std::error_code ec;  // a log that cannot be sized cannot be read: read_replay_log says so next
    const std::uintmax_t size = std::filesystem::file_size(*replay_from, ec);
    rings += ec ? 0 : io::replay_log_memory_bytes(size);
  }
  return {.resident_bytes = 0,
          .result_bytes = result_bytes(sim->total_steps(), sim->record_every(), sim->probe_count()),
          .recorder_bytes = 0,
          .ring_bytes = rings};
}

/// The plan of every paced run (the manifest records it),
/// measured on the solve thread, whose whole stack is then mapped, before
/// the recorder exists and before mlockall; with lock_memory a plan that
/// cannot fit is refused before anything in it is allocated or locked.
void Session::Impl::plan_memory() {
  const PacedConfig& p = paced_settings(cfg);
  map_thread_arena();
  const LockedMemoryPlan plan{
      .vmsize_bytes = io::vm_size_bytes(),
      .recorder_bytes = recorder_bytes(p.trace_solves),
      .result_bytes = result_bytes(sim->total_steps(), sim->record_every(), sim->probe_count()),
      .ring_bytes = link_bytes(externals, slots()) + (record_to ? replay_log_bytes() : 0)};
  memory_plan = plan;
  if (p.lock_memory) {
    check_locked_memory(plan, io::memlock_limit_bytes());
  }
  run_plan = io::check_run_memory({.resident_bytes = 0,
                                   .result_bytes = plan.result_bytes,
                                   .recorder_bytes = plan.recorder_bytes,
                                   .ring_bytes = plan.ring_bytes});
}

/// prepare(); a refused allocation becomes an Error that names the plan, not
/// a bare std::bad_alloc: under the lock with VmSize now and the limit.
void Session::Impl::prepare_simulator() {
  try {
    sim->prepare();
  } catch (const std::bad_alloc&) {
    if (locked && memory_plan) {
      throw locked_allocation_error(locked_total(*memory_plan), io::vm_size_bytes(),
                                    io::memlock_limit_bytes());
    }
    throw run_memory_error(run_plan.value_or(RunMemoryPlan{}), std::nullopt, {});
  }
}

/// Everything before t = 0, on the solve thread (affinity and priority are
/// per thread).
void Session::Impl::set_up() {
  const PacedConfig& p = paced_settings(cfg);
  plan_memory();
  recorder.emplace(p.trace_solves);
  connect_externals();  // before setup: the I/O thread must not inherit pinning or FIFO
  setup_solve_thread(p, io::read_rt_throttle_facts());
  locked = p.lock_memory;
  prepare_simulator();
  if (locked) {
    rec().prefault();
    prefault_stack();
    locked_kib = io::locked_kib();  // the measured locked memory, before t = 0
  }
}

void Session::Impl::solve_main() noexcept {
  try {
    set_up();
    set_phase(Phase::Ready);
    phase.wait(Phase::Ready, std::memory_order_acquire);  // until run() or ~Session
    if (phase.load(std::memory_order_acquire) == Phase::Go) {
      paced_loop();
    }
  } catch (...) {
    error = std::current_exception();
  }
  release_lock();
  if (phase.load(std::memory_order_acquire) == Phase::Starting) {
    set_phase(Phase::Failed);
  }
}

/// The run; an Error that ends it (a miss under abort or past max_misses,
/// a reply timeout, the hold lag bound, a full request ring, a transport
/// failure, a stop request) is kept as `aborted` with the counters up to
/// it, and the controllers are sent the end-of-run frame, before it leaves.
void Session::Impl::paced_loop() {
  Pacer pacer(now_ns(), sim->dt(), ledger);
  PacedLoop loop(*sim, pacer, ledger, rec(), paced_settings(cfg).wait, stop);
  emt::detail::SimulatorRtAccess::set_solve_hook(*sim, &loop);
  const HookGuard guard(*sim);
  try {
    sim->advance(sim->total_steps());
    loop.finish(sim->dt());
  } catch (const Error& e) {
    aborted = AbortedRun{.summary = paced_summary(pacer, 0),
                         .abort = {.error = e.what(), .miss = ledger.fatal()}};
    end_links_after_error(ending_of(e));
    throw;
  }
  if (store != nullptr) {
    store->finish(RunEnd::Completed);  // the end-of-run frames, from the rings' producer
  }
  summary = paced_summary(pacer, loop.end_offset_ns());
}

RunSummary Session::Impl::paced_summary(const Pacer& pacer, std::int64_t end_offset_ns) {
  return {.mode = Mode::Paced,
          .solves = rec().recorded(),
          .compute_misses = ledger.compute(),
          .interface_misses = ledger.interface(),
          .held_values = ledger.held(),
          .max_backlog_ns = pacer.max_backlog_ns(),
          .end_offset_ns = end_offset_ns,
          .locked_kib = locked_kib};
}

/// Ends the lock the run took; its failure is reported unless an earlier
/// error already is.
void Session::Impl::release_lock() noexcept {
  if (!locked) {
    return;
  }
  locked = false;
  try {
    unlock_memory();
  } catch (...) {
    if (!error) {
      error = std::current_exception();
    }
  }
}

void Session::Impl::set_phase(Phase p) noexcept {
  phase.store(p, std::memory_order_release);
  phase.notify_all();
}

/// Waits for the solve thread's setup; rethrows its error. solve_main sets
/// Ready or Failed on every path, and Failed only with `error` set.
void Session::Impl::await_ready() {
  phase.wait(Phase::Starting, std::memory_order_acquire);
  if (phase.load(std::memory_order_acquire) == Phase::Failed) {
    solve_thread.join();
    std::rethrow_exception(error);
  }
}

Session::Session(emt::Simulator& sim, const RealtimeConfig& cfg, const SessionOptions& options)
    : impl_(std::make_unique<Impl>(off_the_bridge(sim), cfg, options)) {
  validate(cfg, options.externals);
  check_log_options(cfg, options);
  if (cfg.mode != Mode::Paced) {
    const RunMemoryPlan plan = io::check_run_memory(impl_->lockstep_plan());
    impl_->connect_externals();
    io::allocate_planned(plan, [&] { sim.prepare(); });
    impl_->check_replay_length();
    return;
  }
  check_step_limits(sim, sim.dt());
  impl_->solve_thread = std::thread([im = impl_.get()] { im->solve_main(); });
  impl_->await_ready();
}

Session::~Session() {
  if (impl_ && impl_->solve_thread.joinable()) {
    Phase ready = Phase::Ready;
    if (impl_->phase.compare_exchange_strong(ready, Phase::Stop, std::memory_order_acq_rel)) {
      impl_->phase.notify_all();
    }
    impl_->solve_thread.join();
  }
}

RunSummary Session::run() {
  Impl& im = *impl_;
  if (im.ran) {
    throw Error("Session::run: a session runs once");
  }
  im.ran = true;
  if (im.cfg.mode != Mode::Paced) {
    return im.run_lockstep();
  }
  im.set_phase(Phase::Go);
  im.solve_thread.join();
  if (im.error) {
    if (im.aborted && im.io) {
      im.io->stop();  // its delays and counts are read after an abort too
    }
    std::rethrow_exception(im.error);
  }
  if (im.io) {
    im.io->finish();
  }
  im.complete_log();
  im.completed = true;
  return im.summary;
}

RunSummary Session::Impl::run_lockstep() {
  LockstepHook hook(stop);
  emt::detail::SimulatorRtAccess::set_solve_hook(*sim, &hook);
  const HookGuard guard(*sim);
  try {
    sim->advance(sim->total_steps());
  } catch (const Error& e) {
    aborted = AbortedRun{.summary = lockstep_summary(hook.solves()),
                         .abort = {.error = e.what(), .miss = std::nullopt}};
    end_links_after_error(ending_of(e));
    if (io) {
      io->stop();  // sends the end-of-run frames; delays() is read after an abort too
    }
    throw;
  }
  finish_links();
  complete_log();
  completed = true;
  return lockstep_summary(sim->total_solves());
}

LoopbackEnds Session::loopback(std::string_view name) {
  for (const auto& l : impl_->links) {
    if (l->spec.name == name) {
      if (l->spec.transport != Transport::Loopback) {
        throw Error("Session::loopback: external '" + std::string(name) +
                    "' has a transport; only a Loopback link has in-process rings");
      }
      return {.requests = &l->requests.ring(), .replies = &l->replies.ring()};
    }
  }
  throw Error("Session::loopback: no external '" + std::string(name) + "'");
}

std::vector<ExternalDelays> Session::delays() const {
  const Impl& im = *impl_;
  if (!im.completed && !im.aborted) {
    throw Error("Session::delays: read after run() returned or aborted");
  }
  std::vector<ExternalDelays> out;
  for (const auto& l : im.links) {
    if (l->transport) {
      out.push_back({.name = l->spec.name,
                     .round_trip = &im.io->round_trip(l->route),
                     .outbound = &im.io->outbound(l->route),
                     .unmatched = im.io->unmatched(l->route),
                     .unanswered = im.io->unanswered(l->route)});
    }
  }
  return out;
}

std::vector<ExternalReceiveBuffer> Session::receive_buffers() const {
  std::vector<ExternalReceiveBuffer> out;
  out.reserve(impl_->links.size());
  for (const auto& l : impl_->links) {
    out.push_back({.name = l->spec.name, .buffer = l->receive_buffer});
  }
  return out;
}

std::vector<ControllerConfigHash> Session::controller_config_hashes() const {
  const Impl& im = *impl_;
  if (!im.completed && !im.aborted) {
    throw Error("Session::controller_config_hashes: read after run() returned or aborted");
  }
  std::vector<ControllerConfigHash> out;
  out.reserve(im.links.size());
  for (std::size_t e = 0; e < im.links.size(); ++e) {
    out.push_back({.name = im.links[e]->spec.name, .hash = im.controller_hash(e)});
  }
  return out;
}

const std::optional<AbortedRun>& Session::aborted() const noexcept {
  return impl_->aborted;
}

const LockedMemoryPlan& Session::memory_plan() const {
  const std::optional<LockedMemoryPlan>& plan = impl_->memory_plan;
  if (!plan) {
    throw Error("Session::memory_plan: only a paced run has a memory plan");
  }
  return *plan;
}

const LatencyRecorder& Session::latency() const {
  const std::optional<LatencyRecorder>& recorder = impl_->recorder;
  if (!recorder) {
    throw Error("Session::latency: only a paced run records latency");
  }
  return *recorder;
}

}  // namespace dommel::rt
