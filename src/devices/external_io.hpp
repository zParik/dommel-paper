#pragma once

// External controllers: a device kind that
// stamps nothing. After every solve it sends each controller request j
// (value 0: the solve's rule; then the exports, read from the other
// stores' probe targets); before the next solve it applies the reply to
// request j to the imported machine inputs, where an in-process exciter or
// governor would. Request 0 is the initial state, sent by initialise().
//
// Lockstep (ImportRules): inject() waits for the reply up to
// reply_timeout_ns (SolverError), yielding between polls and reading the
// run's stop request (StopRequested once it is set). Paced:
// inject() applies the reply if it is in the ring
// and otherwise counts an interface miss in the run's ledger, whose policy
// decides: abort (SolverError), catch_up (wait as lockstep does; the only
// paced path that yields) or hold (apply the last value
// received, a zero-order hold; SolverError once the value applied answers
// a request older than reply_timeout_s of simulated time). An on-time paced
// solve neither blocks nor makes a system call.
// An
// I/O-thread failure (ExternalLink::failed) is rethrown as Error. With a
// replay ring every applied import, received or held, is pushed to it as an
// rt::ReplayRecord.
//
// An imported value is applied as it arrives (finite, else Error): the
// limits of the in-process blocks (SEXS EMIN/EMAX, GAST or TGOV1
// VMIN/VMAX) act only inside those blocks, so an external controller
// applies its own.
//
// The store is the last in solve order (make_device_stores), so its
// update() reads what GENROU's update() wrote and its inject() runs after
// GENROU's, which never reads the inputs it sets.

#include "dommel/netlist.hpp"
#include "dommel/rt/config.hpp"

#include "devices/genrou.hpp"
#include "emt/circuit.hpp"
#include "emt/device.hpp"
#include "rt/frame.hpp"
#include "rt/pacer.hpp"
#include "rt/replay_record.hpp"
#include "rt/spsc_ring.hpp"
#include "rt/stop.hpp"

#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::devices {

/// The rings of one external and the I/O thread's failure report (both
/// owned by the session that binds them; they outlive the run).
struct ExternalLink {
  rt::SpscRing<rt::Sample>* requests = nullptr;
  rt::SpscRing<rt::Sample>* replies = nullptr;
  const std::atomic<bool>* failed = nullptr;
  const std::string* error = nullptr;
};

/// How replies are taken (see the header comment): lockstep waits up to
/// `reply_timeout_ns` for each; paced takes what is there and reports a miss
/// to `ledger` (required when paced). `replay`, when set, receives one record
/// per external and solve (the session's replay log ring).
struct ImportRules {
  rt::Mode mode = rt::Mode::Lockstep;
  std::int64_t reply_timeout_ns = 0;
  rt::MissLedger* ledger = nullptr;
  rt::SpscRing<rt::ReplayRecord>* replay = nullptr;
  /// The replay log writer's failure report (io::ReplayWriter::failed_flag,
  /// error), checked at every record: a write failure stops the run at its
  /// next solve.
  const std::atomic<bool>* replay_failed = nullptr;
  const std::string* replay_error = nullptr;
  /// The run's stop request (rt::StopFlag), read while a reply is awaited:
  /// a set flag ends the wait with StopRequested. Null: none.
  const rt::StopFlag* stop = nullptr;
};

class ExternalIoStore final : public emt::detail::DeviceStore {
 public:
  /// What bind() allocates per request-ring slot: a request's time and
  /// sequence, for the hold lag bound (a session's locked-memory budget
  /// counts it).
  static constexpr std::size_t kBytesPerRequestTime = sizeof(double) + sizeof(std::uint64_t);

  /// Resolves each export among `sources` (the stores before this one) and
  /// marks each import external in `genrou`. Throws `NetlistError` naming
  /// the external for an export that is not "<kind>(<name>)", that is a
  /// Simulator probe (v, i, vt), or that no store provides, and for an
  /// import of a signal other than efd and pm or of a machine `genrou`
  /// does not have (or with no `genrou`).
  ExternalIoStore(std::vector<ExternalIo> externals,
                  std::span<const std::unique_ptr<emt::detail::DeviceStore>> sources,
                  GenrouStore* genrou);

  void collect_pattern(emt::detail::PatternBuilder& /*pb*/) override {}
  void stamp(emt::detail::Circuit& /*c*/) override {}
  void connect_dc_paths(emt::detail::NodeUnionFind& /*uf*/) const override {}
  void phasor_stamp(emt::detail::PhasorSystem& /*sys*/) override {}
  // Injects nothing into the network (it drives a machine's inputs), so the
  // damper certificate's stamp has nothing of it to add; the sizing and the
  // poles refuse it as any store without a loop model.
  [[nodiscard]] std::optional<std::string> loop_refusal(emt::detail::LoopUse use) const override {
    if (use == emt::detail::LoopUse::Stamp) {
      return std::nullopt;
    }
    return DeviceStore::loop_refusal(use);
  }
  /// Sends request 0. Throws `Error` for an external that is not bound, a
  /// reply timeout that is not positive, and paced rules without a ledger.
  void initialise(const emt::detail::Circuit& c, const emt::detail::NodePhasors& p) override;
  /// Applies the replies to the previous solve's requests (not for
  /// Rule::Initial) as the rules say; see the header comment for errors.
  void inject(std::span<double> rhs, double t, emt::detail::Rule rule) override;
  /// Sends this solve's requests. SolverError if a request ring is full.
  void update(std::span<const double> x, double t, emt::detail::Rule rule) override;
  /// The store stamps and injects nothing,
  /// and its imports set GENROU's Efd and Pm, rotor inputs no re-solve
  /// reads; the controller samples the pair's second solve, as an
  /// in-process exciter or governor does. So the four-stage event step's
  /// re-solves exchange nothing with the controller (one request per hooked
  /// solve, total_solves(), as under the CDA pair).
  /// nothing; no companion.
  void set_companion_step(double /*h_c_s*/) override {}
  [[nodiscard]] bool takes_restage() const override {
    return true;
  }
  void save_stage(std::size_t /*slot*/) override {}
  void restage(const emt::detail::StageWeights& /*w*/) override {}
  void inject_restage(std::span<double> /*rhs*/, double /*t*/) override {}
  void update_restage(std::span<const double> /*x*/, double /*t*/) override {}
  bool probe(std::string_view /*kind*/, std::string_view /*name*/,
             emt::detail::ProbeTarget& /*target*/) override {
    return false;
  }
  [[nodiscard]] bool has_probe_kind(std::string_view /*kind*/) const override {
    return false;
  }
  [[nodiscard]] std::string_view device_noun() const override {
    return "external controller";
  }
  [[nodiscard]] StepHooks step_hooks() const override {
    return emt::detail::step_hooks_of<ExternalIoStore>();
  }
  [[nodiscard]] bool external_io() const override {
    return true;
  }

  [[nodiscard]] std::size_t size() const noexcept;
  /// The record of external `e`; `Error` if there is none.
  [[nodiscard]] const ExternalIo& record(std::size_t e) const;
  /// Connects external `e` (before prepare()) and allocates its request
  /// times (kBytesPerRequestTime per request-ring slot). `Error` if there is
  /// no external `e` or a pointer of `link` is null.
  void bind(std::size_t e, const ExternalLink& link);
  void set_import_rules(const ImportRules& rules) noexcept;
  /// Forgets every link and the import rules, whose rings, ledger and log
  /// the binder is about to free (rt::Session's destructor). Afterwards
  /// initialise() and inject() throw the "is not connected" Error.
  void unbind() noexcept;
  /// Sends every external the end-of-run frame that says how the run ended
  /// (rt::end_of_run_frame). Each external that can take it gets it; then
  /// `Error` naming each one that is not bound or whose request ring is full.
  void finish(rt::RunEnd end);

 private:
  struct Import {
    std::size_t machine = 0;
    GenrouStore::Input input = GenrouStore::Input::Efd;
  };
  struct Channel {
    ExternalIo record;
    std::vector<const double*> exports;
    std::vector<Import> imports;
    ExternalLink link;
    std::uint64_t next_request = 0;
    std::uint64_t next_reply = 0;
    /// What the last inject() applied, per import (initially the machine's
    /// own inputs): the values a held solve keeps and a record carries.
    std::array<double, kMaxExternalSignals> applied{};
    /// Simulated time of the request the applied value answers (0 while
    /// the machine's own input stands): the lag bound's reference.
    double fresh_t_s = 0.0;
    /// Simulated time of request s at slot s % size, valid while
    /// request_seq there is s; as many slots as the request ring (bind).
    std::vector<double> request_t_s;
    std::vector<std::uint64_t> request_seq;
  };
  /// `Error` unless external `e` exists.
  void check_index(std::size_t e) const;
  void send(Channel& ch, double t_s, double rule_code);
  rt::Sample await_reply(Channel& ch);
  /// What a paced solve finds in the reply ring: the reply due, only
  /// replies to requests whose solves were held (the newest kept), or none.
  enum class Arrival : std::uint8_t { Due, Late, None };
  void apply(Channel& ch, const rt::Sample& reply);
  void take_paced(std::size_t e, double t_s);
  void hold(std::size_t e, double t_s, const rt::Sample* late);
  Arrival poll_reply(Channel& ch, rt::Sample& due, rt::Sample& late);
  [[nodiscard]] double request_time(const Channel& ch, std::uint64_t seq) const;
  void check_ready(const Channel& ch) const;
  void check_connected(const Channel& ch) const;
  void check_link(const Channel& ch) const;
  void log_import(std::size_t e, std::uint32_t flags);

  std::vector<Channel> channels_;
  GenrouStore* genrou_;
  ImportRules rules_;
  std::uint64_t solve_ = 0;  // solves injected so far (1-based index of the current one)
};

/// The external store for `net`'s externals, or null if it has none.
/// `sources` are the stores already made (the GENROU store among them).
[[nodiscard]] std::unique_ptr<emt::detail::DeviceStore> make_external_io_store(
    const Netlist& net, std::span<const std::unique_ptr<emt::detail::DeviceStore>> sources);

}  // namespace dommel::devices
