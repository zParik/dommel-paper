#include "devices/external_io.hpp"

#include "dommel/errors.hpp"
#include "dommel/netlist.hpp"

#include "devices/genrou.hpp"
#include "emt/circuit.hpp"
#include "emt/device.hpp"
#include "emt/probe_spec.hpp"
#include "rt/clock.hpp"
#include "rt/frame.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace dommel::devices {

namespace {

static_assert(rt::kMaxSignals == kMaxExternalSignals);

/// The probe target of device probe `spec` among `sources`.
const double* resolve_export(const std::string& name, const std::string& spec,
                             std::span<const std::unique_ptr<emt::detail::DeviceStore>> sources) {
  const auto parsed = emt::detail::split_probe_spec(spec);
  if (!parsed) {
    throw NetlistError("external '" + name + "': export '" + spec +
                       "': expected \"<kind>(<name>)\"");
  }
  if (emt::detail::is_simulator_probe_kind(parsed->kind)) {
    throw NetlistError("external '" + name + "': export '" + spec +
                       "' is a Simulator probe; export device probes such as vterm(<machine>)");
  }
  for (const auto& s : sources) {
    emt::detail::ProbeTarget target;
    if (s->probe(parsed->kind, parsed->name, target)) {
      return target.value;
    }
  }
  throw NetlistError("external '" + name + "': export '" + spec + "': no device provides it");
}

/// The machine input `signal` names (Netlist::add_external_io checks the
/// same; the store's constructor is public, so it checks again).
GenrouStore::Input import_input(const std::string& name, const std::string& signal) {
  if (signal == "efd") {
    return GenrouStore::Input::Efd;
  }
  if (signal == "pm") {
    return GenrouStore::Input::Pm;
  }
  throw NetlistError("external '" + name + "': signal '" + signal +
                     "' cannot be imported (efd or pm)");
}

/// No request carries it: a frame's sequence fits an i64.
constexpr std::uint64_t kNoRequest = std::numeric_limits<std::uint64_t>::max();

double seconds(std::int64_t ns) {
  return static_cast<double>(ns) / static_cast<double>(rt::kNsPerS);
}

}  // namespace

ExternalIoStore::ExternalIoStore(std::vector<ExternalIo> externals,
                                 std::span<const std::unique_ptr<emt::detail::DeviceStore>> sources,
                                 GenrouStore* genrou)
    : genrou_(genrou) {
  for (ExternalIo& e : externals) {
    Channel ch;
    ch.record = std::move(e);
    for (const std::string& spec : ch.record.exports) {
      ch.exports.push_back(resolve_export(ch.record.name, spec, sources));
    }
    for (const ExternalImport& in : ch.record.imports) {
      const auto m = genrou_ != nullptr ? genrou_->index_of(in.machine) : std::nullopt;
      if (!m) {
        throw NetlistError("external '" + ch.record.name + "': no GENROU machine '" + in.machine +
                           "'");
      }
      const GenrouStore::Input input = import_input(ch.record.name, in.signal);
      genrou_->set_input_external(*m, input);
      ch.imports.push_back({.machine = *m, .input = input});
    }
    channels_.push_back(std::move(ch));
  }
}

void ExternalIoStore::check_ready(const Channel& ch) const {
  check_connected(ch);
  if (rules_.reply_timeout_ns <= 0) {
    throw Error(std::format(
        "external '{}': the reply timeout must be positive, got {} ns (set_import_rules)",
        ch.record.name, rules_.reply_timeout_ns));
  }
  if (rules_.mode == rt::Mode::Paced && rules_.ledger == nullptr) {
    throw Error("external '" + ch.record.name +
                "': paced imports need the run's miss ledger (set_import_rules)");
  }
}

void ExternalIoStore::initialise(const emt::detail::Circuit& /*c*/,
                                 const emt::detail::NodePhasors& /*p*/) {
  solve_ = 0;
  for (Channel& ch : channels_) {
    check_ready(ch);
    // What a hold before the first reply keeps: the machine's own inputs,
    // which GENROU's initialise() (earlier in solve order) has set.
    for (std::size_t i = 0; i < ch.imports.size(); ++i) {
      const Import& in = ch.imports[i];
      ch.applied.at(i) =
          in.input == GenrouStore::Input::Efd ? genrou_->efd(in.machine) : genrou_->pm(in.machine);
    }
    ch.fresh_t_s = 0.0;
    std::ranges::fill(ch.request_seq, kNoRequest);
    ch.next_request = 0;
    ch.next_reply = 0;
    send(ch, 0.0, 0.0);
  }
}

void ExternalIoStore::inject(std::span<double> /*rhs*/, double t, emt::detail::Rule rule) {
  if (rule == emt::detail::Rule::Initial) {
    return;
  }
  ++solve_;
  for (std::size_t e = 0; e < channels_.size(); ++e) {
    if (rules_.mode == rt::Mode::Lockstep) {
      Channel& ch = channels_[e];
      apply(ch, await_reply(ch));
      log_import(e, 0);
      continue;
    }
    take_paced(e, t);
  }
}

/// Paced: the reply to the previous request if it is there; otherwise an
/// interface miss under the policy.
void ExternalIoStore::take_paced(std::size_t e, double t_s) {
  Channel& ch = channels_[e];
  rt::Sample reply;
  rt::Sample late;
  const Arrival arrival = poll_reply(ch, reply, late);
  if (arrival == Arrival::Due) {
    apply(ch, reply);
    log_import(e, 0);
    return;
  }
  rules_.ledger->count(rt::MissKind::Interface,
                       {.solve = solve_, .t_s = t_s, .external = ch.record.name});  // Abort throws
  if (rules_.ledger->policy() == rt::MissPolicy::Hold) {
    hold(e, t_s, arrival == Arrival::Late ? &late : nullptr);
    return;
  }
  // CatchUp: wait, bounded by reply_timeout_ns. The wait yields the thread
  // (a system call), allowed only here: the solve is late already.
  apply(ch, await_reply(ch));
  log_import(e, 0);
}

/// Hold, a zero-order hold of the controller's output: the newest reply
/// that has arrived (`late`, if any) or else the value applied before; the
/// reply due now is due no more. The lag bound is against the request the
/// applied value answers.
void ExternalIoStore::hold(std::size_t e, double t_s, const rt::Sample* late) {
  Channel& ch = channels_[e];
  rules_.ledger->count_held();
  ++ch.next_reply;
  if (late != nullptr) {
    apply(ch, *late);
  }
  const double timeout_s = seconds(rules_.reply_timeout_ns);
  if (t_s - ch.fresh_t_s > timeout_s) {
    throw SolverError(
        std::format("external '{}': the newest value applied answers the request of t = {:.9f} "
                    "s, more than reply_timeout_s = {:g} s before t = {:.9f} s (hold)",
                    ch.record.name, ch.fresh_t_s, timeout_s, t_s));
  }
  log_import(e, rt::kReplayHeld);
}

/// Pops what has arrived: the reply to request next_reply (Due), or else
/// the newest reply to a request whose solve was held (Late; older ones are
/// discarded), or nothing. At most a ring's capacity of pops.
ExternalIoStore::Arrival ExternalIoStore::poll_reply(Channel& ch, rt::Sample& due,
                                                     rt::Sample& late) {
  check_link(ch);
  Arrival found = Arrival::None;
  while (ch.link.replies->try_pop(due)) {  // bounded by the reply ring's capacity
    if (due.seq < ch.next_reply) {
      late = due;  // arrival is in sequence order: the newest so far
      found = Arrival::Late;
      continue;
    }
    if (due.seq > ch.next_reply) {
      throw Error(std::format("external '{}': reply {} arrived where reply {} was due",
                              ch.record.name, due.seq, ch.next_reply));
    }
    ++ch.next_reply;
    return Arrival::Due;
  }
  return found;
}

/// The simulated time of request `seq`, which the store keeps for as many
/// requests as the request ring holds. SolverError for an older one.
double ExternalIoStore::request_time(const Channel& ch, std::uint64_t seq) const {
  const std::size_t slot = seq % ch.request_seq.size();
  if (ch.request_seq.at(slot) != seq) {
    throw SolverError(std::format(
        "external '{}': reply {} answers a request older than the {} whose times the store "
        "keeps (hold)",
        ch.record.name, seq, ch.request_seq.size()));
  }
  return ch.request_t_s.at(slot);
}

void ExternalIoStore::check_connected(const Channel& ch) const {
  if (ch.link.requests == nullptr) {
    throw Error("external '" + ch.record.name +
                "' is not connected: run the case with dommel run --mode lockstep or --mode "
                "paced");
  }
}

void ExternalIoStore::check_link(const Channel& ch) const {
  check_connected(ch);
  if (ch.link.failed->load(std::memory_order_acquire)) {
    throw Error(*ch.link.error);
  }
}

void ExternalIoStore::log_import(std::size_t e, std::uint32_t flags) {
  if (rules_.replay == nullptr) {
    return;
  }
  if (rules_.replay_failed != nullptr && rules_.replay_failed->load(std::memory_order_acquire)) {
    throw Error(*rules_.replay_error);
  }
  const Channel& ch = channels_[e];
  const rt::ReplayRecord r{.solve = solve_,
                           .external = static_cast<std::uint32_t>(e),
                           .flags = flags,
                           .count = static_cast<std::uint32_t>(ch.imports.size()),
                           .values = ch.applied};
  if (!rules_.replay->try_push(r)) {
    throw Error("replay log: record ring full (the log writer fell behind)");
  }
}

void ExternalIoStore::update(std::span<const double> /*x*/, double t, emt::detail::Rule rule) {
  // Value 0 of a request (src/rt/frame.hpp): 1 for a CDA half step.
  const double code = rule == emt::detail::Rule::BackwardEulerHalf ? 1.0 : 0.0;
  for (Channel& ch : channels_) {
    send(ch, t, code);
  }
}

void ExternalIoStore::send(Channel& ch, double t_s, double rule_code) {
  rt::Sample s;
  s.seq = ch.next_request++;
  s.stamp_ns = std::llround(t_s * static_cast<double>(rt::kNsPerS));
  const std::size_t slot = s.seq % ch.request_seq.size();
  ch.request_seq.at(slot) = s.seq;
  ch.request_t_s.at(slot) = t_s;
  s.count = static_cast<std::uint32_t>(1 + ch.exports.size());
  s.values[0] = rule_code;
  for (std::size_t i = 0; i < ch.exports.size(); ++i) {
    s.values.at(1 + i) = *ch.exports[i];
  }
  if (!ch.link.requests->try_push(s)) {
    // A full ring is a controller lagging past the bound the ring was
    // sized for.
    throw SolverError(std::format(
        "external '{}': more than reply_timeout_s = {:g} s of requests are unanswered (request "
        "ring of {} slots full at request {})",
        ch.record.name, seconds(rules_.reply_timeout_ns), ch.link.requests->capacity(), s.seq));
  }
}

rt::Sample ExternalIoStore::await_reply(Channel& ch) {
  check_link(ch);
  const std::int64_t give_up_ns = rt::now_ns() + rules_.reply_timeout_ns;
  rt::Sample reply;
  while (!ch.link.replies->try_pop(reply)) {  // bounded by give_up_ns
    check_link(ch);
    rt::check_stop(rules_.stop);
    if (rt::now_ns() > give_up_ns) {
      throw SolverError(
          std::format("external '{}': no reply to request {} within reply_timeout_s = {:g} s",
                      ch.record.name, ch.next_reply, seconds(rules_.reply_timeout_ns)));
    }
    std::this_thread::yield();  // lockstep, or a paced solve already late
  }
  if (reply.seq != ch.next_reply) {
    throw Error(
        std::format("external '{}': reply {} arrived where reply {} was due (out of "
                    "order, duplicated or unrequested)",
                    ch.record.name, reply.seq, ch.next_reply));
  }
  ++ch.next_reply;
  return reply;
}

void ExternalIoStore::apply(Channel& ch, const rt::Sample& reply) {
  if (reply.count != ch.imports.size()) {
    throw Error(std::format("external '{}': reply {} carries {} values, expected {}",
                            ch.record.name, reply.seq, reply.count, ch.imports.size()));
  }
  for (std::size_t i = 0; i < ch.imports.size(); ++i) {
    const double v = reply.values.at(i);
    if (!std::isfinite(v)) {
      throw Error(std::format("external '{}': reply {} value {} is not finite", ch.record.name,
                              reply.seq, i));
    }
    if (ch.imports[i].input == GenrouStore::Input::Efd) {
      genrou_->set_efd(ch.imports[i].machine, v);
    } else {
      genrou_->set_pm(ch.imports[i].machine, v);
    }
    ch.applied.at(i) = v;
  }
  ch.fresh_t_s = request_time(ch, reply.seq);
}

void ExternalIoStore::check_index(std::size_t e) const {
  if (e >= channels_.size()) {
    throw Error(
        std::format("external I/O: no external {} (the store has {})", e, channels_.size()));
  }
}

void ExternalIoStore::bind(std::size_t e, const ExternalLink& link) {
  check_index(e);
  Channel& ch = channels_.at(e);
  if (link.requests == nullptr || link.replies == nullptr || link.failed == nullptr ||
      link.error == nullptr) {
    throw Error("external '" + ch.record.name +
                "': bind needs both rings, the failure flag and the error text");
  }
  ch.link = link;
  ch.request_t_s.assign(link.requests->capacity(), 0.0);
  ch.request_seq.assign(link.requests->capacity(), kNoRequest);
}

void ExternalIoStore::set_import_rules(const ImportRules& rules) noexcept {
  rules_ = rules;
}

void ExternalIoStore::unbind() noexcept {
  for (Channel& ch : channels_) {
    ch.link = {};
  }
  rules_ = {};
}

void ExternalIoStore::finish(rt::RunEnd end) {
  const rt::Sample frame = rt::end_of_run_frame(end);
  std::string refused;  // every external gets its frame, whichever refuse
  const auto refuse = [&refused](const std::string& why) {
    refused += (refused.empty() ? "" : "; ") + why;
  };
  for (Channel& ch : channels_) {
    if (ch.link.requests == nullptr) {
      refuse("external '" + ch.record.name + "' is not connected: no end-of-run frame to send");
    } else if (!ch.link.requests->try_push(frame)) {
      refuse("external '" + ch.record.name + "': request ring full at the end of the run");
    }
  }
  if (!refused.empty()) {
    throw Error(refused);
  }
}

std::size_t ExternalIoStore::size() const noexcept {
  return channels_.size();
}

const ExternalIo& ExternalIoStore::record(std::size_t e) const {
  check_index(e);
  return channels_.at(e).record;
}

std::unique_ptr<emt::detail::DeviceStore> make_external_io_store(
    const Netlist& net, std::span<const std::unique_ptr<emt::detail::DeviceStore>> sources) {
  if (net.external_ios().empty()) {
    return nullptr;
  }
  GenrouStore* genrou = nullptr;
  for (const auto& s : sources) {
    genrou = genrou != nullptr ? genrou : dynamic_cast<GenrouStore*>(s.get());
  }
  return std::make_unique<ExternalIoStore>(net.external_ios(), sources, genrou);
}

}  // namespace dommel::devices
