#include "rt/io_thread.hpp"

#include "dommel/errors.hpp"

#include "rt/clock.hpp"
#include "rt/thread.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <exception>
#include <format>
#include <limits>
#include <span>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace dommel::rt {

namespace {

// Send times kept per route: at least this many, and at least the request
// ring's capacity. A paced link's ring is sized to the requests sent
// within two reply timeouts, so every reply that arrives
// within that time finds its send time; a later one is counted in
// unmatched(), never dropped from the record silently.
constexpr std::size_t kMinSendWindow = 1024;
/// Send-window slots of a route whose request ring has `request_capacity`.
std::size_t send_window(std::size_t request_capacity) noexcept {
  return std::bit_ceil(std::max(kMinSendWindow, request_capacity));
}
/// No request carries it: decode refuses a sequence above kEndOfRunSeq.
constexpr std::uint64_t kNoSeq = std::numeric_limits<std::uint64_t>::max();

void check_route(const IoRoute& r) {
  if (r.transport == nullptr || r.requests == nullptr || r.replies == nullptr) {
    throw Error("IoThread: route '" + r.name + "' has a null transport or ring");
  }
  if (r.reply_count > kMaxSignals) {
    throw Error(std::format(
        "IoThread: route '{}' expects {} values per reply, more than a frame carries ({})", r.name,
        r.reply_count, kMaxSignals));
  }
}

/// later - earlier, or -1 (counted by Histogram::negative) when later is
/// before earlier. `earlier` is a local clock reading (>= 0) and `later` may be a
/// peer's stamp as low as -9223372035 s, so later - earlier would overflow
/// an int64 in that case; a non-negative difference always fits.
std::int64_t delay_ns(std::int64_t later, std::int64_t earlier) {
  return later >= earlier ? later - earlier : -1;
}

/// Records the hash a hello reports; a link whose hellos disagree has two
/// configurations, which no manifest can name.
void note_hello(IoRoute& route, std::uint64_t hash) {
  if (route.controller_hash && *route.controller_hash != hash) {
    throw Error(
        std::format("the controller's hellos report two config hashes, 0x{:016x} and 0x{:016x}",
                    *route.controller_hash, hash));
  }
  route.controller_hash = hash;
}

[[noreturn]] void rethrow_named(const std::string& name, const Error& e) {
  throw Error("external '" + name + "': " + e.what());
}

}  // namespace

struct IoThread::Route {
  IoRoute spec;
  std::array<std::byte, kMaxFrameBytes> out{};
  std::size_t out_bytes = 0;
  std::uint64_t out_seq = 0;
  bool pending = false;  // `out` holds a request the transport has not taken yet
  std::array<std::byte, kMaxFrameBytes> in{};
  // Send time of request s at slot s % window (a power of two), valid while
  // sent_seq there equals s.
  std::vector<std::int64_t> sent_ns;
  std::vector<std::uint64_t> sent_seq;
  std::uint64_t unmatched = 0;          // replies (not hellos) without a delay sample
  std::uint64_t unanswered = 0;         // requests that got no reply (unanswered())
  std::uint64_t outstanding = 0;        // requests in the window without a reply yet
  std::uint64_t last_request = kNoSeq;  // the last request sent: no solve applies its reply
  bool out_control = false;             // `out` holds a control frame (no reply expected)
  Histogram round_trip;                 // per controller: each gets its own delay file
  Histogram outbound;
};

IoThread::IoThread(std::vector<IoRoute> routes, std::optional<int> cpu) {
  for (IoRoute& r : routes) {
    check_route(r);
    auto route = std::make_unique<Route>();
    route->spec = std::move(r);
    const std::size_t window = send_window(route->spec.requests->capacity());
    route->sent_ns.assign(window, 0);
    route->sent_seq.assign(window, kNoSeq);
    // The I/O thread's first samples must not page-fault (delay jitter).
    route->round_trip.prefault();
    route->outbound.prefault();
    routes_.push_back(std::move(route));
  }
  thread_ = std::thread([this, cpu] { main(cpu); });
  start_.wait(Start::Pinning, std::memory_order_acquire);
  if (start_.load(std::memory_order_acquire) == Start::Refused) {
    thread_.join();
    throw Error(error_);
  }
}

std::uint64_t IoThread::route_bytes(std::size_t request_capacity) noexcept {
  constexpr std::uint64_t kPerSlotBytes = sizeof(std::int64_t) + sizeof(std::uint64_t);
  constexpr std::uint64_t kDelayHistograms = 2;  // round trip and outbound
  constexpr std::uint64_t kHistogramBytes =
      static_cast<std::uint64_t>(Histogram::kRangeNs) * sizeof(std::uint64_t);
  return sizeof(Route) + (send_window(request_capacity) * kPerSlotBytes) +
         (kDelayHistograms * kHistogramBytes);
}

IoThread::~IoThread() {
  stop();
}

void IoThread::finish() {
  drain_.store(true, std::memory_order_release);
  stop();
  if (failed_.load(std::memory_order_acquire)) {
    throw Error(error_);
  }
}

void IoThread::stop() noexcept {
  stop_.store(true, std::memory_order_release);
  if (thread_.joinable()) {
    thread_.join();
  }
}

const Histogram& IoThread::round_trip(std::size_t route) const {
  return stopped_route(route).round_trip;
}

const Histogram& IoThread::outbound(std::size_t route) const {
  return stopped_route(route).outbound;
}

std::uint64_t IoThread::unmatched(std::size_t route) const {
  return stopped_route(route).unmatched;
}

std::uint64_t IoThread::unanswered(std::size_t route) const {
  return stopped_route(route).unanswered;
}

std::uint64_t IoThread::controller_config_hash(std::size_t route) const {
  return stopped_route(route).spec.controller_hash.value_or(0);
}

const IoThread::Route& IoThread::stopped_route(std::size_t route) const {
  if (thread_.joinable()) {
    throw Error("IoThread: delays are read after stop()");
  }
  if (route >= routes_.size()) {
    throw Error(std::format("IoThread: no route {} (there are {})", route, routes_.size()));
  }
  return *routes_.at(route);
}

bool IoThread::pin(std::optional<int> cpu) noexcept {
  Start outcome = Start::Running;
  if (cpu) {
    try {
      pin_calling_thread(*cpu, "I/O thread");
    } catch (const std::exception& e) {
      error_ = e.what();
      outcome = Start::Refused;
    }
  }
  start_.store(outcome, std::memory_order_release);
  start_.notify_all();
  return outcome == Start::Running;
}

void IoThread::main(std::optional<int> cpu) noexcept {
  if (!pin(cpu)) {
    return;
  }
  try {
    while (!stop_.load(std::memory_order_acquire)) {  // until stop()
      bool worked = false;
      for (const auto& r : routes_) {
        worked = pump(*r) || worked;
      }
      if (!worked) {
        std::this_thread::yield();
      }
    }
    flush();
    if (drain_.load(std::memory_order_acquire)) {
      drain();
    }
  } catch (const std::exception& e) {
    error_ = e.what();
    failed_.store(true, std::memory_order_release);
  }
  for (const auto& r : routes_) {
    count_unanswered(*r);
  }
}

bool IoThread::pump(Route& r) {
  try {
    const bool sent = send_one(r);
    return receive_one(r, true) || sent;
  } catch (const Error& e) {
    rethrow_named(r.spec.name, e);
  }
}

bool IoThread::send_one(Route& r) {
  Sample s;
  if (!r.pending && r.spec.requests->try_pop(s)) {
    r.out_bytes = encode(s, r.out);
    r.out_seq = s.seq;
    r.out_control = is_control(s);
    r.pending = true;
  }
  if (!r.pending) {
    return false;
  }
  const std::int64_t send_ns = now_ns();  // before the call: its time is part of the delay
  if (!r.spec.transport->send(std::span(r.out).first(r.out_bytes))) {
    return false;
  }
  r.pending = false;
  if (!r.out_control) {
    remember_send(r, send_ns);
  }
  return true;
}

/// The send time of request out_seq; a request it displaces from the
/// window was never answered.
void IoThread::remember_send(Route& r, std::int64_t send_ns) {
  const std::size_t slot = r.out_seq % r.sent_seq.size();
  if (r.sent_seq.at(slot) != kNoSeq) {
    ++r.unanswered;
    --r.outstanding;
  }
  r.sent_ns.at(slot) = send_ns;
  r.sent_seq.at(slot) = r.out_seq;
  r.last_request = r.out_seq;
  ++r.outstanding;
}

bool IoThread::receive_one(Route& r, bool forward) {
  const std::size_t n = r.spec.transport->receive(r.in);
  if (n == 0) {
    return false;
  }
  const std::int64_t receive_ns = now_ns();
  const Sample reply = decode(std::span(r.in).first(n), r.spec.reply_count);
  if (reply.seq == kHelloSeq) {
    note_hello(r.spec, reported_config_hash(reply.stamp_ns));
    return true;
  }
  if (reply.seq == kEndOfRunSeq) {
    throw Error("the controller sent an end-of-run frame; only Dommel ends a run");
  }
  const std::size_t slot = reply.seq % r.sent_seq.size();
  if (r.sent_seq.at(slot) == reply.seq) {
    r.round_trip.add(delay_ns(receive_ns, r.sent_ns.at(slot)));
    r.outbound.add(delay_ns(reply.stamp_ns, r.sent_ns.at(slot)));
    r.sent_seq.at(slot) = kNoSeq;  // a duplicate reply gives no second sample
    --r.outstanding;
  } else {
    ++r.unmatched;
  }
  if (forward && !r.spec.replies->try_push(reply)) {
    throw Error("reply ring full (the solve thread fell behind)");
  }
  return true;
}

/// Whether request `seq` was sent and not answered yet.
bool IoThread::awaited(const Route& r, std::uint64_t seq) {
  return seq != kNoSeq && r.sent_seq.at(seq % r.sent_seq.size()) == seq;
}

/// Requests still awaited, the last one excused: no solve applies its reply.
std::uint64_t IoThread::still_awaited(const Route& r) {
  return r.outstanding - (awaited(r, r.last_request) ? 1 : 0);
}

/// After the flush of a finishing run: receive (measure, not forward) the
/// replies still awaited, for up to kDrainTimeoutNs, so a reply in flight
/// when the run ends is not counted as unanswered.
void IoThread::drain() {
  const std::int64_t give_up_ns = now_ns() + kDrainTimeoutNs;
  const auto awaiting = [this] {
    return std::ranges::any_of(routes_, [](const auto& r) { return still_awaited(*r) > 0; });
  };
  while (awaiting() && now_ns() < give_up_ns) {  // bounded by give_up_ns
    bool got = false;
    for (const auto& r : routes_) {
      try {
        got = receive_one(*r, false) || got;
      } catch (const Error& e) {
        rethrow_named(r->spec.name, e);
      }
    }
    if (!got) {
      std::this_thread::yield();
    }
  }
}

void IoThread::count_unanswered(Route& r) noexcept {
  r.unanswered += still_awaited(r);
}

void IoThread::flush() {
  std::string failures;  // every route is flushed, whichever fail
  for (const auto& r : routes_) {
    try {
      flush_route(*r);
    } catch (const Error& e) {
      failures += (failures.empty() ? "" : "; ") + std::string(e.what());
    }
  }
  if (!failures.empty()) {
    throw Error(failures);
  }
}

void IoThread::flush_route(Route& r) {
  const std::int64_t give_up_ns = now_ns() + kFlushTimeoutNs;  // per route
  try {
    while (send_one(r) || r.pending) {  // until the ring is empty; bounded by give_up_ns
      if (r.pending && now_ns() > give_up_ns) {
        throw Error(
            std::format("request {} still refused by the transport {:g} s after stop()", r.out_seq,
                        static_cast<double>(kFlushTimeoutNs) / static_cast<double>(kNsPerS)));
      }
      if (r.pending) {
        std::this_thread::yield();
      }
    }
  } catch (const Error& e) {
    rethrow_named(r.spec.name, e);
  }
}

}  // namespace dommel::rt
