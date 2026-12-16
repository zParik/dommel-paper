#include "dommel/rt/client.hpp"

#include "dommel/errors.hpp"
#include "dommel/netlist.hpp"

#include "io/rt_results.hpp"
#include "io/rt_transport.hpp"
#include "rt/clock.hpp"
#include "rt/frame.hpp"
#include "rt/session.hpp"
#include "rt/sexs_service.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <format>
#include <optional>
#include <string>
#include <thread>

namespace dommel::rt {

namespace {

/// How often a UDP client says hello until the first request (the
/// handshake: Dommel binds `bind` and waits for a hello; one sent before
/// that is lost, so the client repeats it).
constexpr std::int64_t kHelloPeriodNs = 10'000'000;  // 10 ms
/// How long receive() sleeps between polls until the first request, as
/// io::await_hello does on Dommel's side: Dommel may take seconds to start
/// (power flow, steady state), and a yield loop would keep a core busy
/// (measured: 2.0 s of CPU in a 2 s wait). Once requests flow, receive()
/// yields instead, for lockstep latency.
constexpr auto kConnectPollPeriod = std::chrono::milliseconds(1);
/// How long reply() offers a frame to a transport that refuses it (a full
/// shared-memory ring, a full socket buffer). Dommel's I/O thread drains
/// its end continuously, so a ring still full after a second means Dommel
/// stopped reading.
constexpr double kReplyWait_s = 1.0;

/// The controller's end; a UDP socket gets room for `ring_slots` queued
/// requests (io::udp_receive_buffer_bytes).
std::unique_ptr<io::FrameTransport> open_end(const ExternalSpec& spec, double connect_timeout_s,
                                             std::size_t ring_slots, io::ReceiveBuffer& buffer) {
  if (spec.transport == Transport::Udp) {
    auto udp = std::make_unique<io::UdpTransport>(io::parse_ipv4_endpoint(spec.endpoint),
                                                  io::parse_ipv4_endpoint(spec.bind),
                                                  spec.allow_non_loopback);
    buffer.requested_bytes = io::udp_receive_buffer_bytes(ring_slots);
    buffer.granted_bytes = udp->set_receive_buffer(buffer.requested_bytes);
    return udp;
  }
  if (spec.transport == Transport::Shm) {
    return std::make_unique<io::ShmTransport>(spec.endpoint, io::ShmRole::Attach,
                                              connect_timeout_s);
  }
  throw Error("client: external '" + spec.name +
              "' uses the loopback transport, an in-process link with no controller "
              "process (rt::Session::loopback)");
}

/// The link-ring bound of the case's runs (rt::link_ring_slots), which
/// a controller may leave unread; lockstep's without a [realtime] table.
std::size_t ring_slots_of(const io::GridCase& gc) {
  if (!gc.realtime) {
    return link_ring_slots(Mode::Lockstep, 0.0, gc.options.dt);
  }
  return link_ring_slots(gc.realtime->mode, gc.realtime->reply_timeout_s.value_or(0.0),
                         gc.options.dt);
}

/// The request in `frame`, a request of `count` values or an end of run.
Sample decode_request(std::span<const std::byte> frame, std::uint32_t count) {
  Sample s;
  try {
    s = decode(frame, count);
  } catch (const Error& e) {
    throw Error(std::string("client: ") + e.what());
  }
  if (s.seq == kHelloSeq) {
    throw Error("client: malformed request: a hello frame, which only a controller sends");
  }
  return s;
}

/// How the run ended, from its end-of-run frame's time.
RunEnd end_reason(std::int64_t stamp_ns) {
  try {
    return run_end_of(stamp_ns);
  } catch (const Error& e) {
    throw Error(std::string("client: ") + e.what());
  }
}

// Preflight M13: an unknown rule value is an error, not a guess.
Request to_request(const Sample& s) {
  if (s.seq == kEndOfRunSeq) {
    return {.seq = s.seq,
            .t_ns = s.stamp_ns,
            .rule = SolveRule::Initial,
            .exports = {},
            .end_of_run = end_reason(s.stamp_ns)};
  }
  const double code = s.values[0];
  const std::optional<SolveRule> rule = solve_rule(s.seq, code);
  if (!rule) {
    throw Error(s.seq == 0 ? std::format("client: malformed request: request 0 (the initial "
                                         "state) has rule value {:g}, not 0",
                                         code)
                           : std::format("client: malformed request: rule value {:g} is "
                                         "neither 0 nor 1",
                                         code));
  }
  return {.seq = s.seq,
          .t_ns = s.stamp_ns,
          .rule = *rule,
          .exports = std::span<const double>(s.values).subspan(1, s.count - 1),
          .end_of_run = std::nullopt};
}

/// Offers `frame` (the reply to request `seq`, or the hello when there is
/// none) until the transport takes it, for up to kReplyWait_s.
void send_within(io::FrameTransport& t, std::span<const std::byte> frame,
                 std::optional<std::uint64_t> seq) {
  const std::int64_t give_up_ns = io::detail::deadline_ns(kReplyWait_s, "client: the reply wait");
  while (!t.send(frame)) {  // bounded by give_up_ns
    if (now_ns() >= give_up_ns) {
      throw Error(std::format("client: the transport did not take {} within {:g} s",
                              seq ? std::format("the reply to request {}", *seq) : "the hello",
                              kReplyWait_s));
    }
    std::this_thread::yield();
  }
}

}  // namespace

struct Client::Impl {
  std::string name;
  std::unique_ptr<io::FrameTransport> transport;
  bool udp = false;
  bool got_request = false;
  /// The last request received still takes its one reply.
  bool awaiting_reply = false;
  std::uint32_t request_count = 0;  // the rule and the exports
  std::uint32_t reply_count = 0;    // the imports
  std::array<std::byte, kMaxFrameBytes> buf{};
  Sample last{};
  std::uint64_t next_seq = 0;        // the request due next
  std::optional<RunEnd> ended;       // set by the end-of-run frame
  io::ReceiveBuffer receive_buffer;  // UDP: asked for and granted
  std::int64_t received_ns = 0;
  std::int64_t next_hello_ns = 0;
  /// What every hello reports (rt::hello_stamp; 0: no hash).
  std::int64_t hello_stamp_ns = 0;
  /// Until the first request, receive() waits at least until then.
  std::int64_t connect_deadline_ns = 0;
  double connect_timeout_s = 0.0;

  [[nodiscard]] std::int64_t give_up_ns(double timeout_s) const;
  [[nodiscard]] std::string silence(double timeout_s) const;
  [[nodiscard]] Sample hello() const noexcept;
  void hello_if_due();
  Request accept(std::size_t bytes);
  void check_reply(std::uint64_t seq, std::span<const double> imports) const;
};

std::int64_t Client::Impl::give_up_ns(double timeout_s) const {
  const std::int64_t own_ns = io::detail::deadline_ns(timeout_s, "client: the receive timeout");
  return got_request ? own_ns : std::max(own_ns, connect_deadline_ns);
}

std::string Client::Impl::silence(double timeout_s) const {
  return got_request ? std::format("client: no request from Dommel within {:g} s", timeout_s)
                     : std::format(
                           "client: no request from Dommel within {:g} s, nor within the "
                           "connect timeout of {:g} s",
                           timeout_s, connect_timeout_s);
}

Sample Client::Impl::hello() const noexcept {
  return {.seq = kHelloSeq, .stamp_ns = hello_stamp_ns, .count = 0, .values = {}};
}

/// Before the first request only, and over UDP only (shared memory needs no
/// readiness signal: Dommel creates the segment before the first request).
void Client::Impl::hello_if_due() {
  if (!udp || got_request || now_ns() < next_hello_ns) {
    return;
  }
  std::array<std::byte, kMaxFrameBytes> out{};
  // A hello the socket refuses now is repeated one period later.
  (void)transport->send(std::span(out).first(encode(hello(), out)));
  next_hello_ns = now_ns() + kHelloPeriodNs;
}

/// A request in sequence (0, 1, 2, ...; a gap is a request the
/// transport lost, which the controller must not skip silently); the state
/// changes only for a request accepted.
Request Client::Impl::accept(std::size_t bytes) {
  received_ns = now_ns();
  const Sample s = decode_request(std::span(buf).first(bytes), request_count);
  (void)to_request(s);  // a malformed rule first, whatever its sequence
  if (s.seq != kEndOfRunSeq && s.seq != next_seq) {
    throw Error(std::format(
        "client: request {} arrived where request {} was due (a request was lost or repeated)",
        s.seq, next_seq));
  }
  last = s;
  const Request r = to_request(last);  // its exports view `last`
  next_seq = r.end_of_run ? next_seq : next_seq + 1;
  got_request = true;
  awaiting_reply = !r.end_of_run;
  ended = r.end_of_run;
  return r;
}

void Client::Impl::check_reply(std::uint64_t seq, std::span<const double> imports) const {
  if (!awaiting_reply) {
    throw Error(std::format("client: reply to request {}, but no request awaits a reply", seq));
  }
  if (seq != last.seq) {
    throw Error(std::format("client: reply to request {}, but the request awaiting a reply is {}",
                            seq, last.seq));
  }
  if (imports.size() != reply_count) {
    throw Error(
        std::format("client: the reply to request {} carries {} values; external '{}' "
                    "imports {}",
                    seq, imports.size(), name, reply_count));
  }
  for (std::size_t i = 0; i < imports.size(); ++i) {
    if (!std::isfinite(imports[i])) {
      throw Error(
          std::format("client: import {} of the reply to request {} is {}, not a finite "
                      "number",
                      i, seq, imports[i]));
    }
  }
}

Client::Client(const std::filesystem::path& case_path, std::string_view external,
               double connect_timeout_s, std::span<const std::filesystem::path> config_files)
    : Client(io::read_grid_case(case_path), external, connect_timeout_s, config_files) {}

Client::Client(const io::GridCase& gc, std::string_view external, double connect_timeout_s,
               std::span<const std::filesystem::path> config_files)
    : impl_(std::make_unique<Impl>()) {
  const auto spec = std::ranges::find(gc.externals, external, &ExternalSpec::name);
  const auto rec = std::ranges::find(gc.build.externals, external, &ExternalIo::name);
  if (spec == gc.externals.end() || rec == gc.build.externals.end()) {
    throw NetlistError("client: no external '" + std::string(external) + "' in the case");
  }
  impl_->connect_deadline_ns =
      io::detail::deadline_ns(connect_timeout_s, "client: the connect timeout");
  impl_->connect_timeout_s = connect_timeout_s;
  impl_->name = spec->name;
  impl_->request_count = static_cast<std::uint32_t>(1 + rec->exports.size());
  impl_->reply_count = static_cast<std::uint32_t>(rec->imports.size());
  // Before the transport: a file that cannot be read fails before binding.
  impl_->hello_stamp_ns = config_files.empty() ? 0 : hello_stamp(io::config_hash(config_files));
  impl_->udp = spec->transport == Transport::Udp;
  impl_->transport = open_end(*spec, connect_timeout_s, ring_slots_of(gc), impl_->receive_buffer);
  if (spec->transport == Transport::Shm) {
    // Shared memory needs no readiness signal; its one hello reports the hash.
    std::array<std::byte, kMaxFrameBytes> out{};
    send_within(*impl_->transport, std::span(out).first(encode(impl_->hello(), out)), std::nullopt);
  }
}

std::optional<std::string> Client::receive_buffer_shortfall() const {
  return io::receive_buffer_shortfall("client: external '" + impl_->name + "'",
                                      impl_->receive_buffer);
}

std::optional<RunEnd> Client::run_end() const noexcept {
  return impl_->ended;
}

Client::~Client() = default;
Client::Client(Client&&) noexcept = default;
Client& Client::operator=(Client&&) noexcept = default;

Request Client::receive(double timeout_s) {
  Impl& im = *impl_;
  const std::int64_t give_up_ns = im.give_up_ns(timeout_s);
  while (true) {  // bounded by give_up_ns
    const std::size_t n = im.transport->receive(im.buf);
    if (n > 0) {
      return im.accept(n);
    }
    if (now_ns() >= give_up_ns) {
      throw Error(im.silence(timeout_s));
    }
    im.hello_if_due();
    if (im.got_request) {
      std::this_thread::yield();
    } else {
      std::this_thread::sleep_for(kConnectPollPeriod);
    }
  }
}

void Client::reply(std::uint64_t seq, std::span<const double> imports) {
  Impl& im = *impl_;
  im.check_reply(seq, imports);
  Sample r{.seq = seq, .stamp_ns = im.received_ns, .count = im.reply_count, .values = {}};
  std::ranges::copy(imports, r.values.begin());
  std::array<std::byte, kMaxFrameBytes> out{};
  send_within(*im.transport, std::span(out).first(encode(r, out)), seq);
  im.awaiting_reply = false;
}

std::uint64_t serve_sexs(const std::filesystem::path& case_path, std::string_view external,
                         double timeout_s) {
  return serve_sexs(io::read_grid_case(case_path), external, timeout_s);
}

std::uint64_t serve_sexs(const io::GridCase& gc, std::string_view external, double timeout_s) {
  SexsService service(gc, external);  // first: a case it cannot serve fails before connecting
  Client client(gc, external, timeout_s, gc.source_files);
  return serve(client, service, timeout_s);
}

std::uint64_t serve_sexs(Client& client, const io::GridCase& gc, std::string_view external,
                         double timeout_s) {
  SexsService service(gc, external);
  return serve(client, service, timeout_s);
}

}  // namespace dommel::rt
