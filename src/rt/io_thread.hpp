#pragma once

// The I/O thread of a session (spec option B): every transport system call
// happens here, never on the solve thread. It moves requests from each
// route's request ring to its transport and replies from the transport to
// the reply ring, and measures per reply the round trip (receive time minus
// send time) and the outbound one-way delay (the reply's stamp, the
// controller's CLOCK_MONOTONIC at receipt, minus send time; same host
// only). On any error it stores "external '<name>': <message>", sets
// failed() and stops; the solve thread rethrows it (devices::ExternalLink).
// A hello passes nothing on: its stamp reports the controller's config
// hash (rt::reported_config_hash; every hello of a link must report the
// same), an end-of-run frame from the controller is an
// error, and a reply with no matching send time (a sequence never sent, a
// duplicate, or one older than the send window) is passed on without a
// delay sample and counted in unmatched().
//
// The thread never blocks: it polls every route in turn and yields when no
// route had work. It allocates only in the constructor. Given a CPU, it pins
// itself there (rt::pin_calling_thread) before its first poll, and the
// constructor returns only after the pin, or throws its Error.

#include "io/rt_transport.hpp"
#include "rt/clock.hpp"
#include "rt/frame.hpp"
#include "rt/histogram.hpp"
#include "rt/spsc_ring.hpp"

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <thread>
#include <vector>

namespace dommel::rt {

/// One external's link: its transport and the rings the solve thread uses.
struct IoRoute {
  std::string name;
  io::FrameTransport* transport = nullptr;
  SpscRing<Sample>* requests = nullptr;  // solve thread -> I/O thread
  SpscRing<Sample>* replies = nullptr;   // I/O thread -> solve thread
  std::uint32_t reply_count = 0;         // values per reply (the external's imports)
  /// The controller's config hash from a hello already received (UDP:
  /// io::await_hello), or none yet; later hellos must agree with it.
  std::optional<std::uint64_t> controller_hash{};
};

class IoThread {
 public:
  /// Starts the thread, pinned to `cpu` when given (PacedConfig::io_cpu),
  /// else on the creating thread's CPU mask, and waits until it is pinned.
  /// Error for a route with a null pointer or a reply_count above
  /// kMaxSignals, and pin_calling_thread's Error ("cannot pin the I/O
  /// thread to cpu N ...") when the pin is refused; the thread has then
  /// stopped without polling.
  explicit IoThread(std::vector<IoRoute> routes, std::optional<int> cpu = std::nullopt);
  IoThread(const IoThread&) = delete;
  IoThread& operator=(const IoThread&) = delete;
  IoThread(IoThread&&) = delete;
  IoThread& operator=(IoThread&&) = delete;
  ~IoThread();

  /// Ends a run: stop() after the flush also waits up to kDrainTimeoutNs
  /// for the replies still awaited, then Error(error()) if the thread failed
  /// at any time, the flush included. A session calls this, never stop() alone,
  /// so an unsent end-of-run frame or a late transport error cannot end a
  /// run as a success.
  void finish();
  /// Stops receiving, sends every queued request (the end-of-run frame
  /// among them), then joins. A request the transport still refuses after
  /// kFlushTimeoutNs is a failure, only recorded (failed(), error()):
  /// noexcept for the destructor. Idempotent.
  void stop() noexcept;
  /// Set (release) after error() is written; the thread has stopped.
  [[nodiscard]] const std::atomic<bool>& failed() const noexcept {
    return failed_;
  }
  /// Read only after failed() is true or after stop().
  [[nodiscard]] const std::string& error() const noexcept {
    return error_;
  }
  /// Delays of route `route` [ns]; Error before stop() or for no such route.
  [[nodiscard]] const Histogram& round_trip(std::size_t route) const;
  [[nodiscard]] const Histogram& outbound(std::size_t route) const;
  /// Replies of route `route` with no delay sample: a sequence never sent,
  /// a duplicate, or one older than the send window (after stop()).
  [[nodiscard]] std::uint64_t unmatched(std::size_t route) const;
  /// Requests of route `route` that got no reply: one that left the send
  /// window unanswered, or was still unanswered when the run ended (after
  /// finish()'s wait), except the last request, whose reply no solve
  /// applies (after stop()).
  [[nodiscard]] std::uint64_t unanswered(std::size_t route) const;
  /// The config hash route `route`'s controller reported in its hellos, 0
  /// when it sent none or reported none (after stop()).
  [[nodiscard]] std::uint64_t controller_config_hash(std::size_t route) const;

  /// What the constructor allocates for a route whose request ring has
  /// `request_capacity` slots [B]: the route itself (frame buffers), its
  /// send window and its two delay histograms. The locked-memory plan of a
  /// paced session counts it before the thread exists.
  [[nodiscard]] static std::uint64_t route_bytes(std::size_t request_capacity) noexcept;

  /// How long stop() keeps offering a refused request on each route [ns]:
  /// one second.
  static constexpr std::int64_t kFlushTimeoutNs = kNsPerS;
  /// How long finish() keeps receiving the replies still awaited after the
  /// flush [ns]: one second.
  static constexpr std::int64_t kDrainTimeoutNs = kNsPerS;

 private:
  struct Route;
  /// The thread's start: pinned (or not pinned) and polling, or stopped
  /// after a refused pin.
  enum class Start : std::uint8_t { Pinning, Running, Refused };
  void main(std::optional<int> cpu) noexcept;
  /// Pins the thread to `cpu` when given and publishes the outcome in
  /// start_; false after a refused pin, its message in error_.
  bool pin(std::optional<int> cpu) noexcept;
  /// One send and one receive on `r`; true if either moved a frame.
  bool pump(Route& r);
  bool send_one(Route& r);
  /// One received frame; a reply goes to the reply ring when `forward`.
  bool receive_one(Route& r, bool forward);
  void remember_send(Route& r, std::int64_t send_ns);
  void drain();
  static void count_unanswered(Route& r) noexcept;
  [[nodiscard]] static bool awaited(const Route& r, std::uint64_t seq);
  [[nodiscard]] static std::uint64_t still_awaited(const Route& r);
  /// Sends what every route still holds; Error naming each route whose
  /// transport refused a request for kFlushTimeoutNs.
  void flush();
  void flush_route(Route& r);
  [[nodiscard]] const Route& stopped_route(std::size_t route) const;

  std::vector<std::unique_ptr<Route>> routes_;
  std::atomic<bool> stop_{false};
  std::atomic<bool> drain_{false};  // finish(): wait for the replies still awaited
  std::atomic<bool> failed_{false};
  std::atomic<Start> start_{Start::Pinning};
  std::string error_;
  std::thread thread_;  // last: starts after every other member exists
};

}  // namespace dommel::rt
