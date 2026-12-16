#pragma once

// Frame transports between Dommel and an external controller (spec option
// B): UDP over IPv4 and, on Linux, a POSIX shared-memory segment. Frames
// are the VILLAS raw layout of src/rt/frame.hpp; a transport moves their
// bytes and checks only where they come from and how many there are.
//
// Hard constraint 2: UDP binds only the address a
// case configures, loopback (127.0.0.0/8) unless the [[external]] table
// sets allow_non_loopback = true, and a datagram from any source other
// than the configured peer is an error, never dropped. The transports
// carry Dommel's own frames only.
//
// Roles on a link: Dommel's end creates the shared memory and binds the
// case's `bind` address; the controller's end (the client)
// attaches and binds the case's `endpoint`. Every system call here happens
// on the I/O thread or at setup, never on the solve thread.

#include "rt/stop.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <string_view>

namespace dommel::io {

/// One end of a link. Neither call blocks; both throw Error on a transport
/// failure.
class FrameTransport {
 public:
  FrameTransport() = default;
  FrameTransport(const FrameTransport&) = delete;
  FrameTransport& operator=(const FrameTransport&) = delete;
  FrameTransport(FrameTransport&&) = delete;
  FrameTransport& operator=(FrameTransport&&) = delete;
  virtual ~FrameTransport() = default;

  /// Sends one frame; false when the transport cannot take it now (a full
  /// shared-memory ring, a full socket buffer).
  [[nodiscard]] virtual bool send(std::span<const std::byte> frame) = 0;
  /// Copies one waiting frame into `buffer` (at least rt::kMaxFrameBytes,
  /// else Error) and returns its size, or 0 when none waits.
  [[nodiscard]] virtual std::size_t receive(std::span<std::byte> buffer) = 0;
};

struct Ipv4Endpoint {
  std::array<std::uint8_t, 4> address;
  std::uint16_t port;
  friend bool operator==(const Ipv4Endpoint&, const Ipv4Endpoint&) = default;
};

/// "a.b.c.d:port" in decimal, each octet 0-255, port 1-65535 (0 too with
/// `allow_any_port`: the kernel picks one). NetlistError naming the text
/// otherwise; "IPv6 is not supported" for a '[' or a second ':'.
[[nodiscard]] Ipv4Endpoint parse_ipv4_endpoint(std::string_view text, bool allow_any_port = false);
/// In 127.0.0.0/8 (RFC 1122 3.2.1.3).
[[nodiscard]] bool is_loopback(const Ipv4Endpoint& e) noexcept;
/// Outside 0.0.0.0/8, 224.0.0.0/4 and 240.0.0.0/4: one host, not "any",
/// a group or a broadcast. (A subnet's directed broadcast cannot be told
/// apart without its netmask.)
[[nodiscard]] bool is_unicast_host(const Ipv4Endpoint& e) noexcept;
/// The only statement of the address rule (a bridge never reaches a real
/// interface by default): NetlistError for an address that is not a unicast
/// host address, and for one outside 127.0.0.0/8 unless
/// `allow_non_loopback`.
void check_loopback(const Ipv4Endpoint& e, bool allow_non_loopback);
[[nodiscard]] std::string to_string(const Ipv4Endpoint& e);

/// A UDP socket bound to `local` that exchanges datagrams with `peer` only.
class UdpTransport final : public FrameTransport {
 public:
  /// check_loopback on both addresses; Error naming the address and the
  /// system's message when the socket cannot be created, bound or made
  /// non-blocking.
  UdpTransport(const Ipv4Endpoint& local, const Ipv4Endpoint& peer, bool allow_non_loopback);
  UdpTransport(const UdpTransport&) = delete;
  UdpTransport& operator=(const UdpTransport&) = delete;
  UdpTransport(UdpTransport&&) = delete;
  UdpTransport& operator=(UdpTransport&&) = delete;
  ~UdpTransport() override;

  [[nodiscard]] bool send(std::span<const std::byte> frame) override;
  /// Error for a datagram from any source other than the peer, an empty
  /// one, and one of more than rt::kMaxFrameBytes.
  [[nodiscard]] std::size_t receive(std::span<std::byte> buffer) override;
  /// The bound address (the port the kernel picked for port 0).
  [[nodiscard]] Ipv4Endpoint local() const;
  /// Asks for a receive buffer of `bytes` (SO_RCVBUF) and returns the size
  /// the system granted: Linux doubles the request and caps it at
  /// 2 net.core.rmem_max, which only root raises. Error when the socket
  /// refuses either call.
  std::size_t set_receive_buffer(std::size_t bytes);

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

enum class ShmRole : std::uint8_t { Create, Attach };

/// NetlistError unless `name` is "/<name>": a leading slash, then at least
/// one character and no other slash (shm_overview(7)).
void check_shm_name(std::string_view name);

/// One end of a shared-memory segment /dev/shm/<name> holding two SPSC
/// rings (layout: src/io/rt_shm_layout.hpp). Linux only: NetlistError
/// elsewhere.
class ShmTransport final : public FrameTransport {
 public:
  /// `name` passes check_shm_name (NetlistError otherwise). Create makes the
  /// segment (Error if it exists) and removes its name when the first frame
  /// from the attaching end arrives (receive(): both ends then map it, and
  /// the mapping outlives the name), or on destruction if none came; Attach
  /// waits up to `attach_timeout_s` (0 to 1e9 s) for its creator to make
  /// it ready, then checks it was built by this Dommel version.
  ShmTransport(std::string_view name, ShmRole role, double attach_timeout_s);
  ShmTransport(const ShmTransport&) = delete;
  ShmTransport& operator=(const ShmTransport&) = delete;
  ShmTransport(ShmTransport&&) = delete;
  ShmTransport& operator=(ShmTransport&&) = delete;
  ~ShmTransport() override;

  /// Error for a frame of more than rt::kMaxFrameBytes.
  [[nodiscard]] bool send(std::span<const std::byte> frame) override;
  /// Error for an empty frame and one of more than rt::kMaxFrameBytes.
  [[nodiscard]] std::size_t receive(std::span<std::byte> buffer) override;

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

/// Kernel memory one queued request or reply datagram takes [B]: measured
/// on Linux 7.2 loopback, a 212,992-byte default receive buffer held 272
/// requests of 56 B before dropping (783 B each), rounded up.
inline constexpr std::size_t kQueuedDatagramBytes = 1024;

/// The receive buffer a UDP end asks for: room for `ring_slots` queued
/// datagrams, the most a controller within reply_timeout_s can leave
/// unread (rt::link_ring_slots). A system cap below it means a longer lag
/// drops datagrams, which both ends report (rt::Client's sequence check,
/// rt::IoThread::unanswered).
[[nodiscard]] inline std::size_t udp_receive_buffer_bytes(std::size_t ring_slots) noexcept {
  return ring_slots * kQueuedDatagramBytes;
}

/// A UDP end's receive buffer: what it asked for and what the system
/// granted (UdpTransport::set_receive_buffer); both 0 for another transport.
struct ReceiveBuffer {
  std::size_t requested_bytes = 0;
  std::size_t granted_bytes = 0;
};

/// The warning for a grant below the request (`who` first), naming the
/// Linux knob; nothing when the grant covers the request.
[[nodiscard]] std::optional<std::string> receive_buffer_shortfall(std::string_view who,
                                                                  const ReceiveBuffer& b);

/// Polls `t` until a hello frame (UDP readiness: a datagram sent before the
/// controller binds is lost), up to `timeout_s`, and returns the config hash
/// it reports (rt::reported_config_hash; 0: none). Error for a frame other
/// than a hello, a stamp that is no hash, and on timeout naming `external`;
/// StopRequested once `stop` is set (rt::check_stop, read every poll).
[[nodiscard]] std::uint64_t await_hello(FrameTransport& t, std::string_view external,
                                        double timeout_s, const rt::StopFlag* stop = nullptr);

namespace detail {

/// now + timeout_s as a monotonic deadline [ns]; Error "<what> must be a
/// number of seconds in [0, 1e9]" otherwise (NaN and inf included).
[[nodiscard]] std::int64_t deadline_ns(double timeout_s, std::string_view what);
/// Error unless `bytes` can hold the largest frame (the receive contract).
void check_receive_buffer(std::size_t bytes);
/// The system's text for error code `e`, with the number. Both transports
/// use it; MinGW's text for a Winsock code is "Unknown error code"
/// (measured under wine), so the number is what names it there.
[[nodiscard]] std::string system_message(int e);

}  // namespace detail

}  // namespace dommel::io
