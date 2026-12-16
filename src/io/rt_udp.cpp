#include "dommel/errors.hpp"

#include "io/rt_transport.hpp"
#include "rt/clock.hpp"
#include "rt/frame.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstring>
#include <format>
#include <limits>
#include <string>
#include <system_error>
#include <thread>

#if defined(_WIN32)
#include <winsock2.h>
#include <ws2tcpip.h>
#else
#include <arpa/inet.h>
#include <fcntl.h>
#include <netinet/in.h>
#include <sys/socket.h>
#include <unistd.h>

#include <cerrno>
#endif

namespace dommel::io {

namespace {

#if defined(_WIN32)
using Socket = SOCKET;
using IoLength = int;  // Winsock's buffer-length type
constexpr Socket kNoSocket = INVALID_SOCKET;
int last_error() {
  return WSAGetLastError();
}
bool would_block(int e) {
  return e == WSAEWOULDBLOCK;
}
bool too_big(int e) {
  return e == WSAEMSGSIZE;
}
void close_socket(Socket s) {
  closesocket(s);
}
// FIONBIO is built from unsigned constants and ioctlsocket takes a long.
bool make_nonblocking(Socket s) {
  u_long on = 1;
  return ioctlsocket(s, static_cast<long>(FIONBIO), &on) == 0;
}
/// Winsock needs WSAStartup once per process before any socket call.
void start_sockets() {
  static const bool started = [] {
    WSADATA data{};
    return WSAStartup(MAKEWORD(2, 2), &data) == 0;
  }();
  if (!started) {
    throw Error("udp: WSAStartup failed");
  }
}
#else
using Socket = int;
using IoLength = std::size_t;  // POSIX sendto/recvfrom take size_t
constexpr Socket kNoSocket = -1;
int last_error() {
  return errno;
}
bool would_block(int e) {
  return e == EAGAIN || e == EWOULDBLOCK;
}
// Linux truncates an oversize datagram to the buffer instead of failing;
// receive() sees the extra byte.
bool too_big(int /*e*/) {
  return false;
}
void close_socket(Socket s) {
  ::close(s);
}
// fcntl is POSIX's only portable way to set O_NONBLOCK; it is declared
// variadic, and both calls pass an int or nothing, as it expects.
bool make_nonblocking(Socket s) {
  // NOLINTNEXTLINE(cppcoreguidelines-pro-type-vararg)
  const int flags = fcntl(s, F_GETFL);
  // NOLINTNEXTLINE(cppcoreguidelines-pro-type-vararg)
  return flags >= 0 && fcntl(s, F_SETFL, flags | O_NONBLOCK) == 0;
}
void start_sockets() {}
#endif

constexpr std::size_t kMaxOctetDigits = 3;
constexpr std::uint32_t kMaxOctet = 255;
constexpr std::size_t kMaxPortDigits = 5;
// Parenthesised: MSVC's windows.h defines max as a macro unless NOMINMAX.
constexpr std::uint32_t kMaxPort = (std::numeric_limits<std::uint16_t>::max)();

[[noreturn]] void bad_endpoint(std::string_view text) {
  throw NetlistError("udp: '" + std::string(text) +
                     "' is not an IPv4 address and port \"a.b.c.d:port\"");
}

/// A field of 1 to `max_digits` decimal digits; bad_endpoint otherwise.
std::uint32_t decimal(std::string_view field, std::size_t max_digits, std::string_view text) {
  const auto is_digit = [](char c) { return c >= '0' && c <= '9'; };
  if (field.empty() || field.size() > max_digits || !std::ranges::all_of(field, is_digit)) {
    bad_endpoint(text);
  }
  std::uint32_t value = 0;
  std::from_chars(field.data(), field.data() + field.size(), value);  // <= 5 digits: fits
  return value;
}

std::array<std::uint8_t, 4> parse_octets(std::string_view host, std::string_view text) {
  std::array<std::uint8_t, 4> out{};
  for (std::size_t i = 0; i < out.size(); ++i) {
    const std::size_t dot = host.find('.');
    const bool last = i + 1 == out.size();
    if (last != (dot == std::string_view::npos)) {
      bad_endpoint(text);
    }
    const std::uint32_t v = decimal(host.substr(0, dot), kMaxOctetDigits, text);
    if (v > kMaxOctet) {
      bad_endpoint(text);
    }
    out.at(i) = static_cast<std::uint8_t>(v);
    host = last ? std::string_view{} : host.substr(dot + 1);
  }
  return out;
}

std::uint16_t parse_port(std::string_view field, std::string_view text, bool allow_any_port) {
  const std::uint32_t port = decimal(field, kMaxPortDigits, text);
  if (port > kMaxPort) {
    throw NetlistError("udp: '" + std::string(text) + "': port " + std::to_string(port) +
                       " is outside 1-65535");
  }
  if (port == 0 && !allow_any_port) {
    throw NetlistError("udp: '" + std::string(text) +
                       "': port 0 is not allowed here (the kernel would pick a port the other "
                       "end cannot know)");
  }
  return static_cast<std::uint16_t>(port);
}

sockaddr_in to_sockaddr(const Ipv4Endpoint& e) {
  sockaddr_in a{};
  a.sin_family = AF_INET;
  a.sin_port = htons(e.port);
  std::memcpy(&a.sin_addr, e.address.data(), e.address.size());
  return a;
}

Ipv4Endpoint from_sockaddr(const sockaddr_in& a) {
  Ipv4Endpoint e{.address = {}, .port = ntohs(a.sin_port)};
  std::memcpy(e.address.data(), &a.sin_addr, e.address.size());
  return e;
}

[[noreturn]] void oversize() {
  throw Error(std::format("udp: datagram of more than {} bytes", rt::kMaxFrameBytes));
}

/// A bound, non-blocking UDP socket on `local`; Error naming it otherwise.
Socket open_socket(const Ipv4Endpoint& local) {
  start_sockets();
  const Socket s = ::socket(AF_INET, SOCK_DGRAM, 0);
  if (s == kNoSocket) {
    throw Error("udp: socket() failed: " + detail::system_message(last_error()));
  }
  const sockaddr_in a = to_sockaddr(local);
  // NOLINTNEXTLINE(cppcoreguidelines-pro-type-reinterpret-cast): the sockets API
  if (::bind(s, reinterpret_cast<const sockaddr*>(&a), static_cast<socklen_t>(sizeof a)) != 0) {
    const int e = last_error();
    close_socket(s);
    throw Error("udp: cannot bind " + to_string(local) + ": " + detail::system_message(e));
  }
  if (!make_nonblocking(s)) {  // a blocking socket would hang the I/O thread
    const int e = last_error();
    close_socket(s);
    throw Error("udp: cannot make the socket of " + to_string(local) +
                " non-blocking: " + detail::system_message(e));
  }
  return s;
}

/// The config hash the hello `frame` (n > 0 bytes) reports; Error unless it
/// is a hello.
std::uint64_t expect_hello(std::span<const std::byte> frame, const std::string& who) {
  rt::Sample s;
  try {
    s = rt::decode(frame, 0);
  } catch (const Error& e) {
    throw Error("udp: " + who + ": a frame before the hello: " + e.what());
  }
  if (s.seq != rt::kHelloSeq) {
    throw Error("udp: " + who + ": a frame before the hello: sequence " + std::to_string(s.seq));
  }
  try {
    return rt::reported_config_hash(s.stamp_ns);
  } catch (const Error& e) {
    throw Error("udp: " + who + ": " + e.what());
  }
}

}  // namespace

Ipv4Endpoint parse_ipv4_endpoint(std::string_view text, bool allow_any_port) {
  if (text.find('[') != std::string_view::npos || std::ranges::count(text, ':') > 1) {
    throw NetlistError("udp: '" + std::string(text) +
                       "': IPv6 is not supported; give an IPv4 address and port "
                       "\"a.b.c.d:port\"");
  }
  const std::size_t colon = text.find(':');
  if (colon == std::string_view::npos) {
    bad_endpoint(text);
  }
  return {.address = parse_octets(text.substr(0, colon), text),
          .port = parse_port(text.substr(colon + 1), text, allow_any_port)};
}

bool is_unicast_host(const Ipv4Endpoint& e) noexcept {
  // RFC 1122 3.2.1.3: 0/8 means "this host" (0.0.0.0 binds every
  // interface); RFC 5771: 224/4 is multicast; RFC 1112 4: 240/4 is
  // reserved, and 255.255.255.255 (RFC 919) lies in it.
  constexpr std::uint8_t kThisNetwork = 0;
  constexpr std::uint8_t kFirstMulticast = 224;
  return e.address[0] != kThisNetwork && e.address[0] < kFirstMulticast;
}

bool is_loopback(const Ipv4Endpoint& e) noexcept {
  constexpr std::uint8_t kLoopbackNet = 127;  // 127.0.0.0/8, RFC 1122 3.2.1.3
  return e.address[0] == kLoopbackNet;
}

void check_loopback(const Ipv4Endpoint& e, bool allow_non_loopback) {
  if (!is_unicast_host(e)) {
    throw NetlistError("udp: " + to_string(e) +
                       " is not a unicast host address (0.0.0.0/8, multicast 224.0.0.0/4 and "
                       "240.0.0.0/4 with the broadcast address are refused); the bridge "
                       "exchanges frames with one host");
  }
  if (!allow_non_loopback && !is_loopback(e)) {
    throw NetlistError("udp: " + to_string(e) +
                       " is not a loopback address; set allow_non_loopback = true in the "
                       "[[external]] table to reach another host");
  }
}

std::string to_string(const Ipv4Endpoint& e) {
  return std::format("{}.{}.{}.{}:{}", e.address[0], e.address[1], e.address[2], e.address[3],
                     e.port);
}

struct UdpTransport::Impl {
  Socket s = kNoSocket;
  Ipv4Endpoint peer{};
  sockaddr_in peer_addr{};
};

UdpTransport::UdpTransport(const Ipv4Endpoint& local, const Ipv4Endpoint& peer,
                           bool allow_non_loopback)
    : impl_(std::make_unique<Impl>()) {
  check_loopback(local, allow_non_loopback);
  check_loopback(peer, allow_non_loopback);
  impl_->s = open_socket(local);
  impl_->peer = peer;
  impl_->peer_addr = to_sockaddr(peer);
}

UdpTransport::~UdpTransport() {
  close_socket(impl_->s);
}

bool UdpTransport::send(std::span<const std::byte> frame) {
  // NOLINTBEGIN(cppcoreguidelines-pro-type-reinterpret-cast): the sockets API
  const auto n = ::sendto(impl_->s, reinterpret_cast<const char*>(frame.data()),
                          static_cast<IoLength>(frame.size()), 0,
                          reinterpret_cast<const sockaddr*>(&impl_->peer_addr),
                          static_cast<socklen_t>(sizeof impl_->peer_addr));
  // NOLINTEND(cppcoreguidelines-pro-type-reinterpret-cast)
  if (n < 0) {
    const int e = last_error();
    if (would_block(e)) {
      return false;
    }
    throw Error("udp: sendto " + to_string(impl_->peer) + " failed: " + detail::system_message(e));
  }
  return true;
}

std::size_t UdpTransport::receive(std::span<std::byte> buffer) {
  detail::check_receive_buffer(buffer.size());
  std::array<std::byte, rt::kMaxFrameBytes + 1> raw{};  // one more: an oversize one shows
  sockaddr_in from{};
  auto from_len = static_cast<socklen_t>(sizeof from);
  // NOLINTBEGIN(cppcoreguidelines-pro-type-reinterpret-cast): the sockets API
  const auto n =
      ::recvfrom(impl_->s, reinterpret_cast<char*>(raw.data()), static_cast<IoLength>(raw.size()),
                 0, reinterpret_cast<sockaddr*>(&from), &from_len);
  // NOLINTEND(cppcoreguidelines-pro-type-reinterpret-cast)
  if (n < 0) {
    const int e = last_error();
    if (would_block(e)) {
      return 0;
    }
    if (too_big(e)) {
      oversize();
    }
    throw Error("udp: recvfrom failed: " + detail::system_message(e));
  }
  if (from_sockaddr(from) != impl_->peer) {
    throw Error("udp: datagram from " + to_string(from_sockaddr(from)) +
                ", expected only its peer " + to_string(impl_->peer));
  }
  const auto bytes = static_cast<std::size_t>(n);
  if (bytes == 0) {
    throw Error("udp: empty datagram from " + to_string(impl_->peer));
  }
  if (bytes > rt::kMaxFrameBytes) {
    oversize();
  }
  std::copy_n(raw.begin(), bytes, buffer.begin());
  return bytes;
}

std::size_t UdpTransport::set_receive_buffer(std::size_t bytes) {
  // Parenthesised, as kMaxPort above.
  constexpr std::size_t kMaxInt = (std::numeric_limits<int>::max)();
  const int want = static_cast<int>(std::min(bytes, kMaxInt));
  int granted = 0;
  auto len = static_cast<socklen_t>(sizeof granted);
  // NOLINTBEGIN(cppcoreguidelines-pro-type-reinterpret-cast): the sockets API
  if (::setsockopt(impl_->s, SOL_SOCKET, SO_RCVBUF, reinterpret_cast<const char*>(&want),
                   static_cast<socklen_t>(sizeof want)) != 0 ||
      ::getsockopt(impl_->s, SOL_SOCKET, SO_RCVBUF, reinterpret_cast<char*>(&granted), &len) != 0) {
    throw Error("udp: cannot size the receive buffer of " + to_string(impl_->peer) +
                "'s link: " + detail::system_message(last_error()));
  }
  // NOLINTEND(cppcoreguidelines-pro-type-reinterpret-cast)
  return static_cast<std::size_t>(granted);
}

std::optional<std::string> receive_buffer_shortfall(std::string_view who, const ReceiveBuffer& b) {
  if (b.granted_bytes >= b.requested_bytes) {
    return std::nullopt;
  }
  return std::format(
      "{}: the UDP receive buffer is {} B, less than the {} B requested for the datagrams a "
      "controller may leave unread within reply_timeout_s, so a longer lag loses datagrams; on "
      "Linux raise net.core.rmem_max to at least {} B (the kernel grants twice the request, up "
      "to twice that limit)",
      who, b.granted_bytes, b.requested_bytes, (b.requested_bytes + 1) / 2);
}

Ipv4Endpoint UdpTransport::local() const {
  sockaddr_in a{};
  auto len = static_cast<socklen_t>(sizeof a);
  // NOLINTNEXTLINE(cppcoreguidelines-pro-type-reinterpret-cast): the sockets API
  if (::getsockname(impl_->s, reinterpret_cast<sockaddr*>(&a), &len) != 0) {
    throw Error("udp: getsockname failed: " + detail::system_message(last_error()));
  }
  return from_sockaddr(a);
}

std::uint64_t await_hello(FrameTransport& t, std::string_view external, double timeout_s,
                          const rt::StopFlag* stop) {
  const std::string who = "external '" + std::string(external) + "'";
  const std::int64_t give_up_ns = detail::deadline_ns(timeout_s, who + ": the hello timeout");
  std::array<std::byte, rt::kMaxFrameBytes> buf{};
  while (true) {  // bounded by give_up_ns
    const std::size_t n = t.receive(buf);
    if (n > 0) {
      return expect_hello(std::span(buf).first(n), who);
    }
    rt::check_stop(stop);
    if (rt::now_ns() >= give_up_ns) {
      throw Error(std::format("udp: no hello from the controller of external '{}' within {:g} s",
                              external, timeout_s));
    }
    std::this_thread::sleep_for(std::chrono::milliseconds(1));  // setup, not the step path
  }
}

namespace detail {

std::int64_t deadline_ns(double timeout_s, std::string_view what) {
  if (!(timeout_s >= 0.0 && timeout_s <= rt::kMaxTimeout_s)) {  // NaN fails both
    throw Error(
        std::format("{} must be a number of seconds in [0, 1e9], got {:g}", what, timeout_s));
  }
  return rt::now_ns() + std::llround(timeout_s * static_cast<double>(rt::kNsPerS));
}

void check_receive_buffer(std::size_t bytes) {
  if (bytes < rt::kMaxFrameBytes) {
    throw Error(std::format("receive buffer of {} bytes is smaller than the largest frame ({})",
                            bytes, rt::kMaxFrameBytes));
  }
}

std::string system_message(int e) {
  return std::format("{} (error {})", std::system_category().message(e), e);
}

}  // namespace detail

}  // namespace dommel::io
