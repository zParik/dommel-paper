#include "rt/frame.hpp"

#include "dommel/errors.hpp"

#include "rt/clock.hpp"
#include "util/little_endian.hpp"

#include <bit>
#include <cmath>
#include <limits>
#include <string>

namespace dommel::rt {

namespace {

constexpr std::size_t kFieldBytes = 8;
// Largest |seconds| for which seconds * 1e9 + nanoseconds (< 1e9) fits an int64: one
// less than INT64_MAX / 1e9, since the nanoseconds can carry the sum past the
// maximum.
// Both directions use this symmetric bound, even though a negative stamp
// could carry one more second: a frame the encoder writes is always one the
// decoder reads back, and a conservative bound is easier to state than the
// exact asymmetric range.
constexpr std::int64_t kMaxSeconds = (std::numeric_limits<std::int64_t>::max() / kNsPerS) - 1;

static_assert(std::numeric_limits<double>::is_iec559,
              "frames carry IEEE-754 binary64 bit patterns");

std::span<std::byte, kFieldBytes> field(std::span<std::byte> out, std::size_t i) {
  return out.subspan(i * kFieldBytes).first<kFieldBytes>();
}
std::uint64_t read(std::span<const std::byte> in, std::size_t i) {
  return util::load_le64(in.subspan(i * kFieldBytes).first<kFieldBytes>());
}
[[noreturn]] void malformed(const std::string& why) {
  throw Error("malformed frame: " + why);
}

/// The number of values of a frame of `bytes` bytes.
std::uint32_t check_length(std::span<const std::byte> bytes) {
  if (bytes.size() < kFrameHeaderBytes || (bytes.size() - kFrameHeaderBytes) % kFieldBytes != 0 ||
      bytes.size() > kMaxFrameBytes) {
    malformed(std::to_string(bytes.size()) + " bytes is not 24 + 8 n with n <= 16");
  }
  return static_cast<std::uint32_t>((bytes.size() - kFrameHeaderBytes) / kFieldBytes);
}

/// Sequence and time of the header, each range-checked.
void read_header(std::span<const std::byte> bytes, Sample& s) {
  s.seq = read(bytes, 0);
  if (s.seq > kEndOfRunSeq) {
    malformed("negative sequence");
  }
  const auto sec = static_cast<std::int64_t>(read(bytes, 1));
  const auto nsec = static_cast<std::int64_t>(read(bytes, 2));
  if (nsec < 0 || nsec >= kNsPerS) {
    malformed("nanoseconds " + std::to_string(nsec) + " outside [0, 1e9)");
  }
  if (sec > kMaxSeconds || sec < -kMaxSeconds) {
    malformed("seconds " + std::to_string(sec) + " out of range");
  }
  s.stamp_ns = (sec * kNsPerS) + nsec;
}

struct Time {
  std::int64_t sec;
  std::int64_t nsec;
};

/// Floor division: nanoseconds stay in [0, 1e9) for negative stamps too.
Time split_stamp(std::int64_t stamp_ns) {
  Time t{.sec = stamp_ns / kNsPerS, .nsec = stamp_ns % kNsPerS};
  if (t.nsec < 0) {
    t.sec -= 1;
    t.nsec += kNsPerS;
  }
  return t;
}

/// Each invariant of an encodable sample has its own message.
void check_encodable(const Sample& s, std::size_t out_bytes) {
  if (s.count > kMaxSignals) {
    throw Error("encode: " + std::to_string(s.count) + " values exceed the frame maximum of " +
                std::to_string(kMaxSignals));
  }
  if (s.seq > kEndOfRunSeq) {
    throw Error("encode: sequence " + std::to_string(s.seq) +
                " does not fit a signed 64-bit field");
  }
  const std::int64_t sec = split_stamp(s.stamp_ns).sec;
  if (sec > kMaxSeconds || sec < -kMaxSeconds) {
    throw Error("encode: stamp " + std::to_string(s.stamp_ns) + " ns has seconds outside +-" +
                std::to_string(kMaxSeconds));
  }
  if (out_bytes < frame_bytes(s.count)) {
    throw Error("encode: output buffer of " + std::to_string(out_bytes) +
                " bytes is smaller than the frame's " + std::to_string(frame_bytes(s.count)) +
                " bytes");
  }
}

/// A control frame carries no value; any other frame exactly `expected`.
void check_count(const Sample& s, std::uint32_t expected) {
  const std::uint32_t want = is_control(s) ? 0 : expected;
  if (s.count != want) {
    malformed("carries " + std::to_string(s.count) + " values, expected " + std::to_string(want));
  }
}

}  // namespace

bool is_control(const Sample& s) noexcept {
  return s.seq == kHelloSeq || s.seq == kEndOfRunSeq;
}

std::size_t frame_bytes(std::uint32_t count) noexcept {
  return kFrameHeaderBytes + (kFieldBytes * count);
}

std::size_t encode(const Sample& s, std::span<std::byte> out) {
  check_encodable(s, out.size());
  const Time t = split_stamp(s.stamp_ns);
  const std::size_t n = frame_bytes(s.count);
  util::store_le64(field(out, 0), s.seq);
  util::store_le64(field(out, 1), static_cast<std::uint64_t>(t.sec));
  util::store_le64(field(out, 2), static_cast<std::uint64_t>(t.nsec));
  for (std::uint32_t i = 0; i < s.count; ++i) {
    util::store_le64(field(out, 3 + i), std::bit_cast<std::uint64_t>(s.values.at(i)));
  }
  return n;
}

Sample decode(std::span<const std::byte> bytes, std::uint32_t expected_count) {
  Sample s;
  s.count = check_length(bytes);
  read_header(bytes, s);
  check_count(s, expected_count);
  for (std::uint32_t i = 0; i < s.count; ++i) {
    s.values.at(i) = std::bit_cast<double>(read(bytes, 3 + i));
    if (!std::isfinite(s.values.at(i))) {
      malformed("value " + std::to_string(i) + " is not finite");
    }
  }
  return s;
}

namespace {
/// The two hash bits a stamp drops: hash >> 2 is at most 2^62 - 1 ns,
/// 4.6e9 s, inside kMaxSeconds (9.2e9 s); hash >> 1 would not be.
constexpr unsigned kDroppedHashBits = 2;
constexpr std::int64_t kMaxHelloStamp = (std::int64_t{1} << 62U) - 1;
}  // namespace

Sample end_of_run_frame(RunEnd end) noexcept {
  return {
      .seq = kEndOfRunSeq, .stamp_ns = static_cast<std::int64_t>(end), .count = 0, .values = {}};
}

RunEnd run_end_of(std::int64_t stamp_ns) {
  switch (stamp_ns) {
    case static_cast<std::int64_t>(RunEnd::Completed):
      return RunEnd::Completed;
    case static_cast<std::int64_t>(RunEnd::Aborted):
      return RunEnd::Aborted;
    case static_cast<std::int64_t>(RunEnd::Stopped):
      return RunEnd::Stopped;
    default:
      malformed("an end-of-run frame's time " + std::to_string(stamp_ns) +
                " ns is no reason (0 completed, 1 aborted, 2 stopped)");
  }
}

std::int64_t hello_stamp(std::uint64_t config_hash) noexcept {
  return static_cast<std::int64_t>(config_hash >> kDroppedHashBits);
}

std::uint64_t reported_config_hash(std::int64_t stamp_ns) {
  if (stamp_ns < 0 || stamp_ns > kMaxHelloStamp) {
    throw Error("a hello's stamp " + std::to_string(stamp_ns) +
                " is not a config hash (0 to 2^62 - 1)");
  }
  return static_cast<std::uint64_t>(stamp_ns) << kDroppedHashBits;
}

}  // namespace dommel::rt
