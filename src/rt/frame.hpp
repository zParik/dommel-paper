#pragma once

// Frames exchanged with external controllers: the VILLAS `raw` layout,
// 64-bit little-endian with header, implemented from its public
// description (villas-node lib/formats/raw.cpp:66-160, commit 019a669;
// spec option iii): [i64 sequence][i64 seconds][i64 nanoseconds][f64 x n].
//
// Dommel's conventions on top:
//  - request (Dommel -> controller) j: sequence j, time = the solve's
//    simulated time, value 0 the solve's rule (0 trapezoidal, 1 backward
//    Euler half step), then the exports;
//  - reply: the request's sequence, time = the controller's CLOCK_MONOTONIC
//    at receipt (outbound one-way delay), then the imports;
//  - control frames with no values: hello (controller -> Dommel: UDP
//    readiness, and on both transports the controller's config hash in its
//    time, hello_stamp) and end of run (Dommel -> controller; its time, in
//    nanoseconds, says why the run ended: end_of_run_frame).

#include "dommel/rt/config.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

namespace dommel::rt {

/// Values per frame, value 0 of a request included (Netlist caps exports
/// at 15 and imports at 16 to match: kMaxExternalSignals).
inline constexpr std::size_t kMaxSignals = 16;
inline constexpr std::size_t kFrameHeaderBytes = 24;
inline constexpr std::size_t kMaxFrameBytes = kFrameHeaderBytes + (8 * kMaxSignals);
/// Largest sequence an i64 header can carry, reserved for the end of run.
inline constexpr std::uint64_t kEndOfRunSeq = 0x7FFF'FFFF'FFFF'FFFF;
inline constexpr std::uint64_t kHelloSeq = kEndOfRunSeq - 1;

/// One exchanged sample as the solve thread and the I/O thread hold it.
struct Sample {
  std::uint64_t seq = 0;
  std::int64_t stamp_ns = 0;
  std::uint32_t count = 0;
  std::array<double, kMaxSignals> values{};
};

[[nodiscard]] bool is_control(const Sample& s) noexcept;
[[nodiscard]] std::size_t frame_bytes(std::uint32_t count) noexcept;

/// Writes `s` into `out` and returns the byte count. Throws Error when
/// s.count > kMaxSignals, s.seq does not fit an i64, the stamp's seconds lie
/// outside the range decode() accepts, or `out` is too small.
std::size_t encode(const Sample& s, std::span<std::byte> out);

/// Reads one frame. Throws Error "malformed frame: <reason>" for a length
/// that is not 24 + 8 n, a negative sequence, nanoseconds outside
/// [0, 1e9), seconds whose nanosecond count overflows an i64, a value that
/// is not finite, or (except for a control frame, which must carry no
/// values) n != expected_count.
[[nodiscard]] Sample decode(std::span<const std::byte> bytes, std::uint32_t expected_count);

/// The end-of-run frame of a run that ended as `end`: its time in
/// nanoseconds is the code of `end` (0 completed, 1 aborted, 2 stopped), so
/// a controller that reads no reason sees the frame it always saw.
[[nodiscard]] Sample end_of_run_frame(RunEnd end) noexcept;
/// How a run ended, from its end-of-run frame's stamp. Error "malformed
/// frame: ..." for a stamp that is no RunEnd code.
[[nodiscard]] RunEnd run_end_of(std::int64_t stamp_ns);

/// The stamp of a hello that reports `config_hash`, a controller's config
/// hash (io::config_hash of the files it reads): its top 62 bits, so the
/// stamp is a non-negative i64 whose seconds every frame header carries
/// (below kMaxSeconds). 0 means "not reported".
[[nodiscard]] std::int64_t hello_stamp(std::uint64_t config_hash) noexcept;
/// The config hash a hello's stamp reports, its two lowest bits zero.
/// Error for a stamp outside [0, 2^62 - 1].
[[nodiscard]] std::uint64_t reported_config_hash(std::int64_t stamp_ns);

}  // namespace dommel::rt
