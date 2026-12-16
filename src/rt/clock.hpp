#pragma once

#include <cstdint>

namespace dommel::rt {

/// Nanoseconds per second: the monotonic clock's unit and the frames' time
/// unit.
inline constexpr std::int64_t kNsPerS = 1'000'000'000;

/// The longest timeout any wait accepts [s]: 1e9 s (31.7 years) in ns plus a
/// monotonic clock reading stays far inside an int64.
inline constexpr double kMaxTimeout_s = 1e9;

/// The monotonic clock [ns]: clock_gettime(CLOCK_MONOTONIC) on Linux (a
/// vDSO read, no system call, on a TSC clocksource; the run manifest
/// records the clocksource), std::chrono::steady_clock elsewhere. Both are
/// system-wide, so a controller process on the same host reads the same
/// clock.
[[nodiscard]] std::int64_t now_ns() noexcept;

}  // namespace dommel::rt
