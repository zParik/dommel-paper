#pragma once

#include "dommel/rt/config.hpp"

#include <cstdint>

namespace dommel::rt {

/// Returns once now_ns() >= deadline_ns, with the clock reading it saw
/// (the solve's start). Busy spins on now_ns() with a pause instruction.
/// Sleep calls clock_nanosleep(CLOCK_MONOTONIC, TIMER_ABSTIME) (a system
/// call by design, outside the step path) and repeats it on EINTR -- each
/// retry sleeps to the same absolute time, so the loop ends at the
/// deadline -- then finishes with the busy check against an early wake.
/// Elsewhere Sleep uses std::this_thread::sleep_until. Throws Error when
/// clock_nanosleep fails for any reason but EINTR: a wait
/// that silently degraded to busy-waiting would change what the run measures.
std::int64_t wait_until(std::int64_t deadline_ns, WaitStrategy wait);

}  // namespace dommel::rt
