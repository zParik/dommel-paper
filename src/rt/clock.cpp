#include "rt/clock.hpp"

#if defined(__linux__)
#include <ctime>
#else
#include <chrono>
#endif

namespace dommel::rt {

std::int64_t now_ns() noexcept {
#if defined(__linux__)
  timespec ts{};
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (static_cast<std::int64_t>(ts.tv_sec) * kNsPerS) + ts.tv_nsec;
#else
  return std::chrono::duration_cast<std::chrono::nanoseconds>(
             std::chrono::steady_clock::now().time_since_epoch())
      .count();
#endif
}

}  // namespace dommel::rt
