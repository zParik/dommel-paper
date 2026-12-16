#include "rt/wait.hpp"

#include "dommel/errors.hpp"

#include "rt/clock.hpp"

#include <string>
#include <system_error>

#if defined(__linux__)
#include <cerrno>
#include <ctime>
#else
#include <chrono>
#include <thread>
#endif
#if defined(__x86_64__) || defined(_M_X64)
#include <immintrin.h>
#endif

namespace dommel::rt {

namespace {

/// Tells the core it is in a spin loop (x86 PAUSE, Arm YIELD).
void cpu_relax() noexcept {
#if defined(__x86_64__) || defined(_M_X64)
  _mm_pause();
#elif defined(__aarch64__)
  asm volatile("yield");
#endif
}

void sleep_until(std::int64_t deadline_ns) {
#if defined(__linux__)
  const timespec ts{.tv_sec = deadline_ns / kNsPerS, .tv_nsec = deadline_ns % kNsPerS};
  int rc = clock_nanosleep(CLOCK_MONOTONIC, TIMER_ABSTIME, &ts, nullptr);
  while (rc == EINTR) {  // each retry sleeps to the same absolute deadline
    rc = clock_nanosleep(CLOCK_MONOTONIC, TIMER_ABSTIME, &ts, nullptr);
  }
  if (rc != 0) {
    throw Error("wait: clock_nanosleep failed: " + std::system_category().message(rc));
  }
#else
  std::this_thread::sleep_until(std::chrono::steady_clock::time_point(
      std::chrono::duration_cast<std::chrono::steady_clock::duration>(
          std::chrono::nanoseconds(deadline_ns))));
#endif
}

}  // namespace

std::int64_t wait_until(std::int64_t deadline_ns, WaitStrategy wait) {
  if (wait == WaitStrategy::Sleep) {
    sleep_until(deadline_ns);
  }
  std::int64_t now = now_ns();
  while (now < deadline_ns) {  // bounded by the deadline
    cpu_relax();
    now = now_ns();
  }
  return now;
}

}  // namespace dommel::rt
