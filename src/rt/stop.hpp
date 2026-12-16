#pragma once

// A request from outside a run to stop it. The `dommel`
// CLI's SIGINT and SIGTERM handlers store the signal's number into a
// StopFlag; a session reads it where a run can end cleanly: while it waits
// (a controller's hello, a reply) and before every solve. So the run ends
// by an exception, its destructors release what it holds (a shared-memory
// segment among them) and it writes the rows and files it has.
//
// Reading the flag is one atomic load: no system call and no allocation, so
// the paced step path keeps both properties.
// A signal handler may store into it because it
// is lock-free ([support.signal]); it carries no other data, so relaxed
// order suffices on both sides.

#include <atomic>
#include <string>

namespace dommel::rt {

/// 0 until a stop is requested, then the number of the signal that asked.
using StopFlag = std::atomic<int>;
static_assert(StopFlag::is_always_lock_free, "a signal handler stores into a StopFlag");

/// "SIGINT", "SIGTERM", or "signal <n>" for another number.
[[nodiscard]] std::string signal_name(int signal);

/// Throws dommel::StopRequested "run stopped by <signal_name>".
[[noreturn]] void throw_stop(int signal);

/// Nothing while `stop` is null or 0; StopRequested naming the signal once
/// it is set.
inline void check_stop(const StopFlag* stop) {
  if (stop == nullptr) {
    return;
  }
  if (const int signal = stop->load(std::memory_order_relaxed); signal != 0) {
    throw_stop(signal);
  }
}

}  // namespace dommel::rt
