#pragma once

// SIGINT and SIGTERM as a stop request. While a
// StopSignals lives, either signal stores its number into flag() instead of
// ending the process; the session that reads the flag
// (rt::SessionOptions::stop) then ends the run by an exception, so every
// destructor runs (a shared-memory segment is removed, controllers get the
// end-of-run frame) and the CLI writes what the run has and exits with
// 128 + the signal's number. The handler does nothing but that one
// lock-free atomic store, which is async-signal-safe ([support.signal]).
//
// The handler is one-shot: the system resets the disposition to the
// default as it delivers the signal, so a second Ctrl-C ends the process
// the default way, for a run stuck where the flag is not read. The
// destructor restores the dispositions it found. POSIX: sigaction with
// SA_RESETHAND and SA_RESTART. Windows: std::signal, whose handler the CRT
// also resets to SIG_DFL on delivery; that branch is built by the MSVC job
// and has not been run.

#include "rt/stop.hpp"

#include <memory>

namespace dommel::cli::detail {

class StopSignals {
 public:
  /// Clears the flag and installs the handlers. Error when another
  /// StopSignals is alive (a handler has one flag to store into) or when the
  /// system refuses a handler.
  StopSignals();
  /// Restores the dispositions found by the constructor.
  ~StopSignals();
  StopSignals(const StopSignals&) = delete;
  StopSignals& operator=(const StopSignals&) = delete;
  StopSignals(StopSignals&&) = delete;
  StopSignals& operator=(StopSignals&&) = delete;

  /// 0 until SIGINT or SIGTERM arrives, then its number.
  [[nodiscard]] const rt::StopFlag& flag() const noexcept;

 private:
  struct Saved;  // the dispositions found, in the platform's own type
  std::unique_ptr<Saved> saved_;
};

}  // namespace dommel::cli::detail
