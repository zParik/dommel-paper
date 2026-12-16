#pragma once

#include "dommel/rt/config.hpp"

#include "rt/pacer.hpp"

#include <cstdint>
#include <optional>
#include <string>

namespace dommel::rt {

/// What a real-time run reports on stderr and in its manifest.
struct RunSummary {
  Mode mode = Mode::Lockstep;
  std::uint64_t solves = 0;
  std::uint64_t compute_misses = 0;
  std::uint64_t interface_misses = 0;
  std::uint64_t held_values = 0;
  std::int64_t max_backlog_ns = 0;
  /// f_last - (W0 + t_last); 0 in lockstep.
  std::int64_t end_offset_ns = 0;
  /// VmLck of the process after locking and prefaulting (lock_memory), in
  /// KiB; 0 when memory was not locked (the measured locked memory).
  std::uint64_t locked_kib = 0;
};

/// How a run that an error ended stopped: the error's message and, when
/// the miss ledger raised it, the miss (a reply timeout, the hold lag
/// bound, a full request ring, a transport failure or a stop request has
/// none).
struct RunAbort {
  std::string error;
  std::optional<FatalMiss> miss;
};

/// What a run did up to the error that ended it (rt::Session::aborted):
/// its counters (lockstep: the solves that finished), end_offset_ns 0 (no
/// last solve was closed), and how it stopped.
struct AbortedRun {
  RunSummary summary;
  RunAbort abort;
};

}  // namespace dommel::rt
