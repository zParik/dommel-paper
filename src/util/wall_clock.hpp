#pragma once

// A monotonic wall clock for cost reports, kept out of the numeric core:
// a numeric routine that reports its wall time takes the clock as an
// argument, so it reads no clock of its own and its results never depend on
// one (the refinement's sizing).

namespace dommel::util {

/// Seconds on std::chrono::steady_clock from an unspecified origin.
[[nodiscard]] double monotonic_seconds();

}  // namespace dommel::util
