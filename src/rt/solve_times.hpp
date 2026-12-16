#pragma once

#include <cstdint>

namespace dommel::rt {

/// Deadline, start and finish of one solve on the monotonic clock [ns].
struct SolveTimes {
  std::int64_t deadline_ns = 0;
  std::int64_t start_ns = 0;
  std::int64_t finish_ns = 0;
};

}  // namespace dommel::rt
