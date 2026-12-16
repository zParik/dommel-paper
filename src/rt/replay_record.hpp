#pragma once

// One applied import of a run, as the replay log stores it:
// the values the external store applied to the
// machine inputs before solve `solve`, received or held. The solve thread
// pushes one per external and solve into a preallocated ring; the log
// writer's thread drains it to the file, off the step path.

#include "rt/frame.hpp"

#include <array>
#include <cstdint>
#include <type_traits>

namespace dommel::rt {

/// Flag bit: the values were held (MissPolicy::Hold), not received.
inline constexpr std::uint32_t kReplayHeld = 1;

struct ReplayRecord {
  std::uint64_t solve = 0;     // 1-based, among the run's solves
  std::uint32_t external = 0;  // index in the external store's order
  std::uint32_t flags = 0;
  std::uint32_t count = 0;  // the external's imports
  std::array<double, kMaxSignals> values{};
};

static_assert(std::is_trivially_copyable_v<ReplayRecord>, "it travels through an SpscRing");

}  // namespace dommel::rt
