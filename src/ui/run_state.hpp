#pragma once

#include <cstdint>

namespace dommel::ui {

/// Where the full-screen view's run is: before the first run, advancing,
/// or ended (all steps, a cancel at a chunk end, or an error).
enum class RunState : std::uint8_t { Idle, Running, Finished, Cancelled, Failed };

}  // namespace dommel::ui
