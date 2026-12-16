#include "util/wall_clock.hpp"

#include <chrono>

namespace dommel::util {

double monotonic_seconds() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

}  // namespace dommel::util
