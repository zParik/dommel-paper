#include "rt/stop.hpp"

#include "dommel/errors.hpp"

#include <csignal>
#include <string>

namespace dommel::rt {

std::string signal_name(int signal) {
  if (signal == SIGINT) {
    return "SIGINT";
  }
  if (signal == SIGTERM) {
    return "SIGTERM";
  }
  return "signal " + std::to_string(signal);
}

void throw_stop(int signal) {
  throw StopRequested(signal, "run stopped by " + signal_name(signal));
}

}  // namespace dommel::rt
