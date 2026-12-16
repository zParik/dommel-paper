#include "cli/stop_signals.hpp"

#include "dommel/errors.hpp"

#include <array>
#include <atomic>
#include <csignal>
#include <cstddef>
#include <memory>
#include <string>

#if !defined(_WIN32)
#include <cerrno>
#include <system_error>
#endif

namespace {

// A handler takes no context, so the flag it stores into lives here; only
// StopSignals, one at a time, hands it out.
// NOLINTBEGIN(cppcoreguidelines-avoid-non-const-global-variables)
dommel::rt::StopFlag g_stop{0};
std::atomic<bool> g_installed{false};
// NOLINTEND(cppcoreguidelines-avoid-non-const-global-variables)

constexpr std::array<int, 2> kStopSignals = {SIGINT, SIGTERM};

}  // namespace

// The handler: one lock-free store and nothing else.
extern "C" {
static void dommel_on_stop_signal(int signal) {
  g_stop.store(signal, std::memory_order_relaxed);
}
}

namespace dommel::cli::detail {

#if defined(_WIN32)

struct StopSignals::Saved {
  std::array<void (*)(int), kStopSignals.size()> previous{};
  std::size_t installed = 0;

  void restore() const noexcept {
    for (std::size_t i = 0; i < installed; ++i) {
      (void)std::signal(kStopSignals.at(i), previous.at(i));
    }
  }
  void install() {
    for (const int signal : kStopSignals) {
      void (*found)(int) = std::signal(signal, dommel_on_stop_signal);
      if (found == SIG_ERR) {
        restore();
        throw Error("cannot handle " + rt::signal_name(signal));
      }
      previous.at(installed++) = found;
    }
  }
};

#else

struct StopSignals::Saved {
  std::array<struct sigaction, kStopSignals.size()> previous{};
  std::size_t installed = 0;

  void restore() const noexcept {
    for (std::size_t i = 0; i < installed; ++i) {
      (void)sigaction(kStopSignals.at(i), &previous.at(i), nullptr);
    }
  }
  void install() {
    struct sigaction action {};
    action.sa_handler = dommel_on_stop_signal;
    sigemptyset(&action.sa_mask);
    // One-shot (a second signal ends the process), and the system calls a
    // signal interrupts resume (the run reads the flag, not EINTR).
    action.sa_flags = static_cast<int>(SA_RESETHAND | SA_RESTART);
    for (const int signal : kStopSignals) {
      if (sigaction(signal, &action, &previous.at(installed)) != 0) {
        const int e = errno;
        restore();
        throw Error("cannot handle " + rt::signal_name(signal) + ": " +
                    std::system_category().message(e));
      }
      ++installed;
    }
  }
};

#endif

StopSignals::StopSignals() : saved_(std::make_unique<Saved>()) {
  if (g_installed.exchange(true)) {
    throw Error("StopSignals: another one is alive; SIGINT and SIGTERM have one flag");
  }
  g_stop.store(0, std::memory_order_relaxed);
  try {
    saved_->install();
  } catch (const Error&) {
    g_installed.store(false);
    throw;
  }
}

StopSignals::~StopSignals() {
  saved_->restore();
  g_installed.store(false);
}

const rt::StopFlag& StopSignals::flag() const noexcept {
  return g_stop;
}

}  // namespace dommel::cli::detail
