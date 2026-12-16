#include "dommel/rt/config.hpp"

#include "dommel/errors.hpp"

#include "rt/clock.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <span>
#include <string>

namespace dommel::rt {

namespace {

// SCHED_FIFO priority range on Linux (sched(7): 1 lowest, 99 highest).
constexpr int kFifoPriorityMin = 1;
constexpr int kFifoPriorityMax = 99;

void check_scheduling(const PacedConfig& p) {
  const bool fifo = p.scheduling == Scheduling::Fifo;
  if (fifo && (p.priority < kFifoPriorityMin || p.priority > kFifoPriorityMax)) {
    throw NetlistError("realtime: 'priority' must be in [1, 99] with scheduling = \"fifo\", got " +
                       std::to_string(p.priority));
  }
  if (!fifo && p.priority != 0) {
    throw NetlistError("realtime: 'priority' applies only to scheduling = \"fifo\"");
  }
  if (!fifo && p.allow_unthrottled_cpu) {
    throw NetlistError("realtime: 'allow_unthrottled_cpu' applies only to scheduling = \"fifo\"");
  }
}

void check_cpus(const PacedConfig& p) {
  if (p.cpu < 0) {
    throw NetlistError("realtime: 'cpu' must be >= 0, got " + std::to_string(p.cpu));
  }
  if (p.io_cpu && *p.io_cpu < 0) {
    throw NetlistError("realtime: 'io_cpu' must be >= 0, got " + std::to_string(*p.io_cpu));
  }
  if (p.io_cpu == p.cpu) {
    throw NetlistError(std::format(
        "realtime: 'io_cpu' must differ from 'cpu' ({}): the I/O thread polls without sleeping "
        "and would take the solve thread's CPU",
        p.cpu));
  }
}

void check_paced(const PacedConfig& p) {
  check_scheduling(p);
  check_cpus(p);
  if (p.miss_policy == MissPolicy::Abort && p.max_misses != 0) {
    throw NetlistError(
        "realtime: 'max_misses' must be 0 with miss_policy = \"abort\" (abort stops at the "
        "first miss), got " +
        std::to_string(p.max_misses));
  }
}

void check_mode(const RealtimeConfig& cfg) {
  const bool paced = cfg.mode == Mode::Paced;
  if (paced && !cfg.paced) {
    throw NetlistError("realtime: mode = \"paced\" needs its paced settings");
  }
  if (!paced && cfg.paced) {
    throw NetlistError("realtime: paced settings are given but mode = \"lockstep\"");
  }
  if (paced && !paced_supported()) {
    throw NetlistError("realtime: mode = \"paced\" is supported on Linux only");
  }
}

void check_reply_timeout(const std::optional<double>& timeout_s) {
  if (timeout_s && (!std::isfinite(*timeout_s) || *timeout_s <= 0.0)) {
    throw NetlistError("realtime: 'reply_timeout_s' must be finite and positive");
  }
  // The hello wait and every reply wait take it as a deadline in ns.
  if (timeout_s && *timeout_s > kMaxTimeout_s) {
    throw NetlistError(std::format(
        "realtime: 'reply_timeout_s' must be at most {:g} s (rt::kMaxTimeout_s), got {:g}",
        kMaxTimeout_s, *timeout_s));
  }
}

/// The I/O thread serves the shm and udp links only; with none there is
/// nothing to pin.
void check_io_cpu_link(const RealtimeConfig& cfg, std::span<const ExternalSpec> externals) {
  const bool transported = std::ranges::any_of(
      externals, [](const ExternalSpec& e) { return e.transport != Transport::Loopback; });
  if (cfg.paced && cfg.paced->io_cpu && !transported) {
    throw NetlistError(
        "realtime: 'io_cpu' applies only with [[external]] controllers over shm or udp (no I/O "
        "thread runs without them)");
  }
}

}  // namespace

bool paced_supported() noexcept {
#if defined(__linux__)
  return true;
#else
  return false;
#endif
}

void validate(const RealtimeConfig& cfg) {
  check_mode(cfg);
  if (cfg.paced) {
    check_paced(*cfg.paced);
  }
  check_reply_timeout(cfg.reply_timeout_s);
}

void validate(const RealtimeConfig& cfg, std::span<const ExternalSpec> externals) {
  validate(cfg);
  if (!externals.empty() && !cfg.reply_timeout_s) {
    throw NetlistError("realtime: 'reply_timeout_s' is required with [[external]] controllers");
  }
  if (externals.empty() && cfg.reply_timeout_s) {
    throw NetlistError("realtime: 'reply_timeout_s' applies only with [[external]] controllers");
  }
  check_io_cpu_link(cfg, externals);
  for (const ExternalSpec& e : externals) {
    if (e.transport == Transport::Shm && !paced_supported()) {
      throw NetlistError("external '" + e.name + "': transport \"shm\" is supported on Linux only");
    }
  }
}

}  // namespace dommel::rt
