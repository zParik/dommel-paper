#include "rt/pacer.hpp"

#include "dommel/errors.hpp"

#include "rt/clock.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <string>

namespace dommel::rt {

namespace {

std::string where(const MissSite& site) {
  const std::string row = site.row > 0 ? std::format("row {}, ", site.row) : std::string{};
  return std::format("solve {} ({}t = {:.9f} s)", site.solve, row, site.t_s);
}

std::string describe(MissKind kind, const MissSite& site) {
  if (kind == MissKind::Compute) {
    return std::format("compute miss at {}: finished {} ns after the next deadline; c = {} ns",
                       where(site), site.late_ns, site.compute_ns);
  }
  return std::format(
      "interface miss at {}: no reply from external '{}' by the solve's start; "
      "waited {} ns",
      where(site), site.external, site.late_ns);
}

}  // namespace

MissLedger::MissLedger(MissPolicy policy, std::uint64_t max_misses) noexcept
    : policy_(policy), max_misses_(max_misses) {}

void MissLedger::count(MissKind kind, const MissSite& site) {
  (kind == MissKind::Compute ? compute_ : interface_) += 1;
  const std::uint64_t total = compute_ + interface_;
  if (policy_ != MissPolicy::Abort && total <= max_misses_) {
    return;
  }
  fatal_ = FatalMiss{.kind = kind, .solve = site.solve, .t_s = site.t_s};
  if (policy_ == MissPolicy::Abort) {
    throw SolverError(describe(kind, site));
  }
  throw SolverError(std::format("{}; {} misses exceed max_misses = {}", describe(kind, site), total,
                                max_misses_));
}

void MissLedger::count_held() noexcept {
  ++held_;
}

InterfaceResponse MissLedger::interface_response() const {
  switch (policy_) {
    case MissPolicy::Abort:
      return InterfaceResponse::Abort;
    case MissPolicy::CatchUp:
      return InterfaceResponse::Wait;
    case MissPolicy::Hold:
      return InterfaceResponse::Hold;
  }
  throw Error(std::format("pacer: unknown miss policy {}", static_cast<int>(policy_)));
}

Pacer::Pacer(std::int64_t w0_ns, double h_s, MissLedger& ledger) : w0_ns_(w0_ns), ledger_(&ledger) {
  if (!std::isfinite(h_s)) {
    throw Error(std::format("pacer: step h = {} s is not finite", h_s));
  }
  if (h_s < kMinPacedStep_s) {
    throw Error(
        std::format("pacer: step h = {} s is below the minimum {} s: half-step deadlines "
                    "closer than 1.888 ns can round to the same nanosecond",
                    h_s, kMinPacedStep_s));
  }
}

std::int64_t Pacer::deadline_ns(double t_s) const {
  if (!std::isfinite(t_s) || t_s < 0.0 || t_s > kMaxPacedTime_s) {
    throw Error(
        std::format("pacer: simulated time {} s is outside [0, {}] s", t_s, kMaxPacedTime_s));
  }
  return w0_ns_ + std::llround(t_s * static_cast<double>(kNsPerS));
}

std::int64_t Pacer::start_ns(std::int64_t deadline_ns, std::int64_t now_ns) {
  if (started_ && deadline_ns <= last_deadline_ns_) {
    throw Error(
        std::format("pacer: deadline {} ns is not after the previous deadline {} ns; "
                    "simulated time must increase",
                    deadline_ns, last_deadline_ns_));
  }
  started_ = true;
  last_deadline_ns_ = deadline_ns;
  max_backlog_ns_ = std::max(max_backlog_ns_, now_ns - deadline_ns);
  return std::max(deadline_ns, now_ns);
}

bool Pacer::close(const SolveTimes& times, std::int64_t next_deadline_ns, MissSite site) {
  if (times.finish_ns < times.start_ns) {
    throw Error(std::format("pacer: solve {} finished at {} ns before it started at {} ns",
                            site.solve, times.finish_ns, times.start_ns));
  }
  if (next_deadline_ns <= times.deadline_ns) {
    throw Error(
        std::format("pacer: solve {}: next deadline {} ns is not after its own deadline {} ns",
                    site.solve, next_deadline_ns, times.deadline_ns));
  }
  if (times.finish_ns <= next_deadline_ns) {
    return false;
  }
  site.compute_ns = times.finish_ns - times.start_ns;
  site.late_ns = times.finish_ns - next_deadline_ns;
  ledger_->count(MissKind::Compute, site);
  return true;
}

}  // namespace dommel::rt
