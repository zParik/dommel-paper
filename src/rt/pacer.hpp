#pragma once

// Pure pacing logic of a paced run: deadlines from
// simulated time, compute-miss classification and the miss policies. It
// reads no clock and never waits: callers pass clock readings in, so every
// rule is testable on synthetic times. On the
// on-time path nothing here allocates, makes a system call or throws.

#include "dommel/rt/config.hpp"

#include "rt/solve_times.hpp"

#include <cstdint>
#include <optional>
#include <string_view>

namespace dommel::rt {

/// Which deadline a solve missed.
enum class MissKind : std::uint8_t { Compute, Interface };

/// What a solve does when the external value it needs is not there
/// (interface column). `Wait` is the
/// "waiting on interface" state: the only state in which a late solve may
/// yield.
enum class InterfaceResponse : std::uint8_t { Abort, Wait, Hold };

/// Where a miss happened, for its count and its error message. `row` 0
/// means "not known here" (the external store sees solves, not rows).
struct MissSite {
  std::uint64_t solve = 0;      // 1-based index among the run's solves
  std::uint64_t row = 0;        // result row the solve's step writes (k + 1)
  double t_s = 0.0;             // simulated time of the solve
  std::int64_t compute_ns = 0;  // c = f - s (compute miss)
  std::int64_t late_ns = 0;     // f - D_next (compute), time waited (interface)
  std::string_view external{};  // the controller of an interface miss
};

/// The miss whose count ended a run (MissLedger::fatal).
struct FatalMiss {
  MissKind kind = MissKind::Compute;
  std::uint64_t solve = 0;  // as MissSite::solve
  double t_s = 0.0;         // simulated time of the solve
};

/// Counts misses of both kinds and enforces the run's policy bounds.
class MissLedger {
 public:
  MissLedger(MissPolicy policy, std::uint64_t max_misses) noexcept;
  /// Counts one miss. Throws SolverError describing `site` under Abort, or
  /// once compute() + interface() exceeds max_misses; fatal() then names it.
  void count(MissKind kind, const MissSite& site);
  /// The miss that count() threw for, if it did.
  [[nodiscard]] const std::optional<FatalMiss>& fatal() const noexcept {
    return fatal_;
  }
  /// Counts one substituted import value (MissPolicy::Hold).
  void count_held() noexcept;
  /// What the policy does with an interface miss. Throws Error for a value
  /// outside MissPolicy.
  [[nodiscard]] InterfaceResponse interface_response() const;
  [[nodiscard]] MissPolicy policy() const noexcept {
    return policy_;
  }
  [[nodiscard]] std::uint64_t compute() const noexcept {
    return compute_;
  }
  [[nodiscard]] std::uint64_t interface() const noexcept {
    return interface_;
  }
  [[nodiscard]] std::uint64_t held() const noexcept {
    return held_;
  }

 private:
  MissPolicy policy_;
  std::uint64_t max_misses_;
  std::uint64_t compute_ = 0;
  std::uint64_t interface_ = 0;
  std::uint64_t held_ = 0;
  std::optional<FatalMiss> fatal_;
};

/// Longest simulated time a paced run may reach [s]
/// (below it every deadline is within 1 ns of exact).
inline constexpr double kMaxPacedTime_s = 1e6;

/// Smallest step h a paced run accepts [s]. The half step of a CDA pair is h/2
/// = 2 ns, above the 1.888 ns at which two computed deadlines (each within
/// 0.444 ns of exact) can no longer tie.
inline constexpr double kMinPacedStep_s = 4e-9;

class Pacer {
 public:
  /// `w0_ns`: the monotonic-clock reading of simulated time 0; `h_s`: the
  /// run's step. Throws Error for an h_s that is not finite (NaN or inf)
  /// or is below kMinPacedStep_s.
  Pacer(std::int64_t w0_ns, double h_s, MissLedger& ledger);
  /// D = W0 + round(1e9 t_s). Throws Error for a t_s that is not finite
  /// or outside [0, kMaxPacedTime_s].
  [[nodiscard]] std::int64_t deadline_ns(double t_s) const;
  /// When a solve due at `deadline_ns` may start, the previous one having
  /// finished at `now_ns`: max(deadline, now). Records the backlog. Throws
  /// Error when the deadline is not after the previous call's.
  [[nodiscard]] std::int64_t start_ns(std::int64_t deadline_ns, std::int64_t now_ns);
  /// Closes a finished solve against the next deadline: returns true, and
  /// counts a compute miss (the ledger throws under Abort), iff
  /// times.finish_ns > next_deadline_ns. Fills site.compute_ns/late_ns.
  /// Throws Error when the solve finished before it started or the next
  /// deadline is not after its own.
  bool close(const SolveTimes& times, std::int64_t next_deadline_ns, MissSite site);
  [[nodiscard]] std::int64_t max_backlog_ns() const noexcept {
    return max_backlog_ns_;
  }

 private:
  std::int64_t w0_ns_;
  MissLedger* ledger_;
  std::int64_t max_backlog_ns_ = 0;
  std::int64_t last_deadline_ns_ = 0;
  bool started_ = false;
};

}  // namespace dommel::rt
