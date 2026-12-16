#pragma once

// The solve hook of a paced run: before each
// solve it closes the previous one against this solve's deadline, waits
// until the deadline (or starts at once when late) and stamps the start;
// after it, it stamps the finish. Allocation-free and free of system calls
// with WaitStrategy::Busy. A compute miss
// that ends the run (the ledger's SolverError) is recorded, flagged, before
// the error leaves.

#include "dommel/emt/simulator.hpp"
#include "dommel/rt/config.hpp"

#include "emt/solve_hook.hpp"
#include "rt/clock.hpp"
#include "rt/latency.hpp"
#include "rt/pacer.hpp"
#include "rt/stop.hpp"
#include "rt/wait.hpp"

#include <cstdint>

namespace dommel::rt {

/// The clock a paced loop reads and the wait it calls: the monotonic clock
/// (rt/clock.hpp) and wait_until (rt/wait.hpp) unless a test passes a
/// synthetic pair, which makes the waiting side deterministic.
/// Plain function pointers: nothing to
/// allocate, no indirection beyond the call.
struct LoopClock {
  std::int64_t (*now)() noexcept = &rt::now_ns;
  std::int64_t (*wait)(std::int64_t deadline_ns, WaitStrategy strategy) = &rt::wait_until;
};

class PacedLoop final : public emt::detail::SolveHook {
 public:
  /// Every argument must outlive the loop. `stop`, the run's stop request,
  /// is read before each solve, after the previous one is closed and
  /// recorded: once it is set, before_solve throws StopRequested (one
  /// atomic load per solve, no system call). Null: none.
  PacedLoop(const emt::Simulator& sim, Pacer& pacer, MissLedger& ledger, LatencyRecorder& recorder,
            WaitStrategy wait, const StopFlag* stop = nullptr, LoopClock clock = {}) noexcept;
  void before_solve(double t_s, emt::detail::Rule rule) override;
  void after_solve(double t_s, emt::detail::Rule rule) override;
  /// Closes the last solve against its nominal next deadline t_last + dt_s
  /// and records the end offset f_last - D_last ("End offset").
  void finish(double dt_s);
  [[nodiscard]] std::int64_t end_offset_ns() const noexcept {
    return end_offset_ns_;
  }
  /// Solves whose start waited for their deadline: the previous solve (or,
  /// for the first, W0) left time before it.
  [[nodiscard]] std::uint64_t waits() const noexcept {
    return waits_;
  }

 private:
  void close_pending(std::int64_t next_deadline_ns);

  const emt::Simulator* sim_;
  Pacer* pacer_;
  MissLedger* ledger_;
  LatencyRecorder* recorder_;
  WaitStrategy wait_;
  const StopFlag* stop_;
  LoopClock clock_;
  TraceRecord current_{};
  bool pending_ = false;
  std::uint64_t solves_ = 0;
  std::uint64_t waits_ = 0;
  std::uint64_t interface_before_ = 0;
  std::uint64_t held_before_ = 0;
  std::int64_t end_offset_ns_ = 0;
};

}  // namespace dommel::rt
