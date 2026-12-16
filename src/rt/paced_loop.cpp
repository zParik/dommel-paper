#include "rt/paced_loop.hpp"

#include "dommel/errors.hpp"

namespace dommel::rt {

PacedLoop::PacedLoop(const emt::Simulator& sim, Pacer& pacer, MissLedger& ledger,
                     LatencyRecorder& recorder, WaitStrategy wait, const StopFlag* stop,
                     LoopClock clock) noexcept
    : sim_(&sim),
      pacer_(&pacer),
      ledger_(&ledger),
      recorder_(&recorder),
      wait_(wait),
      stop_(stop),
      clock_(clock) {}

void PacedLoop::before_solve(double t_s, emt::detail::Rule rule) {
  const std::int64_t deadline = pacer_->deadline_ns(t_s);
  if (pending_) {
    close_pending(deadline);
  }
  check_stop(stop_);
  const std::int64_t now = clock_.now();
  const std::int64_t target = pacer_->start_ns(deadline, now);
  std::int64_t start = now;
  if (target > now) {
    start = clock_.wait(target, wait_);
    ++waits_;
  }
  current_ = TraceRecord{
      .solve = ++solves_,
      .row = sim_->current_step() + 1,
      .t_s = t_s,
      .rule = static_cast<std::uint8_t>(rule == emt::detail::Rule::BackwardEulerHalf ? 1 : 0),
      .flags = 0,
      .times = {.deadline_ns = deadline, .start_ns = start, .finish_ns = 0}};
  interface_before_ = ledger_->interface();
  held_before_ = ledger_->held();
}

void PacedLoop::after_solve(double /*t_s*/, emt::detail::Rule /*rule*/) {
  current_.times.finish_ns = clock_.now();
  if (ledger_->interface() != interface_before_) {
    current_.flags |= kInterfaceMiss;
  }
  if (ledger_->held() != held_before_) {
    current_.flags |= kHeldValue;
  }
  pending_ = true;
}

void PacedLoop::close_pending(std::int64_t next_deadline_ns) {
  const MissSite site{.solve = current_.solve,
                      .row = current_.row,
                      .t_s = current_.t_s,
                      .compute_ns = 0,
                      .late_ns = 0,
                      .external = {}};
  pending_ = false;
  try {
    if (pacer_->close(current_.times, next_deadline_ns, site)) {
      current_.flags |= kComputeMiss;
    }
  } catch (const SolverError&) {
    // The ledger counted the miss and ends the run (abort, or past
    // max_misses): the solve that missed is recorded first, so the latency
    // record of an aborted run holds it.
    current_.flags |= kComputeMiss;
    recorder_->record(current_);
    throw;
  }
  recorder_->record(current_);
}

void PacedLoop::finish(double dt_s) {
  if (!pending_) {
    return;
  }
  end_offset_ns_ = current_.times.finish_ns - current_.times.deadline_ns;
  close_pending(pacer_->deadline_ns(current_.t_s + dt_s));
}

}  // namespace dommel::rt
