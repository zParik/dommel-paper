#pragma once

#include "emt/circuit.hpp"

namespace dommel::emt::detail {

/// Observer of every solve of Simulator::advance() (not prepare()'s row-0
/// solve). before_solve() comes before the solve's work begins -- for a
/// step's first solve, before that step's event handling (device
/// on_event(), switch toggles, the refactorisation) -- and after_solve()
/// once every device's update() has run (exports are in their rings);
/// recording the row follows the step's last after_solve(). An event step
/// with CDA has two solves, at t_k + h/2 and t_k + h, both
/// Rule::BackwardEulerHalf; the four-stage event step's two re-solves at
/// t_k + h run inside the second. One virtual call per solve, not
/// per element (code quality 10). Implementations must not allocate (src/rt/paced_loop.hpp).
class SolveHook {
 public:
  SolveHook() = default;
  SolveHook(const SolveHook&) = delete;
  SolveHook& operator=(const SolveHook&) = delete;
  SolveHook(SolveHook&&) = delete;
  SolveHook& operator=(SolveHook&&) = delete;
  virtual ~SolveHook() = default;

  virtual void before_solve(double t_s, Rule rule) = 0;
  virtual void after_solve(double t_s, Rule rule) = 0;
};

}  // namespace dommel::emt::detail
