#pragma once

// GAST: simple gas turbine governor (PSS/E model). Block diagram:
//
//   g = Pref - domega/R                       (droop)
//   loadlimit = AT + KT (AT - exhaust)         (temperature/load limit)
//   v = min(g, loadlimit)                      (low-value gate)
//   valve:   T1 lag, non-windup [VMIN, VMAX], input v      -> x1
//   turbine: T2 lag, input x1                              -> x2
//   exhaust: T3 lag, input x2 (feeds `exhaust` above)       -> x3
//   Pm = x2 - DTURB domega
//
// The load-limit's `exhaust` feedback is read *before* this step's exhaust
// lag advances (one-step delay), so a single explicit pass computes v with
// no algebraic loop. The machine coupling uses the same one-step-lag
// causality for exciter and governor inputs.
//
// initialise() is given the mechanical power (and, if nonzero, the speed
// deviation) at t = 0 and solves for the reference Pref that holds it
// there, assuming the unlimited/droop branch of the low-value gate is
// active there (true of every shipped case); throws
// `dommel::SolverError` if `pm0` is outside [VMIN, VMAX] (the valve could
// not hold it) or `pm0 > AT` (already temperature-limited at t = 0, so the
// droop-branch assumption fails at the very first step).

#include "dommel/control/params.hpp"

#include "control/blocks.hpp"

namespace dommel::control {

// GastParams is public (include/dommel/control/params.hpp): Netlist records carry it.

class Gast {
 public:
  Gast() = default;
  /// Throws `dommel::NetlistError` if R <= 0.
  explicit Gast(const GastParams& p);

  /// Sets the reference Pref so that, at speed deviation `domega0`
  /// (default 0), the steady-state output is `pm0`. See the class comment
  /// for the `dommel::SolverError` conditions.
  void initialise(double pm0, double domega0 = 0.0);

  [[nodiscard]] double pref() const {
    return pref_;
  }
  /// Replaces the reference (a Pref step); the states are untouched, so the
  /// output responds from the next step().
  void set_pref(double pref) {
    pref_ = pref;
  }

  /// One step from speed deviation `domega` (pu, omega - 1); returns Pm.
  /// `pref_offset` is a reference tap's offset on Pref for this step only
  /// (with_offset): pref() is not changed.
  double step(double domega, double h, Rule rule, double pref_offset = 0.0);

 private:
  GastParams p_;
  Lag valve_;
  Lag turbine_;
  Lag exhaust_;
  double pref_ = 0.0;
};

}  // namespace dommel::control
