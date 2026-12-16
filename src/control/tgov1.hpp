#pragma once

// TGOV1: steam turbine governor (PSS/E model). Block diagram:
//
//   g = Pref - domega/R                              (droop)
//   valve:  T1 lag, non-windup [VMIN, VMAX], input g   -> x1
//   reheat: lead-lag (1+sT2)/(1+sT3), input x1          -> y
//   Pm = y - DT domega                                (direct damping term)
//
// initialise() is given the mechanical power (and, if nonzero, the speed
// deviation) at t = 0 and solves for the reference Pref that holds it
// there; throws `dommel::SolverError` if `pm0` is outside [VMIN, VMAX].

#include "dommel/control/params.hpp"

#include "control/blocks.hpp"

namespace dommel::control {

// Tgov1Params is public (include/dommel/control/params.hpp): Netlist records carry it.

class Tgov1 {
 public:
  Tgov1() = default;
  /// Throws `dommel::NetlistError` if R <= 0.
  explicit Tgov1(const Tgov1Params& p);

  /// Sets the reference Pref so that, at speed deviation `domega0`
  /// (default 0), the steady-state output is `pm0`. See the class comment
  /// for the `dommel::SolverError` condition.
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
  Tgov1Params p_;
  Lag valve_;
  LeadLag reheat_;
  double pref_ = 0.0;
};

}  // namespace dommel::control
