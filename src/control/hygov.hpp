#pragma once

// HYGOV: hydro turbine-governor (PSS/E and PSLF model name; normative
// derivation). Block diagram, per unit on the machine
// base:
//
//   e = Pref - domega - R c
//   filter:  Tf lag, input e                     -> x1
//   PI:      c = (1 + s Tr)/(r Tr s) x1, |c'| <= VELM,
//            GMIN <= c <= GMAX, non-windup
//   servo:   Tg lag, input c                     -> g
//   water:   Tw q' = 1 - h, h = (q/g)^2
//   Pm = At h (q - qNL) - Dturb domega g
//
// The droop loop is solved inside the step; the servo, the water column and
// the output are in deviation form, so the rest state of initialise() at
// domega0 = 0 holds bit for bit.
// Pref is a speed reference [pu speed], not a power: a change dPref moves
// the rest power by At dPref / R.

#include "dommel/control/params.hpp"

#include "control/blocks.hpp"

namespace dommel::control {

/// The flow at the end of a step of `dt` [s] from flow `q` with the
/// gate `g0` at the step's start and `g1` at its end, under the trapezoidal
/// rule (`trapezoidal`) or backward Euler. Throws `dommel::SolverError` for
/// a gate at or below 1e-6 pu or a step with no root near the start.
[[nodiscard]] double water_column_step(double q, double g0, double g1, double tw_s, double dt_s,
                                       bool trapezoidal);

class Hygov {
 public:
  Hygov() = default;
  /// Throws `dommel::NetlistError` naming the parameter.
  explicit Hygov(const HygovParams& p);

  /// The rest state that outputs `pm0` [pu machine base] at speed deviation
  /// `domega0`; sets Pref. Throws
  /// `dommel::SolverError` when the rest gate is outside [GMIN, GMAX] or at or
  /// below 1e-6 pu, or when At - Dturb domega0 <= 0.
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

  /// The gate command c, the gate g and the flow q.
  [[nodiscard]] double gate_command() const {
    return c_;
  }
  [[nodiscard]] double gate() const {
    return g_;
  }
  [[nodiscard]] double flow() const {
    return q_;
  }

  /// The droop loop's poles as time constants [s],
  /// from the denominator (r Tr Tf / R) s^2 + (Tr (r + R) / R) s + 1.
  [[nodiscard]] DenominatorPoles droop_loop_poles() const;

 private:
  /// The gate command and the filter output at the step's end.
  void step_droop_loop(double reference, double domega, double dt, bool trapezoidal);
  /// The gate at the step's end from the command `c0` at its start.
  void step_servo(double c0, double dt, bool trapezoidal);

  HygovParams p_;
  double x1_ = 0.0;  // filter output
  double e_ = 0.0;   // filter input at the last step's end
  double c_ = 0.0;   // gate command
  double g_ = 0.0;   // gate opening
  double q_ = 0.0;   // turbine flow
  double pref_ = 0.0;
  // The rest state, for the deviation form of the output.
  double g_rest_ = 0.0;
  double pm_rest_ = 0.0;
  double dturb_dw_g_rest_ = 0.0;
};

}  // namespace dommel::control
