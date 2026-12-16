#pragma once

// SEXS: simplified excitation system (PSS/E model). Block diagram:
//
//   Vt -> 1/(1+sTR) -> Vt_m
//   Vref - Vt_m + Vs -> (1+sTA)/(1+sTB) -> K/(1+sTE), non-windup
//   [EMIN, EMAX] -> Efd
//
// TR is a terminal-voltage transducer ahead of the input, which PSS/E's
// SEXS does not define; a case gives it when its data has one (ParaEMT's
// workbook `vm` sheet, te). TR at or below kZeroTime is no transducer:
// the unity Lag then returns Vt itself, bit for bit, so a record without TR
// steps exactly as before.
//
// Vs is a power system stabiliser's output (e.g. IEEEST's), summed into
// the voltage error alongside Vref - Vt; it is not part of PSS/E's own
// SEXS block diagram (which takes only Vref - Vt) but every SEXS
// installation of the 9-bus case (all three machines) has an IEEEST PSS
// feeding exactly this summing junction, so `step` takes it as an optional
// argument (default 0, i.e. no PSS) rather than requiring a separate
// composition layer.
//
// Parameters use PSS/E's own field names: `ta_over_tb` is the ratio TA/TB
// as PSS/E dyr records give it (not TA itself), so `ta_over_tb == 0`
// degenerates the lead-lag to a plain lag without dividing by TB; TA is
// recovered internally as ta_over_tb * tb.
//
// initialise() is given the machine's terminal voltage magnitude and field
// voltage at t = 0 (both steady, from GENROU's own initialisation) and
// solves for the reference Vref that holds Efd there: the lead-lag has unity
// DC gain, so Vref = Vt0 + Efd0 / K. Throws
// `dommel::SolverError` if `efd0` is outside [EMIN, EMAX] -- there is then
// no Vref for which the steady state is even self-consistent, since the
// non-windup lag would immediately start pulling the output back inside
// the limit.

#include "dommel/control/params.hpp"

#include "control/blocks.hpp"

namespace dommel::control {

// SexsParams is public (include/dommel/control/params.hpp): Netlist records carry it.

class Sexs {
 public:
  Sexs() = default;
  /// Throws `dommel::NetlistError`, naming the field, if TA/TB, TB, K, TE or
  /// TR is not finite, EMIN or EMAX is NaN, K <= 0 or TR < 0.
  explicit Sexs(const SexsParams& p);

  /// Sets the reference Vref so that, at terminal voltage `vt0`, the
  /// steady-state output is `efd0`. Throws `dommel::SolverError` if `efd0`
  /// is outside [EMIN, EMAX].
  void initialise(double vt0, double efd0);

  [[nodiscard]] double vref() const {
    return vref_;
  }
  /// Replaces the reference (e.g. a Vref step); the states are untouched,
  /// so the output responds from the next step().
  void set_vref(double vref) {
    vref_ = vref;
  }

  /// One step from measured terminal voltage `vt` and, if a PSS feeds this
  /// SEXS, its output `vs` (pu, added to the voltage error; default 0) and
  /// Vs's mean excess over the step (Ieeest::mean_excess under
  /// ClampMean::Exact, else 0); returns Efd.
  /// `vref_offset` is a reference tap's offset on Vref for this step only
  /// (with_offset): vref() is not changed.
  double step(double vt, double h, Rule rule, double vs = 0.0, double vs_mean_excess = 0.0,
              double vref_offset = 0.0);

 private:
  SexsParams p_;
  Lag transducer_;  ///< Vt to Vt_m, a bypass at TR <= kZeroTime
  LeadLag lead_lag_;
  Lag lag_;
  double vref_ = 0.0;
};

}  // namespace dommel::control
