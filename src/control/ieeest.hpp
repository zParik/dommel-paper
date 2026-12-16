#pragma once

// IEEEST: power system stabiliser (PSS/E model). Block diagram, input speed
// deviation domega:
//
//   filter:    (1+A5 s+A6 s^2)/((1+A1 s+A2 s^2)(1+A3 s+A4 s^2))
//   lead-lag 1: (1+sT1)/(1+sT2)
//   lead-lag 2: (1+sT3)/(1+sT4)
//   washout:    KS sT5/(1+sT6)
//   limit:      clamp to [LSMIN, LSMAX]
//   VCU/VCL:    output forced to 0 if the terminal voltage is outside
//               [VCL, VCU]; VCU == 0 or VCL == 0 disables that side of the
//               gate (PSS/E convention).
//
// The filter's single (1+A5 s+A6 s^2) numerator is realised over the first
// denominator factor, with coefficients A1 and A2, as one second-order
// section (filter_), and the second denominator factor, with coefficients A3
// and A4, as a second, separate plain second-order low-pass with no
// numerator shaping (filter2_, in series right after filter_); see
// SecondOrderFilter. The two are genuinely cascaded (filter2_'s input is
// filter_'s output), giving the full 4th order (denominator) / 2nd order
// (numerator) transfer function.
//
// VCU/VCL need a terminal-voltage input that the model's stated input
// (speed deviation alone) does not carry; `step` takes it as an optional
// fourth argument, `vt_pu` (after domega, h, rule; default 1.0 pu, i.e.
// never gates when both VCU and VCL are 0, as in every case file of the
// repository). The model definition does not say what the ungated case
// does; passing the output through is this implementation's choice.
//
// initialise() sets every internal state for domega = 0 (steady state),
// which is 0 for every block here (the washout alone would already force
// the final output to 0 regardless of upstream state, but the interior
// states are set consistently too so a first non-zero step does not need a
// settling transient it wouldn't otherwise have).

#include "dommel/control/params.hpp"

#include "control/blocks.hpp"

namespace dommel::control {

// IeeestParams is public (include/dommel/control/params.hpp): Netlist records carry it.

class Ieeest {
 public:
  Ieeest() = default;
  /// Throws `dommel::NetlistError` if LSMIN > LSMAX (the final clamp is a
  /// plain `std::clamp`, not routed through a limited Lag, so nothing else
  /// validates this ordering).
  explicit Ieeest(const IeeestParams& p);

  /// Sets every internal state for domega = 0 (steady state; output 0) at
  /// terminal voltage `vt0_pu` (read only for VCU/VCL, as in step()).
  void initialise(double vt0_pu);

  /// One step from speed deviation `domega` (pu) and, only when VCU or VCL
  /// is nonzero, terminal voltage `vt_pu`; returns the stabiliser output.
  double step(double domega, double h, Rule rule, double vt_pu = 1.0);

  /// The last step's output mean over the
  /// step less its end-point mean: clamp_mean_excess of the washout output
  /// at the step's two ends against [LSMIN, LSMAX] on a trapezoidal step
  /// whose output is ungated at both ends, else 0 (a backward-Euler half
  /// step, a gate at either end).
  [[nodiscard]] double mean_excess() const {
    return mean_excess_;
  }

 private:
  IeeestParams p_;
  SecondOrderFilter filter_;
  SecondOrderFilter filter2_;
  LeadLag lead_lag1_;
  LeadLag lead_lag2_;
  Washout washout_;
  /// Whether VCU or VCL forces the output to 0 at terminal voltage `vt_pu`.
  [[nodiscard]] bool gated(double vt_pu) const;

  double w_prev_ = 0.0;       // the washout output at the last step's end
  bool prev_ungated_ = true;  // the last step's output was not gated (VCU/VCL)
  double mean_excess_ = 0.0;
};

}  // namespace dommel::control
