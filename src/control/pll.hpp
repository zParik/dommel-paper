#pragma once

// A synchronous-reference-frame PLL for the EMT inverter:
// a PI on the measured q-axis
// voltage drives the frequency deviation dw [pu], whose integral is the
// angle offset delta [rad] of the frame theta = w_b t + delta. No WECC or
// EPRI document defines a PLL (the generic models are positive sequence);
// this one is derived. Pure: step() returns the next state.

#include "dommel/control/params.hpp"

#include "control/wecc_blocks.hpp"

#include <string_view>

namespace dommel::control {

class Pll {
 public:
  struct State {
    double delta_rad = 0.0;  ///< angle offset of the frame from w_b t [rad]
    wecc::PiState pi{};      ///< the PI's integral x [pu] and last v_q [pu]
    double dw_pu = 0.0;      ///< frequency deviation [pu]
  };

  /// Throws `NetlistError` naming the parameter: Kp, Ki or f_hz not finite or
  /// <= 0. Kp = 0 is zeta = 0:
  /// undamped, it never tracks a phase step.
  Pll(const PllParams& p, double f_hz);

  /// Locked at nominal frequency with angle offset delta0_rad.
  [[nodiscard]] State initialise(double delta0_rad) const {
    return {.delta_rad = delta0_rad};
  }
  /// The angle offset [rad] dt_s after `s` at its frequency, where the
  /// injection and the measurement of the next solve take place. The
  /// measurement at this angle differs from the one at the end-of-step angle
  /// by a second-order term (term 1), so the loop has no step delay.
  [[nodiscard]] double predicted_delta(const State& s, double dt_s) const {
    return s.delta_rad + (wb_rad_s_ * s.dw_pu * dt_s);
  }
  /// One step with the v_q measured at predicted_delta(s, dt_s).
  [[nodiscard]] State step(const State& s, double vq_pu, double dt_s, wecc::Method m) const;
  /// The end-of-step angle of step() as an affine function of the v_q it
  /// is given: step(s, v_q, dt_s, m).delta_rad = c_rad + k_rad_per_pu v_q
  /// in exact arithmetic. Trapezoidal: c =
  /// delta + (dt / 2) w_b (dw + x + (dt / 2) Ki v_q,n), k = (dt / 2) w_b
  /// (Kp + (dt / 2) Ki); backward Euler: c = delta + dt w_b x, k = dt w_b
  /// (Kp + dt Ki). The RMS inverter solves its frame from it.
  struct EndAngle {
    double c_rad;
    double k_rad_per_pu;
  };
  [[nodiscard]] EndAngle end_angle(const State& s, double dt_s, wecc::Method m) const;
  /// The frequency [pu].
  [[nodiscard]] static double frequency(const State& s) {
    return 1.0 + s.dw_pu;
  }

  /// The gains the PLL was built with.
  [[nodiscard]] const PllParams& params() const {
    return p_;
  }

 private:
  PllParams p_;
  double wb_rad_s_ = 0.0;  ///< w_b = 2 pi f_hz
};

/// The PLL of inverter `name` with its record's gains `p` and rated
/// frequency `f_hz`: Pll's NetlistError with the inverter's name in front,
/// so the EMT and the RMS store refuse a record in the same words.
[[nodiscard]] Pll named_pll(const PllParams& p, double f_hz, std::string_view name);

}  // namespace dommel::control
