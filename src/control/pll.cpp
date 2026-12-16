#include "control/pll.hpp"

#include "dommel/errors.hpp"

#include <numbers>
#include <string>
#include <string_view>

namespace dommel::control {

namespace {

constexpr std::string_view kModel = "PLL";

}  // namespace

Pll::Pll(const PllParams& p, double f_hz) : p_(p), wb_rad_s_(2.0 * std::numbers::pi * f_hz) {
  wecc::require_positive(p.kp, kModel, "Kp");
  wecc::require_positive(p.ki, kModel, "Ki");
  wecc::require_positive(f_hz, kModel, "f_hz");
}

Pll::State Pll::step(const State& s, double vq_pu, double dt_s, wecc::Method m) const {
  const wecc::PiSpec pi_spec{.kp = p_.kp, .ki = p_.ki};
  // The PI integral of v_q and its output, the frequency deviation.
  State n{.pi = wecc::pi_step(s.pi, vq_pu, pi_spec, {}, dt_s, m)};
  n.dw_pu = wecc::pi_output(n.pi, vq_pu, pi_spec);
  if (m == wecc::Method::Trapezoidal) {
    // The trapezoidal angle.
    n.delta_rad = s.delta_rad + (0.5 * dt_s * wb_rad_s_ * (s.dw_pu + n.dw_pu));
  } else {
    // The backward-Euler angle.
    n.delta_rad = s.delta_rad + (dt_s * wb_rad_s_ * n.dw_pu);
  }
  return n;
}

Pll::EndAngle Pll::end_angle(const State& s, double dt_s, wecc::Method m) const {
  if (m == wecc::Method::Trapezoidal) {
    const double h = 0.5 * dt_s;
    return {.c_rad = s.delta_rad + (h * wb_rad_s_ * (s.dw_pu + s.pi.x + (h * p_.ki * s.pi.e_prev))),
            .k_rad_per_pu = h * wb_rad_s_ * (p_.kp + (h * p_.ki))};
  }
  return {.c_rad = s.delta_rad + (dt_s * wb_rad_s_ * s.pi.x),
          .k_rad_per_pu = dt_s * wb_rad_s_ * (p_.kp + (dt_s * p_.ki))};
}

Pll named_pll(const PllParams& p, double f_hz, std::string_view name) {
  try {
    return {p, f_hz};
  } catch (const NetlistError& e) {
    throw NetlistError(std::string(name) + ": " + e.what());
  }
}

}  // namespace dommel::control
