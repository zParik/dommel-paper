#pragma once

// The GENROU rotor model as pure functions of its constants, states and
// stator current, shared by the EMT device (GenrouStore, genrou.hpp, whose
// header comment states the equations term by term) and the RMS machine.
// Everything here is per
// unit on the machine base and allocation-free except the SolverError of
// rotor_steady_state.
//
// Discretisation: the flux dynamics of each axis are linear, x' = A x + r,
// and one implicit step of either rule is the 2 x 2 solve
//   (I - k A) x_new = x + k_f f_n + k r,
// k = k_f = dt/2 for the trapezoidal rule and k = dt, k_f = 0 for backward
// Euler (note). The swing equation 2H dw/dt = Pm / w - Te - D (w - 1)
// under the same k, k_f is the quadratic
//   (2H + k D) w^2 - (2H w_n + 2H k_f f_n + k D - k Te) w - k Pm = 0
// in w_new, whose positive root is taken (note), and the angle advances
// by k_f w_b (w_n - 1) + k w_b (w_new - 1).

#include "dommel/errors.hpp"
#include "dommel/netlist.hpp"

#include "control/wecc_blocks.hpp"
#include "util/arctangent.hpp"
#include "util/elementary.hpp"
#include "util/magnitude.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <numbers>
#include <string>
#include <string_view>

namespace dommel::devices::genrou {

/// Which rule one step uses: the WECC blocks' enum, reused (trapezoidal at
/// the given step, or backward Euler over the given step).
using Method = control::wecc::Method;

/// Quadratic saturation Se(psi) = b (psi - a)^2 / psi for psi > a, else 0.
/// b == 0 means none.
struct SaturationCurve {
  double a = 0.0;
  double b = 0.0;
};

/// The curve through Se(1.0) = s10 and Se(1.2) = s12 (both 0: none; s10 = 0
/// and s12 > 0: a = 1). Needs s12 >= 1.2 s10 when s10 > 0 (Netlist::
/// add_genrou validates it), so 0 <= a < 1.
[[nodiscard]] inline SaturationCurve genrou_saturation(double s10, double s12) {
  if (s10 <= 0.0 && s12 <= 0.0) {
    return {};
  }
  if (s10 <= 0.0) {
    // Se(1.0) = 0: the curve starts at psi = 1.
    return {.a = 1.0, .b = 1.2 * s12 / 0.04};
  }
  // Se(1.2) 1.2 / Se(1.0) = ((1.2 - a) / (1 - a))^2.
  const double r = std::sqrt(1.2 * s12 / s10);
  const double a = (r - 1.2) / (r - 1.0);
  return {.a = a, .b = s10 / ((1.0 - a) * (1.0 - a))};
}

/// Se(psi) for `c`.
[[nodiscard]] inline double saturation(const SaturationCurve& c, double psi) {
  if (c.b == 0.0 || psi <= c.a) {
    return 0.0;
  }
  const double d = psi - c.a;
  return c.b * d * d / psi;
}

/// The pu rotor constants of a GENROU record (the rotor part of the EMT
/// device's constants; the stator companion is the EMT side's own).
struct RotorConstants {
  double wb = 0.0;  // base (synchronous) angular frequency [rad/s]
  double two_h = 0.0, d = 0.0;
  double xd = 0.0, xq = 0.0, xdp = 0.0, xqp = 0.0, xpp = 0.0, xl = 0.0;
  double td0p = 0.0, td0pp = 0.0, tq0p = 0.0, tq0pp = 0.0;
  double ad = 0.0, kd = 0.0, k1d = 0.0, k2d = 0.0;
  double bq = 0.0, kq = 0.0, k1q = 0.0, k2q = 0.0;
  double ksat_q = 0.0;  // (Xq - Xl)/(Xd - Xl)
  SaturationCurve sat;
};

[[nodiscard]] inline RotorConstants rotor_constants(const GenrouParams& p) {
  RotorConstants k;
  k.wb = 2.0 * std::numbers::pi * p.f_hz;
  k.two_h = 2.0 * p.H;
  k.d = p.D;
  k.xd = p.Xd;
  k.xq = p.Xq;
  k.xdp = p.Xdp;
  k.xqp = p.Xqp;
  k.xpp = p.Xdpp;
  k.xl = p.Xl;
  k.td0p = p.Td0p;
  k.td0pp = p.Td0pp;
  k.tq0p = p.Tq0p;
  k.tq0pp = p.Tq0pp;
  k.ad = p.Xdp - p.Xl;
  k.kd = (p.Xdp - p.Xdpp) / (k.ad * k.ad);
  k.k1d = (p.Xdpp - p.Xl) / k.ad;
  k.k2d = (p.Xdp - p.Xdpp) / k.ad;
  k.bq = p.Xqp - p.Xl;
  k.kq = (p.Xqp - p.Xdpp) / (k.bq * k.bq);
  k.k1q = (p.Xdpp - p.Xl) / k.bq;
  k.k2q = (p.Xqp - p.Xdpp) / k.bq;
  k.ksat_q = (p.Xq - p.Xl) / (p.Xd - p.Xl);
  k.sat = genrou_saturation(p.S10, p.S12);
  return k;
}

/// Rotor states, inputs and state derivatives at one instant.
struct RotorState {
  double eqp = 0.0, psikd = 0.0, edp = 0.0, psikq = 0.0, w = 1.0, delta = 0.0;
  double psid = 0.0, psiq = 0.0;  // psi''d, psi''q
  double efd = 0.0, pm = 0.0;     // inputs [pu]
  std::array<double, 5> f{};      // d/dt of eqp, psikd, edp, psikq, w
};

/// Linear flux dynamics of one axis, dx/dt = A x + r, x = (E'q, psi_kd) on
/// the d axis and (E'd, psi_kq) on the q axis; r holds the inputs and the
/// saturation term.
struct Axis {
  double a11, a12, a21, a22, r1, r2;

  [[nodiscard]] std::array<double, 2> derivative(double x1, double x2) const {
    return {(a11 * x1) + (a12 * x2) + r1, (a21 * x1) + (a22 * x2) + r2};
  }
  /// One implicit step of `dt_s` from (x1, x2), whose derivative was `f`,
  /// under `m` (note): trapezoidal (I - dt/2 A) x_new = x + dt/2 (f +
  /// r), or backward Euler (I - dt A) x_new = x + dt r, which does not use
  /// `f`.
  [[nodiscard]] std::array<double, 2> step(double x1, double x2, double f1, double f2, double dt_s,
                                           Method m) const {
    if (m == Method::Trapezoidal) {
      const double k = dt_s / 2.0;
      return solve(k, x1 + (k * (f1 + r1)), x2 + (k * (f2 + r2)));
    }
    return solve(dt_s, x1 + (dt_s * r1), x2 + (dt_s * r2));
  }

 private:
  /// (I - k A) x = b by Cramer's rule.
  [[nodiscard]] std::array<double, 2> solve(double k, double b1, double b2) const {
    const double m11 = 1.0 - (k * a11), m12 = -k * a12, m21 = -k * a21, m22 = 1.0 - (k * a22);
    const double det = (m11 * m22) - (m12 * m21);
    return {((m22 * b1) - (m12 * b2)) / det, ((m11 * b2) - (m21 * b1)) / det};
  }
};

/// The d axis (E'q, psi_kd) with stator current `id`, field voltage `efd`
/// and saturation term `sat_d` = psi''d Se.
[[nodiscard]] inline Axis d_axis(const RotorConstants& k, double id, double efd, double sat_d) {
  return {.a11 = -(1.0 + ((k.xd - k.xdp) * k.kd)) / k.td0p,
          .a12 = (k.xd - k.xdp) * k.kd / k.td0p,
          .a21 = 1.0 / k.td0pp,
          .a22 = -1.0 / k.td0pp,
          .r1 = (efd - ((k.xd - k.xdp) * (1.0 - (k.kd * k.ad)) * id) - sat_d) / k.td0p,
          .r2 = -k.ad * id / k.td0pp};
}

/// The q axis (E'd, psi_kq) with stator current `iq` and saturation term
/// `sat_q` = psi''q Se (Xq - Xl)/(Xd - Xl).
[[nodiscard]] inline Axis q_axis(const RotorConstants& k, double iq, double sat_q) {
  return {.a11 = -(1.0 + ((k.xq - k.xqp) * k.kq)) / k.tq0p,
          .a12 = (k.xq - k.xqp) * k.kq / k.tq0p,
          .a21 = 1.0 / k.tq0pp,
          .a22 = -1.0 / k.tq0pp,
          .r1 = (((k.xq - k.xqp) * (1.0 - (k.kq * k.bq)) * iq) + sat_q) / k.tq0p,
          .r2 = k.bq * iq / k.tq0pp};
}

/// psi''d, psi''q.
struct SubtransientFlux {
  double psid = 0.0;
  double psiq = 0.0;
};

/// psi''d = k1d E'q + k2d psi_kd, psi''q = -k1q E'd - k2q psi_kq. The map
/// is linear, so applied to the four state derivatives it gives d psi''/dt.
[[nodiscard]] inline SubtransientFlux subtransient_flux(const RotorConstants& k, double eqp,
                                                        double psikd, double edp, double psikq) {
  return {.psid = (k.k1d * eqp) + (k.k2d * psikd), .psiq = (-k.k1q * edp) - (k.k2q * psikq)};
}

/// Te = psi''d iq - psi''q id.
[[nodiscard]] inline double electrical_torque(double psid, double psiq, double id, double iq) {
  return (psid * iq) - (psiq * id);
}

/// dw/dt of the swing equation at speed `w` (PSS/E form, Tm = Pm / w).
[[nodiscard]] inline double swing_derivative(const RotorConstants& k, double w, double te,
                                             double pm) {
  return ((pm / w) - te - (k.d * (w - 1.0))) / k.two_h;
}

/// The result of one swing step: the new speed and the angle's increment.
struct SwingStep {
  double w_new = 1.0;
  double delta_increment_rad = 0.0;
};

/// The state-free coefficients of swing_step's quadratic for a step of
/// `dt_s` under `m`: k of the header comment (dt / 2 trapezoidal, dt
/// backward Euler), k / 2H, and qa = 1 + (k / 2H) D, the quadratic divided
/// by 2H being qa w^2 - qb w - (k / 2H) Pm = 0. Shared by swing_step and
/// the derivative of its root that the RMS machine's analytic block takes
/// (src/rms/genrou_rms.cpp, swing_gain).
struct SwingWeights {
  double k;
  double k2h;
  double qa;
};

[[nodiscard]] inline SwingWeights swing_weights(const RotorConstants& k, double dt_s, Method m) {
  const double kk = m == Method::Trapezoidal ? dt_s / 2.0 : dt_s;
  const double k2h = kk / k.two_h;
  return {.k = kk, .k2h = k2h, .qa = 1.0 + (k2h * k.d)};
}

/// One implicit step of the swing equation from speed `w_n` with derivative
/// `f_w_n`, electrical torque `te` and the mechanical power `pm_end` of the
/// step's end point (note): the positive root of the quadratic in the
/// header comment. Its discriminant is negative only for a nonsensical
/// motoring state, which is clamped to the vertex.
[[nodiscard]] inline SwingStep swing_step(const RotorConstants& k, double w_n, double f_w_n,
                                          double te, double pm_end, double dt_s, Method m) {
  const bool trapezoidal = m == Method::Trapezoidal;
  const SwingWeights sw = swing_weights(k, dt_s, m);
  const double kk = sw.k;  // k of the header comment
  // The quadratic divided by 2H: qa w^2 - qb w - (kk / 2H) Pm = 0. Backward
  // Euler does not read f_w_n (no 0 * f: a non-finite f would poison it).
  const double k2h = sw.k2h;
  const double qa = sw.qa;
  const double qb =
      trapezoidal ? w_n + (kk * f_w_n) + (k2h * (k.d - te)) : w_n + (k2h * (k.d - te));
  const double disc = (qb * qb) + (4.0 * qa * k2h * pm_end);
  const double w = (qb + std::sqrt(std::max(disc, 0.0))) / (2.0 * qa);
  // k_f w_b (w_n - 1) + k w_b (w_new - 1), written per rule (k_f = k, or 0).
  const double d_delta = trapezoidal ? kk * k.wb * (w_n + w - 2.0) : kk * k.wb * (w - 1.0);
  return {.w_new = w, .delta_increment_rad = d_delta};
}

/// The state derivatives at `s` with stator current (id, iq) and `se` =
/// Se(|psi''|) of `s`. The caller takes the magnitude: the RMS machine with
/// util::magnitude, the EMT device with
/// util::radius.
[[nodiscard]] inline std::array<double, 5> rotor_derivatives(const RotorConstants& k,
                                                             const RotorState& s, double id,
                                                             double iq, double se) {
  const auto fd = d_axis(k, id, s.efd, s.psid * se).derivative(s.eqp, s.psikd);
  const auto fq = q_axis(k, iq, s.psiq * se * k.ksat_q).derivative(s.edp, s.psikq);
  const double te = electrical_torque(s.psid, s.psiq, id, iq);
  return {fd[0], fd[1], fq[0], fq[1], swing_derivative(k, s.w, te, s.pm)};
}

/// The steady state at the positive-sequence EMF `e_pu` and stator current
/// `i_pu` (out of the machine), both on the machine base in the network
/// frame, with `se` = Se(|e_pu|): the E_Q-axis construction with the
/// saturated q-axis reactance (genrou.hpp, "Initial state"; note), w =
/// 1, Pm = Te, and the derivatives (zero to rounding). The caller takes the
/// magnitude, as for rotor_derivatives. `SolverError`, prefixed by `name`,
/// if the operating point needs a negative field voltage.
[[nodiscard]] inline RotorState rotor_steady_state(const RotorConstants& k,
                                                   std::complex<double> e_pu,
                                                   std::complex<double> i_pu, double se,
                                                   std::string_view name) {
  using cd = std::complex<double>;
  RotorState st;
  const double xq_sat = k.xpp + ((k.xq - k.xpp) / (1.0 + (se * k.ksat_q)));
  const cd e_q = e_pu + util::multiply(cd{0.0, xq_sat - k.xpp}, i_pu);
  const double delta = util::full_angle(e_q.imag(), e_q.real());
  const cd to_dq = util::multiply(cd{0.0, 1.0}, util::polar(1.0, -delta));  // e^{-j(delta - pi/2)}
  const cd idq = util::multiply(i_pu, to_dq);
  const cd edq = util::multiply(e_pu, to_dq);
  const double id = idq.real(), iq = idq.imag();
  st.psid = edq.imag();   // e''q = psi''d at w = 1
  st.psiq = -edq.real();  // e''d = -psi''q
  st.edp = -st.psiq - ((k.xqp - k.xpp) * iq);
  st.psikq = st.edp + (k.bq * iq);
  st.eqp = st.psid + ((k.xdp - k.xpp) * id);
  st.psikd = st.eqp - (k.ad * id);
  st.efd = st.eqp + ((k.xd - k.xdp) * id) + (st.psid * se);
  if (!(st.efd >= 0.0)) {
    throw SolverError(std::string(name) +
                      ": initial field voltage Efd = " + std::to_string(st.efd) +
                      " pu is negative (the operating point cannot be excited)");
  }
  st.w = 1.0;
  st.delta = delta;
  const double te = electrical_torque(st.psid, st.psiq, id, iq);
  st.pm = te;  // Pm balances Te at w = 1
  // Derivatives at the start (zero to rounding: a steady state), with the
  // saturation of |E''| the construction used; the swing's is exactly 0.
  st.f = rotor_derivatives(k, st, id, iq, se);
  return st;
}

}  // namespace dommel::devices::genrou

namespace dommel::devices {

/// GENROU's probe kinds (genrou.hpp's header comment, "Probes"), in the
/// order the stores of both fidelities bind them
/// (the RMS machine answers the same names). Here, below both stores,
/// so the RMS machine does not include the EMT store's header for it.
inline constexpr auto kGenrouProbeKinds = std::to_array<std::string_view>(
    {"speed", "angle", "pe", "qe", "efd", "pm", "vterm", "vs", "te"});

}  // namespace dommel::devices
