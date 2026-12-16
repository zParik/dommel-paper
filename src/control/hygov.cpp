#include "control/hygov.hpp"

#include "dommel/errors.hpp"

#include "control/blocks.hpp"
#include "control/wecc_blocks.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <string_view>

namespace dommel::control {

namespace {

/// Below this gate opening [pu] the head h = (q/g)^2 of the water column is
/// undefined: a guard against a vanishing
/// divisor, not a physical parameter.
constexpr double kMinGatePu = 1e-6;

constexpr std::string_view kModel = "HygovParams";

void require_open_gate(double g) {
  if (!(g > kMinGatePu)) {
    throw SolverError(
        std::format("HYGOV: gate opening {} pu at or below {} pu: the head (q/g)^2 is undefined", g,
                    kMinGatePu));
  }
}

}  // namespace

double water_column_step(double q, double g0, double g1, double tw_s, double dt_s,
                         bool trapezoidal) {
  require_open_gate(g1);
  const double s = dt_s / (2.0 * tw_s);
  const double r1 = q / g1;
  const double inv_g1_sq = 1.0 / (g1 * g1);
  double alpha = 0.0;
  double beta = 0.0;
  double gamma = 0.0;
  if (trapezoidal) {
    require_open_gate(g0);
    const double r0 = q / g0;
    alpha = s * inv_g1_sq;
    beta = 1.0 + (2.0 * s * q * inv_g1_sq);
    gamma = s * ((1.0 - (r0 * r0)) + (1.0 - (r1 * r1)));
  } else {
    alpha = 2.0 * s * inv_g1_sq;
    beta = 1.0 + (4.0 * s * q * inv_g1_sq);
    gamma = 2.0 * s * (1.0 - (r1 * r1));
  }
  const double disc = (beta * beta) + (4.0 * alpha * gamma);
  if (!(disc >= 0.0)) {
    throw SolverError(std::format(
        "HYGOV: water column has no real flow at the step's end (q = {}, gate {} to {})", q, g0,
        g1));
  }
  const double den = beta + std::sqrt(disc);
  if (!(den > 0.0)) {
    throw SolverError(
        std::format("HYGOV: water column has no flow near q = {} at the step's end (gate {} to {})",
                    q, g0, g1));
  }
  return q + (2.0 * gamma / den);
}

Hygov::Hygov(const HygovParams& p) : p_(p) {
  wecc::require_positive(p.r_perm, kModel, "R");
  wecc::require_positive(p.r_temp, kModel, "r");
  wecc::require_positive(p.tr, kModel, "Tr");
  wecc::require_positive(p.tf, kModel, "Tf");
  wecc::require_positive(p.tg, kModel, "Tg");
  wecc::require_positive(p.velm, kModel, "VELM");
  wecc::require_nonnegative(p.gmin, kModel, "GMIN");
  if (!(p.gmin < p.gmax)) {
    throw NetlistError(
        std::format("HygovParams: GMIN ({}) must be below GMAX ({})", p.gmin, p.gmax));
  }
  wecc::require_positive(p.tw, kModel, "TW");
  wecc::require_positive(p.at, kModel, "At");
  wecc::require_nonnegative(p.dturb, kModel, "Dturb");
  wecc::require_nonnegative(p.qnl, kModel, "qNL");
}

void Hygov::initialise(double pm0, double domega0) {
  const double turbine_gain = p_.at - (p_.dturb * domega0);
  if (!(turbine_gain > 0.0)) {
    throw SolverError(
        std::format("HYGOV: At - Dturb domega0 = {} at or below 0: no rest gate for Pm0 = {}",
                    turbine_gain, pm0));
  }
  const double g0 = (pm0 + (p_.at * p_.qnl)) / turbine_gain;
  if (g0 < p_.gmin || g0 > p_.gmax) {
    throw SolverError(
        std::format("HYGOV: rest gate {} pu (Pm0 = {}) outside [GMIN, GMAX] = [{}, {}]", g0, pm0,
                    p_.gmin, p_.gmax));
  }
  require_open_gate(g0);
  x1_ = 0.0;
  e_ = 0.0;
  c_ = g0;
  g_ = g0;
  q_ = g0;
  pref_ = domega0 + (p_.r_perm * g0);
  g_rest_ = g0;
  pm_rest_ = pm0;
  dturb_dw_g_rest_ = (p_.dturb * domega0) * g0;
}

void Hygov::step_droop_loop(double reference, double domega, double dt, bool trapezoidal) {
  const double inv_r = 1.0 / p_.r_temp;
  const double pi_gain = dt / (p_.r_temp * p_.tr);  // the PI integrator's dt / (r Tr)
  double a_coef = 0.0;
  double b_coef = 0.0;
  double c_coef = 0.0;
  double k_coef = 0.0;
  if (trapezoidal) {
    const double a = dt / (2.0 * p_.tf);
    a_coef = (((1.0 - a) * x1_) + (a * e_)) / (1.0 + a);
    b_coef = a / (1.0 + a);
    c_coef = c_ - (x1_ * inv_r) + (0.5 * pi_gain * x1_);
    k_coef = inv_r + (0.5 * pi_gain);
  } else {
    const double b = dt / p_.tf;
    a_coef = x1_ / (1.0 + b);
    b_coef = b / (1.0 + b);
    c_coef = c_ - (x1_ * inv_r);
    k_coef = inv_r + pi_gain;
  }
  const double rk = p_.r_perm * k_coef;
  double e = (reference - domega - (p_.r_perm * c_coef) - (rk * a_coef)) / (1.0 + (rk * b_coef));
  const double c_free = c_coef + (k_coef * (a_coef + (b_coef * e)));
  const double max_move = p_.velm * dt;
  const double c_new =
      std::clamp(c_ + std::clamp(c_free - c_, -max_move, max_move), p_.gmin, p_.gmax);
  if (c_new != c_free) {
    e = reference - domega - (p_.r_perm * c_new);
  }
  x1_ = a_coef + (b_coef * e);
  e_ = e;
  c_ = c_new;
}

void Hygov::step_servo(double c0, double dt, bool trapezoidal) {
  if (trapezoidal) {
    const double a = dt / (2.0 * p_.tg);
    g_ += a * ((c0 - g_) + (c_ - g_)) / (1.0 + a);
  } else {
    const double b = dt / p_.tg;
    g_ += b * (c_ - g_) / (1.0 + b);
  }
}

double Hygov::step(double domega, double h, Rule rule, double pref_offset) {
  const bool trapezoidal = rule == Rule::Trapezoidal;
  const double dt = trapezoidal ? h : 0.5 * h;
  const double c0 = c_;
  const double g0 = g_;
  step_droop_loop(with_offset(pref_, pref_offset), domega, dt, trapezoidal);
  step_servo(c0, dt, trapezoidal);
  q_ = water_column_step(q_, g0, g_, p_.tw, dt, trapezoidal);
  const double ratio = q_ / g_;
  const double head = ratio * ratio;
  return pm_rest_ + (p_.at * ((head * (q_ - p_.qnl)) - (g_rest_ - p_.qnl))) -
         (((p_.dturb * domega) * g_) - dturb_dw_g_rest_);
}

DenominatorPoles Hygov::droop_loop_poles() const {
  const double c2 = p_.r_temp * p_.tr * p_.tf / p_.r_perm;
  const double c1 = p_.tr * (p_.r_temp + p_.r_perm) / p_.r_perm;
  return denominator_poles(c1, c2);
}

}  // namespace dommel::control
