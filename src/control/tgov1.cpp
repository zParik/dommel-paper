#include "control/tgov1.hpp"

#include "dommel/errors.hpp"

#include <string>

namespace dommel::control {

Tgov1::Tgov1(const Tgov1Params& p) : p_(p), valve_(1.0, p.t1, p.vmin, p.vmax), reheat_(p.t2, p.t3) {
  if (p.r <= 0.0) {
    throw dommel::NetlistError("Tgov1Params: R must be > 0, got " + std::to_string(p.r));
  }
}

void Tgov1::initialise(double pm0, double domega0) {
  // A Pm0 below VMIN within the tolerance
  // starts the governor at its lower limit.
  if (pm0 < p_.vmin && p_.vmin - pm0 <= p_.vmin_tol_pu) {
    pm0 = p_.vmin;
  }
  if (pm0 < p_.vmin || pm0 > p_.vmax) {
    throw dommel::SolverError("Tgov1::initialise: pm0=" + std::to_string(pm0) +
                              " outside [VMIN, VMAX] = [" + std::to_string(p_.vmin) + ", " +
                              std::to_string(p_.vmax) + "] (tolerance below VMIN " +
                              std::to_string(p_.vmin_tol_pu) + ")");
  }
  // Pm = y - DT domega, so the valve/reheat chain must settle at
  // pm0 + DT domega0, not pm0, whenever domega0 != 0.
  const double x_ss = pm0 + (p_.dt * domega0);
  pref_ = x_ss + (domega0 / p_.r);
  valve_.initialise(x_ss);
  reheat_.initialise(x_ss);
}

double Tgov1::step(double domega, double h, Rule rule, double pref_offset) {
  const double g = with_offset(pref_, pref_offset) - (domega / p_.r);
  const double x1 = valve_.step(g, h, rule);
  const double y = reheat_.step(x1, h, rule);
  return y - (p_.dt * domega);
}

}  // namespace dommel::control
