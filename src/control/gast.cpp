#include "control/gast.hpp"

#include "dommel/errors.hpp"

#include <algorithm>
#include <string>

namespace dommel::control {

Gast::Gast(const GastParams& p)
    : p_(p), valve_(1.0, p.t1, p.vmin, p.vmax), turbine_(1.0, p.t2), exhaust_(1.0, p.t3) {
  if (p.r <= 0.0) {
    throw dommel::NetlistError("GastParams: R must be > 0, got " + std::to_string(p.r));
  }
}

void Gast::initialise(double pm0, double domega0) {
  if (pm0 < p_.vmin || pm0 > p_.vmax) {
    throw dommel::SolverError("Gast::initialise: pm0=" + std::to_string(pm0) +
                              " outside [VMIN, VMAX] = [" + std::to_string(p_.vmin) + ", " +
                              std::to_string(p_.vmax) + "]");
  }
  if (pm0 > p_.at) {
    throw dommel::SolverError("Gast::initialise: pm0=" + std::to_string(pm0) + " exceeds AT=" +
                              std::to_string(p_.at) + " (already temperature-limited at t = 0)");
  }
  // Pm = x2 - DTURB domega, so the turbine/valve/exhaust chain must settle
  // at pm0 + DTURB domega0, not pm0, whenever domega0 != 0, for the output
  // to equal pm0 exactly; Pref follows from the valve's own steady state
  // (v = x2_ss) through the droop relation.
  const double x2_ss = pm0 + (p_.dturb * domega0);
  pref_ = x2_ss + (domega0 / p_.r);
  valve_.initialise(x2_ss);
  turbine_.initialise(x2_ss);
  exhaust_.initialise(x2_ss);
}

double Gast::step(double domega, double h, Rule rule, double pref_offset) {
  const double g = with_offset(pref_, pref_offset) - (domega / p_.r);
  const double loadlimit = p_.at + (p_.kt * (p_.at - exhaust_.value()));
  const double v = std::min(g, loadlimit);

  const double x1 = valve_.step(v, h, rule);
  const double x2 = turbine_.step(x1, h, rule);
  exhaust_.step(x2, h, rule);

  return x2 - (p_.dturb * domega);
}

}  // namespace dommel::control
