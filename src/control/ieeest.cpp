#include "control/ieeest.hpp"

#include "dommel/errors.hpp"

#include <algorithm>
#include <string>

namespace dommel::control {

Ieeest::Ieeest(const IeeestParams& p)
    : p_(p),
      filter_(p.a1, p.a2, p.a5, p.a6),
      filter2_(p.a3, p.a4, 0.0, 0.0),
      lead_lag1_(p.t1, p.t2),
      lead_lag2_(p.t3, p.t4),
      washout_(p.ks, p.t5, p.t6) {
  if (p.lsmin > p.lsmax) {
    throw dommel::NetlistError("IeeestParams: LSMIN must be <= LSMAX, got LSMIN=" +
                               std::to_string(p.lsmin) + ", LSMAX=" + std::to_string(p.lsmax));
  }
}

void Ieeest::initialise(double vt0_pu) {
  filter_.initialise(0.0);
  filter2_.initialise(0.0);
  lead_lag1_.initialise(0.0);
  lead_lag2_.initialise(0.0);
  washout_.initialise(0.0);
  w_prev_ = 0.0;
  prev_ungated_ = !gated(vt0_pu);
  mean_excess_ = 0.0;
}

bool Ieeest::gated(double vt_pu) const {
  const bool gated_high = p_.vcu != 0.0 && vt_pu > p_.vcu;
  const bool gated_low = p_.vcl != 0.0 && vt_pu < p_.vcl;
  return gated_high || gated_low;
}

double Ieeest::step(double domega, double h, Rule rule, double vt_pu) {
  const double z0a = filter_.step(domega, h, rule);
  const double z0b = filter2_.step(z0a, h, rule);
  const double z1 = lead_lag1_.step(z0b, h, rule);
  const double z2 = lead_lag2_.step(z1, h, rule);
  const double w = washout_.step(z2, h, rule);
  const double limited = std::clamp(w, p_.lsmin, p_.lsmax);

  const bool ungated = !gated(vt_pu);
  mean_excess_ = rule == Rule::Trapezoidal && ungated && prev_ungated_
                     ? clamp_mean_excess(w_prev_, w, p_.lsmin, p_.lsmax)
                     : 0.0;
  w_prev_ = w;
  prev_ungated_ = ungated;
  return ungated ? limited : 0.0;
}

}  // namespace dommel::control
