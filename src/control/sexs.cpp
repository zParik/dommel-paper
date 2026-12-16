#include "control/sexs.hpp"

#include "dommel/errors.hpp"

#include <array>
#include <cmath>
#include <string>
#include <string_view>
#include <utility>

namespace dommel::control {

namespace {

/// Refuses a record before any block is built from it, naming the field:
/// every path to a Sexs (Netlist::add_sexs, the rt service's own copy of the
/// case record) gets the same loud check.
/// A NaN or infinite time constant would otherwise step NaN or freeze
/// its block, and a negative TR would fail inside an unnamed Lag.
const SexsParams& validated(const SexsParams& p) {
  const std::array<std::pair<double, std::string_view>, 5> values{
      {{p.ta_over_tb, "TA/TB"}, {p.tb, "TB"}, {p.k, "K"}, {p.te, "TE"}, {p.tr, "TR"}}};
  for (const auto& [value, name] : values) {
    if (!std::isfinite(value)) {
      throw dommel::NetlistError("SexsParams: " + std::string(name) + " must be finite, got " +
                                 std::to_string(value));
    }
  }
  if (std::isnan(p.emin) || std::isnan(p.emax)) {
    throw dommel::NetlistError("SexsParams: EMIN and EMAX must not be NaN");
  }
  if (p.k <= 0.0) {
    throw dommel::NetlistError("SexsParams: K must be > 0, got " + std::to_string(p.k));
  }
  if (p.tr < 0.0) {
    throw dommel::NetlistError("SexsParams: TR must be >= 0, got " + std::to_string(p.tr));
  }
  return p;
}

}  // namespace

Sexs::Sexs(const SexsParams& p)
    : p_(validated(p)),
      transducer_(1.0, p.tr),
      lead_lag_(p.ta_over_tb * p.tb, p.tb),
      lag_(p.k, p.te, p.emin, p.emax) {}

void Sexs::initialise(double vt0, double efd0) {
  if (efd0 < p_.emin || efd0 > p_.emax) {
    throw dommel::SolverError("Sexs::initialise: efd0=" + std::to_string(efd0) +
                              " outside [EMIN, EMAX] = [" + std::to_string(p_.emin) + ", " +
                              std::to_string(p_.emax) + "]");
  }
  vref_ = vt0 + (efd0 / p_.k);
  // The transducer at rest, Vt_m = Vt0, so the error is unchanged.
  transducer_.initialise(vt0);
  const double err0 = vref_ - vt0;
  lead_lag_.initialise(err0);
  lag_.initialise(err0);
}

double Sexs::step(double vt, double h, Rule rule, double vs, double vs_mean_excess,
                  double vref_offset) {
  // The transducer reads the (possibly tapped) Vt.
  const double vt_m = transducer_.step(vt, h, rule);
  const double err = with_offset(vref_, vref_offset) - vt_m + vs;
  // Vs's mean excess is the error's (Vref and Vt are smooth); the
  // lead-lag's output carries it scaled by its feedthrough.
  const double z = lead_lag_.step(err, h, rule, vs_mean_excess);
  return lag_.step(z, h, rule, lead_lag_.feedthrough() * vs_mean_excess);
}

}  // namespace dommel::control
