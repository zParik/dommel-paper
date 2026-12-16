#include "devices/genrou_checks.hpp"

#include "dommel/errors.hpp"
#include "dommel/netlist.hpp"

#include "util/finite_checks.hpp"

#include <array>
#include <string>
#include <string_view>
#include <utility>

namespace dommel::devices {

namespace {

/// Every parameter's domain.
void check_domains(const GenrouParams& p, double sys_base_mva, const std::string& name) {
  const std::array<std::pair<double, std::string_view>, 15> positive = {{
      {p.mbase_mva, "mbase_mva"},
      {p.vbase_kv, "vbase_kv"},
      {p.f_hz, "f_hz"},
      {p.H, "H"},
      {p.Xd, "Xd"},
      {p.Xq, "Xq"},
      {p.Xdp, "Xdp"},
      {p.Xqp, "Xqp"},
      {p.Xdpp, "Xdpp"},
      {p.Xl, "Xl"},
      {p.Td0p, "Td0p"},
      {p.Td0pp, "Td0pp"},
      {p.Tq0p, "Tq0p"},
      {p.Tq0pp, "Tq0pp"},
      {sys_base_mva, "sys_base_mva"},
  }};
  for (const auto& [value, what] : positive) {
    util::check_positive_finite(value, name, what);
  }
  const std::array<std::pair<double, std::string_view>, 4> nonnegative = {{
      {p.D, "D"},
      {p.Ra, "Ra"},
      {p.S10, "S10"},
      {p.S12, "S12"},
  }};
  for (const auto& [value, what] : nonnegative) {
    util::check_nonnegative_finite(value, name, what);
  }
}

/// The orderings the rotor model needs and the saturation fit's condition.
void check_orderings(const GenrouParams& p, const std::string& name) {
  if (!(p.Xl < p.Xdpp && p.Xdpp <= p.Xdp && p.Xdp <= p.Xd)) {
    throw NetlistError(name + ": reactances must satisfy 0 < Xl < Xdpp <= Xdp <= Xd");
  }
  if (!(p.Xdpp <= p.Xqp && p.Xqp <= p.Xq)) {
    throw NetlistError(name + ": reactances must satisfy Xdpp <= Xqp <= Xq (Xq'' = Xd'')");
  }
  if (!(p.Td0pp < p.Td0p && p.Tq0pp < p.Tq0p)) {
    throw NetlistError(name + ": time constants must satisfy Td0pp < Td0p and Tq0pp < Tq0p");
  }
  if (p.S10 > 0.0 && p.S12 < 1.2 * p.S10) {
    throw NetlistError(name +
                       ": saturation needs S12 >= 1.2 S10 (quadratic Se = B (psi - A)^2 / psi "
                       "with A >= 0)");
  }
}

}  // namespace

void check_genrou_params(const GenrouParams& p, double sys_base_mva, const std::string& name) {
  check_domains(p, sys_base_mva, name);
  check_orderings(p, name);
}

}  // namespace dommel::devices
