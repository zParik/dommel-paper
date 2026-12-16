// pf::case_state and pf::check_case_state: a case's stored operating point
// as a solution, and its consistency with Dommel's network equations.

#include "dommel/errors.hpp"
#include "dommel/grid/case.hpp"
#include "dommel/pf/power_flow.hpp"

#include "pf/network.hpp"
#include "util/elementary.hpp"
#include "util/magnitude.hpp"
#include <Eigen/Core>
#include <Eigen/SparseCore>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <numbers>
#include <vector>

namespace dommel::pf {

namespace {

using detail::Complex;

constexpr double kDegToRad = std::numbers::pi / 180.0;

/// The case's own branch ratios, indexed like Case::branches.
std::vector<double> case_taps(const grid::Case& c) {
  std::vector<double> taps(c.branches.size());
  std::ranges::transform(c.branches, taps.begin(), [](const grid::Branch& b) { return b.tap; });
  return taps;
}

/// The stored complex bus voltages, indexed like Case::buses.
Eigen::VectorXcd stored_voltages(const grid::Case& c) {
  Eigen::VectorXcd v(static_cast<Eigen::Index>(c.buses.size()));
  for (std::size_t i = 0; i < c.buses.size(); ++i) {
    const grid::Bus& b = c.buses.at(i);
    v(static_cast<Eigen::Index>(i)) = util::polar(b.vm, b.va_deg * kDegToRad);
  }
  return v;
}

/// Whether generator `g` contributes to its bus: in service, at a bus that
/// is not isolated.
bool live(const grid::Case& c, const grid::Generator& g) {
  return g.in_service && c.buses.at(c.bus_index(g.bus)).type != grid::BusType::Isolated;
}

/// S_g - S_l(|V|) - V conj(Y V) at every bus; 0 at an isolated bus.
std::vector<Complex> residuals(const grid::Case& c, const Eigen::VectorXcd& v,
                               const detail::ComplexSparse& ybus) {
  const std::vector<detail::BusData> bus = detail::aggregate_buses(c);
  const Eigen::VectorXcd current = ybus * v;
  std::vector<Complex> r(c.buses.size());
  for (std::size_t i = 0; i < c.buses.size(); ++i) {
    if (c.buses.at(i).type == grid::BusType::Isolated) {
      continue;
    }
    const auto k = static_cast<Eigen::Index>(i);
    const detail::BusData& b = bus.at(i);
    const double vm = util::magnitude(v(k));
    const Complex load{detail::load_p(b, vm), detail::load_q(b, vm)};
    r.at(i) = Complex{b.pg, b.qg} - load - util::multiply(v(k), std::conj(current(k)));
  }
  return r;
}

/// pf::solve's unenforced-limit flag of a generator's own Q.
QLimit stored_q_limit(const grid::Generator& g) {
  if (g.qg > g.qmax) {
    return QLimit::AboveMax;
  }
  return g.qg < g.qmin ? QLimit::BelowMin : QLimit::Within;
}

/// The printed injections at each bus, in units of `PrintPrecision::
/// power_pu` (P and Q of every live generator and in-service load, the
/// load's current and admittance parts scaled by |V| and |V|^2), plus the
/// shunt term `shunt_pu` |V|^2 where the bus has a shunt.
std::vector<double> injection_rounding(const grid::Case& c, const Eigen::VectorXcd& v,
                                       const PrintPrecision& p) {
  std::vector<double> d(c.buses.size(), 0.0);
  for (const grid::Generator& g : c.generators) {
    if (live(c, g)) {
      d.at(c.bus_index(g.bus)) += 2.0 * p.power_pu;
    }
  }
  for (const grid::Load& l : c.loads) {
    if (l.in_service) {
      const std::size_t i = c.bus_index(l.bus);
      const double vm = util::magnitude(v(static_cast<Eigen::Index>(i)));
      d.at(i) += 2.0 * p.power_pu * (1.0 + vm + (vm * vm));
    }
  }
  for (std::size_t i = 0; i < c.buses.size(); ++i) {
    const grid::Bus& b = c.buses.at(i);
    if (b.gs != 0.0 || b.bs != 0.0) {
      d.at(i) += p.shunt_pu * util::norm2(v(static_cast<Eigen::Index>(i)));
    }
  }
  return d;
}

/// The bound b_i on the residual that the printed precision alone leaves at
/// each bus.
std::vector<double> residual_bounds(const grid::Case& c, const Eigen::VectorXcd& v,
                                    const detail::ComplexSparse& ybus, const PrintPrecision& p) {
  std::vector<double> b = injection_rounding(c, v, p);
  const Eigen::VectorXcd current = ybus * v;
  const double dtheta = p.va_deg * kDegToRad;
  for (Eigen::Index i = 0; i < ybus.outerSize(); ++i) {
    const double vi = util::magnitude(v(i));
    double off_v = 0.0;   // sum_{j != i} |Y_ij|
    double off_vv = 0.0;  // sum_{j != i} |Y_ij| |V_j|
    double all_vv = 0.0;  // sum_j |Y_ij| |V_j|
    double diag = 0.0;    // |Y_ii|
    for (detail::ComplexSparse::InnerIterator it(ybus, i); it; ++it) {
      const double y = util::magnitude(it.value());
      const double vj = util::magnitude(v(it.col()));
      all_vv += y * vj;
      if (it.col() == i) {
        diag = y;
      } else {
        off_v += y;
        off_vv += y * vj;
      }
    }
    const auto k = static_cast<std::size_t>(i);
    b.at(k) += ((util::magnitude(current(i)) + (vi * diag) + (vi * off_v)) * p.vm_pu) +
               (2.0 * vi * off_vv * dtheta) + (p.branch_rel * vi * all_vv);
  }
  return b;
}

}  // namespace

grid::Case case_with_stored_q(grid::Case c) {
  for (grid::Bus& b : c.buses) {
    if (b.type == grid::BusType::PV) {
      b.type = grid::BusType::PQ;
    }
  }
  for (grid::Generator& g : c.generators) {
    const grid::Bus& b = c.buses.at(c.bus_index(g.bus));
    if (b.type == grid::BusType::Slack) {
      g.vg = b.vm;
      g.reg_bus = 0;
      g.wind_mode = 0;
    }
  }
  return c;
}

std::vector<double> case_state_bounds(const grid::Case& c, const PrintPrecision& p) {
  grid::validate(c);
  return residual_bounds(c, stored_voltages(c), detail::build_ybus(c, case_taps(c)), p);
}

CaseStateCheck check_case_state(const grid::Case& c, const PrintPrecision& p) {
  grid::validate(c);
  const Eigen::VectorXcd v = stored_voltages(c);
  const detail::ComplexSparse ybus = detail::build_ybus(c, case_taps(c));
  CaseStateCheck out;
  for (const Complex& r : residuals(c, v, ybus)) {
    out.residual_pu.push_back(util::magnitude(r));
  }
  out.bound_pu = residual_bounds(c, v, ybus, p);
  Options options;
  options.flat_start = false;
  if (!c.tap_controls.empty()) {
    options.tap_adjustment = TapAdjustment::Lock;
  }
  out.held = solve(case_with_stored_q(c), options);
  return out;
}

Solution case_state(const grid::Case& c) {
  grid::validate(c);
  if (c.buses.empty()) {
    throw SolverError("case state: case has no buses");
  }
  Solution sol;
  for (const grid::Bus& b : c.buses) {
    sol.vm.push_back(b.vm);
    sol.va_rad.push_back(b.va_deg * kDegToRad);
  }
  for (const grid::Generator& g : c.generators) {
    const bool on = live(c, g);
    sol.p_gen.push_back(on ? g.pg : 0.0);
    sol.q_gen.push_back(on ? g.qg : 0.0);
    sol.q_limit.push_back(on ? stored_q_limit(g) : QLimit::Within);
  }
  sol.tap = case_taps(c);
  const Eigen::VectorXcd v = stored_voltages(c);
  for (std::size_t k = 0; k < c.branches.size(); ++k) {
    sol.flows.push_back(detail::branch_flow(c, c.branches.at(k), sol.tap.at(k), v));
  }
  for (const grid::TapControl& t : c.tap_controls) {
    const double vm = c.buses.at(c.bus_index(t.controlled_bus)).vm;
    const bool in_band = vm >= t.vm_lo && vm <= t.vm_hi;
    sol.tap_controls.push_back(TapControlResult{
        .status = in_band ? TapStatus::InBand : TapStatus::OutOfBand, .position = t.position0});
  }
  const std::vector<Complex> r = residuals(c, v, detail::build_ybus(c, sol.tap));
  for (const Complex& ri : r) {
    sol.max_mismatch = std::max({sol.max_mismatch, std::abs(ri.real()), std::abs(ri.imag())});
  }
  return sol;
}

}  // namespace dommel::pf
