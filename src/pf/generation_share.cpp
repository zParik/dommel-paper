// Splitting a bus's solved generation among its generators, after MATPOWER
// 8.1's lib/pfsoln.m (https://github.com/MATPOWER/matpower/blob/8.1/lib/pfsoln.m,
// tag 8.1 = commit 1a828c7; the line numbers below are that file's),
// reimplemented from the rule it states
// Which lists where this differs from MATPOWER and why).
// MATPOWER's own steps: Qg of the generators at PV and reference buses only
// (lines 40-54; generators at PQ buses keep their Qg), split in proportion
// to each generator's reactive range (lines 84-92), with equal shares at a
// bus whose range is below 10 eps Mvar (lines 94-101); Pg of the reference
// bus's first generator only, net of the others there (lines 104-114).

#include "pf/generation_share.hpp"

#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace dommel::pf::detail {

namespace {

// A bus whose total reactive range is below this many Mvar has none to
// share by: MATPOWER lib/pfsoln.m:95 at tag 8.1 (an absolute test in Mvar,
// `abs(Cg * (Qg_min - Qg_max)) < 10*eps`).
constexpr double kZeroRangeMvar = 10.0 * std::numeric_limits<double>::epsilon();

using GeneratorsByBus = std::vector<std::vector<std::size_t>>;

GeneratorsByBus generators_by_bus(const grid::Case& c) {
  GeneratorsByBus at(c.buses.size());
  for (std::size_t g = 0; g < c.generators.size(); ++g) {
    const grid::Generator& gen = c.generators.at(g);
    if (!gen.in_service) {
      continue;
    }
    const std::size_t i = c.bus_index(gen.bus);
    if (c.buses.at(i).type != grid::BusType::Isolated) {
      at.at(i).push_back(g);
    }
  }
  return at;
}

// Every generator but the first keeps its specified value; the first
// takes the rest of `total`.
void first_takes_rest(const std::vector<std::size_t>& gens, double total,
                      const std::vector<double>& spec, std::vector<double>& out) {
  double others = 0.0;
  for (std::size_t k = 1; k < gens.size(); ++k) {
    out.at(gens.at(k)) = spec.at(gens.at(k));
    others += spec.at(gens.at(k));
  }
  out.at(gens.front()) = total - others;
}

// Every generator at the same fraction of its own [qmin, qmax]; equal
// shares of the violation when the bus has no range.
void share_by_range(const grid::Case& c, const std::vector<std::size_t>& gens, double total,
                    std::vector<double>& out) {
  double qmin_sum = 0.0;
  double qmax_sum = 0.0;
  for (const std::size_t g : gens) {
    qmin_sum += c.generators.at(g).qmin;
    qmax_sum += c.generators.at(g).qmax;
  }
  const double range = qmax_sum - qmin_sum;
  if (std::abs(range) * c.base_mva < kZeroRangeMvar) {
    const double each = (total - qmin_sum) / static_cast<double>(gens.size());
    for (const std::size_t g : gens) {
      out.at(g) = c.generators.at(g).qmin + each;
    }
    return;
  }
  const double fraction = (total - qmin_sum) / range;
  for (const std::size_t g : gens) {
    const grid::Generator& gen = c.generators.at(g);
    out.at(g) = gen.qmin + (fraction * (gen.qmax - gen.qmin));
  }
}

}  // namespace

void share_generation(const grid::Case& c, const std::vector<double>& p_bus,
                      const std::vector<double>& q_bus, const std::vector<BusQ>& bus_q,
                      Solution& sol) {
  const std::size_t n = c.generators.size();
  sol.p_gen.assign(n, 0.0);
  sol.q_gen.assign(n, 0.0);
  std::vector<double> pg_spec(n);
  std::vector<double> qg_spec(n);
  for (std::size_t g = 0; g < n; ++g) {
    pg_spec.at(g) = c.generators.at(g).pg;
    qg_spec.at(g) = c.generators.at(g).qg;
  }
  const GeneratorsByBus at = generators_by_bus(c);
  for (std::size_t i = 0; i < at.size(); ++i) {
    const std::vector<std::size_t>& gens = at.at(i);
    if (gens.empty()) {
      continue;
    }
    if (gens.size() == 1) {
      sol.p_gen.at(gens.front()) = p_bus.at(i);
      sol.q_gen.at(gens.front()) = q_bus.at(i);
      continue;
    }
    first_takes_rest(gens, p_bus.at(i), pg_spec, sol.p_gen);
    if (bus_q.at(i) == BusQ::Free) {
      share_by_range(c, gens, q_bus.at(i), sol.q_gen);
    } else {
      first_takes_rest(gens, q_bus.at(i), qg_spec, sol.q_gen);
    }
  }
}

}  // namespace dommel::pf::detail
