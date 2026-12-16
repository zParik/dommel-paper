#pragma once

#include "dommel/grid/case.hpp"
#include "dommel/pf/power_flow.hpp"

#include <cstdint>

namespace dommel::pf::detail {

/// How a bus's reactive generation was determined by the solve: `Free` at
/// a PV or slack bus (the solve found it) or a bus held at its reactive
/// limit, `Fixed` at a PQ bus (the generators' own `qg`).
enum class BusQ : std::uint8_t { Free, Fixed };

/// Splits each bus's solved generation (`p_bus`/`q_bus`, per unit, indexed
/// like `Case::buses`) among the bus's in-service generators, after
/// MATPOWER 8.1's `pfsoln`:
/// every generator but the bus's first
/// keeps its specified `pg` and the first takes the rest of P; a `Free`
/// bus's Q puts every generator at the same fraction of its own [qmin,
/// qmax] (equal shares of the violation when the bus's range is below
/// 10 eps Mvar); at a `Fixed` bus every generator but the first keeps its
/// specified `qg` and the first takes the rest of Q. MATPOWER instead leaves
/// every generator at a PQ bus, and every non-reference generator's P, at
/// its specified value; the two differ by at most the solve's mismatch. A bus with one generator
/// gives it the bus totals unchanged. Generators at isolated buses and out-of-service generators
/// read zero. Writes `sol.p_gen`/`sol.q_gen`.
void share_generation(const grid::Case& c, const std::vector<double>& p_bus,
                      const std::vector<double>& q_bus, const std::vector<BusQ>& bus_q,
                      Solution& sol);

}  // namespace dommel::pf::detail
