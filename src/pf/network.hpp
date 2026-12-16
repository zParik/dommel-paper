#pragma once

// The Newton-Raphson core of pf::solve, shared by src/pf/newton.cpp (the
// iteration), src/pf/controls.cpp (tap groups and reactive limits) and
// src/pf/solve.cpp (the public entry point). Internal.

#include "dommel/grid/case.hpp"
#include "dommel/pf/power_flow.hpp"

#include <Eigen/SparseCore>

#include <complex>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace dommel::pf::detail {

using Complex = std::complex<double>;
using ComplexSparse = Eigen::SparseMatrix<Complex, Eigen::RowMajor, int>;

/// Per-bus data extracted from the case once, indexed like `Case::buses`.
struct BusData {
  grid::BusType type = grid::BusType::PQ;
  // In-service loads (Case::loads only) summed per ZIP component, pu at
  // 1 pu voltage: the bus load at magnitude v is pd + pd_i v + pd_y v^2
  // (and Q likewise) -- see load_p/load_q.
  double pd = 0.0;
  double qd = 0.0;
  double pd_i = 0.0;
  double qd_i = 0.0;
  double pd_y = 0.0;
  double qd_y = 0.0;
  double pg = 0.0;  // sum of in-service generator Pg/Qg at this bus, pu
  double qg = 0.0;
  double qmax = 0.0;  // sum of in-service generator qmax/qmin at this bus, pu
  double qmin = 0.0;
  bool has_gen = false;      // at least one in-service generator
  double vm_setpoint = 0.0;  // PV/slack only: first in-service generator's vg (or Bus::vm)
};

[[nodiscard]] std::vector<BusData> aggregate_buses(const grid::Case& case_in);

/// A bus's load P / Q at voltage magnitude `vm`: constant power + constant
/// current (proportional to vm) + constant admittance (to vm^2).
[[nodiscard]] double load_p(const BusData& b, double vm);
[[nodiscard]] double load_q(const BusData& b, double vm);

/// A PV bus's reactive state: regulating its
/// voltage, or held at its generators' summed upper or lower limit.
enum class QState : std::uint8_t { Regulating, AtMax, AtMin };

/// One transformer of a tap group:
/// its ratio at integer group shift n is `t0`
/// for n = 0 and `tap_lo + (position0 + sign n) step` otherwise; `sign` is
/// +1 when raising the ratio raises the controlled voltage (winding-1
/// side).
struct TapMember {
  std::size_t branch;
  std::size_t control;  // index into Case::tap_controls
  double t0;
  double tap_lo;
  double step;
  int position0;
  int sign;
};

/// The controls of one bus: its index, its band, the members and the shift
/// range [n_lo, n_hi] that keeps every member on its grid.
struct TapGroup {
  std::size_t bus;
  double vm_lo;
  double vm_hi;
  int n_lo;
  int n_hi;
  std::vector<TapMember> members;
};

[[nodiscard]] double member_tap(const TapMember& m, int n);

/// Which quantities the Newton system solves for. Every bus in `angle_bus`
/// has an angle unknown and a P row; every bus in `q_bus` has a Q row and a
/// magnitude unknown in the same slot. `angle_index`/`q_index` map a bus
/// index to its slot, or -1. `q_gen` is the reactive generation a Q row
/// holds the bus to.
struct Formulation {
  std::vector<int> angle_bus;
  std::vector<int> q_bus;
  std::vector<int> angle_index;
  std::vector<int> q_index;
  std::vector<double> q_gen;
};

/// PV buses then PQ buses (each in bus order) for the angles. For the Q
/// rows, PQ buses, then PV buses whose `q_state` (indexed like
/// `Case::buses`) is at a limit, held at that summed limit.
[[nodiscard]] Formulation make_formulation(const std::vector<BusData>& bus,
                                           const std::vector<QState>& q_state);

/// One solve's inputs besides the case: its per-bus data, the formulation,
/// the branch ratios (indexed like `Case::branches`) its Ybus uses, and the
/// tap groups (for the sensitivity dV/dn).
struct Problem {
  std::vector<BusData> bus;
  Formulation form;
  std::vector<double> taps;
  std::vector<TapGroup> groups;
};

/// The four Y-bus entries of one branch at ratio `tap` (MATPOWER's from-side
/// tap model, see power_flow.hpp): yff at (from, from), yft at (from, to),
/// ytf at (to, from), ytt at (to, to).
struct BranchEntries {
  Complex yff;
  Complex yft;
  Complex ytf;
  Complex ytt;
};

/// yff = (y + j b/2) / tap^2, yft = ytf = -y / tap, ytt = y + j b/2, with
/// y = 1 / (r + j x). The one place these are formed: build_ybus, branch_flow
/// and the RMS network's branch events all
/// call it, so a branch removed by an event takes out exactly what the
/// Y-bus held.
[[nodiscard]] BranchEntries branch_entries(const grid::Branch& br, double tap);

/// Bus admittance matrix of the active branches (branch_entries for branch
/// k at ratio `taps[k]`), plus the bus shunts.
[[nodiscard]] ComplexSparse build_ybus(const grid::Case& case_in, const std::vector<double>& taps);

/// The state of a converged (or last) Newton iterate.
struct NewtonResult {
  Eigen::VectorXd vm;
  Eigen::VectorXd va;
  Eigen::VectorXcd v;
  Eigen::VectorXcd s;  // calculated injection V .* conj(Ybus V)
  int iterations = 0;
  double max_mismatch = 0.0;
};

/// Newton steps from `vm`/`va` until the largest mismatch is within
/// `options.tolerance`, bounded by `options.max_iterations` (else
/// `SolverError`).
[[nodiscard]] NewtonResult iterate(const grid::Case& case_in, const Problem& problem,
                                   Eigen::VectorXd vm, Eigen::VectorXd va, const Options& options);

/// dV/dn of group `g`'s controlled bus at the converged state `res` of
/// `problem`, from the Jacobian and the closed-form tap derivatives;
/// 0 when that bus's
/// magnitude is not an unknown of the formulation.
[[nodiscard]] double voltage_sensitivity(const grid::Case& case_in, const Problem& problem,
                                         const NewtonResult& res, std::size_t g);

/// Branch `br`'s end flows at bus voltages `v` and ratio `tap`; zero for an
/// inactive branch.
[[nodiscard]] BranchFlow branch_flow(const grid::Case& case_in, const grid::Branch& br, double tap,
                                     const Eigen::VectorXcd& v);

}  // namespace dommel::pf::detail
