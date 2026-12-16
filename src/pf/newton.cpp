// Polar Newton-Raphson AC power flow (MATPOWER conventions; see
// include/dommel/pf/power_flow.hpp for the branch/load/generator model).
//
// Unknowns (detail::Formulation): bus voltage angle theta at every bus of
// `angle_bus` (PV and PQ buses) and voltage magnitude Vm at every bus of
// `q_bus` (PQ buses); slack theta/Vm and PV Vm are boundary conditions,
// never unknowns. Mismatch: F = Sspec - Scalc(V), real part at every
// `angle_bus` bus, imaginary part at every `q_bus` bus, where Scalc = V .*
// conj(Ybus * V) and Sspec = Sgen - Sload(Vm) (loads are voltage dependent:
// constant power + constant current + constant admittance, see load_p).
// Each step solves J * dx = F for J = d(Scalc + Sload)/dx (restricted to
// the formulation's row and column sets) and updates theta/Vm by dx;
// converged when max(|F|) <= tolerance. The closed-form entries of J (see
// `accumulate_jacobian_row` below) are the textbook power-flow Jacobian,
// re-derived by direct differentiation of P_i/Q_i from the S_i = V_i *
// conj(sum_k Y_ik V_k) definition, plus the load terms on the diagonal, and
// checked end-to-end against a finite-difference Jacobian of the same
// nonlinear system, through the public solve() API since this code is
// internal.

#include "dommel/errors.hpp"

#include "pf/network.hpp"
#include "util/elementary.hpp"
#include "util/magnitude.hpp"
#include <Eigen/SparseLU>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <utility>
#include <vector>

namespace dommel::pf::detail {

namespace {

using RealSparse = Eigen::SparseMatrix<double, Eigen::ColMajor, int>;

void add_loads(const grid::Case& case_in, std::vector<BusData>& bus) {
  // Case::loads is the single authoritative load source (grid::Bus's doc
  // comment): Bus::pd/qd are an informational copy of the same MATPOWER/RAW
  // value the reader already turned into a Load, so folding them in here
  // too would double every load.
  for (const grid::Load& load : case_in.loads) {
    if (!load.in_service) {
      continue;
    }
    // Voltage-dependent: evaluated at the bus's iterated voltage magnitude
    // (documented on pf::solve).
    BusData& b = bus.at(case_in.bus_index(load.bus));
    b.pd += load.p;
    b.qd += load.q;
    b.pd_i += load.ip;
    b.qd_i += load.iq;
    b.pd_y += load.yp;
    b.qd_y += load.yq;
  }
}

void add_generators(const grid::Case& case_in, std::vector<BusData>& bus) {
  for (const grid::Generator& gen : case_in.generators) {
    if (!gen.in_service) {
      continue;
    }
    BusData& b = bus.at(case_in.bus_index(gen.bus));
    b.pg += gen.pg;
    b.qg += gen.qg;
    b.qmax += gen.qmax;
    b.qmin += gen.qmin;
    if (!b.has_gen) {
      b.vm_setpoint = gen.vg;
      b.has_gen = true;
    }
  }
  for (std::size_t i = 0; i < bus.size(); ++i) {
    if (!bus.at(i).has_gen &&
        (bus.at(i).type == grid::BusType::PV || bus.at(i).type == grid::BusType::Slack)) {
      bus.at(i).vm_setpoint = case_in.buses.at(i).vm;
    }
  }
}

Complex branch_series_y(const grid::Branch& br) {
  return util::divide(Complex(1.0, 0.0), Complex(br.r, br.x));
}

// V, computed complex bus injection S = V .* conj(Ybus * V), and the P/Q
// mismatch vector F = Sspec - Scalc restricted to the unknown rows
// (`angle_bus` real power, then `q_bus` reactive power, in that order).
struct IterationState {
  Eigen::VectorXcd v;
  Eigen::VectorXcd s;  // calculated injection
  Eigen::VectorXd f;   // mismatch
};

IterationState evaluate(const Problem& p, const ComplexSparse& ybus, const Eigen::VectorXd& vm,
                        const Eigen::VectorXd& va) {
  const auto n = static_cast<Eigen::Index>(vm.size());
  IterationState st;
  st.v.resize(n);
  for (Eigen::Index i = 0; i < n; ++i) {
    // Not std::polar: its precondition is rho >= 0, but a divergent
    // iteration (e.g. an infeasible case on its way to SolverError) can
    // overshoot Vm negative before max_iterations is reached, and this must
    // stay well-defined (and cheap) rather than trip that precondition.
    st.v(i) = vm(i) * Complex(util::cosine(va(i)), util::sine(va(i)));
  }
  st.s = st.v.cwiseProduct((ybus * st.v).conjugate());

  const auto nang = static_cast<Eigen::Index>(p.form.angle_bus.size());
  const auto nq = static_cast<Eigen::Index>(p.form.q_bus.size());
  st.f.resize(nang + nq);
  for (Eigen::Index r = 0; r < nang; ++r) {
    const auto i = static_cast<std::size_t>(p.form.angle_bus.at(static_cast<std::size_t>(r)));
    const double v = vm(static_cast<Eigen::Index>(i));
    st.f(r) = (p.bus.at(i).pg - load_p(p.bus.at(i), v)) - st.s(static_cast<Eigen::Index>(i)).real();
  }
  for (Eigen::Index r = 0; r < nq; ++r) {
    const auto i = static_cast<std::size_t>(p.form.q_bus.at(static_cast<std::size_t>(r)));
    const double v = vm(static_cast<Eigen::Index>(i));
    st.f(nang + r) =
        (p.form.q_gen.at(i) - load_q(p.bus.at(i), v)) - st.s(static_cast<Eigen::Index>(i)).imag();
  }
  return st;
}

// The derivatives of bus i's calculated injection (plus its load, on the
// diagonal) with respect to theta_k and Vm_k, for Ybus(i, k) = g + j b.
struct InjectionDerivatives {
  double dp_dtheta;
  double dp_dvm;
  double dq_dtheta;
  double dq_dvm;
};

InjectionDerivatives injection_derivatives(const BusData& bd, const Eigen::VectorXd& vm,
                                           const Eigen::VectorXd& va, Complex s_i, Complex y_ik,
                                           int i, int k) {
  const double g = y_ik.real();
  const double b = y_ik.imag();
  if (k == i) {
    const double pi = s_i.real();
    const double qi = s_i.imag();
    // The load's own voltage dependence adds to the diagonal Vm entries:
    // the mismatch is F = Sg - Sload(Vm) - Scalc, so the Newton matrix is
    // d(Scalc + Sload)/dx and dSload/dVm = (ip + 2 yp Vm) + j (iq + 2 yq
    // Vm).
    return {.dp_dtheta = -qi - (b * vm(i) * vm(i)),
            .dp_dvm = (pi / vm(i)) + (g * vm(i)) + bd.pd_i + (2.0 * bd.pd_y * vm(i)),
            .dq_dtheta = pi - (g * vm(i) * vm(i)),
            .dq_dvm = (qi / vm(i)) - (b * vm(i)) + bd.qd_i + (2.0 * bd.qd_y * vm(i))};
  }
  const double theta_ik = va(i) - va(k);
  const double c = util::cosine(theta_ik);
  const double sn = util::sine(theta_ik);
  return {.dp_dtheta = vm(i) * vm(k) * ((g * sn) - (b * c)),
          .dp_dvm = vm(i) * ((g * c) + (b * sn)),
          .dq_dtheta = -vm(i) * vm(k) * ((g * c) + (b * sn)),
          .dq_dvm = vm(i) * ((g * sn) - (b * c))};
}

// Adds row `i`'s contribution to J (dScalc/d[theta; Vm], restricted to the
// formulation's rows and columns) for every neighbour k with Ybus(i, k) != 0
// (including k == i). See the file header for the formulas' origin.
void accumulate_jacobian_row(const Problem& p, const ComplexSparse& ybus, const Eigen::VectorXd& vm,
                             const Eigen::VectorXd& va, const Eigen::VectorXcd& s, int i,
                             std::vector<Eigen::Triplet<double>>& triplets) {
  const auto nang = static_cast<int>(p.form.angle_bus.size());
  const int row_p = p.form.angle_index.at(static_cast<std::size_t>(i));  // -1 at the slack
  const int row_q = p.form.q_index.at(static_cast<std::size_t>(i));      // -1 at PV/slack
  const BusData& bd = p.bus.at(static_cast<std::size_t>(i));
  for (ComplexSparse::InnerIterator it(ybus, i); it; ++it) {
    const int k = static_cast<int>(it.col());
    const InjectionDerivatives d = injection_derivatives(bd, vm, va, s(i), it.value(), i, k);
    const int col_theta = p.form.angle_index.at(static_cast<std::size_t>(k));
    const int col_vm = p.form.q_index.at(static_cast<std::size_t>(k));
    if (row_p >= 0 && col_theta >= 0) {
      triplets.emplace_back(row_p, col_theta, d.dp_dtheta);
    }
    if (row_p >= 0 && col_vm >= 0) {
      triplets.emplace_back(row_p, nang + col_vm, d.dp_dvm);
    }
    if (row_q >= 0 && col_theta >= 0) {
      triplets.emplace_back(nang + row_q, col_theta, d.dq_dtheta);
    }
    if (row_q >= 0 && col_vm >= 0) {
      triplets.emplace_back(nang + row_q, nang + col_vm, d.dq_dvm);
    }
  }
}

// Adds dS_bus/dn = `ds` (one bus's share of a group column) at that bus's
// P and Q rows, where they exist.
void add_column_entry(const Formulation& form, std::size_t bus, int col, Complex ds,
                      std::vector<Eigen::Triplet<double>>& triplets) {
  const auto nang = static_cast<int>(form.angle_bus.size());
  const int row_p = form.angle_index.at(bus);
  const int row_q = form.q_index.at(bus);
  if (row_p >= 0) {
    triplets.emplace_back(row_p, col, ds.real());
  }
  if (row_q >= 0) {
    triplets.emplace_back(nang + row_q, col, ds.imag());
  }
}

// Adds group g's column dScalc/dn = sum_i sign_i step_i dS/dt_i at column
// `col` (the sensitivity's right-hand side), from the closed-form tap
// derivatives of the branch injections:
//   dS_f/dt = -(2/t) Vf conj(Yff Vf) - (1/t) Vf conj(Yfm Vm)
//   dS_m/dt = -(1/t) Vm conj(Ymf Vf)
void add_group_column(const grid::Case& c, const TapGroup& group, const std::vector<double>& taps,
                      const Eigen::VectorXcd& v, const Formulation& form, int col,
                      std::vector<Eigen::Triplet<double>>& triplets) {
  for (const TapMember& m : group.members) {
    const grid::Branch& br = c.branches.at(m.branch);
    const std::size_t f = c.bus_index(br.from);
    const std::size_t to = c.bus_index(br.to);
    const double t = taps.at(m.branch);
    const BranchEntries e = branch_entries(br, t);
    const Complex yff = e.yff;
    const Complex yfm = e.yft;
    const Complex vf = v(static_cast<Eigen::Index>(f));
    const Complex vm_to = v(static_cast<Eigen::Index>(to));
    const double dt_dn = static_cast<double>(m.sign) * m.step;
    const Complex ds_f =
        (-(2.0 / t) * vf * std::conj(yff * vf)) - ((1.0 / t) * vf * std::conj(yfm * vm_to));
    const Complex ds_m = -(1.0 / t) * vm_to * std::conj(yfm * vf);
    add_column_entry(form, f, col, dt_dn * ds_f, triplets);
    add_column_entry(form, to, col, dt_dn * ds_m, triplets);
  }
}

// The Jacobian of the formulation at a point.
RealSparse jacobian(const Problem& p, const ComplexSparse& ybus, const Eigen::VectorXd& vm,
                    const Eigen::VectorXd& va, const IterationState& st) {
  const auto n = static_cast<int>(vm.size());
  std::vector<Eigen::Triplet<double>> triplets;
  for (int i = 0; i < n; ++i) {
    accumulate_jacobian_row(p, ybus, vm, va, st.s, i, triplets);
  }
  const auto m = static_cast<Eigen::Index>(st.f.size());
  RealSparse jac(m, m);
  jac.setFromTriplets(triplets.begin(), triplets.end());
  jac.makeCompressed();
  return jac;
}

void factorize(const RealSparse& jac, Eigen::SparseLU<RealSparse>& lu) {
  lu.analyzePattern(jac);
  lu.factorize(jac);
  if (lu.info() != Eigen::Success) {
    throw SolverError("power flow: Newton-Raphson Jacobian factorization failed (singular case)");
  }
}

/// Applies the Newton update `dx` (angles, then magnitudes, in formulation
/// order) to `vm`/`va`.
void apply_newton_update(const Formulation& form, const Eigen::VectorXd& dx, Eigen::VectorXd& vm,
                         Eigen::VectorXd& va) {
  const auto nang = static_cast<Eigen::Index>(form.angle_bus.size());
  for (Eigen::Index r = 0; r < nang; ++r) {
    va(form.angle_bus.at(static_cast<std::size_t>(r))) += dx(r);
  }
  const auto nq = static_cast<Eigen::Index>(form.q_bus.size());
  for (Eigen::Index r = 0; r < nq; ++r) {
    vm(form.q_bus.at(static_cast<std::size_t>(r))) += dx(nang + r);
  }
}

}  // namespace

std::vector<BusData> aggregate_buses(const grid::Case& case_in) {
  std::vector<BusData> bus(case_in.buses.size());
  for (std::size_t i = 0; i < bus.size(); ++i) {
    bus.at(i).type = case_in.buses.at(i).type;
  }
  add_loads(case_in, bus);
  add_generators(case_in, bus);
  return bus;
}

double load_p(const BusData& b, double vm) {
  return b.pd + (b.pd_i * vm) + (b.pd_y * vm * vm);
}

double load_q(const BusData& b, double vm) {
  return b.qd + (b.qd_i * vm) + (b.qd_y * vm * vm);
}

double member_tap(const TapMember& m, int n) {
  if (n == 0) {
    return m.t0;
  }
  return m.tap_lo + (static_cast<double>(m.position0 + (m.sign * n)) * m.step);
}

Formulation make_formulation(const std::vector<BusData>& bus, const std::vector<QState>& q_state) {
  Formulation form;
  form.angle_index.assign(bus.size(), -1);
  form.q_index.assign(bus.size(), -1);
  form.q_gen.assign(bus.size(), 0.0);
  std::vector<int> pq;
  std::vector<int> limited;
  for (std::size_t i = 0; i < bus.size(); ++i) {
    form.q_gen.at(i) = bus.at(i).qg;
    if (bus.at(i).type == grid::BusType::PV) {
      form.angle_bus.push_back(static_cast<int>(i));
      if (q_state.at(i) != QState::Regulating) {
        limited.push_back(static_cast<int>(i));
        form.q_gen.at(i) = q_state.at(i) == QState::AtMax ? bus.at(i).qmax : bus.at(i).qmin;
      }
    } else if (bus.at(i).type == grid::BusType::PQ) {
      pq.push_back(static_cast<int>(i));
    }
  }
  form.angle_bus.insert(form.angle_bus.end(), pq.begin(), pq.end());
  form.q_bus = std::move(pq);
  form.q_bus.insert(form.q_bus.end(), limited.begin(), limited.end());
  for (std::size_t r = 0; r < form.angle_bus.size(); ++r) {
    form.angle_index.at(static_cast<std::size_t>(form.angle_bus.at(r))) = static_cast<int>(r);
  }
  for (std::size_t r = 0; r < form.q_bus.size(); ++r) {
    form.q_index.at(static_cast<std::size_t>(form.q_bus.at(r))) = static_cast<int>(r);
  }
  return form;
}

BranchEntries branch_entries(const grid::Branch& br, double tap) {
  const Complex y = branch_series_y(br);
  const Complex bc(0.0, br.b / 2.0);
  return {.yff = (y + bc) / (tap * tap), .yft = -y / tap, .ytf = -y / tap, .ytt = y + bc};
}

ComplexSparse build_ybus(const grid::Case& case_in, const std::vector<double>& taps) {
  const auto n = static_cast<Eigen::Index>(case_in.buses.size());
  std::vector<Eigen::Triplet<Complex>> triplets;
  triplets.reserve(case_in.buses.size() + (4 * case_in.branches.size()));

  for (std::size_t i = 0; i < case_in.buses.size(); ++i) {
    const grid::Bus& b = case_in.buses.at(i);
    if (b.gs != 0.0 || b.bs != 0.0) {
      triplets.emplace_back(static_cast<int>(i), static_cast<int>(i), Complex(b.gs, b.bs));
    }
  }

  for (std::size_t k = 0; k < case_in.branches.size(); ++k) {
    const grid::Branch& br = case_in.branches.at(k);
    if (!grid::branch_active(case_in, br)) {
      continue;
    }
    const auto i = static_cast<int>(case_in.bus_index(br.from));
    const auto m = static_cast<int>(case_in.bus_index(br.to));
    const BranchEntries e = branch_entries(br, taps.at(k));
    triplets.emplace_back(i, i, e.yff);
    triplets.emplace_back(i, m, e.yft);
    triplets.emplace_back(m, i, e.ytf);
    triplets.emplace_back(m, m, e.ytt);
  }

  ComplexSparse ybus(n, n);
  ybus.setFromTriplets(triplets.begin(), triplets.end());  // sums duplicates
  ybus.makeCompressed();
  return ybus;
}

NewtonResult iterate(const grid::Case& case_in, const Problem& problem, Eigen::VectorXd vm,
                     Eigen::VectorXd va, const Options& options) {
  const ComplexSparse ybus = build_ybus(case_in, problem.taps);
  IterationState st = evaluate(problem, ybus, vm, va);
  int iterations = 0;
  double max_mismatch = st.f.size() == 0 ? 0.0 : st.f.cwiseAbs().maxCoeff();
  while (max_mismatch > options.tolerance) {
    if (iterations >= options.max_iterations) {
      throw SolverError(std::format(
          "power flow: Newton-Raphson did not converge after {} iterations (max mismatch "
          "{:.3g} pu, tolerance {:.3g} pu)",
          iterations, max_mismatch, options.tolerance));
    }
    Eigen::SparseLU<RealSparse> lu;
    factorize(jacobian(problem, ybus, vm, va, st), lu);
    const Eigen::VectorXd dx = lu.solve(st.f);
    apply_newton_update(problem.form, dx, vm, va);
    ++iterations;
    st = evaluate(problem, ybus, vm, va);
    max_mismatch = st.f.cwiseAbs().maxCoeff();
  }
  return NewtonResult{.vm = std::move(vm),
                      .va = std::move(va),
                      .v = std::move(st.v),
                      .s = std::move(st.s),
                      .iterations = iterations,
                      .max_mismatch = max_mismatch};
}

double voltage_sensitivity(const grid::Case& case_in, const Problem& problem,
                           const NewtonResult& res, std::size_t g) {
  const TapGroup& group = problem.groups.at(g);
  const int col_v = problem.form.q_index.at(group.bus);
  if (col_v < 0) {
    return 0.0;
  }
  const ComplexSparse ybus = build_ybus(case_in, problem.taps);
  const IterationState st = evaluate(problem, ybus, res.vm, res.va);
  Eigen::SparseLU<RealSparse> lu;
  factorize(jacobian(problem, ybus, res.vm, res.va, st), lu);
  // dScalc/dn as a one-column matrix, then dx/dn = -J^-1 dScalc/dn.
  std::vector<Eigen::Triplet<double>> column;
  add_group_column(case_in, group, problem.taps, st.v, problem.form, 0, column);
  Eigen::VectorXd ds_dn = Eigen::VectorXd::Zero(st.f.size());
  for (const Eigen::Triplet<double>& e : column) {
    ds_dn(e.row()) += e.value();
  }
  const Eigen::VectorXd dx_dn = lu.solve(ds_dn);
  const auto nang = static_cast<Eigen::Index>(problem.form.angle_bus.size());
  return -dx_dn(nang + col_v);
}

BranchFlow branch_flow(const grid::Case& case_in, const grid::Branch& br, double tap,
                       const Eigen::VectorXcd& v) {
  if (!grid::branch_active(case_in, br)) {
    return {.pf = 0.0, .qf = 0.0, .pt = 0.0, .qt = 0.0};
  }
  const auto i = static_cast<Eigen::Index>(case_in.bus_index(br.from));
  const auto k = static_cast<Eigen::Index>(case_in.bus_index(br.to));
  const BranchEntries e = branch_entries(br, tap);
  const Complex vf = v(i);
  const Complex vt = v(k);
  const Complex if_ = (e.yff * vf) + (e.yft * vt);
  const Complex it = (e.ytf * vf) + (e.ytt * vt);
  const Complex sf = vf * std::conj(if_);
  const Complex st = vt * std::conj(it);
  return {.pf = sf.real(), .qf = sf.imag(), .pt = st.real(), .qt = st.imag()};
}

}  // namespace dommel::pf::detail
