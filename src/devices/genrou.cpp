#include "devices/genrou.hpp"

#include "dommel/errors.hpp"
#include "dommel/netlist.hpp"

#include "cyber/bank.hpp"
#include "cyber/target.hpp"
#include "devices/store_lookup.hpp"
#include "devices/three_phase_math.hpp"
#include "devices/wecc_chain.hpp"
#include "emt/circuit.hpp"
#include "emt/device.hpp"
#include "emt/loop_network.hpp"
#include "util/elementary.hpp"
#include "util/magnitude.hpp"

#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <format>
#include <memory>
#include <numbers>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::devices {

namespace {

using cd = std::complex<double>;
using emt::detail::Rule;
using three_phase::phase_angles;
using three_phase::phase_rotation;
using three_phase::positive_sequence;
using three_phase::Vec3;

// Per-step code indexes three-element arrays with operator[] (fixed size 3,
// loop bounds 0..2), as the engine's own kernels do.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access,cppcoreguidelines-pro-bounds-constant-array-index)

/// Product of the symmetric circulant 3x3 matrix (self s, mutual m) with x.
Vec3 circulant(double s, double m, const Vec3& x) {
  const double sum = x[0] + x[1] + x[2];
  const double d = s - m;
  return {(d * x[0]) + (m * sum), (d * x[1]) + (m * sum), (d * x[2]) + (m * sum)};
}

/// Stator admittances at the trapezoidal steady-state frequency
/// s = j (2/h) tan_half: positive sequence y1 = (Ra + s L'')^-1 and the
/// circulant 3x3 (self, mutual) built with the zero-sequence (Ra + s L0)^-1.
struct StatorAdmittance {
  cd y1, self, mut;
};

/// Terminal voltage magnitude [pu]: the abc space-vector magnitude
/// sqrt(2/3 (va^2 + vb^2 + vc^2)) over the peak phase base `vpk` (the
/// Simulator's vt(<bus>) formula).
double terminal_vt(const Vec3& v, double vpk) {
  return std::sqrt((2.0 / 3.0) * ((v[0] * v[0]) + (v[1] * v[1]) + (v[2] * v[2]))) / vpk;
}

}  // namespace

GenrouStore::GenrouStore(std::vector<GenrouMachine> machines, double h,
                         const GenrouControlRecords& controls)
    : machines_(std::move(machines)), h_(h), hc_(h) {
  const std::size_t n = machines_.size();
  c_.resize(n);
  for (std::size_t m = 0; m < n; ++m) {
    c_[m] = constants_of(machines_[m], h);
  }
  s_.assign(n, State{});
  e_stamped_.assign(n, {});
  trips_.clear(n);
  taps_.clear(n);
  std::vector<ControlRecords> per_machine(n);
  attach_exciters_and_governors(controls, per_machine);
  attach_stabilisers(controls, per_machine);
  controls_.reserve(n);
  for (const ControlRecords& r : per_machine) {
    controls_.emplace_back(r.exciter, r.governor, r.stabiliser);
  }
}

GenrouStore::Constants GenrouStore::constants_of(const GenrouMachine& g, double h) {
  const auto circ = [](double v0, double v1, double& self, double& mut) {
    self = (v0 + (2.0 * v1)) / 3.0;
    mut = (v0 - v1) / 3.0;
  };
  const GenrouParams& p = g.p;
  Constants k;
  k.rotor = genrou::rotor_constants(p);
  k.vpk = std::sqrt(2.0 / 3.0) * p.vbase_kv * kVPerKv;
  k.s_mach = p.mbase_mva * kVaPerMva;
  k.s_sys = g.sys_base_mva * kVaPerMva;
  k.ipk = 2.0 * k.s_mach / (3.0 * k.vpk);
  const double zb = p.vbase_kv * p.vbase_kv / p.mbase_mva;
  k.ra = p.Ra * zb;
  k.l1 = p.Xdpp * zb / k.rotor.wb;
  k.l0 = p.Xl * zb / k.rotor.wb;
  const double x1 = 2.0 * k.l1 / h, x0 = 2.0 * k.l0 / h;
  const double g1 = 1.0 / (k.ra + x1), g0 = 1.0 / (k.ra + x0);
  circ(g0, g1, k.g_self, k.g_mut);
  circ(g0 * (x0 - k.ra), g1 * (x1 - k.ra), k.kt_self, k.kt_mut);
  circ(g0 * x0, g1 * x1, k.kb_self, k.kb_mut);
  return k;
}

std::size_t GenrouStore::control_machine(const std::string& machine, std::string_view role) const {
  const auto m = index_of(machine);
  if (!m) {
    throw NetlistError(std::string(role) + " for machine '" + machine +
                       "': no GENROU machine of that name");
  }
  return *m;
}

void GenrouStore::second_control(std::size_t m, std::string_view role) const {
  throw NetlistError(machines_[m].name + ": more than one " + std::string(role));
}

void GenrouStore::attach_exciters_and_governors(const GenrouControlRecords& controls,
                                                std::vector<ControlRecords>& per_machine) const {
  for (const auto& r : controls.sexs) {
    const std::size_t m = control_machine(r.machine, "SEXS exciter");
    if (per_machine[m].exciter) {
      second_control(m, "exciter");
    }
    per_machine[m].exciter = r.p;
  }
  const auto attach_governors = [&](const auto& records, std::string_view role) {
    for (const auto& r : records) {
      const std::size_t m = control_machine(r.machine, role);
      if (per_machine[m].governor) {
        second_control(m, "governor");
      }
      per_machine[m].governor = r.p;
    }
  };
  attach_governors(controls.gast, "GAST governor");
  attach_governors(controls.tgov1, "TGOV1 governor");
  attach_governors(controls.hygov, "HYGOV governor");
}

void GenrouStore::attach_stabilisers(const GenrouControlRecords& controls,
                                     std::vector<ControlRecords>& per_machine) const {
  for (const auto& r : controls.ieeest) {
    const std::size_t m = control_machine(r.machine, "IEEEST stabiliser");
    if (per_machine[m].stabiliser) {
      second_control(m, "stabiliser");
    }
    per_machine[m].stabiliser = r.p;
  }
}

namespace {

StatorAdmittance stator_admittance(double ra, double l1, double l0, double h, double tan_half) {
  const cd s{0.0, 2.0 / h * tan_half};
  const cd y1 = util::divide(cd{1.0, 0.0}, ra + (s * l1));
  const cd y0 = util::divide(cd{1.0, 0.0}, ra + (s * l0));
  return {.y1 = y1, .self = (y0 + (2.0 * y1)) / 3.0, .mut = (y0 - y1) / 3.0};
}

}  // namespace

void GenrouStore::collect_pattern(emt::detail::PatternBuilder& pb) {
  for (const auto& g : machines_) {
    pb.add_block(g.nodes);
  }
}

void GenrouStore::stamp(emt::detail::Circuit& c) {
  for (std::size_t m = 0; m < machines_.size(); ++m) {
    const auto& nd = machines_[m].nodes;
    for (std::size_t j = 0; j < 3; ++j) {
      for (std::size_t k = 0; k < 3; ++k) {
        emt::detail::add_value(c.values, emt::detail::find_slot(c.pattern, nd[j], nd[k]),
                               j == k ? c_[m].g_self : c_[m].g_mut);
      }
    }
  }
}

void GenrouStore::set_step(double h_s) {
  h_ = h_s;
  hc_ = h_s;
  for (std::size_t m = 0; m < machines_.size(); ++m) {
    c_[m] = constants_of(machines_[m], h_s);
  }
}

void GenrouStore::set_companion_step(double h_c_s) {
  hc_ = h_c_s;
  for (std::size_t m = 0; m < machines_.size(); ++m) {
    c_[m] = constants_of(machines_[m], h_c_s);
  }
}

void GenrouStore::connect_dc_paths(emt::detail::NodeUnionFind& uf) const {
  // Each phase reaches the grounded neutral through its winding and the EMF.
  for (const auto& g : machines_) {
    for (const int a : g.nodes) {
      uf.unite(a, ground);
    }
  }
}

void GenrouStore::loop_stamp(emt::detail::LoopStamp& s) const {
  // The stator's discrete admittance at
  // w, s = (2/h) (1 - w) / (1 + w) (at w = 0 the time-step stamp's g_self,
  // g_mut); the flux and rotor states are slow.
  const cd w = s.w();
  const cd sl = (2.0 / s.h_s()) * util::divide(1.0 - w, 1.0 + w);
  for (std::size_t m = 0; m < machines_.size(); ++m) {
    const Constants& k = c_[m];
    const cd y1 = util::divide(1.0, k.ra + (sl * k.l1));
    const cd y0 = util::divide(1.0, k.ra + (sl * k.l0));
    const cd self = (y0 + (2.0 * y1)) / 3.0;
    const cd mut = (y0 - y1) / 3.0;
    const auto& nd = machines_[m].nodes;
    for (std::size_t j = 0; j < 3; ++j) {
      for (std::size_t l = 0; l < 3; ++l) {
        s.add(nd[j], nd[l], j == l ? self : mut);
      }
    }
  }
}

void GenrouStore::loop_poles(double h_s, std::vector<emt::detail::RealPole>& out) const {
  // loop_stamp's y = 1 / (ra + (2 l / h) (1 - w) / (1 + w)); an inductance of
  // 0 leaves y = 1 / ra, which has no pole.
  for (const Constants& k : c_) {
    for (const auto& [l, rank] : {std::pair{k.l1, 2}, std::pair{k.l0, 1}}) {
      if (l > 0.0) {
        out.push_back({.z = emt::detail::series_rl_pole(k.ra, 2.0 * l / h_s), .rank = rank});
      }
    }
  }
}

cd GenrouStore::stamp_emf(std::size_t m, cd y1) const {
  const GenrouMachine& g = machines_[m];
  const Constants& k = c_[m];
  if (!g.v_init_pu) {
    throw NetlistError(g.name +
                       ": set_steady_state() needs the machine's power-flow terminal voltage "
                       "(add_genrou v_pf_pu) to fix its EMF");
  }
  const cd v = *g.v_init_pu * k.vpk;
  const cd i = std::conj(util::divide(g.s_init_pu_sys * k.s_sys, 1.5 * v));
  return v + util::divide(i, y1);
}

void GenrouStore::phasor_stamp(emt::detail::PhasorSystem& sys) {
  for (std::size_t m = 0; m < machines_.size(); ++m) {
    const GenrouMachine& g = machines_[m];
    const Constants& k = c_[m];
    three_phase::check_rated_frequency(g.name, "machine", g.p.f_hz, sys.frequency_hz);
    const auto y = stator_admittance(k.ra, k.l1, k.l0, hc_, sys.tan_half);
    const cd e = stamp_emf(m, y.y1);
    e_stamped_[m] = e;
    const auto& nd = g.nodes;
    for (std::size_t j = 0; j < 3; ++j) {
      for (std::size_t l = 0; l < 3; ++l) {
        sys.add(nd[j], nd[l], j == l ? y.self : y.mut);
      }
      // Y E for a positive-sequence E is y1 E.
      sys.inject(nd[j], y.y1 * e * phase_rotation(j));
    }
  }
  stamped_ = true;
}

std::vector<emt::detail::MachineTerminal> GenrouStore::machine_terminals(double tan_half) const {
  std::vector<emt::detail::MachineTerminal> out;
  out.reserve(machines_.size());
  for (std::size_t m = 0; m < machines_.size(); ++m) {
    const Constants& k = c_[m];
    const auto y = stator_admittance(k.ra, k.l1, k.l0, hc_, tan_half);
    out.push_back({.name = machines_[m].name,
                   .nodes = machines_[m].nodes,
                   .base_v = k.vpk,
                   .s_sys_va = k.s_sys,
                   .two_h_sys_s = k.rotor.two_h * k.s_mach / k.s_sys,
                   .e_v = stamp_emf(m, y.y1),
                   .y1_s = y.y1,
                   .rectified = controls_[m].has_exciter()});
  }
  return out;
}

void GenrouStore::set_rotor_steady_state(std::size_t m, cd e_pu, cd i_pu) {
  const genrou::RotorConstants& k = c_[m].rotor;
  State& st = s_[m];
  st.rotor = genrou::rotor_steady_state(
      k, e_pu, i_pu, genrou::saturation(k.sat, util::magnitude(e_pu)), machines_[m].name);
  st.psid_prev = st.rotor.psid;
  st.psiq_prev = st.rotor.psiq;
  st.w_prev = st.rotor.w;
  st.delta_prev = st.rotor.delta;
  st.psid_p = st.rotor.psid;
  st.psiq_p = st.rotor.psiq;
  const auto& f = st.rotor.f;
  const auto dpsi = genrou::subtransient_flux(k, f[0], f[1], f[2], f[3]);
  st.dpsid = dpsi.psid;
  st.dpsiq = dpsi.psiq;
  st.dpsid_prev = st.dpsid;
  st.dpsiq_prev = st.dpsiq;
  // The rest's inputs formed f and are the first slope's base.
  st.efd_f_pu = st.rotor.efd;
  st.pm_f_pu = st.rotor.pm;
  st.efd_b_pu = st.rotor.efd;
  st.pm_b_pu = st.rotor.pm;
}

void GenrouStore::initialise(const emt::detail::Circuit& /*c*/, const emt::detail::NodePhasors& p) {
  const bool from_stamp = stamped_;
  stamped_ = false;
  initialised_ = false;
  for (std::size_t m = 0; m < machines_.size(); ++m) {
    const GenrouMachine& g = machines_[m];
    const Constants& k = c_[m];
    State& st = s_[m];
    st = State{};  // zero state: de-energised at synchronous speed
    st.t_last = 0.0;
    st.t_prev = -h_;
    if (p.v.empty()) {
      initialise_controls(m, 0.0);
      continue;
    }
    three_phase::check_rated_frequency(g.name, "machine", g.p.f_hz, p.frequency_hz);
    const auto y = stator_admittance(k.ra, k.l1, k.l0, hc_, p.tan_half);
    const std::array<cd, 3> v = three_phase::gather_phasors(p.v, g.nodes);
    const cd v1 = positive_sequence(v);
    cd e1;
    if (from_stamp) {
      e1 = e_stamped_[m];
    } else {
      const cd s = g.s_init_pu_sys * k.s_sys;
      if (v1 == 0.0 && s != 0.0) {
        throw SolverError(g.name + ": zero terminal voltage with a nonzero power-flow output");
      }
      const cd i1 = v1 == 0.0 ? cd{} : std::conj(util::divide(s, 1.5 * v1));
      e1 = v1 + util::divide(i1, y.y1);
    }
    std::array<cd, 3> e{};
    std::array<cd, 3> i{};
    for (std::size_t j = 0; j < 3; ++j) {
      e[j] = e1 * phase_rotation(j);
    }
    for (std::size_t j = 0; j < 3; ++j) {
      for (std::size_t l = 0; l < 3; ++l) {
        i[j] += (j == l ? y.self : y.mut) * (e[l] - v[l]);
      }
    }
    set_rotor_steady_state(m, e1 / k.vpk, positive_sequence(i) / k.ipk);
    Vec3 vr{};
    for (std::size_t j = 0; j < 3; ++j) {
      st.i[j] = i[j].real();
      st.wv[j] = (e[j] - v[j]).real();
      st.e[j] = e[j].real();
      vr[j] = v[j].real();
    }
    set_probes_from_terminal(m, vr);
    st.pm_sys = st.rotor.pm * k.s_mach / k.s_sys;
    st.te_sys = st.pm_sys;  // the steady state's Te = Pm (rotor_steady_state)
    initialise_controls(m, terminal_vt(vr, k.vpk));
  }
  initialised_ = true;
}

void GenrouStore::inject(std::span<double> rhs, double t, Rule rule) {
  for (std::size_t m = 0; m < machines_.size(); ++m) {
    const Constants& k = c_[m];
    State& st = s_[m];
    if (st.tripped) {
      continue;  // injects nothing
    }
    const genrou::RotorState& r = st.rotor;
    double psid = r.psid, psiq = r.psiq, w = r.w, delta = r.delta;
    double dpsid = st.dpsid, dpsiq = st.dpsiq;
    if (rule != Rule::Initial) {
      // Linear extrapolation from the last two solves.
      const double frac = (t - st.t_last) / (st.t_last - st.t_prev);
      psid += (r.psid - st.psid_prev) * frac;
      psiq += (r.psiq - st.psiq_prev) * frac;
      w += (r.w - st.w_prev) * frac;
      delta += (r.delta - st.delta_prev) * frac;
      dpsid += (st.dpsid - st.dpsid_prev) * frac;
      dpsiq += (st.dpsiq - st.dpsiq_prev) * frac;
    }
    st.psid_p = psid;
    st.psiq_p = psiq;
    st.delta_p = delta;
    const double wb = k.rotor.wb;
    const double theta = (wb * t) + delta - (std::numbers::pi / 2.0);
    util::check_angle(machines_[m].name, "rotor frame angle w_b t + delta - pi / 2", theta, wb, t);
    const util::SinCos sc = util::sincos(theta);
    st.cos_t = sc.cos;
    st.sin_t = sc.sin;
    const auto ang = phase_angles(st.cos_t, st.sin_t);
    // Speed voltage plus the transformer voltage of the subtransient flux.
    const double ed = (-w * psiq) + (dpsid / wb);
    const double eq = (w * psid) + (dpsiq / wb);
    st.ed_p = ed;
    st.eq_p = eq;
    for (std::size_t j = 0; j < 3; ++j) {
      st.e[j] = k.vpk * ((ed * ang.cos[j]) - (eq * ang.sin[j]));
    }
    // Stator companion history (as a coupled inductance with series Ra).
    switch (rule) {
      case Rule::Trapezoidal: {
        const Vec3 gw = circulant(k.g_self, k.g_mut, st.wv);
        const Vec3 ki = circulant(k.kt_self, k.kt_mut, st.i);
        st.ih = {gw[0] + ki[0], gw[1] + ki[1], gw[2] + ki[2]};
        break;
      }
      case Rule::BackwardEulerHalf:
        st.ih = circulant(k.kb_self, k.kb_mut, st.i);
        break;
      case Rule::Initial: {
        const Vec3 gw = circulant(k.g_self, k.g_mut, st.wv);
        st.ih = {st.i[0] - gw[0], st.i[1] - gw[1], st.i[2] - gw[2]};
        break;
      }
    }
    const Vec3 ge = circulant(k.g_self, k.g_mut, st.e);
    const auto& nd = machines_[m].nodes;
    for (std::size_t j = 0; j < 3; ++j) {
      emt::detail::inject(rhs, nd[j], ge[j] + st.ih[j]);
    }
  }
}

void GenrouStore::set_probes_from_terminal(std::size_t m, const Vec3& v) {
  State& st = s_[m];
  const three_phase::InstantPower pq = three_phase::instantaneous_pq(v, st.i, c_[m].s_sys);
  st.pe = pq.p;
  st.qe = pq.q;
}

GenrouStore::StepInputs GenrouStore::step_inputs(std::size_t m, double dt) const {
  const genrou::RotorConstants& k = c_[m].rotor;
  const State& st = s_[m];
  const genrou::RotorState& r = st.rotor;
  const double dt_prev = st.t_last - st.t_prev;
  if (!(dt_prev > 0.0)) {
    throw SolverError(machines_[m].name + ": rotor step after a step of length " +
                      std::to_string(dt_prev) + " s; the input slope needs a positive one");
  }
  const double rho = dt / dt_prev;
  // The step starts from the inputs held
  // now (the controls' output of t_last, or a refresh's right limit) and ends
  // at their linear extrapolation; r.f, formed with the last step's end
  // inputs, is moved to the start inputs (f is affine in Efd through
  // Efd / T'd0 and in Pm through Pm / (2H w)).
  return {.efd_end_pu = r.efd + (rho * (r.efd - st.efd_b_pu)),
          .pm_end_pu = r.pm + (rho * (r.pm - st.pm_b_pu)),
          .f_eqp_pu_s = r.f[0] + ((r.efd - st.efd_f_pu) / k.td0p),
          .f_w_pu_s = r.f[4] + ((r.pm - st.pm_f_pu) / (r.w * k.two_h))};
}

void GenrouStore::require_frame_range(double t_end_s) const {
  // delta at t = 0 is a util::full_angle (or 0 from the zero state),
  // so |delta - pi / 2| <= 3 pi / 2.
  constexpr double kOffsetBoundRad = 1.5 * std::numbers::pi;
  for (std::size_t m = 0; m < machines_.size(); ++m) {
    util::require_angle_range(machines_[m].name, "rotor frame angle", c_[m].rotor.wb, t_end_s,
                              kOffsetBoundRad);
  }
}

/// util::radius of a machine quantity, its range error naming the machine
/// and the quantity: a value above 2^500 is a diverged run.
double GenrouStore::named_radius(std::size_t m, const char* what, double d, double q) const {
  try {
    return util::radius(d, q);
  } catch (const SolverError& e) {
    throw SolverError(machines_[m].name + ": the " + what + " (" + e.what() +
                      "; the network solution diverged)");
  }
}

void GenrouStore::update_rotor(std::size_t m, double dt, double id, double iq) {
  using genrou::Method;
  const genrou::RotorConstants& k = c_[m].rotor;
  State& st = s_[m];
  const genrou::RotorState& r = st.rotor;
  const StepInputs in = step_inputs(m, dt);
  // Saturation of the end point from the predicted psi'' (the one the solve
  // used); the start point's is inside r.f.
  const double se_p =
      genrou::saturation(k.sat, named_radius(m, "subtransient flux", st.psid_p, st.psiq_p));
  const auto xd_new = genrou::d_axis(k, id, in.efd_end_pu, st.psid_p * se_p)
                          .step(r.eqp, r.psikd, in.f_eqp_pu_s, r.f[1], dt, Method::Trapezoidal);
  const auto xq_new = genrou::q_axis(k, iq, st.psiq_p * se_p * k.ksat_q)
                          .step(r.edp, r.psikq, r.f[2], r.f[3], dt, Method::Trapezoidal);
  const auto psi = genrou::subtransient_flux(k, xd_new[0], xd_new[1], xq_new[0], xq_new[1]);
  const double te = genrou::electrical_torque(psi.psid, psi.psiq, id, iq);
  const auto sw =
      genrou::swing_step(k, r.w, in.f_w_pu_s, te, in.pm_end_pu, dt, Method::Trapezoidal);
  // The te probe: this end point's torque on the system base. At a steady
  // state it is pe plus the stator copper loss, te = pe + Ra_sys |i_sys|^2:
  // with w = 1 and d psi''/dt = 0 the EMF is j psi'' in the rotor frame, so
  // Re{E'' conj(I)} = psi''d iq - psi''q id = Te, and the trapezoidal
  // companion of Ra + L'' at a balanced sinusoid of w_b is V = E'' - (Ra +
  // j (2L''/h) tan(w_b h / 2)) I exactly, whose reactive part is orthogonal
  // to I.
  st.te_sys = te * c_[m].s_mach / c_[m].s_sys;
  genrou::RotorState next{.eqp = xd_new[0],
                          .psikd = xd_new[1],
                          .edp = xq_new[0],
                          .psikq = xq_new[1],
                          .w = sw.w_new,
                          .delta = r.delta + sw.delta_increment_rad,
                          .psid = psi.psid,
                          .psiq = psi.psiq,
                          .efd = r.efd,
                          .pm = r.pm};
  // Derivatives at the new point (its own saturation), formed with the step's
  // end inputs.
  genrou::RotorState at_end = next;
  at_end.efd = in.efd_end_pu;
  at_end.pm = in.pm_end_pu;
  next.f = genrou::rotor_derivatives(
      k, at_end, id, iq,
      genrou::saturation(k.sat, named_radius(m, "subtransient flux", next.psid, next.psiq)));
  st.efd_f_pu = in.efd_end_pu;
  st.pm_f_pu = in.pm_end_pu;
  st.efd_b_pu = r.efd;
  st.pm_b_pu = r.pm;
  st.psid_prev = r.psid;
  st.psiq_prev = r.psiq;
  st.w_prev = r.w;
  st.delta_prev = r.delta;
  st.rotor = next;
  st.dpsid_prev = st.dpsid;
  st.dpsiq_prev = st.dpsiq;
  const auto dpsi = genrou::subtransient_flux(k, next.f[0], next.f[1], next.f[2], next.f[3]);
  st.dpsid = dpsi.psid;
  st.dpsiq = dpsi.psiq;
}

void GenrouStore::update(std::span<const double> x, double t, Rule rule) {
  for (std::size_t m = 0; m < machines_.size(); ++m) {
    const Constants& k = c_[m];
    State& st = s_[m];
    if (st.tripped) {
      continue;  // frozen
    }
    const auto& nd = machines_[m].nodes;
    Vec3 v{};
    for (std::size_t j = 0; j < 3; ++j) {
      v[j] = emt::detail::at(x, nd[j]);
      st.wv[j] = st.e[j] - v[j];
    }
    const Vec3 gw = circulant(k.g_self, k.g_mut, st.wv);
    for (std::size_t j = 0; j < 3; ++j) {
      st.i[j] = gw[j] + st.ih[j];
    }
    set_probes_from_terminal(m, v);
    // Park transform of the stator current at the solve's own angle.
    const auto ang = phase_angles(st.cos_t, st.sin_t);
    const double scale = 2.0 / 3.0 / k.ipk;
    const double id =
        scale * ((ang.cos[0] * st.i[0]) + (ang.cos[1] * st.i[1]) + (ang.cos[2] * st.i[2]));
    const double iq =
        -scale * ((ang.sin[0] * st.i[0]) + (ang.sin[1] * st.i[1]) + (ang.sin[2] * st.i[2]));
    update_rotor(m, t - st.t_last, id, iq);
    // Controls on this solve's values; their outputs apply from the next.
    // The blocks take the full step h and halve it themselves under
    // BackwardEulerHalf (src/control/blocks.hpp).
    step_controls(m, terminal_vt(v, k.vpk), h_,
                  rule == Rule::BackwardEulerHalf ? control::Rule::BackwardEulerHalf
                                                  : control::Rule::Trapezoidal);
    if (st.event_hold) {
      // First solve after an event: the next prediction holds this solve's
      // derivative rather than extrapolating from the pre-event one.
      st.dpsid_prev = st.dpsid;
      st.dpsiq_prev = st.dpsiq;
      st.event_hold = false;
    }
    // Prediction error of the EMF phasor; e^{j(delta_p - delta)} to second
    // order (the angle error is tiny).
    const double ed_c = (-st.rotor.w * st.rotor.psiq) + (st.dpsid / k.rotor.wb);
    const double eq_c = (st.rotor.w * st.rotor.psid) + (st.dpsiq / k.rotor.wb);
    const double da = st.delta_p - st.rotor.delta;
    const double rc = 1.0 - (da * da / 2.0);
    st.pred_err = named_radius(m, "EMF prediction error", (st.ed_p * rc) - (st.eq_p * da) - ed_c,
                               (st.ed_p * da) + (st.eq_p * rc) - eq_c);
    st.t_prev = st.t_last;
    st.t_last = t;
  }
}

bool GenrouStore::probe(std::string_view kind, std::string_view name,
                        emt::detail::ProbeTarget& target) {
  const auto m = index_of(name);
  if (!m) {
    return false;
  }
  const State& st = s_[*m];
  return bind_probe(kGenrouProbeKinds,
                    {&st.rotor.w, &st.rotor.delta, &st.pe, &st.qe, &st.rotor.efd, &st.pm_sys,
                     &st.vt, &st.vs, &st.te_sys},
                    kind, target);
}

bool GenrouStore::has_probe_kind(std::string_view kind) const {
  return has_kind(kGenrouProbeKinds, kind);
}

void GenrouStore::set_pm(std::size_t m, double pm_pu) {
  State& st = s_.at(m);
  st.rotor.pm = pm_pu;
  st.pm_sys = pm_pu * c_.at(m).s_mach / c_.at(m).s_sys;
}

void GenrouStore::set_efd(std::size_t m, double efd_pu) {
  s_.at(m).rotor.efd = efd_pu;
}

std::vector<std::size_t> GenrouStore::event_steps(double h, std::size_t n_steps) {
  return trips_.snap(
      machines_.size(), [&](std::size_t m) { return machines_[m].trip_time; }, h, n_steps);
}

void GenrouStore::trip_at(std::size_t m, std::size_t k) {
  trips_.set(m, k, machines_.at(m).name);
}

void GenrouStore::on_event(std::size_t step) {
  for (std::size_t m = 0; m < machines_.size(); ++m) {
    State& st = s_[m];
    st.dpsid_prev = st.dpsid;
    st.dpsiq_prev = st.dpsiq;
    st.event_hold = true;
    if (trips_.due(m, step) && !st.tripped) {
      // Trip: no injection from here on, zero stator current, frozen states.
      st.tripped = true;
      st.i = {};
      st.ih = {};
      st.e = {};
      st.wv = {};
      st.pe = 0.0;
      st.qe = 0.0;
      st.te_sys = 0.0;
    }
  }
}

void GenrouStore::save_stage(std::size_t slot) {
  for (State& st : s_) {
    st.i_stage.at(slot) = st.i;
  }
}

void GenrouStore::restage(const emt::detail::StageWeights& w) {
  for (State& st : s_) {
    if (!st.tripped) {
      st.i = emt::detail::stage_start(st.i_stage, w);
    }
  }
}

void GenrouStore::inject_restage(std::span<double> rhs, double t) {
  for (std::size_t m = 0; m < machines_.size(); ++m) {
    if (!s_[m].tripped && t != s_[m].t_last) {
      throw SolverError(
          std::format("{}: a re-solve of the four-stage event step at t = {} s is "
                      "not at the pair's second solve, t = {} s",
                      machines_[m].name, t, s_[m].t_last));
    }
  }
  inject(rhs, t, Rule::BackwardEulerHalf);
}

void GenrouStore::update_restage(std::span<const double> x, double /*t*/) {
  for (std::size_t m = 0; m < machines_.size(); ++m) {
    const Constants& k = c_[m];
    State& st = s_[m];
    if (st.tripped) {
      continue;
    }
    const auto& nd = machines_[m].nodes;
    Vec3 v{};
    for (std::size_t j = 0; j < 3; ++j) {
      v[j] = emt::detail::at(x, nd[j]);
      st.wv[j] = st.e[j] - v[j];
    }
    const Vec3 gw = circulant(k.g_self, k.g_mut, st.wv);
    for (std::size_t j = 0; j < 3; ++j) {
      st.i[j] = gw[j] + st.ih[j];
    }
    set_probes_from_terminal(m, v);
  }
}

void GenrouStore::refresh_right_limit() {
  for (std::size_t m = 0; m < machines_.size(); ++m) {
    State& st = s_[m];
    if (st.tripped || !taps_.tapped(m)) {
      continue;
    }
    const double efd_left = st.rotor.efd;
    const double pm_left = st.rotor.pm;
    step_controls(m, st.vt, 0.0, control::Rule::Trapezoidal);
    // The next rotor step starts
    // from the right limit; its jump is no slope, so the slope's base moves
    // with it.
    st.efd_b_pu += st.rotor.efd - efd_left;
    st.pm_b_pu += st.rotor.pm - pm_left;
  }
}

void GenrouStore::initialise_controls(std::size_t m, double vt0) {
  State& st = s_[m];
  st.vt = vt0;
  st.vs = 0.0;
  controls_[m].initialise(vt0, st.rotor.efd, st.rotor.pm, machines_[m].name);
  st.x = controls_[m].signals_at_rest(vt0, st.rotor.efd);
}

void GenrouStore::step_controls(std::size_t m, double vt, double h_s, control::Rule rule) {
  State& st = s_[m];
  const GenrouControls::Outputs out =
      controls_[m].step(vt, st.rotor.w - 1.0, h_s, rule, st.rotor.efd, st.rotor.pm,
                        control::ClampMean::EndPoints, taps_.of(m));
  st.x = out.x;
  st.vt = vt;
  st.vs = out.vs_pu;
  st.rotor.efd = out.efd_pu;
  st.rotor.pm = out.pm_pu;
  st.pm_sys = st.rotor.pm * c_[m].s_mach / c_[m].s_sys;
}

std::optional<std::size_t> GenrouStore::index_of(std::string_view name) const {
  return index_by_name(machines_, name);
}

std::optional<std::size_t> GenrouStore::injector_bytes(const cyber::Params& p,
                                                       const cyber::Grid& g) const {
  const std::optional<std::size_t> m = index_of(p.device);
  if (!m) {
    return std::nullopt;
  }
  cyber::check_on_machine(p,
                          {.exciter = controls_[*m].has_exciter(),
                           .governor = controls_[*m].has_governor(),
                           .fastest_pole_s = controls_[*m].fastest_pole_s()},
                          g);
  return 0;
}

cyber::Binding GenrouStore::bind_injector(const cyber::Params& p, bool install) {
  const std::optional<std::size_t> m = index_of(p.device);
  if (!m || !initialised_ || !p.signal) {
    throw Error("perturbation '" + p.name + "': GenrouStore::bind_injector needs machine '" +
                p.device + "' initialised and a signal (call injector_bytes first)");
  }
  const auto i = static_cast<std::size_t>(cyber::machine_signal(*p.signal).value());
  return {.tap = install ? taps_.install(*m, i) : nullptr, .x = &s_[*m].x.at(i)};
}

void GenrouStore::clear_injectors() {
  taps_.clear(machines_.size());
}

void GenrouStore::set_input_external(std::size_t m, Input in) {
  if (m >= machines_.size()) {
    throw Error("set_input_external: no machine " + std::to_string(m) + " (the store has " +
                std::to_string(machines_.size()) + ")");
  }
  controls_[m].set_external(in);
}

double GenrouStore::vref(std::size_t m) const {
  return controls_.at(m).vref(machines_.at(m).name);
}

void GenrouStore::set_vref(std::size_t m, double vref_pu) {
  require_set_point(machines_.at(m).name, "set_vref()", vref_pu, "Vref", initialised_);
  controls_.at(m).set_vref(vref_pu, machines_.at(m).name);
}

double GenrouStore::pref(std::size_t m) const {
  return controls_.at(m).pref(machines_.at(m).name);
}

void GenrouStore::set_pref(std::size_t m, double pref_pu) {
  require_set_point(machines_.at(m).name, "set_pref()", pref_pu, "Pref", initialised_);
  controls_.at(m).set_pref(pref_pu, machines_.at(m).name);
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access,cppcoreguidelines-pro-bounds-constant-array-index)

std::unique_ptr<emt::detail::DeviceStore> make_genrou_store(const Netlist& net, double h) {
  if (net.genrou_machines().empty()) {
    return nullptr;
  }
  return std::make_unique<GenrouStore>(net.genrou_machines(), h,
                                       GenrouControlRecords{.sexs = net.sexs_exciters(),
                                                            .gast = net.gast_governors(),
                                                            .tgov1 = net.tgov1_governors(),
                                                            .hygov = net.hygov_governors(),
                                                            .ieeest = net.ieeest_stabilisers()});
}

}  // namespace dommel::devices
