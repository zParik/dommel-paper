#include "rms/genrou_rms.hpp"

#include "dommel/errors.hpp"

#include "cyber/target.hpp"
#include "devices/genrou_checks.hpp"
#include "devices/wecc_chain.hpp"
#include "emt/grid_time.hpp"
#include "rms/dc_network.hpp"
#include "util/arctangent.hpp"
#include "util/elementary.hpp"
#include "util/finite_checks.hpp"
#include "util/held_bytes.hpp"
#include "util/index.hpp"
#include "util/magnitude.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <format>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::rms::detail {

namespace {

using cd = std::complex<double>;
using devices::genrou::Axis;
using devices::genrou::Method;
using devices::genrou::RotorConstants;
using devices::genrou::RotorState;
using devices::genrou::SubtransientFlux;
using devices::genrou::SwingWeights;

/// e^{-j(delta - pi/2)} = j e^{-j delta}: the factor that takes a network
/// phasor to x_d + j x_q; its conjugate takes d-q back.
cd to_rotor_frame(double delta_rad) {
  return util::multiply(cd{0.0, 1.0}, util::polar(1.0, -delta_rad));
}

/// The quantities the inner iteration runs on:
/// the end-point speed,
/// angle, inputs, and the saturation terms psi''d Se and psi''q Se ksat_q
/// of the end-point flux (the d- and q-axis `sat` arguments of the shared
/// rotor functions).
struct Iterate {
  double w_pu, delta_rad, efd_pu, pm_pu, sat_d_pu, sat_q_pu;
};

/// What one pass computes from an Iterate: the next Iterate and the
/// candidate states behind it.
struct Pass {
  Iterate next;
  std::array<double, 2> xd;  // E'q, psi_kd
  std::array<double, 2> xq;  // E'd, psi_kq
  SubtransientFlux psi;
  double id, iq;
  double te_pu;  // Te of psi and (id, iq)
  double tm_pu;  // Pm / w - D (w - 1) at the end point, as the swing step took it
  /// The stator DC torque impulse J at this end point [pu torque s]:
  /// the swing step took Te + J / k; 0 without a DC.
  double j_pu_s;
  devices::GenrouControls controls;
  devices::GenrouControls::Signals x;  // the controls' signals before their taps
  double vs;
  /// Se at |psi''| = util::magnitude(psi) (the next iterate's saturation
  /// terms and, for the accepted pass, the stored derivative's).
  double se;
};

Iterate inner_start(const RotorConstants& k, const RotorState& r, double dt_s) {
  const double se = devices::genrou::saturation(k.sat, util::magnitude({r.psid, r.psiq}));
  return {.w_pu = r.w,
          .delta_rad = r.delta + (dt_s * k.wb * (r.w - 1.0)),
          .efd_pu = r.efd,
          .pm_pu = r.pm,
          .sat_d_pu = r.psid * se,
          .sat_q_pu = r.psiq * se * k.ksat_q};
}

/// The flux step as an affine map of the axis current:
/// psi''d = alpha_d + beta_d id,
/// psi''q = alpha_q + beta_q iq. `alpha` is the step at zero current;
/// `beta` (the rule's, genrou_rms_step_rule) is the step of an axis whose r
/// is dr/di (d_axis at id = 1 with Efd = sat = 0, q_axis at iq = 1 with sat
/// = 0: both exact, every other term of r being zero) from the zero state
/// with zero f, so no difference of two near-equal steps is formed. Exact
/// in exact arithmetic because Axis::step is affine in (x, f, r).
struct AffineFlux {
  SubtransientFlux alpha, beta;
};

AffineFlux axis_affine_form(const RotorConstants& k, const RotorState& r, const Iterate& it,
                            const GenrouRmsStepRule& rule) {
  const auto pd = devices::genrou::d_axis(k, 0.0, it.efd_pu, it.sat_d_pu)
                      .step(r.eqp, r.psikd, r.f[0], r.f[1], rule.dt_s, rule.m);
  const auto pq = devices::genrou::q_axis(k, 0.0, it.sat_q_pu)
                      .step(r.edp, r.psikq, r.f[2], r.f[3], rule.dt_s, rule.m);
  return {.alpha = devices::genrou::subtransient_flux(k, pd[0], pd[1], pq[0], pq[1]),
          .beta = rule.beta};
}

/// The current of one pass: the stator equation in the rotor frame
/// with the affine flux map substituted, two real linear
/// equations in (id, iq), by Cramer's rule:
///   [ Ra,             -X'' + w beta_q ] [id] = [ -w alpha_q - v_d ]
///   [ X'' - w beta_d,  Ra            ] [iq]   [  w alpha_d - v_q ].
std::pair<double, double> stator_current(const GenrouRmsConstants& k, const AffineFlux& af,
                                         double w, cd v_dq) {
  const double xpp = k.rotor.xpp;
  const double a11 = k.ra_pu, a12 = -xpp + (w * af.beta.psiq);
  const double a21 = xpp - (w * af.beta.psid), a22 = k.ra_pu;
  const double b1 = (-w * af.alpha.psiq) - v_dq.real();
  const double b2 = (w * af.alpha.psid) - v_dq.imag();
  const double det = (a11 * a22) - (a12 * a21);
  return {((b1 * a22) - (a12 * b2)) / det, ((a11 * b2) - (a21 * b1)) / det};
}

/// The step `h_s` and rule the GENROU control blocks take for a solve over
/// dt_s under `m`: the blocks halve the step they are given under
/// control::Rule::BackwardEulerHalf (src/control/blocks.hpp, the EMT
/// engine's CDA half step of h/2 from h), so a backward-Euler solve over
/// dt_s hands them 2 dt_s with that rule; the trapezoidal solve hands them
/// dt_s with control::Rule::Trapezoidal.
struct ControlStep {
  double h_s;
  control::Rule rule;
};

ControlStep control_step(double dt_s, Method m) {
  if (m == Method::Trapezoidal) {
    return {.h_s = dt_s, .rule = control::Rule::Trapezoidal};
  }
  return {.h_s = 2.0 * dt_s, .rule = control::Rule::BackwardEulerHalf};
}

/// One pass of the inner iteration from the iterate `it`: the
/// stator solve gives the current, the affine map at that current the fluxes, then Te, the swing
/// step with the iterate's Pm as the end-point input, the controls (a copy of the t_n state) with
/// |V| and the new speed under the signal taps `taps`, and the saturation
/// at the new |psi''|.
Pass inner_pass(const GenrouRmsConstants& k, const GenrouRmsState& s, const Iterate& it, cd v_pu,
                const GenrouRmsStepRule& rule, std::span<const cyber::Tap> taps) {
  const RotorConstants& rk = k.rotor;
  const RotorState& r = s.rotor;
  const double dt_s = rule.dt_s;
  const Method m = rule.m;
  const AffineFlux af = axis_affine_form(rk, r, it, rule);
  const cd rot = to_rotor_frame(it.delta_rad);
  const auto [id, iq] = stator_current(k, af, it.w_pu, util::multiply(v_pu, rot));
  Pass p{.next = {},
         .xd = devices::genrou::d_axis(rk, id, it.efd_pu, it.sat_d_pu)
                   .step(r.eqp, r.psikd, r.f[0], r.f[1], dt_s, m),
         .xq = devices::genrou::q_axis(rk, iq, it.sat_q_pu)
                   .step(r.edp, r.psikq, r.f[2], r.f[3], dt_s, m),
         .psi = {},
         .id = id,
         .iq = iq,
         .te_pu = 0.0,
         .tm_pu = 0.0,
         .j_pu_s = 0.0,
         .controls = s.controls,
         .x = {},
         .vs = 0.0,
         .se = 0.0};
  p.psi = devices::genrou::subtransient_flux(rk, p.xd[0], p.xd[1], p.xq[0], p.xq[1]);
  p.te_pu = devices::genrou::electrical_torque(p.psi.psid, p.psi.psiq, id, iq);
  // The swing step subtracts J exactly through Te + J / k.
  double te_swing = p.te_pu;
  if (rule.dc.active) {
    const cd frame = std::conj(rot);
    p.j_pu_s = dc_torque_integral(rule.dc, util::multiply(cd{p.psi.psid, p.psi.psiq}, frame),
                                  util::multiply(cd{id, iq}, frame), frame);
    te_swing += p.j_pu_s / devices::genrou::swing_weights(rk, dt_s, m).k;
  }
  const auto sw = devices::genrou::swing_step(rk, r.w, r.f[4], te_swing, it.pm_pu, dt_s, m);
  p.tm_pu = (it.pm_pu / sw.w_new) - (rk.d * (sw.w_new - 1.0));
  const ControlStep cs = control_step(dt_s, m);
  // ClampMean::Exact: the exact step mean of a clamped control output.
  const devices::GenrouControls::Outputs out =
      p.controls.step(util::magnitude(v_pu), sw.w_new - 1.0, cs.h_s, cs.rule, r.efd, r.pm,
                      control::ClampMean::Exact, taps);
  p.x = out.x;
  p.vs = out.vs_pu;
  const double se = devices::genrou::saturation(rk.sat, util::magnitude({p.psi.psid, p.psi.psiq}));
  p.se = se;
  p.next = {.w_pu = sw.w_new,
            .delta_rad = r.delta + sw.delta_increment_rad,
            .efd_pu = out.efd_pu,
            .pm_pu = out.pm_pu,
            .sat_d_pu = p.psi.psid * se,
            .sat_q_pu = p.psi.psiq * se * rk.ksat_q};
  return p;
}

/// Every change of the iterate at most kInnerTolPu (a non-finite change
/// fails the test, so a diverged loop reaches the cap and its error).
bool inner_converged(const Iterate& a, const Iterate& b) {
  const auto within = [](double x, double y) { return std::abs(x - y) <= kInnerTolPu; };
  return within(a.w_pu, b.w_pu) && within(a.delta_rad, b.delta_rad) && within(a.efd_pu, b.efd_pu) &&
         within(a.pm_pu, b.pm_pu) && within(a.sat_d_pu, b.sat_d_pu) &&
         within(a.sat_q_pu, b.sat_q_pu);
}

[[noreturn]] void inner_failure(std::string_view name, const Iterate& a, const Iterate& b,
                                cd v_pu) {
  throw SolverError(std::format(
      "{}: the implicit rotor step did not converge in {} passes at V = {:.6g} pu, {:.4g} rad "
      "(|dw| {:.3g}, |ddelta| {:.3g} rad, |dEfd| {:.3g}, |dPm| {:.3g})",
      name, kMaxInnerIterations, util::magnitude(v_pu), util::full_angle(v_pu.imag(), v_pu.real()),
      std::abs(b.w_pu - a.w_pu), std::abs(b.delta_rad - a.delta_rad), std::abs(b.efd_pu - a.efd_pu),
      std::abs(b.pm_pu - a.pm_pu)));
}

/// y_m E'' of rotor state `r` with `from_dq` = e^{j(delta -
/// pi/2)} of its angle, E'' = (e''d + j e''q) from_dq.
cd norton_injection(const GenrouRmsConstants& k, const RotorState& r, cd from_dq) {
  const cd e_dq{-r.w * r.psiq, r.w * r.psid};
  return util::multiply(util::multiply(stator_admittance_sys_pu(k), e_dq), from_dq);
}

/// The step means of kGenrouRmsStepMeanKinds for the step from `s` under
/// `m` whose end point is the pass `p` [pu torque, system base], and
/// whether an event step's half step stays open.
/// swing_step's quadratic is
/// 2H (w_new - w_n) = k_f 2H f_n + k (Pm_end / w_new - Te - D (w_new - 1))
/// (genrou_rotor.hpp), with 2H f_n the start point's Pm / w - Te - D (w -
/// 1) on the trapezoidal rule (k_f = k = dt/2) and k_f = 0, k = dt on
/// backward Euler: so the trapezoidal step's means are those of the end
/// points, a half step's its end point's, and the two half steps of an
/// event step (dt = h/2 each) average to the grid step's.
/// With the stator DC offset the swing step subtracted J as well,
/// so its mean J / dt joins te_sw on each solve and is te_st alone.
struct StepMeans {
  double te_sys_pu, pm_sys_pu, te_st_sys_pu;
  bool half_step_open;
};

StepMeans step_means(const GenrouRmsConstants& k, const GenrouRmsState& s, const Pass& p,
                     const GenrouRmsStepRule& rule) {
  const double te_end = p.te_pu * k.base_ratio;
  const double tm_end = p.tm_pu * k.base_ratio;
  const bool dc = rule.dc.active;
  const double j = dc ? (p.j_pu_s / rule.dt_s) * k.base_ratio : 0.0;
  if (rule.m == Method::Trapezoidal) {
    const RotorState& r = s.rotor;
    const double tm_start = ((r.pm / r.w) - (k.rotor.d * (r.w - 1.0))) * k.base_ratio;
    const double te = (s.te_sys_pu + te_end) / 2.0;
    return {.te_sys_pu = dc ? te + j : te,
            .pm_sys_pu = (tm_start + tm_end) / 2.0,
            .te_st_sys_pu = j,
            .half_step_open = false};
  }
  if (!s.half_step_open) {
    return {.te_sys_pu = dc ? te_end + j : te_end,
            .pm_sys_pu = tm_end,
            .te_st_sys_pu = j,
            .half_step_open = true};
  }
  return {.te_sys_pu = (s.te_sw_sys_pu + (dc ? te_end + j : te_end)) / 2.0,
          .pm_sys_pu = (s.pm_sw_sys_pu + tm_end) / 2.0,
          .te_st_sys_pu = dc ? (s.te_st_sys_pu + j) / 2.0 : 0.0,
          .half_step_open = false};
}

/// The accepted state from the converged pass: the derivatives at the new
/// point (with the pass's own Se, whose psi'' is the new point's), the
/// current back in the network frame (x = (x_d + j x_q)
/// e^{j(delta - pi/2)}), the terminal power on the system base, and the
/// Norton injection with the same frame factor. The te probe is the pass's
/// Te on the system base; the stator equation gives P = w Te - Ra |I|^2 at
/// every accepted state (to the inner tolerance), so at a steady state, w = 1,
/// te = pe + Ra_sys |I_sys|^2. The
/// property is checked by the GENROU Te test of the RMS suite.
GenrouRmsCandidate finish_step(const GenrouRmsConstants& k, const GenrouRmsState& s, const Pass& p,
                               const GenrouRmsStepRule& rule, cd v_pu, int passes) {
  RotorState next{.eqp = p.xd[0],
                  .psikd = p.xd[1],
                  .edp = p.xq[0],
                  .psikq = p.xq[1],
                  .w = p.next.w_pu,
                  .delta = p.next.delta_rad,
                  .psid = p.psi.psid,
                  .psiq = p.psi.psiq,
                  .efd = p.next.efd_pu,
                  .pm = p.next.pm_pu,
                  .f = {}};
  next.f = devices::genrou::rotor_derivatives(k.rotor, next, p.id, p.iq, p.se);
  const cd from_dq = std::conj(to_rotor_frame(next.delta));
  const cd i_pu = util::multiply(cd{p.id, p.iq}, from_dq);
  const cd s_mach = util::multiply(v_pu, std::conj(i_pu));
  const StepMeans means = step_means(k, s, p, rule);
  return {.state = {.rotor = next,
                    .controls = p.controls,
                    .x = p.x,
                    .vt_pu = util::magnitude(v_pu),
                    .vs_pu = p.vs,
                    .i_pu = i_pu,
                    .pe_pu = s_mach.real() * k.base_ratio,
                    .qe_pu = s_mach.imag() * k.base_ratio,
                    .pm_sys_pu = next.pm * k.base_ratio,
                    .te_sys_pu = p.te_pu * k.base_ratio,
                    .te_sw_sys_pu = means.te_sys_pu,
                    .pm_sw_sys_pu = means.pm_sys_pu,
                    .te_st_sys_pu = means.te_st_sys_pu,
                    .idc_pu = s.idc_pu,
                    .half_step_open = means.half_step_open,
                    .tripped = false,
                    .passes = passes},
          .i_sys_pu = norton_injection(k, next, from_dq),
          .frame = from_dq};
}

/// A real 2 x 2 matrix [[a, b], [c, d]] and a real 2-vector, for the
/// partial analytic block.
struct Mat2 {
  double a, b, c, d;
};
struct Vec2 {
  double x, y;
};

Mat2 mul(const Mat2& m, const Mat2& n) {
  return {.a = (m.a * n.a) + (m.b * n.c),
          .b = (m.a * n.b) + (m.b * n.d),
          .c = (m.c * n.a) + (m.d * n.c),
          .d = (m.c * n.b) + (m.d * n.d)};
}

Vec2 mul(const Mat2& m, Vec2 v) {
  return {.x = (m.a * v.x) + (m.b * v.y), .y = (m.c * v.x) + (m.d * v.y)};
}

/// The real matrix of a multiplication by `z`.
Mat2 times(cd z) {
  return {.a = z.real(), .b = -z.imag(), .c = z.imag(), .d = z.real()};
}

/// d w_new / d Te of swing_step's quadratic qa w^2 - qb w - (k / 2H) Pm = 0
/// (its weights `sw`) at its root `w`, Pm held: qb holds -(k / 2H) Te, so
/// (2 qa w - qb) dw = -(k / 2H) w dTe, and 2 qa w - qb = qa w + (k / 2H) Pm
/// / w at the root.
double swing_gain(const SwingWeights& sw, double w, double pm_pu) {
  return -(sw.k2h * w) / ((sw.qa * w) + (sw.k2h * pm_pu / w));
}

using util::norm2;

/// Whether `rule` is the rule of a step of `dt_s` under `m` (false for the
/// NaN step a store's rules start with).
bool same_step(const GenrouRmsStepRule& rule, double dt_s, Method m) {
  return rule.dt_s == dt_s && rule.m == m;
}

}  // namespace

GenrouRmsConstants genrou_rms_constants(const GenrouParams& p, double sys_base_mva) {
  GenrouRmsConstants k{.rotor = devices::genrou::rotor_constants(p),
                       .ra_pu = p.Ra,
                       .base_ratio = p.mbase_mva / sys_base_mva,
                       .y_m_sys_pu = {}};
  // base_ratio / (Ra + j X'') as base_ratio (Ra - j X'') / (Ra^2 + X''^2),
  // real operations only: the complex
  // quotient went through the C runtime's division, whose result is not the
  // same on every platform, and ran three times per machine per Newton
  // iteration.
  const double z2 = (k.ra_pu * k.ra_pu) + (k.rotor.xpp * k.rotor.xpp);
  k.y_m_sys_pu = {(k.base_ratio * k.ra_pu) / z2, -(k.base_ratio * k.rotor.xpp) / z2};
  return k;
}

cd stator_admittance_sys_pu(const GenrouRmsConstants& k) {
  return k.y_m_sys_pu;
}

GenrouRmsState genrou_rms_initial_state(const GenrouRmsConstants& k,
                                        const devices::GenrouControls& controls, cd v_pu,
                                        cd s_pu_sys, std::string_view name) {
  if (v_pu == cd{}) {
    throw SolverError(std::string(name) +
                      ": zero power-flow terminal voltage (the rotor angle is undefined)");
  }
  const cd s_mach = s_pu_sys / k.base_ratio;
  // I = conj(S / V) = conj(S) V / |V|^2, real divisor only.
  const double v2 = (v_pu.real() * v_pu.real()) + (v_pu.imag() * v_pu.imag());
  const cd num = util::multiply(std::conj(s_mach), v_pu);
  const cd i_pu{num.real() / v2, num.imag() / v2};
  const cd e_pu = v_pu + util::multiply(cd{k.ra_pu, k.rotor.xpp}, i_pu);
  const double se = devices::genrou::saturation(k.rotor.sat, util::magnitude(e_pu));
  GenrouRmsState st{.rotor = devices::genrou::rotor_steady_state(k.rotor, e_pu, i_pu, se, name),
                    .controls = controls,
                    .x = {},
                    .vt_pu = util::magnitude(v_pu),
                    .vs_pu = 0.0,
                    .i_pu = i_pu,
                    .pe_pu = s_mach.real() * k.base_ratio,
                    .qe_pu = s_mach.imag() * k.base_ratio,
                    .pm_sys_pu = 0.0,
                    .te_sys_pu = 0.0,
                    .te_sw_sys_pu = 0.0,
                    .pm_sw_sys_pu = 0.0,
                    .te_st_sys_pu = 0.0,
                    .idc_pu = 0.0,
                    .half_step_open = false,
                    .tripped = false,
                    .passes = 0};
  st.pm_sys_pu = st.rotor.pm * k.base_ratio;
  st.te_sys_pu = st.pm_sys_pu;  // Te = Pm at the steady state (rotor_steady_state)
  st.te_sw_sys_pu = st.te_sys_pu;
  st.pm_sw_sys_pu = st.pm_sys_pu;  // Pm / w - D (w - 1) at w = 1
  st.controls.initialise(st.vt_pu, st.rotor.efd, st.rotor.pm, name);
  st.x = st.controls.signals_at_rest(st.vt_pu, st.rotor.efd);
  return st;
}

GenrouRmsStepRule genrou_rms_step_rule(const GenrouRmsConstants& k, double dt_s,
                                       control::wecc::Method m) {
  const RotorConstants& rk = k.rotor;
  const auto qd = devices::genrou::d_axis(rk, 1.0, 0.0, 0.0).step(0.0, 0.0, 0.0, 0.0, dt_s, m);
  const auto qq = devices::genrou::q_axis(rk, 1.0, 0.0).step(0.0, 0.0, 0.0, 0.0, dt_s, m);
  return {.dt_s = dt_s,
          .m = m,
          .beta = devices::genrou::subtransient_flux(rk, qd[0], qd[1], qq[0], qq[1]),
          .dc = {}};
}

GenrouRmsState genrou_rms_right_limit(const GenrouRmsConstants& k, const GenrouRmsState& s,
                                      std::span<const cyber::Tap> taps) {
  GenrouRmsState n = s;
  const devices::GenrouControls::Outputs out =
      n.controls.step(s.vt_pu, s.rotor.w - 1.0, 0.0, control::Rule::Trapezoidal, s.rotor.efd,
                      s.rotor.pm, control::ClampMean::Exact, taps);
  n.x = out.x;
  n.vs_pu = out.vs_pu;
  if (out.efd_pu == s.rotor.efd && out.pm_pu == s.rotor.pm) {
    return n;
  }
  const RotorConstants& rk = k.rotor;
  const auto d_new = devices::genrou::d_axis(rk, 0.0, out.efd_pu, 0.0);
  const auto d_old = devices::genrou::d_axis(rk, 0.0, s.rotor.efd, 0.0);
  n.rotor.f[0] += d_new.r1 - d_old.r1;
  n.rotor.f[1] += d_new.r2 - d_old.r2;
  n.rotor.f[4] += devices::genrou::swing_derivative(rk, s.rotor.w, 0.0, out.pm_pu) -
                  devices::genrou::swing_derivative(rk, s.rotor.w, 0.0, s.rotor.pm);
  n.rotor.efd = out.efd_pu;
  n.rotor.pm = out.pm_pu;
  n.pm_sys_pu = out.pm_pu * k.base_ratio;
  return n;
}

GenrouRmsCandidate genrou_rms_step(const GenrouRmsConstants& k, const GenrouRmsState& s, cd v_pu,
                                   const GenrouRmsStepRule& rule, std::string_view name,
                                   std::span<const cyber::Tap> taps) {
  if (!util::is_positive_finite(rule.dt_s)) {
    throw std::logic_error(
        std::format("{}: the step rule's dt_s = {} s is not a positive, finite step (form it with "
                    "genrou_rms_step_rule)",
                    name, rule.dt_s));
  }
  if (s.half_step_open && rule.m == Method::Trapezoidal) {
    throw std::logic_error(std::string(name) +
                           ": a trapezoidal step after one backward-Euler half step (an event "
                           "step's half steps come in pairs)");
  }
  Iterate it = inner_start(k.rotor, s.rotor, rule.dt_s);
  Pass p = inner_pass(k, s, it, v_pu, rule, taps);
  // Bounded by kMaxInnerIterations passes; the pass whose output
  // moved the iterate by at most kInnerTolPu is the accepted one.
  int pass = 1;
  while (!inner_converged(it, p.next)) {
    if (pass == kMaxInnerIterations) {
      inner_failure(name, it, p.next, v_pu);
    }
    it = p.next;
    p = inner_pass(k, s, it, v_pu, rule, taps);
    ++pass;
  }
  return finish_step(k, s, p, rule, v_pu, pass);
}

// With q =
// (Efd, Pm, sat) frozen, A(w) i = b(w) - v, v = rot V (rot =
// e^{-j(delta - pi/2)}), psi'' = alpha + diag(beta) i, Te = psi''d iq -
// psi''q id, w = W(Te), delta = delta_n + c + k w_b w and I = y_m frame j w
// psi''. So di = ce dw - M rot dV with M = A^{-1} and ce = M [(-psi''q,
// psi''d) + k w_b j v], dw = s^T dV with s^T = -g t^T M rot / (1 - g t.ce),
// g = dW/dTe, t = dTe/di, and dI = y_m frame j [c2 s^T - w diag(beta) M
// rot] dV with c2 = psi'' + w beta o ce + k w_b j w psi''.
DeviceStore::Block2x2 genrou_partial_block(const GenrouRmsConstants& k, const GenrouRmsState& s,
                                           cd frame, const GenrouRmsStepRule& rule, cd v_pu) {
  const RotorState& r = s.rotor;
  const SubtransientFlux& beta = rule.beta;
  const cd rot = std::conj(frame);
  const cd v = util::multiply(v_pu, rot);
  const cd i = util::multiply(s.i_pu, rot);
  const double w = r.w;
  const double a12 = -k.rotor.xpp + (w * beta.psiq);
  const double a21 = k.rotor.xpp - (w * beta.psid);
  const double det = (k.ra_pu * k.ra_pu) - (a12 * a21);
  const Mat2 m_inv{.a = k.ra_pu / det, .b = -a12 / det, .c = -a21 / det, .d = k.ra_pu / det};
  const SwingWeights sw = devices::genrou::swing_weights(k.rotor, rule.dt_s, rule.m);
  const double kwb = sw.k * k.rotor.wb;
  const Vec2 ce = mul(m_inv, {.x = -r.psiq - (kwb * v.imag()), .y = r.psid + (kwb * v.real())});
  Vec2 t{.x = (i.imag() * beta.psid) - r.psiq, .y = r.psid - (i.real() * beta.psiq)};
  const double g = swing_gain(sw, w, r.pm);
  // The swing step's Te + J / k adds t_J / k to t and g w_b u_J to
  // the loop (d delta = k w_b dw).
  double loop_dc = 0.0;
  if (rule.dc.active) {
    const DcGradient dj =
        dc_torque_gradient(rule.dc, {r.psid, r.psiq}, i, beta.psid, beta.psiq, frame);
    t.x += dj.t_id_pu_s / sw.k;
    t.y += dj.t_iq_pu_s / sw.k;
    loop_dc = g * k.rotor.wb * dj.u_delta_pu_s;
  }
  const Mat2 mr = mul(m_inv, times(rot));
  const double den = 1.0 - (g * ((t.x * ce.x) + (t.y * ce.y))) - loop_dc;
  const Vec2 srow{.x = -g * ((t.x * mr.a) + (t.y * mr.c)) / den,
                  .y = -g * ((t.x * mr.b) + (t.y * mr.d)) / den};
  const Vec2 c2{.x = r.psid + (w * beta.psid * ce.x) - (kwb * w * r.psiq),
                .y = r.psiq + (w * beta.psiq * ce.y) + (kwb * w * r.psid)};
  const Mat2 inner{.a = (c2.x * srow.x) - (w * beta.psid * mr.a),
                   .b = (c2.x * srow.y) - (w * beta.psid * mr.b),
                   .c = (c2.y * srow.x) - (w * beta.psiq * mr.c),
                   .d = (c2.y * srow.y) - (w * beta.psiq * mr.d)};
  const Mat2 out =
      mul(times(util::multiply(util::multiply(k.y_m_sys_pu, frame), cd{0.0, 1.0})), inner);
  return {.drr = out.a, .dri = out.b, .dir = out.c, .dii = out.d};
}

cd norton_injection_sys_pu(const GenrouRmsConstants& k, const GenrouRmsState& s) {
  if (s.tripped) {
    return {};
  }
  return norton_injection(k, s.rotor, std::conj(to_rotor_frame(s.rotor.delta)));
}

GenrouRmsRecord genrou_rms_record(const grid::Case& c, const pf::Solution& sol,
                                  const grid::Dynamics& dyn, std::size_t gi, int slot,
                                  std::optional<double> trip_time_s) {
  const grid::Generator& gen = c.generators.at(gi);
  const grid::Bus& bus = c.buses.at(c.bus_index(gen.bus));
  const grid::MachineDynamics& md = build::detail::machine_record(dyn, gen);
  return {.name = build::detail::generator_name(gen.bus, gen.id),
          .slot = slot,
          .params = build::detail::genrou_params(md, gen, bus, c.f_hz),
          .controls = build::detail::controls_of(dyn, gen),
          .s_pf_pu_sys = {sol.p_gen.at(gi), sol.q_gen.at(gi)},
          .sys_base_mva = c.base_mva,
          .trip_time_s = trip_time_s};
}

GenrouRmsStore::GenrouRmsStore(std::vector<GenrouRmsRecord> records) : dc_full_(0), dc_half_(0) {
  const std::size_t n = records.size();
  names_.reserve(n);
  slots_.reserve(n);
  constants_.reserve(n);
  dc_constants_.reserve(n);
  controls0_.reserve(n);
  s_pf_pu_sys_.reserve(n);
  trip_time_s_.reserve(n);
  for (GenrouRmsRecord& r : records) {
    devices::check_genrou_params(r.params, r.sys_base_mva, r.name);  // the Netlist's checks
    names_.push_back(std::move(r.name));
    slots_.push_back(r.slot);
    constants_.push_back(genrou_rms_constants(r.params, r.sys_base_mva));
    const devices::genrou::RotorConstants& rk = constants_.back().rotor;
    dc_constants_.push_back(dc_constants(axis_transfers(rk, rk.wb)));
    controls0_.emplace_back(r.controls.sexs, r.controls.governor, r.controls.ieeest);
    s_pf_pu_sys_.push_back(r.s_pf_pu_sys);
    trip_time_s_.push_back(r.trip_time_s);
  }
  trips_.clear(n);
  taps_.clear(n);
  states_.assign(n, GenrouRmsState{});
  candidates_.assign(n, GenrouRmsState{});
  candidate_i_sys_pu_.assign(n, cd{});
  candidate_frame_.assign(n, cd{1.0, 0.0});
  rules_.assign(n, GenrouRmsStepRule{});
  dc_formed_epoch_.assign(n, 0);
}

// The arrays are sized once in the constructor and indexed together.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

void GenrouRmsStore::admittances(std::vector<std::pair<int, cd>>& diag) const {
  for (std::size_t d = 0; d < size(); ++d) {
    diag.emplace_back(slots_[d], stator_admittance_sys_pu(constants_[d]));
  }
}

void GenrouRmsStore::initialise(std::span<const cd> v_pu) {
  initialised_ = false;
  for (std::size_t d = 0; d < size(); ++d) {
    states_[d] = genrou_rms_initial_state(constants_[d], controls0_[d], v_pu[util::uz(slots_[d])],
                                          s_pf_pu_sys_[d], names_[d]);
    candidates_[d] = states_[d];
    candidate_i_sys_pu_[d] = norton_injection_sys_pu(constants_[d], states_[d]);
    candidate_frame_[d] = std::conj(to_rotor_frame(states_[d].rotor.delta));
  }
  initialised_ = true;
}

void GenrouRmsStore::step_candidates(std::span<const cd> v_pu, double dt_s, control::wecc::Method m,
                                     std::span<cd> i_pu) {
  dc_last_dt_s_ = dt_s;
  for (std::size_t d = 0; d < size(); ++d) {
    const GenrouRmsState& s = states_[d];
    if (s.tripped) {
      candidates_[d] = s;  // frozen: holds and injects nothing
      candidate_i_sys_pu_[d] = cd{};
      candidate_frame_[d] = cd{1.0, 0.0};
      continue;
    }
    GenrouRmsStepRule& rule = rules_[d];
    if (!same_step(rule, dt_s, m)) {
      rule = genrou_rms_step_rule(constants_[d], dt_s, m);
      dc_formed_epoch_[d] = kNoEpoch;
    }
    if (dc_formed_epoch_[d] != dc_epoch_) {  // once per machine and step
      rule.dc = dc_present_ ? machine_dc_step(d, dt_s) : DcStep{};
      dc_formed_epoch_[d] = dc_epoch_;
    }
    const auto slot = util::uz(slots_[d]);
    const GenrouRmsCandidate c =
        genrou_rms_step(constants_[d], s, v_pu[slot], rule, names_[d], taps_.of(d));
    candidates_[d] = c.state;
    candidate_i_sys_pu_[d] = c.i_sys_pu;
    candidate_frame_[d] = c.frame;
    i_pu[slot] += candidate_i_sys_pu_[d];
  }
}

void GenrouRmsStore::jacobian_blocks(std::span<const cd> v_pu, double dt_s, control::wecc::Method m,
                                     std::span<Block2x2> blocks) const {
  for (std::size_t d = 0; d < size(); ++d) {
    const GenrouRmsState& s = states_[d];
    if (s.tripped) {
      blocks[d] = {.drr = 0.0, .dri = 0.0, .dir = 0.0, .dii = 0.0};
      continue;
    }
    const GenrouRmsStepRule& rule = rules_[d];
    if (!same_step(rule, dt_s, m)) {
      throw std::logic_error(names_[d] +
                             ": jacobian_blocks over another step than the step_candidates call "
                             "before it (DeviceStore's order)");
    }
    const GenrouRmsConstants& k = constants_[d];
    const std::span<const cyber::Tap> taps = taps_.of(d);
    const auto injection_at = [&](cd v) {
      return genrou_rms_step(k, s, v, rule, names_[d], taps).i_sys_pu;
    };
    blocks[d] =
        forward_difference_block(injection_at, v_pu[util::uz(slots_[d])], candidate_i_sys_pu_[d]);
  }
}

void GenrouRmsStore::frame_units(std::span<const cd> /*v_pu*/, std::span<cd> units) const {
  std::ranges::copy(candidate_frame_, units.begin());
}

bool GenrouRmsStore::partial_blocks(std::span<const cd> v_pu, double dt_s, control::wecc::Method m,
                                    std::span<Block2x2> blocks) const {
  for (std::size_t d = 0; d < size(); ++d) {
    if (states_[d].tripped) {
      blocks[d] = {.drr = 0.0, .dri = 0.0, .dir = 0.0, .dii = 0.0};
      continue;
    }
    const GenrouRmsStepRule& rule = rules_[d];
    if (!same_step(rule, dt_s, m)) {
      throw std::logic_error(names_[d] +
                             ": partial_blocks over another step than the step_candidates call "
                             "before it (DeviceStore's order)");
    }
    blocks[d] = genrou_partial_block(constants_[d], candidates_[d], candidate_frame_[d], rule,
                                     v_pu[util::uz(slots_[d])]);
  }
  return true;
}

void GenrouRmsStore::add_map_noise(std::span<double> noise_pu) const {
  constexpr double kTail = kInnerContraction / (1.0 - kInnerContraction);
  for (std::size_t d = 0; d < size(); ++d) {
    noise_pu[util::uz(slots_[d])] += kTail * kInnerTolPu * util::magnitude(candidate_i_sys_pu_[d]);
  }
}

void GenrouRmsStore::accept() {
  for (std::size_t d = 0; d < size(); ++d) {
    states_[d] = candidates_[d];
  }
  if (dc_present_) {
    advance_dc();
    truncate_dc();
    cutoff_dc();
  }
  dc_switched_ = false;
  ++dc_epoch_;
}

const DcWeights& GenrouRmsStore::dc_weights(double dt_s) const {
  if (dt_s == dc_full_.dt_s) {
    return dc_full_;
  }
  if (dt_s == dc_half_.dt_s) {
    return dc_half_;
  }
  throw std::logic_error(std::format(
      "GENROU stator DC offset: a solve of {} s, neither the grid step {} s nor its half", dt_s,
      dc_full_.dt_s));
}

DcStep GenrouRmsStore::machine_dc_step(std::size_t d, double dt_s) const {
  const GenrouRmsState& s = states_[d];
  const std::size_t m = dc_modes_max_, kept = dc_kept_[d];
  const cd frame = std::conj(to_rotor_frame(s.rotor.delta));
  return dc_step(std::span<const cd>(dc_amp_).subspan(d * m, kept),
                 std::span<const std::uint32_t>(dc_mode_).subspan(d * m, kept), dc_weights(dt_s),
                 dc_constants_[d],
                 {.psi_pu = util::multiply(cd{s.rotor.psid, s.rotor.psiq}, frame),
                  .i_pu = dc_start_current_pu(d),
                  .frame = frame});
}

DcBoundTerms GenrouRmsStore::machine_bound_terms(std::size_t d) const {
  const GenrouRmsState& s = states_[d];
  return dc_bound_terms(dc_constants_[d], util::magnitude({s.rotor.psid, s.rotor.psiq}),
                        util::magnitude(s.i_pu), constants_[d].rotor.two_h);
}

void GenrouRmsStore::advance_dc() {
  const DcWeights& w = dc_weights(dc_last_dt_s_);
  const std::size_t m = dc_modes_max_;
  for (std::size_t d = 0; d < size(); ++d) {
    for (std::size_t j = 0; j < dc_kept_[d]; ++j) {
      dc_amp_[(d * m) + j] = util::multiply(dc_amp_[(d * m) + j], w.decay[dc_mode_[(d * m) + j]]);
    }
  }
}

/// Truncates the DC modes of every machine with the truncation on, dropping
/// the modes whose bound on the speed they can still move is smallest,
/// then sets each machine's idc from the
/// amplitudes it keeps.
void GenrouRmsStore::truncate_dc() {
  const std::size_t m = dc_modes_max_;
  const std::span<const double> lambda(dc_lambda_);
  dc_present_ = false;
  for (std::size_t d = 0; d < size(); ++d) {
    const std::span<cd> amp = std::span<cd>(dc_amp_).subspan(d * m, m);
    const std::span<std::uint32_t> mode = std::span<std::uint32_t>(dc_mode_).subspan(d * m, m);
    if (dc_truncation_ && dc_kept_[d] > 0) {
      dc_kept_[d] =
          truncate_modes(amp, mode, dc_kept_[d], lambda, machine_bound_terms(d),
                         dc_cutoff_speed_pu_ * kDcTruncationShare, dc_dropped_pu_[d], dc_sort_);
    }
    cd sum{};
    for (std::size_t j = 0; j < dc_kept_[d]; ++j) {
      sum += amp[j];
    }
    states_[d].idc_pu = util::magnitude(sum);
    dc_present_ = dc_present_ || dc_kept_[d] > 0;
  }
}

/// Every machine's amplitudes zeroed once the largest bound is at
/// most the cutoff's share of the tolerance (the whole of it with the
/// truncation off).
void GenrouRmsStore::cutoff_dc() {
  const double share = dc_truncation_ ? 1.0 - kDcTruncationShare : 1.0;
  const double bound = dc_speed_bound_pu();
  if (bound <= dc_cutoff_speed_pu_ * share) {
    dc_bound_at_cutoff_pu_ = bound;
    std::ranges::fill(dc_kept_, std::size_t{0});
    for (GenrouRmsState& s : states_) {
      s.idc_pu = 0.0;
    }
    dc_present_ = false;
  }
}

void GenrouRmsStore::trip_at(std::size_t d, std::size_t k) {
  trips_.set(d, k, names_.at(d));
}

void GenrouRmsStore::refresh_right_limit() {
  for (std::size_t d = 0; d < size(); ++d) {
    if (states_[d].tripped || !taps_.tapped(d)) {
      continue;
    }
    states_[d] = genrou_rms_right_limit(constants_[d], states_[d], taps_.of(d));
    candidates_[d] = states_[d];
  }
}

void GenrouRmsStore::on_event(std::size_t step) {
  for (std::size_t d = 0; d < size(); ++d) {
    GenrouRmsState& s = states_[d];
    if (trips_.due(d, step) && !s.tripped) {
      s.tripped = true;
      ++service_changes_;
      s.i_pu = cd{};
      s.pe_pu = 0.0;
      s.qe_pu = 0.0;
      s.te_sys_pu = 0.0;
      s.te_sw_sys_pu = 0.0;
      s.pm_sw_sys_pu = 0.0;
      s.te_st_sys_pu = 0.0;
      s.idc_pu = 0.0;
      if (!dc_kept_.empty()) {  // sized only with the model on (prepare_switching)
        dc_kept_[d] = 0;
      }
      s.half_step_open = false;
      s.passes = 0;  // the held state took no step
    }
  }
}

void GenrouRmsStore::prepare_switching(double dt_s, const DcNetwork& dc) {
  for (std::size_t d = 0; d < size(); ++d) {
    const DcConstants& c = dc_constants_[d];  // H_d = Hbar + dH / 2, H_q = Hbar - dH / 2
    const double im_hd = (c.hbar + c.dh_half).imag(), im_hq = (c.hbar - c.dh_half).imag();
    if (!(im_hd > 0.0 && im_hq > 0.0)) {
      throw NetlistError(std::format(
          "{}: Im H_d = {:.6g}, Im H_q = {:.6g} at w_b: the rotor is not passive, so its DC "
          "offset's braking would accelerate",
          names_[d], im_hd, im_hq));
    }
  }
  dc_grid_dt_s_ = dt_s;
  // A second prepare() starts the model over: no DC offset is present until
  // the run's first event step forms one (a run before it may have left
  // modes behind), and no cutoff has fired.
  dc_present_ = false;
  dc_switched_ = false;
  dc_bound_at_cutoff_pu_ = 0.0;
  const std::size_t n = size(), m = dc.inductors();
  dc_modes_max_ = m;
  dc_element_.assign(n, 0);
  for (std::size_t d = 0; d < n; ++d) {
    dc_element_[d] = dc.element_of(this, d);
  }
  dc_lambda_.assign(m, 0.0);
  dc_full_ = DcWeights(m);
  dc_half_ = DcWeights(m);
  dc_amp_.assign(n * m, cd{});
  dc_mode_.assign(n * m, 0);
  dc_kept_.assign(n, 0);
  dc_dropped_pu_.assign(n, 0.0);
  dc_sort_.assign(m, DcModeBound{.bound_pu = 0.0, .slot = 0});
  dc_i_post_.assign(n, cd{});
}

void GenrouRmsStore::dc_elements(DcElements& out) const {
  for (std::size_t d = 0; d < size(); ++d) {
    const GenrouRmsConstants& k = constants_[d];
    out.inductors.push_back({.from = kGround,
                             .to = slots_[d],
                             .ratio = 1.0,
                             .r_pu = k.ra_pu / k.base_ratio,
                             .x_pu = k.rotor.xpp / k.base_ratio,
                             .branch = kNoBranch,
                             .owner = this,
                             .device = d});
  }
}

void GenrouRmsStore::dc_presence(std::span<std::uint8_t> present) const {
  for (std::size_t d = 0; d < size(); ++d) {
    if (states_[d].tripped) {
      present[dc_element_[d]] = 0;
    }
  }
}

double GenrouRmsStore::dc_speed_bound_pu() const {
  if (!dc_present_) {
    return 0.0;
  }
  const std::size_t m = dc_modes_max_;
  double worst = 0.0;
  for (std::size_t d = 0; d < size(); ++d) {
    const std::size_t kept = dc_kept_[d];
    worst = std::max(worst, detail::dc_speed_bound_pu(
                                std::span<const cd>(dc_amp_).subspan(d * m, kept),
                                std::span<const std::uint32_t>(dc_mode_).subspan(d * m, kept),
                                dc_lambda_, machine_bound_terms(d)));
  }
  return worst;
}

std::size_t GenrouRmsStore::dc_bytes(std::size_t machines, std::size_t inductors) {
  const std::size_t n = machines, m = inductors;
  const std::size_t per_machine = (2 * sizeof(std::size_t)) + sizeof(double) + sizeof(cd) +
                                  (m * (sizeof(cd) + sizeof(std::uint32_t)));
  return (m * sizeof(double)) + (2 * DcWeights::bytes_for(m)) + (m * sizeof(DcModeBound)) +
         (n * per_machine);
}

std::size_t GenrouRmsStore::dc_buffer_bytes() const {
  return util::held_bytes(dc_element_) + util::held_bytes(dc_lambda_) + dc_full_.bytes() +
         dc_half_.bytes() + util::held_bytes(dc_amp_) + util::held_bytes(dc_mode_) +
         util::held_bytes(dc_kept_) + util::held_bytes(dc_dropped_pu_) +
         util::held_bytes(dc_sort_) + util::held_bytes(dc_i_post_);
}

void GenrouRmsStore::removed_injections(std::size_t step, std::span<cd> i_pu) const {
  for (std::size_t d = 0; d < size(); ++d) {
    if (trips_.due(d, step)) {
      const RotorState& r = states_[d].rotor;
      i_pu[util::uz(slots_[d])] +=
          norton_injection(constants_[d], r, std::conj(to_rotor_frame(r.delta)));
    }
  }
}

void GenrouRmsStore::take_dc_modes(std::size_t d, const DcNetwork& dc) {
  const std::size_t e = dc_element_[d], m = dc_modes_max_;
  dc_kept_[d] = keep_images(
      dc.modes(), [&](std::size_t k) { return dc.share(e, k); }, constants_[d].base_ratio,
      std::span<cd>(dc_amp_).subspan(d * m, m),
      std::span<std::uint32_t>(dc_mode_).subspan(d * m, m));
  dc_present_ = dc_present_ || dc_kept_[d] > 0;
}

void GenrouRmsStore::on_switching(const SwitchingView& view) {
  const DcNetwork& dc = view.dc;
  const std::span<const double> lambda = dc.lambda();
  std::ranges::copy(lambda, dc_lambda_.begin());
  dc_full_.form(lambda, dc.wb_rad_s(), dc_grid_dt_s_);
  dc_half_.form(lambda, dc.wb_rad_s(), dc_grid_dt_s_ / 2.0);
  dc_present_ = false;
  for (std::size_t d = 0; d < size(); ++d) {
    dc_kept_[d] = 0;
    dc_dropped_pu_[d] = 0.0;
    if (states_[d].tripped) {
      continue;
    }
    const GenrouRmsConstants& k = constants_[d];
    const cd jump = util::multiply(k.y_m_sys_pu / k.base_ratio, view.dv_pu[util::uz(slots_[d])]);
    dc_i_post_[d] = states_[d].i_pu - jump;
    take_dc_modes(d, dc);
  }
  dc_switched_ = true;
  ++dc_epoch_;
}

void GenrouRmsStore::switching_ports(std::span<std::uint32_t> ports_per_slot) const {
  for (std::size_t d = 0; d < size(); ++d) {
    if (!states_[d].tripped) {
      ++ports_per_slot[util::uz(slots_[d])];
    }
  }
}

std::vector<std::size_t> GenrouRmsStore::event_steps(double dt_s, std::size_t n_steps) {
  return trips_.snap(size(), [&](std::size_t d) { return trip_time_s_[d]; }, dt_s, n_steps);
}

bool GenrouRmsStore::probe(std::string_view kind, std::string_view name, const double*& target) {
  const std::optional<std::size_t> d = index_of(name);
  if (!d) {
    return false;
  }
  const GenrouRmsState& st = states_[*d];
  return bind_rms_probe(devices::kGenrouProbeKinds,
                        {&st.rotor.w, &st.rotor.delta, &st.pe_pu, &st.qe_pu, &st.rotor.efd,
                         &st.pm_sys_pu, &st.vt_pu, &st.vs_pu, &st.te_sys_pu},
                        kind, target) ||
         bind_rms_probe(kGenrouRmsStepMeanKinds,
                        {&st.te_sw_sys_pu, &st.pm_sw_sys_pu, &st.te_st_sys_pu}, kind, target) ||
         bind_rms_probe(kGenrouRmsDcKinds, {&st.idc_pu}, kind, target);
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

std::optional<std::size_t> GenrouRmsStore::index_of(std::string_view name) const {
  return index_of_name(names_, name);
}

std::optional<std::size_t> GenrouRmsStore::injector_bytes(const cyber::Params& p,
                                                          const cyber::Grid& g) const {
  const std::optional<std::size_t> d = index_of(p.device);
  if (!d) {
    return std::nullopt;
  }
  cyber::check_on_machine(p,
                          {.exciter = controls0_.at(*d).has_exciter(),
                           .governor = controls0_.at(*d).has_governor(),
                           .fastest_pole_s = controls0_.at(*d).fastest_pole_s()},
                          g);
  return 0;
}

cyber::Binding GenrouRmsStore::bind_injector(const cyber::Params& p, bool install) {
  const std::optional<std::size_t> d = index_of(p.device);
  if (!d || !initialised_ || !p.signal) {
    throw Error("perturbation '" + p.name + "': GenrouRmsStore::bind_injector needs machine '" +
                p.device + "' initialised and a signal (call injector_bytes first)");
  }
  const auto i = static_cast<std::size_t>(cyber::machine_signal(*p.signal).value());
  return {.tap = install ? taps_.install(*d, i) : nullptr, .x = &states_.at(*d).x.at(i)};
}

void GenrouRmsStore::clear_injectors() {
  taps_.clear(size());
}

cd GenrouRmsStore::dc_pu(std::size_t d) const {
  cd sum{};
  for (std::size_t j = 0; j < (dc_kept_.empty() ? 0 : dc_kept_.at(d)); ++j) {
    sum += dc_amp_.at((d * dc_modes_max_) + j);
  }
  return sum;
}

double GenrouRmsStore::vref(std::size_t m) const {
  devices::require_initialised(names_.at(m), "vref()", "Vref", initialised_);
  return states_.at(m).controls.vref(names_.at(m));
}

void GenrouRmsStore::set_vref(std::size_t m, double vref_pu) {
  devices::require_set_point(names_.at(m), "set_vref()", vref_pu, "Vref", initialised_);
  states_.at(m).controls.set_vref(vref_pu, names_.at(m));
}

double GenrouRmsStore::pref(std::size_t m) const {
  devices::require_initialised(names_.at(m), "pref()", "Pref", initialised_);
  return states_.at(m).controls.pref(names_.at(m));
}

void GenrouRmsStore::set_pref(std::size_t m, double pref_pu) {
  devices::require_set_point(names_.at(m), "set_pref()", pref_pu, "Pref", initialised_);
  states_.at(m).controls.set_pref(pref_pu, names_.at(m));
}

}  // namespace dommel::rms::detail
