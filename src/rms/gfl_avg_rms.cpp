#include "rms/gfl_avg_rms.hpp"

#include "dommel/errors.hpp"

#include "build/case_topology.hpp"
#include "control/gfl_checks.hpp"
#include "cyber/target.hpp"
#include "devices/gfl_avg.hpp"
#include "rms/driving_point.hpp"
#include "rms/wecc_ibr_rms.hpp"
#include "util/arctangent.hpp"
#include "util/elementary.hpp"
#include "util/index.hpp"
#include "util/magnitude.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <format>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::rms::detail {

namespace {

using cd = std::complex<double>;

cd frame_unit(double delta_rad) {
  return {util::cosine(delta_rad), util::sine(delta_rad)};
}

/// The converter current at QSS: the command i* where |V_conv| = |v + Z_f i*|
/// <= `limit_pu` (min(M_set, M_max) sqrt(u)); else V_conv held at that limit
/// in its direction and the current it drives through Z_f.
cd saturated_current(cd i_star, cd v_dq, cd z_f, double limit_pu) {
  const cd v_conv = v_dq + util::multiply(z_f, i_star);
  const double mag = util::magnitude(v_conv);
  if (mag <= limit_pu) {
    return i_star;
  }
  return util::divide((v_conv * (limit_pu / mag)) - v_dq, z_f);
}

/// The probes of state `s` from its frame quantities: the terminal voltage
/// `v_dq`, the converter current `s.i_dq`, the shunt `y_c`, the filter
/// `z_f`, and the chain's slow output `o`.
void finish(GflAvgRmsState& s, cd v_dq, cd y_c, cd z_f, double base_ratio,
            const control::GflSlowOutput& o) {
  const cd i_t = s.i_dq - util::multiply(y_c, v_dq);  // into the grid at f
  const cd v_conv = v_dq + util::multiply(z_f, s.i_dq);
  const cd s_t = util::multiply(v_dq, std::conj(i_t));
  s.i_pu = util::multiply(i_t, s.unit);
  s.pe_pu = s_t.real() * base_ratio;
  s.qe_pu = s_t.imag() * base_ratio;
  s.vterm_pu = util::magnitude(v_dq);
  s.ip_pu = s.i_dq.real();
  s.iq_pu = -s.i_dq.imag();
  s.ipcmd_pu = o.c.ip;
  s.iqcmd_pu = o.c.iq;
  s.freq_pu = control::Pll::frequency(s.pll);
  s.vd_pu = v_dq.real();
  s.vq_pu = v_dq.imag();
  s.vdc_pu = std::sqrt(s.chain.u);
  s.pconv_pu = util::multiply(v_conv, std::conj(s.i_dq)).real();
  s.md_pu = v_conv.real() / o.vdc_m;
  s.mq_pu = v_conv.imag() / o.vdc_m;
  s.rt_mode = static_cast<double>(static_cast<int>(o.mode));
  s.dc_trip_now = o.dc_trip;
  s.vdc_m_pu = o.vdc_m;
}

/// The lags the RMS form steps at h_R (T_v, T_p, T_q; the
/// fast lags T_im, T_ff sit at QSS) at or above h_R / 2, where the
/// trapezoid's pole stops alternating; 0
/// is none. `who` names the record or the perturbation.
void refuse_stiff_slow_lags(const control::GflParams& p, double dt_s, const std::string& who) {
  for (const control::GflField& f : control::gfl_fields()) {
    if (f.role != control::FieldRole::Pole || control::is_fast_loop(f) || f.dead(p)) {
      continue;
    }
    const double t_s = control::gfl_field_value(f, p);
    if (t_s > 0.0 && t_s < dt_s / 2.0) {
      throw NetlistError(std::format(
          "{}: {} = {} s is below half the RMS step {} s, where the RMS form's trapezoidal lag "
          "alternates",
          who, f.name, t_s, dt_s));
    }
  }
}

}  // namespace

GflAvgRmsRecord gfl_avg_rms_record(const grid::Case& c, const pf::Solution& sol,
                                   const grid::GflDynamics& rec, std::size_t gi, int slot,
                                   std::optional<double> trip_time_s, double probe_dt_s,
                                   bool relayed) {
  const grid::Generator& gen = c.generators.at(gi);
  return {.name = build::detail::generator_name(gen.bus, gen.id),
          .slot = slot,
          .params = rec.params,
          .mbase_mva = rec.mbase.value_or(gen.mbase),
          .f_hz = c.f_hz,
          .s_pf_pu_sys = {sol.p_gen.at(gi), sol.q_gen.at(gi)},
          .sys_base_mva = c.base_mva,
          .trip_time_s = trip_time_s,
          .probe_dt_s = probe_dt_s,
          .relayed = relayed};
}

GflAvgRmsStore::GflAvgRmsStore(std::vector<GflAvgRmsRecord> records, double dt_s) : dt_s_(dt_s) {
  const std::size_t n = records.size();
  for (GflAvgRmsRecord& r : records) {
    if (!(dt_s > 0.0) || !(r.probe_dt_s > 0.0)) {
      throw NetlistError(std::format(
          "{}: the RMS form needs the RMS step ({} s) and the EMT step its fast-loop probe "
          "evaluates (rms::Options::gfl_probe_dt_s, the case's [simulation] dt; {} s), both "
          "positive",
          r.name, dt_s, r.probe_dt_s));
    }
    // The delay rule at the twin's step.
    control::check_gfl_delay(r.params, r.probe_dt_s, r.name);
    refuse_stiff_slow_lags(r.params, dt_s, r.name);
    // The chopper rule at h_R.
    control::check_gfl_chopper_step(r.params, dt_s, r.name);
    base_.push_back({.chain = control::GflChain(r.params, dt_s), .fast = {}});
    plls_.push_back(control::named_pll(r.params.pll, r.f_hz, r.name));
    base_ratio_.push_back(r.mbase_mva / r.sys_base_mva);
    f_hz_.push_back(r.f_hz);
    probe_dt_s_.push_back(r.probe_dt_s);
    relayed_.push_back(r.relayed ? 1 : 0);
    // Y_C(j w_b) = 1 / (R_d - j / B_f), B_f = w_b C_f in pu.
    y_c_pu_.push_back(
        util::divide(cd{1.0, 0.0}, cd{r.params.filter.rd, -1.0 / r.params.filter.bf}));
    z_f_pu_.push_back({r.params.filter.rf, r.params.filter.xf});
    trip_time_s_.push_back(r.trip_time_s);
    s_pf_pu_sys_.push_back(r.s_pf_pu_sys);
    names_.push_back(std::move(r.name));
    slots_.push_back(r.slot);
    params_.push_back(std::move(r.params));
  }
  z_grid_pu_.assign(n, cd{});
  v_eff_cap_pu_.assign(n, 0.0);
  states_.resize(n);
  candidates_.resize(n);
  candidate_i_sys_pu_.assign(n, cd{});
  fast_.assign(n, FastProbes{});
  trips_.clear(n);
  tripped_.assign(n, 0);
  trip_asked_.assign(n, 0);
  trip_vdc_pu_.assign(n, 0.0);
  removed_i_sys_pu_.assign(n, cd{});
  taps_.clear(n);
  alt_.clear(n);
}

// The arrays are sized once in the constructor and indexed together.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

void GflAvgRmsStore::initialise(std::span<const cd> v_pu) {
  initialised_ = false;
  std::ranges::fill(tripped_, std::uint8_t{0});
  std::ranges::fill(trip_asked_, std::uint8_t{0});
  for (std::size_t d = 0; d < size(); ++d) {
    const cd v = v_pu[util::uz(slots_[d])];
    if (util::magnitude(v) == 0.0) {
      throw SolverError(names_[d] +
                        ": zero power-flow terminal voltage (the terminal angle is undefined)");
    }
    // The system-base power converted to the device base.
    const cd i1 = std::conj(util::divide(s_pf_pu_sys_[d] / base_ratio_[d], v));
    const cd i = i1 + util::multiply(y_c_pu_[d], v);
    const cd v_conv = v + util::multiply(z_f_pu_[d], i);
    // The DC-trip bound.
    control::check_dc_trip_bound(params_[d], util::magnitude(v_conv), names_[d]);
    const double delta0 = util::full_angle(v.imag(), v.real());
    const cd back{util::cosine(delta0), -util::sine(delta0)};
    GflAvgRmsState& s = states_[d];
    s = GflAvgRmsState{};
    s.chain = base_[d].chain.at_rest({.v0 = util::multiply(v, back),
                                      .i0 = util::multiply(i, back),
                                      .it0 = util::multiply(i1, back),
                                      .v_cmd0 = util::multiply(v_conv, back),
                                      .p_conv0 = util::multiply(v_conv, std::conj(i)).real()},
                                     names_[d]);
    s.pll = plls_[d].initialise(delta0);
    s.unit = frame_unit(delta0);
    s.i_dq = util::multiply(i, back);
    finish(s, util::multiply(v, back), y_c_pu_[d], z_f_pu_[d], base_ratio_[d],
           {.i_ref = s.i_dq, .c = {.ip = s.i_dq.real(), .iq = -s.i_dq.imag()}, .vdc_m = 1.0});
    candidates_[d] = s;
    candidate_i_sys_pu_[d] = s.i_pu * base_ratio_[d];
  }
  initialised_ = true;
}

control::GflFastMargins GflAvgRmsStore::fast_of(std::size_t d, const control::GflParams& p) const {
  return control::gfl_fast_margins(control::gfl_loop(p, probe_dt_s_[d], f_hz_[d], z_grid_pu_[d]));
}

std::optional<std::string> GflAvgRmsStore::outside_region(std::size_t d,
                                                          const control::PllParams& g) const {
  const double k = control::Pll(g, f_hz_[d])
                       .end_angle({}, dt_s_, control::wecc::Method::Trapezoidal)
                       .k_rad_per_pu;
  if (k * v_eff_cap_pu_[d] < 1.0) {
    return std::nullopt;
  }
  return std::format(
      "PLL Kp = {}, Ki = {}: at the RMS step dt = {} s the end-of-step angle's gain k = {} rad/pu "
      "times V_eff,cap = {} pu is {}, not below 1, so the PLL's frame could fold",
      g.kp, g.ki, dt_s_, k, v_eff_cap_pu_[d], k * v_eff_cap_pu_[d]);
}

void GflAvgRmsStore::check_step(double dt_s, DrivingPointImpedance& z_th) {
  if (dt_s != dt_s_) {
    throw Error(
        std::format("GflAvgRmsStore: built for the step {} s, checked at {} s", dt_s_, dt_s));
  }
  for (std::size_t d = 0; d < size(); ++d) {
    // Z on the inverter's base: S_b / S_sys times the system-base value.
    const cd z_pu = z_th.at(slots_[d]) * base_ratio_[d];
    if (!(z_pu.real() >= 0.0 && z_pu.imag() > 0.0)) {
      throw NetlistError(std::format(
          "{}: the RMS network's Thevenin impedance at the terminal is {} + j {} pu (inverter "
          "base); the fast-loop probe needs a series R-L grid, R >= 0 and X > 0",
          names_[d], z_pu.real(), z_pu.imag()));
    }
    z_grid_pu_[d] = z_pu;
    // The PLL region's V_eff,cap = abs(V0) + 2 abs(Z_th) I_max: the terminal
    // voltage behind a Thevenin source E = V0 - Z_th I0 with abs(I0), abs(I)
    // <= I_max.
    v_eff_cap_pu_[d] =
        states_[d].vterm_pu + (2.0 * util::magnitude(z_pu) * params_[d].limiter.imax);
    if (std::optional<std::string> why = outside_region(d, params_[d].pll)) {
      throw NetlistError(names_[d] + ": " + *why);
    }
    base_[d].fast = fast_of(d, params_[d]);
    publish_fast(d);
  }
  stepped_ = true;
}

const GflRmsController& GflAvgRmsStore::now(std::size_t d) const {
  return alt_.now(d, base_[d], names_[d]);
}

void GflAvgRmsStore::publish_fast(std::size_t d) {
  const control::GflFastMargins& f = now(d).fast;
  fast_[d] = {.ok = f.r < 1.0 ? 1.0 : 0.0,
              .r = f.r,
              .kpc_above = f.kpc_above,
              .kpc_below = f.kpc_below,
              .td_s = f.td_from_s};
}

GflAvgRmsState GflAvgRmsStore::step_one(std::size_t d, cd v_pu, double dt_s,
                                        control::wecc::Method m) const {
  const GflAvgRmsState& s = states_[d];
  const control::Pll pll = alt_.pll_now(d, plls_[d], names_[d]);
  // The end-of-step angle.
  const EndAngleRoot root = pll_end_angle(pll, s.pll, v_pu, dt_s, m, names_[d]);
  GflAvgRmsState n = s;
  n.unit = frame_unit(root.delta_rad);
  n.angle_step_rad = root.last_step_rad;
  const cd v_dq = util::multiply(v_pu, std::conj(n.unit));
  n.pll = pll.step(s.pll, v_dq.imag(), dt_s, m);
  // The measurements see the previous accepted command.
  const cd it_seen = s.i_dq - util::multiply(y_c_pu_[d], v_dq);
  const cd v_conv_seen = v_dq + util::multiply(z_f_pu_[d], s.i_dq);
  control::GflSlowOutput o{};
  try {
    o = now(d).chain.step_qss(n.chain,
                              {.i = s.i_dq,
                               .v = v_dq,
                               .it = it_seen,
                               .p_conv = util::multiply(v_conv_seen, std::conj(s.i_dq)).real(),
                               .physical_bound = false},
                              taps_.of(d));
  } catch (const SolverError& e) {
    throw SolverError(names_[d] + ": " + e.what());
  }
  // The controller clamps |m| at M_set before the physical M_max, so
  // the converter voltage reaches min(M_set, M_max) sqrt(u) of the set in
  // force.
  const control::GflConverterParams& conv = now(d).chain.params().converter;
  const double limit_pu = std::min(conv.m_set, conv.m_max) * std::sqrt(n.chain.u);
  // The converter current, saturated at the voltage limit.
  n.i_dq = saturated_current(o.i_ref, v_dq, z_f_pu_[d], limit_pu);
  finish(n, v_dq, y_c_pu_[d], z_f_pu_[d], base_ratio_[d], o);
  return n;
}

void GflAvgRmsStore::step_candidates(std::span<const cd> v_pu, double dt_s, control::wecc::Method m,
                                     std::span<cd> i_pu) {
  for (std::size_t d = 0; d < size(); ++d) {
    if (tripped_[d] != 0) {
      candidates_[d] = states_[d];
      candidate_i_sys_pu_[d] = cd{};
      continue;
    }
    const auto slot = util::uz(slots_[d]);
    candidates_[d] = step_one(d, v_pu[slot], dt_s, m);
    // The injection on the system base.
    candidate_i_sys_pu_[d] = candidates_[d].i_pu * base_ratio_[d];
    i_pu[slot] += candidate_i_sys_pu_[d];
  }
}

void GflAvgRmsStore::jacobian_blocks(std::span<const cd> v_pu, double dt_s, control::wecc::Method m,
                                     std::span<Block2x2> blocks) const {
  for (std::size_t d = 0; d < size(); ++d) {
    if (tripped_[d] != 0) {
      blocks[d] = {.drr = 0.0, .dri = 0.0, .dir = 0.0, .dii = 0.0};
      continue;
    }
    const auto injection_at = [&](cd v) { return step_one(d, v, dt_s, m).i_pu * base_ratio_[d]; };
    blocks[d] =
        forward_difference_block(injection_at, v_pu[util::uz(slots_[d])], candidate_i_sys_pu_[d]);
  }
}

void GflAvgRmsStore::frame_units(std::span<const cd> /*v_pu*/, std::span<cd> units) const {
  for (std::size_t d = 0; d < size(); ++d) {
    units[d] = tripped_[d] != 0 ? cd{1.0, 0.0} : candidates_[d].unit;
  }
}

void GflAvgRmsStore::add_map_noise(std::span<double> noise_pu) const {
  for (std::size_t d = 0; d < size(); ++d) {
    noise_pu[util::uz(slots_[d])] +=
        util::magnitude(candidate_i_sys_pu_[d]) * std::abs(candidates_[d].angle_step_rad);
  }
}

void GflAvgRmsStore::accept() {
  for (std::size_t d = 0; d < size(); ++d) {
    states_[d] = candidates_[d];
    publish_fast(d);
    if (tripped_[d] != 0 || trip_asked_[d] != 0 || !states_[d].dc_trip_now) {
      continue;
    }
    if (relayed_[d] == 0) {
      throw SolverError(std::format(
          "{}: the DC undervoltage trip decided (measured v_dc = {} pu below Vuv = {} pu for "
          "Tuv = {} s), and the inverter is not a relayed device: register it with a [[relay]] "
          "table so that its trip acts",
          names_[d], states_[d].vdc_m_pu, params_[d].dc.power->vuv_pu, params_[d].dc.power->tuv_s));
    }
    trip_asked_[d] = 1;
    trip_vdc_pu_[d] = states_[d].vdc_m_pu;
    states_[d].dc_trip = 1.0;
  }
}

std::optional<InternalTrip> GflAvgRmsStore::internal_trip(std::size_t d) const {
  if (trip_asked_.at(d) == 0 || tripped_.at(d) != 0) {
    return std::nullopt;
  }
  return InternalTrip{.element = "dc_uv", .value = trip_vdc_pu_.at(d)};
}

void GflAvgRmsStore::on_event(std::size_t step) {
  for (std::size_t d = 0; d < size(); ++d) {
    if (!trips_.due(d, step) || tripped_[d] != 0) {
      continue;
    }
    GflAvgRmsState& s = states_[d];
    removed_i_sys_pu_[d] = s.i_pu * base_ratio_[d];
    tripped_[d] = 1;
    ++service_changes_;
    s.i_pu = cd{};
    s.pe_pu = 0.0;
    s.qe_pu = 0.0;
    candidates_[d] = s;
    candidate_i_sys_pu_[d] = cd{};
  }
}

void GflAvgRmsStore::removed_injections(std::size_t step, std::span<cd> i_pu) const {
  for (std::size_t d = 0; d < size(); ++d) {
    if (trips_.due(d, step)) {
      i_pu[util::uz(slots_[d])] += removed_i_sys_pu_[d];
    }
  }
}

bool GflAvgRmsStore::probe(std::string_view kind, std::string_view name, const double*& target) {
  const std::optional<std::size_t> d = index_of(name);
  if (!d) {
    return false;
  }
  const GflAvgRmsState& st = states_[*d];
  const FastProbes& f = fast_[*d];
  return bind_rms_probe(devices::kGflAvgProbeKinds,
                        {&st.pe_pu, &st.qe_pu, &st.vterm_pu, &st.ip_pu, &st.iq_pu, &st.ipcmd_pu,
                         &st.iqcmd_pu, &st.freq_pu, &st.pll.delta_rad, &st.vd_pu, &st.vq_pu,
                         &st.vdc_pu, &st.pconv_pu, &st.md_pu, &st.mq_pu, &st.rt_mode, &st.dc_trip},
                        kind, target) ||
         bind_rms_probe(kGflRmsProbeKinds, {&f.ok, &f.r, &f.kpc_above, &f.kpc_below, &f.td_s}, kind,
                        target);
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

std::vector<std::size_t> GflAvgRmsStore::event_steps(double dt_s, std::size_t n_steps) {
  return trips_.snap(size(), [&](std::size_t d) { return trip_time_s_.at(d); }, dt_s, n_steps);
}

void GflAvgRmsStore::trip_at(std::size_t d, std::size_t k) {
  trips_.set(d, k, names_.at(d));
}

bool GflAvgRmsStore::breakpoint_reaches_network(const cyber::Params& p) const {
  return index_of(p.device).has_value();
}

bool GflAvgRmsStore::breakpoint_acts(const cyber::Params& p) const {
  if (!index_of(p.device) || p.cls != cyber::Class::Parameter || !p.parameter) {
    return true;
  }
  const control::GflField* f = control::find_gfl_field(*p.parameter);
  return f == nullptr || !(control::is_fast_loop(*f) || f->name == "converter.td_s");
}

std::optional<std::size_t> GflAvgRmsStore::index_of(std::string_view name) const {
  return index_of_name(names_, name);
}

std::optional<std::size_t> GflAvgRmsStore::injector_bytes(const cyber::Params& p,
                                                          const cyber::Grid& g) const {
  const std::optional<std::size_t> d = index_of(p.device);
  if (!d) {
    return std::nullopt;
  }
  if (!initialised_ || !stepped_) {
    throw Error("perturbation '" + p.name + "': GflAvgRmsStore needs inverter '" + p.device +
                "' initialised and its step checked (prepare() binds injectors after both)");
  }
  // The fast loop's rules at the EMT twin's step and grid, the
  // RMS form's own on the lags it steps.
  const double probe_dt_s = probe_dt_s_.at(*d);
  const auto twin_steps =
      static_cast<std::size_t>(std::llround(static_cast<double>(g.n_steps) * g.dt_s / probe_dt_s));
  cyber::check_on_gfl(
      p, params_.at(*d), probe_dt_s,
      cyber::make_grid(probe_dt_s, std::max<std::size_t>(twin_steps, 1), std::nullopt),
      {.step_s = dt_s_, .steps_fast_loop = false});
  if (p.cls != cyber::Class::Parameter) {
    using S = control::GflSignal;
    const S s = cyber::gfl_signal(p.signal.value()).value();
    if (s == S::Ip || s == S::Iq || s == S::Vd || s == S::Vq || s == S::Md || s == S::Mq ||
        s == S::PllVq) {
      throw NetlistError(std::format(
          "perturbation '{}' on {}: signal {} has no tap point in the RMS form: the inner loop "
          "and the modulator sit at their quasi-steady state i = i*, and the PLL's v_q is solved "
          "inside the step's end angle",
          p.name, names_.at(*d), cyber::to_string(p.signal.value())));
    }
    return 0;
  }
  const control::GflParams changed = cyber::changed_gfl_params(params_.at(*d), p);
  refuse_stiff_slow_lags(changed, dt_s_,
                         std::format("perturbation '{}' on {}", p.name, names_.at(*d)));
  if (std::optional<std::string> why = outside_region(*d, changed.pll)) {
    throw NetlistError(std::format("perturbation '{}' on {}: {}", p.name, names_.at(*d), *why));
  }
  return sizeof(GflRmsController) + sizeof(control::Pll) + names_.at(*d).size();
}

cyber::Binding GflAvgRmsStore::bind_injector(const cyber::Params& p, bool install) {
  const std::optional<std::size_t> d = index_of(p.device);
  if (!d || !initialised_ || !stepped_) {
    throw Error("perturbation '" + p.name + "': GflAvgRmsStore::bind_injector needs inverter '" +
                p.device + "' prepared (call injector_bytes first)");
  }
  const std::size_t m = *d;
  if (p.cls != cyber::Class::Parameter) {
    const std::size_t i = control::gfl_index(cyber::gfl_signal(p.signal.value()).value());
    return {.tap = install ? taps_.install(m, i) : nullptr, .x = &states_.at(m).chain.x.at(i)};
  }
  const control::GflField* f = p.parameter ? control::find_gfl_field(*p.parameter) : nullptr;
  if (f == nullptr) {
    throw Error("perturbation '" + p.name + "': names no controller setting of '" + p.device +
                "' (cyber::check_on_gfl refuses such a record first)");
  }
  const double base = control::gfl_field_value(*f, params_.at(m));
  if (!install) {
    return {.base = base};
  }
  const control::GflParams changed = cyber::changed_gfl_params(params_.at(m), p);
  const auto s = alt_.add(
      m, {.chain = control::GflChain(changed, dt_s_), .fast = fast_of(m, changed)},
      control::named_pll(changed.pll, f_hz_.at(m), names_.at(m)), f_hz_.at(m), params_.at(m).pll);
  return {.alternate = s.on, .weight = p.rise_s ? s.weight : nullptr, .base = base};
}

void GflAvgRmsStore::clear_injectors() {
  taps_.clear(size());
  alt_.clear(size());
}

}  // namespace dommel::rms::detail
