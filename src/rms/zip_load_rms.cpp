#include "rms/zip_load_rms.hpp"

#include "dommel/errors.hpp"

#include "build/case_topology.hpp"
#include "devices/zip_law.hpp"
#include "rms/dc_elements.hpp"
#include "util/index.hpp"
#include "util/magnitude.hpp"

#include <complex>
#include <cstddef>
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

/// The power V conj(I_L) of the drawn current at |V| = `m_pu` and
/// filtered magnitude `vf_pu`, with the law's S(vf) = `s_vf_pu`, written
/// out as |V| conj(bracket):
///   S0 (|V| - v) |V| + S(v) (|V| / v),
/// in real arithmetic, grouped so that at v = |V| it is S(v) exactly (the
/// quotient is 1.0 and the first term 0): the rest state's probe is the
/// law's value, as the power flow's load record is.
cd zip_drawn_power_pu(const ZipLoadParams& p, double vf_pu, double m_pu, cd s_vf_pu) {
  const cd s0{p.p0_pu, p.q0_pu};
  return (s0 * ((m_pu - vf_pu) * m_pu)) + (s_vf_pu * (m_pu / vf_pu));
}

/// The drawn current at terminal voltage `v_pu` of magnitude `m_pu` with the
/// law's S(vf) = `s_vf_pu`: the bracket conj(S0) |V| + conj(S(v)) / v -
/// conj(S0) v in real arithmetic on the two real divisors v and |V| (no complex
/// division on the step path), its two S0
/// terms grouped as conj(S0) (|V| - v) so that at v = |V| the bracket is
/// conj(S(v)) / v exactly and the rest state is the power flow's load current
/// to the rounding of one division and one rotation.
/// Zero at or below kZipMinPu.
cd drawn_current_pu(const ZipLoadParams& p, double vf_pu, cd v_pu, double m_pu, cd s_vf_pu) {
  if (vf_pu <= devices::kZipMinPu || m_pu <= devices::kZipMinPu) {
    return {};
  }
  const double dv_pu = m_pu - vf_pu;
  const cd bracket{(p.p0_pu * dv_pu) + (s_vf_pu.real() / vf_pu),
                   -((p.q0_pu * dv_pu) + (s_vf_pu.imag() / vf_pu))};
  return util::multiply(v_pu / m_pu, bracket);
}

/// The current and the probe values of `s` at terminal voltage `v_pu` from
/// its filtered magnitude s.vf_pu: pe and qe are the power of the drawn
/// current, as the EMT device's pe and qe are the power of its phase
/// currents (ZipLoadStore::update).
void finish_state(ZipLoadRmsState& s, const ZipLoadParams& p, cd v_pu) {
  // |V| and S(vf) once for the current and the power.
  const double m_pu = util::magnitude(v_pu);
  const cd s_vf_pu = devices::zip_power(p, s.vf_pu);
  s.i_pu = drawn_current_pu(p, s.vf_pu, v_pu, m_pu, s_vf_pu);
  if (s.i_pu == cd{}) {
    s.pe_pu = 0.0;
    s.qe_pu = 0.0;
    return;
  }
  const cd s_pu = zip_drawn_power_pu(p, s.vf_pu, m_pu, s_vf_pu);
  s.pe_pu = s_pu.real();
  s.qe_pu = s_pu.imag();
}

}  // namespace

ZipLoadRmsConstants zip_load_rms_constants(const ZipLoadParams& p, double sys_base_mva) {
  return {.base_ratio = p.base_mva / sys_base_mva,
          .filter = control::wecc::LagSpec{.k = 1.0, .t_s = 1.0 / p.f_hz}};
}

cd zip_drawn_current_pu(const ZipLoadParams& p, double vf_pu, cd v_pu) {
  return drawn_current_pu(p, vf_pu, v_pu, util::magnitude(v_pu), devices::zip_power(p, vf_pu));
}

ZipLoadRmsState zip_load_rms_initial_state(const ZipLoadParams& p, cd v_pu) {
  const double vt0_pu = util::magnitude(v_pu);
  ZipLoadRmsState st{.filter = control::wecc::lag_steady(vt0_pu), .vf_pu = vt0_pu, .i_pu = {}};
  finish_state(st, p, v_pu);
  return st;
}

ZipLoadRmsState zip_load_rms_step(const ZipLoadParams& p, const ZipLoadRmsConstants& k,
                                  const ZipLoadRmsState& s, cd v_pu, double dt_s,
                                  control::wecc::Method m) {
  ZipLoadRmsState n{
      .filter = control::wecc::lag_step(s.filter, util::magnitude(v_pu), k.filter, false, dt_s, m),
      .vf_pu = 0.0,
      .i_pu = {}};
  n.vf_pu = n.filter.y;
  finish_state(n, p, v_pu);
  return n;
}

ZipLoadRmsRecord zip_load_rms_record(const grid::Case& c, const pf::Solution& sol,
                                     const grid::Load& load, int slot) {
  const std::size_t b = c.bus_index(load.bus);
  return {.name = build::detail::load_name(load.bus, load.id),
          .slot = slot,
          .params =
              build::detail::zip_load_params(load, c.buses.at(b), c.base_mva, c.f_hz, sol.vm.at(b)),
          .sys_base_mva = c.base_mva};
}

ZipLoadRmsStore::ZipLoadRmsStore(std::vector<ZipLoadRmsRecord> records) {
  const std::size_t n = records.size();
  names_.reserve(n);
  slots_.reserve(n);
  params_.reserve(n);
  constants_.reserve(n);
  for (ZipLoadRmsRecord& r : records) {
    names_.push_back(std::move(r.name));
    slots_.push_back(r.slot);
    params_.push_back(r.params);
    constants_.push_back(zip_load_rms_constants(r.params, r.sys_base_mva));
  }
  states_.assign(n, ZipLoadRmsState{});
  candidates_.assign(n, ZipLoadRmsState{});
  candidate_i_sys_pu_.assign(n, cd{});
}

// The arrays are sized once in the constructor and indexed together.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

void ZipLoadRmsStore::initialise(std::span<const cd> v_pu) {
  for (std::size_t d = 0; d < size(); ++d) {
    states_[d] = zip_load_rms_initial_state(params_[d], v_pu[util::uz(slots_[d])]);
    candidates_[d] = states_[d];
    candidate_i_sys_pu_[d] = -states_[d].i_pu * constants_[d].base_ratio;
  }
}

void ZipLoadRmsStore::step_candidates(std::span<const cd> v_pu, double dt_s,
                                      control::wecc::Method m, std::span<cd> i_pu) {
  for (std::size_t d = 0; d < size(); ++d) {
    const auto slot = util::uz(slots_[d]);
    candidates_[d] = zip_load_rms_step(params_[d], constants_[d], states_[d], v_pu[slot], dt_s, m);
    // The load draws I_L, so its Norton injection is -I_L on the
    // system base.
    candidate_i_sys_pu_[d] = -candidates_[d].i_pu * constants_[d].base_ratio;
    i_pu[slot] += candidate_i_sys_pu_[d];
  }
}

void ZipLoadRmsStore::jacobian_blocks(std::span<const cd> v_pu, double dt_s,
                                      control::wecc::Method m, std::span<Block2x2> blocks) const {
  for (std::size_t d = 0; d < size(); ++d) {
    const ZipLoadRmsConstants& k = constants_[d];
    const auto injection_at = [&](cd v) {
      return -zip_load_rms_step(params_[d], k, states_[d], v, dt_s, m).i_pu * k.base_ratio;
    };
    blocks[d] =
        forward_difference_block(injection_at, v_pu[util::uz(slots_[d])], candidate_i_sys_pu_[d]);
  }
}

void ZipLoadRmsStore::frame_units(std::span<const cd> v_pu, std::span<cd> units) const {
  terminal_frame_units(slots_, v_pu, units);
}

void ZipLoadRmsStore::accept() {
  for (std::size_t d = 0; d < size(); ++d) {
    states_[d] = candidates_[d];
  }
}

void ZipLoadRmsStore::on_event(std::size_t /*step*/) {
  // A load has no event of its own.
}

void ZipLoadRmsStore::switching_admittances(std::span<cd> y60_pu) const {
  for (std::size_t d = 0; d < size(); ++d) {
    const ZipLoadParams& p = params_[d];
    const double b = constants_[d].base_ratio;
    y60_pu[util::uz(slots_[d])] += cd{p.p0_pu * b, -p.q0_pu * b};
  }
}

void ZipLoadRmsStore::dc_elements(DcElements& out) const {
  for (std::size_t d = 0; d < size(); ++d) {
    const ZipLoadParams& p = params_[d];
    const double b = constants_[d].base_ratio;
    if (!(p.p0_pu >= 0.0)) {
      throw NetlistError(std::format(
          "rms: stator_dc_terms: load {} has P0 = {} pu; the DC network "
          "holds a ZIP load's P0 as a conductance to ground, and a "
          "negative one can make a DC mode grow, so it needs P0 >= 0. Run the case with "
          "[rms] stator_dc_terms = false",
          names_[d], p.p0_pu));
    }
    if (p.p0_pu != 0.0) {
      out.conductances.push_back({.slot = slots_[d], .g_pu = p.p0_pu * b});
    }
    if (p.q0_pu > 0.0) {  // the EMT device's parallel inductor (zip_load.cpp)
      out.inductors.push_back({.from = slots_[d],
                               .to = kGround,
                               .ratio = 1.0,
                               .r_pu = 0.0,
                               .x_pu = 1.0 / (p.q0_pu * b),
                               .branch = kNoBranch,
                               .owner = this,
                               .device = d});
    }
  }
}

std::vector<std::size_t> ZipLoadRmsStore::event_steps(double /*dt_s*/, std::size_t /*n_steps*/) {
  return {};
}

bool ZipLoadRmsStore::probe(std::string_view kind, std::string_view name, const double*& target) {
  const std::optional<std::size_t> d = index_of(name);
  if (!d) {
    return false;
  }
  const ZipLoadRmsState& st = states_[*d];
  return bind_rms_probe(devices::kZipRmsProbeKinds, {&st.pe_pu, &st.qe_pu, &st.vf_pu}, kind,
                        target);
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

std::optional<std::size_t> ZipLoadRmsStore::index_of(std::string_view name) const {
  return index_of_name(names_, name);
}

}  // namespace dommel::rms::detail
