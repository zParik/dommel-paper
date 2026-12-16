#include "devices/zip_load.hpp"

#include "dommel/netlist.hpp"

#include "devices/store_lookup.hpp"
#include "devices/zip_law.hpp"
#include "emt/circuit.hpp"
#include "emt/device.hpp"
#include "util/arctangent.hpp"
#include "util/elementary.hpp"
#include "util/magnitude.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <memory>
#include <numbers>
#include <optional>
#include <span>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::devices {

namespace {

using cd = std::complex<double>;
using emt::detail::Rule;

constexpr cd kA{-0.5, std::numbers::sqrt3 / 2.0};  // e^{j 2pi/3}

// Per-step code indexes fixed-size arrays with operator[] (sizes set at
// construction), as the engine's own kernels do.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access,cppcoreguidelines-pro-bounds-constant-array-index)

/// Instantaneous (or phasor) space vector (2/3)(a + kA b + kA^2 c).
cd space_vector(double a, double b, double c) {
  return (2.0 / 3.0) * (a + (kA * b) + (util::multiply(kA, kA) * c));
}

/// The space-vector current the rated companion (Y0 = conj(S0) ipk / v0,
/// stamped as g0 plus the reactive branch) does *not* already draw: the
/// departure of the actual ZIP law from the rated admittance,
///   ipk [conj(S(v))/v - conj(S0) v] e^{j theta},
/// zero at v = 1 whenever the ZIP coefficients sum to 1 (S(1) = S0 exactly
/// then). Below kZipMinPu the whole target current -- not just this
/// residual -- is 0 (de-energised start), so the caller must not add a
/// rated-Y0 term on top in that regime; this function accounts for that
/// itself by returning 0 outright (conj(S0) v is also ~0 there).
cd correction_isv(const ZipLoadParams& p, double ipk, double v, double theta) {
  if (v <= kZipMinPu) {
    return {};
  }
  const cd s = zip_power(p, v);
  const cd y = (std::conj(s) / v) - (std::conj(cd{p.p0_pu, p.q0_pu}) * v);
  return ipk * y * util::polar(1.0, theta);
}

}  // namespace

ZipLoadStore::ZipLoadStore(std::vector<ZipLoad> loads, double h) : loads_(std::move(loads)) {
  const std::size_t n = loads_.size();
  c_.resize(n);
  s_.assign(n, State{});
  slot_.assign(n, {});
  for (std::size_t d = 0; d < n; ++d) {
    const ZipLoadParams& p = loads_[d].p;
    Constants& k = c_[d];
    k.v0 = std::sqrt(2.0 / 3.0) * p.vbase_kv * kVPerKv;
    k.s_base = p.base_mva * kVaPerMva;
    k.ipk = 2.0 * k.s_base / (3.0 * k.v0);
    k.tau = 1.0 / p.f_hz;
    k.omega = 2.0 * std::numbers::pi * p.f_hz;
    const double y0 = k.ipk / k.v0;  // |Y0| per unit (P0, Q0) = 1
    k.g0 = p.p0_pu * y0;
    const double tan_half = util::tangent(k.omega * h / 2.0);
    if (p.q0_pu > 0.0) {  // lagging (negative susceptance): parallel inductor
      k.reactive = Reactive::Inductor;
      k.gx = tan_half * p.q0_pu * y0;
    } else if (p.q0_pu < 0.0) {  // leading (positive susceptance): parallel capacitor
      k.reactive = Reactive::Capacitor;
      k.gx = -p.q0_pu * y0 / tan_half;
    }
  }
}

void ZipLoadStore::collect_pattern(emt::detail::PatternBuilder& pb) {
  for (const auto& l : loads_) {
    for (const int a : l.nodes) {
      pb.add_two_terminal(a, ground);
    }
  }
}

void ZipLoadStore::stamp(emt::detail::Circuit& c) {
  for (std::size_t d = 0; d < loads_.size(); ++d) {
    const auto& nd = loads_[d].nodes;
    const double g = c_[d].g0 + c_[d].gx;
    for (std::size_t ph = 0; ph < 3; ++ph) {
      const auto slot = emt::detail::conductance_slots(c.pattern, nd[ph], ground);
      slot_[d][ph] = slot;
      emt::detail::add_conductance(c.values, slot, g);
    }
  }
}

void ZipLoadStore::connect_dc_paths(emt::detail::NodeUnionFind& uf) const {
  // Each phase reaches the grounded neutral through the stamped admittance.
  for (const auto& l : loads_) {
    for (const int a : l.nodes) {
      uf.unite(a, ground);
    }
  }
}

void ZipLoadStore::phasor_stamp(emt::detail::PhasorSystem& sys) {
  for (std::size_t d = 0; d < loads_.size(); ++d) {
    const ZipLoadParams& p = loads_[d].p;
    const Constants& k = c_[d];
    // Y_pf: the (plain, undiscretised -- this is a linear phasor solve, not
    // a real-time companion, so no s = j (2/h) tan(wh/2) warping applies)
    // admittance that reproduces S(v_pf) exactly whenever the network's own
    // solved magnitude at this bus comes out to v_pf: the same
    // linearise-around-the-known-operating-point technique the
    // constant-impedance load builder already uses (Z = |V0|^2/conj(S0)
    // from the power flow). See the header's note on phasor_stamp() for why no
    // extra injection is needed on top, unlike the rated-point (v = 1)
    // admittance stamp() and inject()/initialise() still use.
    const cd s_pf = zip_power(p, p.v_pf_pu);
    const cd y_pf = k.ipk * std::conj(s_pf) / (k.v0 * p.v_pf_pu * p.v_pf_pu);
    const auto& nd = loads_[d].nodes;
    for (std::size_t ph = 0; ph < 3; ++ph) {
      sys.add_admittance(nd[ph], ground, y_pf);
    }
  }
}

void ZipLoadStore::initialise(const emt::detail::Circuit& /*c*/,
                              const emt::detail::NodePhasors& p) {
  for (std::size_t d = 0; d < loads_.size(); ++d) {
    const auto& nd = loads_[d].nodes;
    const Constants& k = c_[d];
    State& st = s_[d];
    st = State{};  // zero state
    if (p.v.empty()) {
      continue;
    }
    const cd va = emt::detail::phasor_at(p.v, nd[0]);
    const cd vb = emt::detail::phasor_at(p.v, nd[1]);
    const cd vc = emt::detail::phasor_at(p.v, nd[2]);
    st.va = va.real();
    st.vb = vb.real();
    st.vc = vc.real();
    const std::array<cd, 3> vph = {va, vb, vc};
    const cd vsv = space_vector(st.va, st.vb, st.vc);
    const double m0 = util::magnitude(vsv) / k.v0;
    st.vf = m0;
    st.m_prev = m0;
    const double theta = m0 > kZipMinPu ? util::full_angle(vsv.imag(), vsv.real()) : 0.0;
    const cd corr = correction_isv(loads_[d].p, k.ipk, st.vf, theta);
    const std::array<double, 3> corr_abc = {corr.real(),
                                            util::multiply(util::multiply(corr, kA), kA).real(),
                                            util::multiply(corr, kA).real()};
    const std::array<double, 3> v = {st.va, st.vb, st.vc};
    for (std::size_t ph = 0; ph < 3; ++ph) {
      cd ix_phasor{};
      if (k.reactive == Reactive::Inductor) {
        ix_phasor = vph[ph] * cd{0.0, -k.gx / p.tan_half};
      } else if (k.reactive == Reactive::Capacitor) {
        ix_phasor = vph[ph] * cd{0.0, k.gx * p.tan_half};
      }
      st.ix[ph] = ix_phasor.real();
      st.corr[ph] = corr_abc[ph];
      // The recorded currents at row 0 are the stored (target) ones (see
      // Simulator::set_initial_phasors): g0 v + ix + corr, all evaluated at
      // the stored (t = 0) voltage.
      st.i[ph] = (k.g0 * v[ph]) + st.ix[ph] + st.corr[ph];
    }
    st.pe = ((st.va * st.i[0]) + (st.vb * st.i[1]) + (st.vc * st.i[2])) / k.s_base;
    st.qe =
        (((st.vb - st.vc) * st.i[0]) + ((st.vc - st.va) * st.i[1]) + ((st.va - st.vb) * st.i[2])) /
        std::numbers::sqrt3 / k.s_base;
  }
}

void ZipLoadStore::inject(std::span<double> rhs, double t, Rule rule) {
  for (std::size_t d = 0; d < loads_.size(); ++d) {
    const Constants& k = c_[d];
    State& st = s_[d];
    // Predicted terminal voltage: the last known space vector rotated
    // forward by the nominal omega (exact for a steady f_hz sinusoid; see
    // the header comment). Rule::Initial's solve is at t_last itself (row
    // 0), so no rotation applies there.
    const cd vsv_last = space_vector(st.va, st.vb, st.vc);
    const cd vsv_pred = rule == Rule::Initial
                            ? vsv_last
                            : util::multiply(vsv_last, util::polar(1.0, k.omega * (t - st.t_last)));
    const double theta =
        st.vf > kZipMinPu ? util::full_angle(vsv_pred.imag(), vsv_pred.real()) : 0.0;
    const cd corr = correction_isv(loads_[d].p, k.ipk, st.vf, theta);
    const std::array<double, 3> corr_abc = {corr.real(),
                                            util::multiply(util::multiply(corr, kA), kA).real(),
                                            util::multiply(corr, kA).real()};
    const std::array<double, 3> v = {st.va, st.vb, st.vc};  // last known/solved (= predicted base)
    const auto& nd = loads_[d].nodes;
    for (std::size_t ph = 0; ph < 3; ++ph) {
      // Reactive branch companion history, same rules as the netlist's own
      // InductorStore ("i = g v + i_hist") / CapacitorStore ("i = g v -
      // i_hist", stored here negated so the same "i = g_x v + ih" applies
      // uniformly in update()).
      double ih = 0.0;
      if (k.reactive == Reactive::Inductor) {
        const double gv = k.gx * v[ph];
        ih = rule == Rule::Trapezoidal         ? st.ix[ph] + gv
             : rule == Rule::BackwardEulerHalf ? st.ix[ph]
                                               : st.ix[ph] - gv;
      } else if (k.reactive == Reactive::Capacitor) {
        const double gv = k.gx * v[ph];
        const double hist = rule == Rule::Trapezoidal         ? gv + st.ix[ph]
                            : rule == Rule::BackwardEulerHalf ? gv
                                                              : gv - st.ix[ph];
        ih = -hist;
      }
      st.ihx[ph] = ih;
      st.corr[ph] = corr_abc[ph];
      // The device draws g0 v + gx v + ih + corr from the node (a Norton
      // load, g0 + gx already stamped in the matrix); rhs holds current
      // sourced *into* the node, so the drawn (history + correction) part
      // enters negated; without it the device would be a net source.
      emt::detail::inject(rhs, nd[ph], -(st.corr[ph] + ih));
    }
  }
}

void ZipLoadStore::set_currents(std::size_t d, const std::array<double, 3>& v) {
  const Constants& k = c_[d];
  State& st = s_[d];
  for (std::size_t ph = 0; ph < 3; ++ph) {
    if (k.reactive != Reactive::None) {
      st.ix[ph] = (k.gx * v[ph]) + st.ihx[ph];
    }
    st.i[ph] = (k.g0 * v[ph]) + st.ix[ph] + st.corr[ph];
  }
  const auto [va, vb, vc] = v;
  st.pe = ((va * st.i[0]) + (vb * st.i[1]) + (vc * st.i[2])) / k.s_base;
  st.qe = (((vb - vc) * st.i[0]) + ((vc - va) * st.i[1]) + ((va - vb) * st.i[2])) /
          std::numbers::sqrt3 / k.s_base;
}

void ZipLoadStore::update(std::span<const double> x, double t, Rule /*rule*/) {
  for (std::size_t d = 0; d < loads_.size(); ++d) {
    const Constants& k = c_[d];
    State& st = s_[d];
    const auto& nd = loads_[d].nodes;
    const double va = emt::detail::at(x, nd[0]);
    const double vb = emt::detail::at(x, nd[1]);
    const double vc = emt::detail::at(x, nd[2]);
    set_currents(d, {va, vb, vc});
    // |V| filter, plain trapezoidal with dt = t - t_last (correct for a CDA
    // half step too; see the header comment for why no Rule branch is
    // needed here).
    const double dt = t - st.t_last;
    const double m = util::magnitude(space_vector(va, vb, vc)) / k.v0;
    const double kk = dt / (2.0 * k.tau);
    st.vf = ((st.vf * (1.0 - kk)) + (kk * (st.m_prev + m))) / (1.0 + kk);
    st.m_prev = m;
    st.va = va;
    st.vb = vb;
    st.vc = vc;
    st.t_last = t;
  }
}

void ZipLoadStore::save_stage(std::size_t slot) {
  for (State& st : s_) {
    st.v_stage.at(slot) = {st.va, st.vb, st.vc};
    st.ix_stage.at(slot) = st.ix;
  }
}

void ZipLoadStore::restage(const emt::detail::StageWeights& w) {
  for (State& st : s_) {
    const std::array<double, 3> v = emt::detail::stage_start(st.v_stage, w);
    st.va = v[0];
    st.vb = v[1];
    st.vc = v[2];
    st.ix = emt::detail::stage_start(st.ix_stage, w);
  }
}

void ZipLoadStore::inject_restage(std::span<double> rhs, double /*t*/) {
  for (std::size_t d = 0; d < loads_.size(); ++d) {
    const Constants& k = c_[d];
    State& st = s_[d];
    const std::array<double, 3> v = {st.va, st.vb, st.vc};  // the stage's start
    for (std::size_t ph = 0; ph < 3; ++ph) {
      // The backward-Euler h/2 histories of inject(); st.corr is held.
      double ih = 0.0;
      if (k.reactive == Reactive::Inductor) {
        ih = st.ix[ph];
      } else if (k.reactive == Reactive::Capacitor) {
        ih = -(k.gx * v[ph]);
      }
      st.ihx[ph] = ih;
      emt::detail::inject(rhs, loads_[d].nodes[ph], -(st.corr[ph] + ih));
    }
  }
}

void ZipLoadStore::update_restage(std::span<const double> x, double /*t*/) {
  for (std::size_t d = 0; d < loads_.size(); ++d) {
    State& st = s_[d];
    const auto& nd = loads_[d].nodes;
    const std::array<double, 3> v = {emt::detail::at(x, nd[0]), emt::detail::at(x, nd[1]),
                                     emt::detail::at(x, nd[2])};
    set_currents(d, v);
    st.va = v[0];
    st.vb = v[1];
    st.vc = v[2];
  }
}

bool ZipLoadStore::probe(std::string_view kind, std::string_view name,
                         emt::detail::ProbeTarget& target) {
  const auto d = index_by_name(loads_, name);
  if (!d) {
    return false;
  }
  const State& st = s_[*d];
  return bind_probe(kZipProbeKinds, {&st.i[0], &st.i[1], &st.i[2], &st.pe, &st.qe, &st.vf}, kind,
                    target);
}

bool ZipLoadStore::has_probe_kind(std::string_view kind) const {
  return has_kind(kZipProbeKinds, kind);
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access,cppcoreguidelines-pro-bounds-constant-array-index)

std::unique_ptr<emt::detail::DeviceStore> make_zip_load_store(const Netlist& net, double h) {
  if (net.zip_loads().empty()) {
    return nullptr;
  }
  return std::make_unique<ZipLoadStore>(net.zip_loads(), h);
}

}  // namespace dommel::devices
