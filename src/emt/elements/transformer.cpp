// Single-phase two-winding transformer: an ideal ratio n = Np/Ns with one
// MNA branch unknown j (the current into the ideal primary winding) plus an
// optional series winding resistance r and leakage inductance l referred to
// the primary, between p1 and the internal node `<name>.int`.
//
// The series r and l form one companion branch. Trapezoidal (step h):
//   v_n + v_{n-1} = r (i_n + i_{n-1}) + (2l/h)(i_n - i_{n-1})
//   => i_n = g v_n + g (v_{n-1} + (2l/h - r) i_{n-1}),  g = 1/(r + 2l/h).
// Backward Euler with step h/2 (CDA half step):
//   v_n = r i_n + (2l/h)(i_n - i_{n-1})  =>  i_n = g v_n + g (2l/h) i_{n-1},
// with the same g, so CDA needs no refactorisation. With l = 0 the branch is
// a plain resistor (history 0); with r = 0 it reduces to the inductor
// companion model. With r = l = 0 the ideal winding sits directly on p1 and
// no internal node exists.
//
// Probe i(<transformer>) is j, the primary current into the ideal winding at
// its p side (equal to the current entering p1).

#include "emt/circuit.hpp"
#include "util/magnitude.hpp"

#include <algorithm>
#include <array>
#include <complex>
#include <cstddef>
#include <span>
#include <utility>
#include <vector>

namespace dommel::emt::detail {

void fill_transformer_store(const Netlist& net, Circuit& c) {
  auto& tr = c.transformers;
  for (const auto& e : net.transformers()) {
    tr.p1.push_back(e.p1);
    tr.p2.push_back(e.p2);
    tr.s1.push_back(e.s1);
    tr.s2.push_back(e.s2);
    tr.n.push_back(e.ratio);
    const bool series = e.l_leak > 0.0 || e.r_winding > 0.0;
    tr.series.push_back(series ? 1 : 0);
    const double lh = 2.0 * e.l_leak / c.h_companion;
    tr.r.push_back(e.r_winding);
    tr.lh.push_back(lh);
    tr.g.push_back(series ? 1.0 / (e.r_winding + lh) : 0.0);
    if (series) {
      tr.mid.push_back(c.n);
      c.unknown_names.push_back(e.name + ".int");
      ++c.n;
    } else {
      tr.mid.push_back(e.p1);
    }
    tr.row.push_back(c.n);
    c.unknown_names.push_back("branch current of " + e.name);
    ++c.n;
  }
  const std::size_t count = tr.n.size();
  tr.i_hist.assign(count, 0.0);
  tr.i.assign(count, 0.0);
  tr.v.assign(count, 0.0);
  tr.slot.resize(count);
  tr.ideal_slot.resize(count);
}

void add_transformer_pattern(const Circuit& c, std::vector<std::pair<int, int>>& coords) {
  const auto& tr = c.transformers;
  for (std::size_t e = 0; e < tr.n.size(); ++e) {
    const int p1 = tr.p1.at(e);
    const int mid = tr.mid.at(e);
    const int k = tr.row.at(e);
    if (tr.series.at(e) != 0) {
      coords.emplace_back(p1, p1);
      coords.emplace_back(p1, mid);
      coords.emplace_back(mid, p1);
      coords.emplace_back(mid, mid);
    }
    for (const int node : {mid, tr.p2.at(e), tr.s1.at(e), tr.s2.at(e)}) {
      coords.emplace_back(k, node);
      coords.emplace_back(node, k);
    }
  }
}

void stamp_transformers(Circuit& c) {
  auto& tr = c.transformers;
  const auto& p = c.pattern;
  std::span<double> values(c.values);
  for (std::size_t e = 0; e < tr.n.size(); ++e) {
    const int mid = tr.mid.at(e);
    const int k = tr.row.at(e);
    if (tr.series.at(e) != 0) {
      tr.slot.at(e) = conductance_slots(p, tr.p1.at(e), mid);
      add_conductance(values, tr.slot.at(e), tr.g.at(e));
    } else {
      tr.slot.at(e) = {-1, -1, -1, -1};
    }
    const std::array<int, 4> nodes = {mid, tr.p2.at(e), tr.s1.at(e), tr.s2.at(e)};
    const double n = tr.n.at(e);
    const std::array<double, 4> coef = {1.0, -1.0, -n, n};
    auto& s = tr.ideal_slot.at(e);
    for (std::size_t q = 0; q < 4; ++q) {
      s.at(q) = find_slot(p, k, nodes.at(q));
      s.at(q + 4) = find_slot(p, nodes.at(q), k);
      add_value(values, s.at(q), coef.at(q));
      add_value(values, s.at(q + 4), coef.at(q));
    }
  }
}

void reset_transformers(Circuit& c) {
  auto& tr = c.transformers;
  std::ranges::fill(tr.i_hist, 0.0);
  std::ranges::fill(tr.i, 0.0);
  std::ranges::fill(tr.v, 0.0);
}

void init_transformers(Circuit& c, double tan_half, std::span<const std::complex<double>> v) {
  using cd = std::complex<double>;
  auto& tr = c.transformers;
  for (std::size_t e = 0; e < tr.n.size(); ++e) {
    if (tr.series.at(e) == 0) {
      continue;  // j is algebraic (the Rule::Initial solve finds it)
    }
    // Ideal winding: v_mid = v_p2 + n (v_s1 - v_s2). Series branch, from its
    // trapezoidal recursion (r + 2l/h) i_n = v_n + v_{n-1} + (2l/h - r)
    // i_{n-1}: I = V / (r + j tan(omega h / 2) 2l/h) = V / (r + s l).
    const cd mid = phasor_at(v, tr.p2.at(e)) +
                   (tr.n.at(e) * (phasor_at(v, tr.s1.at(e)) - phasor_at(v, tr.s2.at(e))));
    const cd vs = phasor_at(v, tr.p1.at(e)) - mid;
    const cd is = util::divide(vs, cd{tr.r.at(e), tan_half * tr.lh.at(e)});
    tr.v.at(e) = vs.real();
    tr.i.at(e) = is.real();
  }
}

void add_transformer_phasor_stamps(const Circuit& c, PhasorSystem& sys) {
  using cd = std::complex<double>;
  const auto& tr = c.transformers;
  for (std::size_t e = 0; e < tr.n.size(); ++e) {
    const int mid = tr.mid.at(e);
    const int k = tr.row.at(e);
    if (tr.series.at(e) != 0) {
      // Trapezoidal steady state of the series R-L (see init_transformers).
      sys.add_admittance(tr.p1.at(e), mid,
                         util::divide(cd{1.0, 0.0}, cd{tr.r.at(e), sys.tan_half * tr.lh.at(e)}));
    }
    // Ideal winding rows, exactly as stamp_transformers.
    const std::array<int, 4> nodes = {mid, tr.p2.at(e), tr.s1.at(e), tr.s2.at(e)};
    const double n = tr.n.at(e);
    const std::array<double, 4> coef = {1.0, -1.0, -n, n};
    for (std::size_t q = 0; q < 4; ++q) {
      sys.add(k, nodes.at(q), coef.at(q));
      sys.add(nodes.at(q), k, coef.at(q));
    }
  }
}

// Per-step kernels: indices resolved at build time (see circuit.hpp).
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

void load_transformer_rhs(Circuit& c, Rule rule, std::span<double> rhs) {
  auto& tr = c.transformers;
  for (std::size_t e = 0; e < tr.n.size(); ++e) {
    if (tr.series[e] == 0 || tr.lh[e] == 0.0) {
      continue;  // no series branch, or purely resistive: no history
    }
    const double g = tr.g[e];
    // Rule::Initial reproduces the stored state: i = g v + i_hist.
    const double ih = rule == Rule::Trapezoidal ? g * (tr.v[e] + (tr.lh[e] - tr.r[e]) * tr.i[e])
                      : rule == Rule::BackwardEulerHalf ? g * tr.lh[e] * tr.i[e]
                                                        : tr.i[e] - (g * tr.v[e]);
    tr.i_hist[e] = ih;
    inject(rhs, tr.p1[e], -ih);
    inject(rhs, tr.mid[e], ih);
  }
}

void update_transformers(Circuit& c, std::span<const double> x) {
  auto& tr = c.transformers;
  for (std::size_t e = 0; e < tr.n.size(); ++e) {
    if (tr.series[e] == 0) {
      continue;
    }
    const double v = at(x, tr.p1[e]) - at(x, tr.mid[e]);
    tr.v[e] = v;
    tr.i[e] = tr.g[e] * v + tr.i_hist[e];
  }
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

}  // namespace dommel::emt::detail
