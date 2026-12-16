// N-winding (N <= kMaxWindings) coupled inductance. Companion model
// generalises the plain inductor's to a matrix: i(t) = G v(t) + I_hist, with
// v_k = V(from[k]) - V(to[k]), i_k the current flowing from[k] -> to[k], and
// G = (h/2) L^-1 (n x n, SPD; validated by Netlist::add_coupled_inductor).
// Trapezoidal history I_hist = i(t-h) + G v(t-h); backward Euler with step
// h/2 (CDA half step) I_hist = i(t-h), same G, so CDA needs no
// refactorisation -- exactly as for the plain inductor. No MNA branch
// unknown is added: like a plain inductor, the conductance is stamped
// directly between each winding's terminals (here as an n x n block rather
// than a single value).
//
// n = 1 is computed as h / (2L) directly (not via the general matrix
// inverse below) so it matches InductorStore's g bit-for-bit.
//
// Probe i(<name>) is winding 0's current; i(<name>[k]) is winding k's
// (Simulator::probe_current).

#include "emt/circuit.hpp"

#include <algorithm>
#include <array>
#include <complex>
#include <cstddef>
#include <span>
#include <utility>
#include <vector>

namespace dommel::emt::detail {

namespace {

using Mat = std::array<std::array<double, kMaxWindings>, kMaxWindings>;

/// Inverts the n x n (n <= kMaxWindings) upper-left block of `m` by
/// Gauss-Jordan elimination with partial pivoting; entries outside that
/// block are unused. `m` is SPD (Netlist::add_coupled_inductor's Cholesky
/// check), so every pivot is safely nonzero -- this never sees a singular
/// matrix.
Mat invert(Mat m, std::size_t n) {
  Mat inv{};
  for (std::size_t i = 0; i < n; ++i) {
    inv.at(i).at(i) = 1.0;
  }
  for (std::size_t col = 0; col < n; ++col) {
    std::size_t piv = col;
    for (std::size_t r = col + 1; r < n; ++r) {
      if (std::abs(m.at(r).at(col)) > std::abs(m.at(piv).at(col))) {
        piv = r;
      }
    }
    std::swap(m.at(col), m.at(piv));
    std::swap(inv.at(col), inv.at(piv));
    const double d = m.at(col).at(col);
    for (std::size_t j = 0; j < n; ++j) {
      m.at(col).at(j) /= d;
      inv.at(col).at(j) /= d;
    }
    for (std::size_t r = 0; r < n; ++r) {
      if (r == col) {
        continue;
      }
      const double f = m.at(r).at(col);
      if (f == 0.0) {
        continue;
      }
      for (std::size_t j = 0; j < n; ++j) {
        m.at(r).at(j) -= f * m.at(col).at(j);
        inv.at(r).at(j) -= f * inv.at(col).at(j);
      }
    }
  }
  return inv;
}

}  // namespace

void fill_coupled_inductor_store(const Netlist& net, Circuit& c) {
  auto& ci = c.coupled_inductors;
  const double h = c.h_companion;
  for (const auto& e : net.coupled_inductors()) {
    const std::size_t n = e.from.size();
    ci.n.push_back(n);
    for (std::size_t k = 0; k < kMaxWindings; ++k) {
      ci.from.push_back(k < n ? e.from.at(k) : 0);
      ci.to.push_back(k < n ? e.to.at(k) : 0);
    }
    std::array<double, kMaxWindings * kMaxWindings> g_block{};
    if (n == 1) {
      g_block.at(0) = h / (2.0 * e.l.at(0));  // matches InductorStore's g exactly
    } else {
      Mat lm{};
      for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
          lm.at(i).at(j) = e.l.at((i * n) + j);
        }
      }
      const Mat linv = invert(lm, n);
      for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
          g_block.at((i * kMaxWindings) + j) = (h / 2.0) * linv.at(i).at(j);
        }
      }
    }
    for (const double gv : g_block) {
      ci.g.push_back(gv);
    }
  }
  const std::size_t count = ci.n.size();
  ci.i_hist.assign(count * kMaxWindings, 0.0);
  ci.i.assign(count * kMaxWindings, 0.0);
  ci.v.assign(count * kMaxWindings, 0.0);
  ci.slot.assign(count * kMaxWindings * kMaxWindings, Slots{-1, -1, -1, -1});
}

void add_coupled_inductor_pattern(const Circuit& c, std::vector<std::pair<int, int>>& coords) {
  const auto& ci = c.coupled_inductors;
  for (std::size_t e = 0; e < ci.n.size(); ++e) {
    const std::size_t n = ci.n.at(e);
    const std::size_t base = e * kMaxWindings;
    for (std::size_t k = 0; k < n; ++k) {
      const int fk = ci.from.at(base + k);
      const int tk = ci.to.at(base + k);
      for (std::size_t j = 0; j < n; ++j) {
        const int fj = ci.from.at(base + j);
        const int tj = ci.to.at(base + j);
        coords.emplace_back(fk, fj);
        coords.emplace_back(fk, tj);
        coords.emplace_back(tk, fj);
        coords.emplace_back(tk, tj);
      }
    }
  }
}

void stamp_coupled_inductors(Circuit& c) {
  auto& ci = c.coupled_inductors;
  const auto& p = c.pattern;
  std::span<double> values(c.values);
  for (std::size_t e = 0; e < ci.n.size(); ++e) {
    const std::size_t n = ci.n.at(e);
    const std::size_t base = e * kMaxWindings;
    const std::size_t block_base = e * kMaxWindings * kMaxWindings;
    for (std::size_t k = 0; k < n; ++k) {
      const int fk = ci.from.at(base + k);
      const int tk = ci.to.at(base + k);
      for (std::size_t j = 0; j < n; ++j) {
        const int fj = ci.from.at(base + j);
        const int tj = ci.to.at(base + j);
        const std::size_t idx = block_base + (k * kMaxWindings) + j;
        const Slots s = {find_slot(p, fk, fj), find_slot(p, fk, tj), find_slot(p, tk, fj),
                         find_slot(p, tk, tj)};
        ci.slot.at(idx) = s;
        add_conductance(values, s, ci.g.at(idx));
      }
    }
  }
}

void reset_coupled_inductors(Circuit& c) {
  auto& ci = c.coupled_inductors;
  std::ranges::fill(ci.i_hist, 0.0);
  std::ranges::fill(ci.i, 0.0);
  std::ranges::fill(ci.v, 0.0);
}

void init_coupled_inductors(Circuit& c, double tan_half, std::span<const std::complex<double>> v) {
  using cd = std::complex<double>;
  auto& ci = c.coupled_inductors;
  // Trapezoidal steady state, as for the plain inductor: I = (s L)^-1 V =
  // -j G V / tan(omega h / 2), G = (h/2) L^-1.
  const cd k_adm{0.0, -1.0 / tan_half};
  for (std::size_t e = 0; e < ci.n.size(); ++e) {
    const std::size_t n = ci.n.at(e);
    const std::size_t base = e * kMaxWindings;
    const std::size_t block_base = e * kMaxWindings * kMaxWindings;
    std::array<cd, kMaxWindings> vp{};
    for (std::size_t k = 0; k < n; ++k) {
      vp.at(k) = phasor_at(v, ci.from.at(base + k)) - phasor_at(v, ci.to.at(base + k));
    }
    for (std::size_t k = 0; k < n; ++k) {
      cd gv{};
      for (std::size_t j = 0; j < n; ++j) {
        gv += ci.g.at(block_base + (k * kMaxWindings) + j) * vp.at(j);
      }
      ci.v.at(base + k) = vp.at(k).real();
      ci.i.at(base + k) = (k_adm * gv).real();
    }
  }
}

void add_coupled_inductor_phasor_stamps(const Circuit& c, PhasorSystem& sys) {
  using cd = std::complex<double>;
  const auto& ci = c.coupled_inductors;
  // Trapezoidal steady state (see init_coupled_inductors): Y = -j G / tan_half,
  // stamped with the same (from/to) x (from/to) pattern as stamp_coupled_inductors.
  const cd k_adm{0.0, -1.0 / sys.tan_half};
  for (std::size_t e = 0; e < ci.n.size(); ++e) {
    const std::size_t n = ci.n.at(e);
    const std::size_t base = e * kMaxWindings;
    const std::size_t block_base = e * kMaxWindings * kMaxWindings;
    for (std::size_t k = 0; k < n; ++k) {
      const int fk = ci.from.at(base + k);
      const int tk = ci.to.at(base + k);
      for (std::size_t j = 0; j < n; ++j) {
        const int fj = ci.from.at(base + j);
        const int tj = ci.to.at(base + j);
        const cd y = k_adm * ci.g.at(block_base + (k * kMaxWindings) + j);
        sys.add(fk, fj, y);
        sys.add(fk, tj, -y);
        sys.add(tk, fj, -y);
        sys.add(tk, tj, y);
      }
    }
  }
}

// Per-step kernels: indices resolved at build time (see circuit.hpp).
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

void load_coupled_inductor_rhs(Circuit& c, Rule rule, std::span<double> rhs) {
  auto& ci = c.coupled_inductors;
  for (std::size_t e = 0; e < ci.n.size(); ++e) {
    const std::size_t n = ci.n[e];
    const std::size_t base = e * kMaxWindings;
    const std::size_t block_base = e * kMaxWindings * kMaxWindings;
    for (std::size_t k = 0; k < n; ++k) {
      // Trapezoidal i + G v; BE (h/2) i; Rule::Initial (reproduce the stored
      // state) i - G v.
      double ih = ci.i[base + k];
      if (rule != Rule::BackwardEulerHalf) {
        double gv = 0.0;
        for (std::size_t j = 0; j < n; ++j) {
          gv += ci.g[block_base + (k * kMaxWindings) + j] * ci.v[base + j];
        }
        ih += rule == Rule::Trapezoidal ? gv : -gv;
      }
      ci.i_hist[base + k] = ih;
      inject(rhs, ci.from[base + k], -ih);
      inject(rhs, ci.to[base + k], ih);
    }
  }
}

void update_coupled_inductors(Circuit& c, std::span<const double> x) {
  auto& ci = c.coupled_inductors;
  for (std::size_t e = 0; e < ci.n.size(); ++e) {
    const std::size_t n = ci.n[e];
    const std::size_t base = e * kMaxWindings;
    const std::size_t block_base = e * kMaxWindings * kMaxWindings;
    for (std::size_t k = 0; k < n; ++k) {
      ci.v[base + k] = at(x, ci.from[base + k]) - at(x, ci.to[base + k]);
    }
    for (std::size_t k = 0; k < n; ++k) {
      double s = ci.i_hist[base + k];
      for (std::size_t j = 0; j < n; ++j) {
        s += ci.g[block_base + (k * kMaxWindings) + j] * ci.v[base + j];
      }
      ci.i[base + k] = s;
    }
  }
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

}  // namespace dommel::emt::detail
