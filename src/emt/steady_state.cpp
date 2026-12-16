// Sinusoidal steady state of the discretised network (Simulator::
// set_steady_state): one complex MNA solve at the trapezoidal rule's
// bilinear-transform frequency, so the node phasors it returns are an exact
// steady state of the simulation itself, not merely of the continuous
// circuit (they differ by O((w h)^2)).

#include "dommel/errors.hpp"

#include "emt/circuit.hpp"
#include "emt/complex_lu.hpp"
#include "emt/csc_pattern.hpp"
#include "util/elementary.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <memory>
#include <numbers>
#include <numeric>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

namespace dommel::emt::detail {

namespace {

using cd = std::complex<double>;

template <class... Ts>
struct Overloaded : Ts... {
  using Ts::operator()...;
};
template <class... Ts>
Overloaded(Ts...) -> Overloaded<Ts...>;

/// True if a PWL is identically zero on (-inf, 0): its held first value is
/// 0, every point before 0 is 0, and no segment from a point before 0 rises
/// towards a nonzero point at or after 0.
bool pwl_zero_before_start(const Pwl& p) {
  const auto& pts = p.points;
  if (pts.front().second != 0.0) {
    return false;
  }
  const auto next = std::ranges::find_if(pts, [](const auto& pt) { return pt.first >= 0.0; });
  if (std::any_of(pts.begin(), next, [](const auto& pt) { return pt.second != 0.0; })) {
    return false;
  }
  return next == pts.begin() || next == pts.end() || next->second == 0.0;
}

struct CompressedPhasorMatrix {
  CscPattern pattern;
  std::vector<cd> values;  // one per entry of pattern
};

/// The phasor system's matrix in CSC, rows ascending in each column.
/// Duplicate entries are summed in stamping order (a stable sort by column
/// then row), the order Eigen's setFromTriplets summed them in, so the
/// matrix's bits are those of that sum.
CompressedPhasorMatrix compress(const PhasorSystem& sys, int n) {
  std::vector<std::size_t> order(sys.entries.size());
  std::iota(order.begin(), order.end(), std::size_t{0});
  std::ranges::stable_sort(order, [&](std::size_t l, std::size_t r) {
    const auto& [lr, lc] = sys.entries[l].first;
    const auto& [rr, rc] = sys.entries[r].first;
    return std::pair{lc, lr} < std::pair{rc, rr};
  });
  CompressedPhasorMatrix m;
  m.pattern.n = n;
  m.pattern.col_ptr.assign(static_cast<std::size_t>(n) + 1, 0);
  int last_row = -1;
  int last_col = -1;
  for (const std::size_t k : order) {
    const auto& [rc, y] = sys.entries[k];
    if (rc.first == last_row && rc.second == last_col) {
      m.values.back() += y;
      continue;
    }
    last_row = rc.first;
    last_col = rc.second;
    m.pattern.row_idx.push_back(rc.first);
    m.values.push_back(y);
    ++m.pattern.col_ptr.at(static_cast<std::size_t>(rc.second) + 1);
  }
  std::partial_sum(m.pattern.col_ptr.begin(), m.pattern.col_ptr.end(), m.pattern.col_ptr.begin());
  return m;
}

}  // namespace

cd source_phasor(const Waveform& w, double frequency_hz, std::string_view owner) {
  const auto fail = [&](const std::string& why) -> cd {
    throw NetlistError("steady state: source " + std::string(owner) + " " + why);
  };
  return std::visit(
      Overloaded{
          [&](const Sine& s) -> cd {
            if (s.offset != 0.0) {
              return fail("has a nonzero offset (a DC component has no phasor)");
            }
            if (s.amplitude == 0.0) {
              return {};
            }
            if (s.freq_hz != frequency_hz) {
              return fail("is a Sine at " + std::to_string(s.freq_hz) + " Hz, not the " +
                          std::to_string(frequency_hz) + " Hz steady state");
            }
            // A sin(wt + phi) = Re{A e^{j(phi - pi/2)} e^{jwt}}.
            return util::polar(s.amplitude, s.phase_rad - (std::numbers::pi / 2.0));
          },
          [&](const Dc& d) -> cd {
            return d.value == 0.0 ? cd{} : fail("is a nonzero Dc (no phasor)");
          },
          [&](const Step& s) -> cd {
            return s.amplitude == 0.0 || s.t0 >= 0.0
                       ? cd{}
                       : fail("is a Step already on before t = 0 (no phasor)");
          },
          [&](const Ramp& r) -> cd {
            return r.slope == 0.0 || r.t0 >= 0.0
                       ? cd{}
                       : fail("is a Ramp already rising before t = 0 (no phasor)");
          },
          [&](const Pwl& p) -> cd {
            return pwl_zero_before_start(p) ? cd{}
                                            : fail("is a PWL nonzero before t = 0 (no phasor)");
          },
      },
      w);
}

double phasor_tan_half(double h_s, double frequency_hz) {
  return util::tangent(2.0 * std::numbers::pi * frequency_hz * h_s / 2.0);
}

std::vector<cd> solve_steady_state(const Circuit& c, const Netlist& net, double frequency_hz,
                                   std::span<const PhasorStamp> phasor_stamp) {
  PhasorSystem sys;
  sys.frequency_hz = frequency_hz;
  sys.omega = 2.0 * std::numbers::pi * frequency_hz;
  sys.tan_half = phasor_tan_half(c.h, frequency_hz);
  sys.rhs.assign(static_cast<std::size_t>(c.n), cd{});

  // Every node gets a (zero) diagonal entry, as in the real pattern, so an
  // isolated node gives a clean singular-matrix error.
  for (int k = 0; k < c.node_count; ++k) {
    sys.add(k, k, cd{});
  }
  const auto& rs = c.resistors;
  for (std::size_t e = 0; e < rs.g.size(); ++e) {
    sys.add_admittance(rs.a.at(e), rs.b.at(e), rs.g.at(e));
  }
  // Trapezoidal steady state (see apply_initial_phasors): inductor
  // -j g / tan_half, capacitor j tan_half g.
  const auto& ls = c.inductors;
  for (std::size_t e = 0; e < ls.g.size(); ++e) {
    sys.add_admittance(ls.a.at(e), ls.b.at(e), cd{0.0, -ls.g.at(e) / sys.tan_half});
  }
  const auto& cs = c.capacitors;
  for (std::size_t e = 0; e < cs.g.size(); ++e) {
    sys.add_admittance(cs.a.at(e), cs.b.at(e), cd{0.0, cs.g.at(e) * sys.tan_half});
  }
  const auto& sw = c.switches;
  for (std::size_t e = 0; e < sw.a.size(); ++e) {
    sys.add_admittance(sw.a.at(e), sw.b.at(e),
                       sw.closed.at(e) != 0 ? sw.g_on.at(e) : sw.g_off.at(e));
  }
  const auto& vs = c.voltage_sources;
  for (std::size_t e = 0; e < vs.row.size(); ++e) {
    const int k = vs.row.at(e);
    sys.add(vs.pos.at(e), k, 1.0);
    sys.add(k, vs.pos.at(e), 1.0);
    sys.add(vs.neg.at(e), k, -1.0);
    sys.add(k, vs.neg.at(e), -1.0);
    sys.inject(k, source_phasor(vs.w.at(e), frequency_hz, net.voltage_sources().at(e).name));
  }
  const auto& is = c.current_sources;
  for (std::size_t e = 0; e < is.w.size(); ++e) {
    const cd p = source_phasor(is.w.at(e), frequency_hz, net.current_sources().at(e).name);
    sys.inject(is.to.at(e), p);
    sys.inject(is.from.at(e), -p);
  }
  add_line_phasor_stamps(c, sys);
  add_transformer_phasor_stamps(c, sys);
  add_coupled_inductor_phasor_stamps(c, sys);
  for (const auto& stamp : phasor_stamp) {
    stamp(sys);
  }

  const CompressedPhasorMatrix a = compress(sys, c.n);
  // KLU's complex LU when the build has it: its pivot magnitudes and
  // quotients are SuiteSparse's own code,
  // so the factors do not depend on the C library.
  const std::unique_ptr<ComplexLu> lu = make_complex_lu(a.pattern, true);
  if (!lu->factor(a.pattern, a.values, true)) {
    throw SolverError("steady state: singular phasor system at " + std::to_string(frequency_hz) +
                      " Hz");
  }
  std::vector<cd> x = sys.rhs;
  lu->solve(x, 1);
  if (!std::ranges::all_of(
          x, [](cd z) { return std::isfinite(z.real()) && std::isfinite(z.imag()); })) {
    throw SolverError("steady state: phasor solve failed at " + std::to_string(frequency_hz) +
                      " Hz");
  }
  x.resize(static_cast<std::size_t>(c.node_count));
  return x;
}

}  // namespace dommel::emt::detail
