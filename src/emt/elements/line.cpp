// Bergeron (lossless) transmission line. Each end is a conductance 1/zc to
// ground in parallel with a history current source built from the far end's
// voltage and current tau seconds earlier. The pattern entries are just the
// two diagonals, so the line never changes the matrix after build; all
// per-step work is history: read the ring buffers at t - tau (linear
// interpolation between the bracketing grid samples; before t = 0 zero, or
// the steady-state past written by init_lines) and write the new end values
// after each full grid solve.
//
// Probe i(<line>) is i_ab, the current entering the line at end a.

#include "dommel/errors.hpp"

#include "emt/circuit.hpp"
#include "emt/delay_ring.hpp"
#include "util/elementary.hpp"
#include "util/magnitude.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace dommel::emt::detail {

void fill_line_store(const Netlist& net, Circuit& c) {
  auto& ln = c.lines;
  ln.buf_begin.assign(1, 0);
  for (const auto& e : net.lines()) {
    if (!(e.tau >= c.h)) {
      throw NetlistError(e.name + ": travel time tau must be >= dt");
    }
    const double q = e.tau / c.h;  // >= 1 since tau >= h
    ln.name.push_back(e.name);
    ln.a.push_back(e.a);
    ln.b.push_back(e.b);
    ln.g.push_back(1.0 / e.zc);
    ln.tau_steps.push_back(q);
    const auto cap = static_cast<std::size_t>(std::ceil(q)) + 2;
    ln.cap.push_back(cap);
    ln.buf_begin.push_back(ln.buf_begin.back() + cap);
  }
  const std::size_t count = ln.g.size();
  ln.hist_a.assign(count, 0.0);
  ln.hist_b.assign(count, 0.0);
  ln.v_a.assign(count, 0.0);
  ln.v_b.assign(count, 0.0);
  ln.i_ab.assign(count, 0.0);
  ln.i_ba.assign(count, 0.0);
  ln.slot.resize(count);
}

void add_line_pattern(const Circuit& c, std::vector<std::pair<int, int>>& coords) {
  const auto& ln = c.lines;
  for (std::size_t e = 0; e < ln.g.size(); ++e) {
    coords.emplace_back(ln.a.at(e), ln.a.at(e));
    coords.emplace_back(ln.b.at(e), ln.b.at(e));
  }
}

void stamp_lines(Circuit& c) {
  auto& ln = c.lines;
  std::span<double> values(c.values);
  for (std::size_t e = 0; e < ln.g.size(); ++e) {
    Slots& s = ln.slot.at(e);
    s = {find_slot(c.pattern, ln.a.at(e), ln.a.at(e)), -1, -1,
         find_slot(c.pattern, ln.b.at(e), ln.b.at(e))};
    add_value(values, s.at(0), ln.g.at(e));
    add_value(values, s.at(3), ln.g.at(e));
  }
}

void reset_lines(Circuit& c) {
  auto& ln = c.lines;
  const std::size_t total = ln.buf_begin.back();
  // assign() reuses capacity after the first call (sizes never change).
  ln.buf_va.assign(total, 0.0);
  ln.buf_vb.assign(total, 0.0);
  ln.buf_iab.assign(total, 0.0);
  ln.buf_iba.assign(total, 0.0);
  std::ranges::fill(ln.hist_a, 0.0);
  std::ranges::fill(ln.hist_b, 0.0);
  std::ranges::fill(ln.v_a, 0.0);
  std::ranges::fill(ln.v_b, 0.0);
  std::ranges::fill(ln.i_ab, 0.0);
  std::ranges::fill(ln.i_ba, 0.0);
  ln.write_step = kOffGrid;
}

// Per-step kernels: indices resolved at build time (see circuit.hpp).
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

namespace {

/// Line `e`'s ring of buffer `buf` (emt/delay_ring.hpp): its cap slots.
std::span<const double> ring_of(const LineStore& ln, const std::vector<double>& buf,
                                std::size_t e) {
  return std::span<const double>(buf).subspan(ln.buf_begin[e], ln.cap[e]);
}

}  // namespace

void load_line_rhs(Circuit& c, double t, std::size_t grid_step, std::span<double> rhs) {
  auto& ln = c.lines;
  ln.write_step = grid_step;
  // Position of the solve on the step grid: exact for grid solves, t/h for
  // the off-grid CDA half step.
  const double pos = grid_step == kOffGrid ? t / c.h : static_cast<double>(grid_step);
  for (std::size_t e = 0; e < ln.g.size(); ++e) {
    const double p = pos - ln.tau_steps[e];
    const double g = ln.g[e];
    const double ia =
        -(g * delayed(ring_of(ln, ln.buf_vb, e), p) + delayed(ring_of(ln, ln.buf_iba, e), p));
    const double ib =
        -(g * delayed(ring_of(ln, ln.buf_va, e), p) + delayed(ring_of(ln, ln.buf_iab, e), p));
    ln.hist_a[e] = ia;
    ln.hist_b[e] = ib;
    inject(rhs, ln.a[e], -ia);
    inject(rhs, ln.b[e], -ib);
  }
}

void update_lines(Circuit& c, std::span<const double> x) {
  auto& ln = c.lines;
  const bool write = ln.write_step != kOffGrid;
  for (std::size_t e = 0; e < ln.g.size(); ++e) {
    const double va = at(x, ln.a[e]);
    const double vb = at(x, ln.b[e]);
    ln.v_a[e] = va;
    ln.v_b[e] = vb;
    ln.i_ab[e] = ln.g[e] * va + ln.hist_a[e];
    ln.i_ba[e] = ln.g[e] * vb + ln.hist_b[e];
    if (write) {
      const std::size_t slot = ln.buf_begin[e] + (ln.write_step % ln.cap[e]);  // write_step >= 0
      ln.buf_va[slot] = va;
      ln.buf_vb[slot] = vb;
      ln.buf_iab[slot] = ln.i_ab[e];
      ln.buf_iba[slot] = ln.i_ba[e];
    }
  }
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

LinePhasorAdmittance line_phasor_admittance(const Circuit& c, std::size_t e, double omega) {
  using cd = std::complex<double>;
  const auto& ln = c.lines;
  const cd d = delay_phasor(ln.tau_steps.at(e), omega * c.h);  // the operator delayed() realises
  const cd den = 1.0 - util::multiply(d, d);
  if (util::magnitude(den) < 1e-12) {
    throw SolverError("steady state: line " + ln.name.at(e) +
                      " is at a half-wave resonance; its steady state is indeterminate");
  }
  const double g = ln.g.at(e);
  return {.y11 = util::divide(g * (1.0 + util::multiply(d, d)), den),
          .y12 = util::divide(-2.0 * g * d, den)};
}

void add_line_phasor_stamps(const Circuit& c, PhasorSystem& sys) {
  const auto& ln = c.lines;
  for (std::size_t e = 0; e < ln.g.size(); ++e) {
    const auto [y11, y12] = line_phasor_admittance(c, e, sys.omega);
    const int a = ln.a.at(e);
    const int b = ln.b.at(e);
    sys.add(a, a, y11);
    sys.add(a, b, y12);
    sys.add(b, a, y12);
    sys.add(b, b, y11);
  }
}

void init_lines(Circuit& c, double omega, std::span<const std::complex<double>> v) {
  using cd = std::complex<double>;
  auto& ln = c.lines;
  for (std::size_t e = 0; e < ln.g.size(); ++e) {
    const auto [y11, y12] = line_phasor_admittance(c, e, omega);
    const cd va = phasor_at(v, ln.a.at(e));
    const cd vb = phasor_at(v, ln.b.at(e));
    const cd iab = (y11 * va) + (y12 * vb);
    const cd iba = (y12 * va) + (y11 * vb);
    // Past samples at steps -m, m = 0 .. cap-1: Re{X z^-m}.
    const std::size_t cap = ln.cap.at(e);
    for (std::size_t m = 0; m < cap; ++m) {
      const cd back = util::polar(1.0, -omega * c.h * static_cast<double>(m));
      const std::size_t slot = ln.buf_begin.at(e) + ring_slot(cap, -static_cast<std::ptrdiff_t>(m));
      ln.buf_va.at(slot) = (va * back).real();
      ln.buf_vb.at(slot) = (vb * back).real();
      ln.buf_iab.at(slot) = (iab * back).real();
      ln.buf_iba.at(slot) = (iba * back).real();
    }
    ln.v_a.at(e) = va.real();
    ln.v_b.at(e) = vb.real();
    ln.i_ab.at(e) = iab.real();
    ln.i_ba.at(e) = iba.real();
  }
}

}  // namespace dommel::emt::detail
