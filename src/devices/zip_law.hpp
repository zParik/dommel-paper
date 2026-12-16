#pragma once

// The ZIP load law, shared by the EMT device (src/devices/zip_load.hpp) and
// the RMS device (src/rms/zip_load_rms.hpp) so the two fidelities draw the
// same power at the same filtered voltage.
// Per unit on ZipLoadParams::base_mva, v the filtered terminal magnitude in
// pu of the load's rated voltage:
//   S(v) = P0 (pz v^2 + pi v + pp) + j Q0 (qz v^2 + qi v + qp),  v >= v_break;
//   S(v) = S(v_break) (v / v_break)^2,                          v <= v_break,
// constant impedance at or below the break and value-continuous there (the
// two forms agree at v = v_break, so zip_component may test either way;
// PSS/E's PQBRAK convention). The builder refuses a load whose solved
// voltage is at or below the break.

#include "dommel/netlist.hpp"

#include <array>
#include <complex>
#include <string_view>

namespace dommel::devices {

/// The ZIP load's probe kinds, in the order the EMT store (ZipLoadStore::
/// probe) binds them: the three phase currents, then the power drawn and
/// the filtered magnitude.
inline constexpr auto kZipProbeKinds =
    std::to_array<std::string_view>({"ia", "ib", "ic", "pe", "qe", "vf"});
/// The kinds a phasor has: the tail of
/// kZipProbeKinds, the phase currents having no positive-sequence
/// counterpart; the RMS store (ZipLoadRmsStore::probe) binds these.
inline constexpr auto kZipRmsProbeKinds =
    std::to_array<std::string_view>({kZipProbeKinds[3], kZipProbeKinds[4], kZipProbeKinds[5]});

/// Below this filtered magnitude [pu] a ZIP device draws no current rather
/// than dividing by (near) zero: both devices divide conj(S(v)) by v, and
/// the RMS device its frame unit V by |V|; a terminal reaches a magnitude
/// this small only from a de-energised (zero-state) start before the
/// voltage has built up, where S(v) is of order v^2 and the current it
/// stands for is 0 to rounding anyway.
inline constexpr double kZipMinPu = 1e-9;

/// One ZIP component (P or Q) at filtered per-unit magnitude `v`: s0 (z v^2
/// + i v + p) for v >= v_break; at or below v_break, the value at v_break
/// scaled by (v / v_break)^2 (constant impedance, continuous at the break).
[[nodiscard]] inline double zip_component(double s0, double z, double i, double p, double v,
                                          double v_break) {
  double vv = v;
  double scale = 1.0;
  if (v < v_break) {
    vv = v_break;
    scale = (v * v) / (v_break * v_break);
  }
  return s0 * ((z * vv * vv) + (i * vv) + p) * scale;
}

/// P(v) + j Q(v) [pu on p.base_mva] at filtered per-unit magnitude `v_pu`.
[[nodiscard]] inline std::complex<double> zip_power(const ZipLoadParams& p, double v_pu) {
  return {zip_component(p.p0_pu, p.pz, p.pi, p.pp, v_pu, p.v_break),
          zip_component(p.q0_pu, p.qz, p.qi, p.qp, v_pu, p.v_break)};
}

}  // namespace dommel::devices
