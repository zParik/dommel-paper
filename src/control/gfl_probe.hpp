#pragma once

// The GFL-AVG fast-loop probe in C++: the
// characteristic polynomial char(w) of the inner loop with the filter, the
// transport delay read by the Bergeron line's operator and a Thevenin grid,
// the complex Schur-Cohn test of "every mode inside |z| < r", the spectral
// radius by bisection, and the Kpc and T_d margins. It is a port of the awk
// reference probe's build_char, inside, radius, kpc_margin and delay_margin
// in the same arithmetic in the same order, so that its values equal the
// probe's; a unit test checks them against stored rows. Rational arithmetic
// plus sin and cos of k phi_b only, as determinism requires. Allocates: the
// RMS store calls it at prepare() only.

#include "dommel/control/params.hpp"

#include <complex>
#include <span>
#include <vector>

namespace dommel::control {

/// The loop model of the probe: per unit of the
/// inverter base (X and B at the rated frequency f_hz), times in seconds; the
/// grid's Thevenin impedance R_g + j X_g behind the terminal f, its voltage an
/// input (zero); the PLL frozen.
struct GflLoop {
  double h_s = 0.0;
  double f_hz = 0.0;
  double xf = 0.0, rf = 0.0, bf = 0.0, rd = 0.0;
  double xg = 0.0, rg = 0.0;
  double td_s = 0.0, tim_s = 0.0, tff_s = 0.0;
  double kff = 0.0, kpc = 0.0, kic = 0.0, xh = 0.0;
};

/// The loop of record `p` at step `h_s` and rated frequency `f_hz` behind
/// the grid impedance `z_grid_pu` [pu, inverter base, at f_hz]. `Error` for
/// a grid impedance with a negative part: the probe's grid is a series R-L
/// branch.
[[nodiscard]] GflLoop gfl_loop(const GflParams& p, double h_s, double f_hz,
                               std::complex<double> z_grid_pu);

/// c_0 .. c_n of char(w), trailing zero coefficients dropped.
[[nodiscard]] std::vector<std::complex<double>> gfl_char_poly(const GflLoop& l);

/// Whether every root lambda of the reversed polynomial of `c` (the
/// step map's modes) lies inside |z| < r, by the complex Schur-Cohn
/// recursion. A level whose reduced polynomial vanishes (a mode on the
/// circle |z| = r) is not inside.
[[nodiscard]] bool gfl_modes_inside(std::span<const std::complex<double>> c, double r);

/// The spectral radius of the step map, bisected to 1e-13 relative.
[[nodiscard]] double gfl_spectral_radius(const GflLoop& l);

/// r < 1.
[[nodiscard]] bool gfl_fast_stable(const GflLoop& l);

/// The margins: the multiples of Kpc above and
/// below 1 at which the loop first becomes unstable (1 % scan to x 100 and
/// x 0.01, then bisection to 1e-6 relative), and the first T_d above the
/// record's at which it does (scan in T_d / 400 to 3 T_d, bisection to
/// 1e-9 s). A margin is 0 when none lies in its scanned range, and all three
/// are 0 when the loop is unstable at `l` (r >= 1).
struct GflFastMargins {
  double r = 0.0;
  double kpc_above = 0.0;
  double kpc_below = 0.0;
  double td_from_s = 0.0;
};
[[nodiscard]] GflFastMargins gfl_fast_margins(const GflLoop& l);

}  // namespace dommel::control
