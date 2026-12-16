#pragma once

// The WECC inverter's injected current at EMT:
// the command's space vector g_n = kappa E_n
// e^{j theta_n} enters the network as the mean of two consecutive samples,
// whose zero at z = -1 cancels the trapezoidal inductor's pole there.
//
// Per solve, in pu of the inverter's peak base current i_pk, I_n = Ip - j Iq
// the command at the solve's own time, the chain's pre-step to t_n,
// and theta_n the solve's
// angle:
//  - a trapezoidal solve injects u_n = (g_n + b_n) / 2 with the envelope
//    extrapolated by half its last change, E_n = I_n + (I_n - I_n-1) / 2,
//    which removes the mean's own half-step delay, so the mean's envelope
//    is I(t_n) - (1/4) h^2 I'', second order; and
//    kappa = e^{j phi/2} / cos(phi/2) = 1 + j tan(phi/2), phi = w_b dt,
//    which makes the mean exact at rated frequency. b_n is
//    the previous sample recomputed with this solve's kappa,
//    kappa E_n-1 e^{j theta_n-1}, except on the first trapezoidal solve
//    after a CDA pair, where it is the pairing X = Y_2 + (Y_2 - Y_1);
//  - a backward-Euler half step injects its sample itself, Y = I_n e^{j
//    theta_n}, with no mean, kappa or extrapolation: the
//    network has no pole at z = -1 there.
//
// sample() computes the pending solve's injection from the committed state
// and may be called again for the same solve with the same result;
// commit() makes the pending sample the previous one after the solve.
// Allocation-free. The transcendentals are kappa's sine and cosine,
// evaluated when phi changes (so the bytes do not depend on the platform's
// libm);
// FrameLeadTaper takes its cosines once, when it is built.

#include "util/elementary.hpp"

#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <numbers>

namespace dommel::devices {

/// The envelope's lead lambda in E_n = I_n + lambda (I_n - I_n-1): the
/// pre-step makes the command current, and the mean centres half a step
/// back, so 1/2 of a step.
inline constexpr double kEnvelopeLead = 0.5;
/// The frame's lead mu [steps]: a trapezoidal sample's frame leads the
/// measurement's by mu w_b h (dw_n-1 + dw_n-2) / 2, the PLL's frame at
/// t_n + mu h to O(h^2), which the mean centres on t_n.
/// The certificate's P_dq
/// carries it.
inline constexpr double kFrameLead = 0.5;
/// The frame lead's taper after a CDA pair [solves]: the lead is weighted by
/// (1 - cos(pi j / (m + 1))) / 2 on the j-th trapezoidal solve, j = 1..m, so
/// it switches on with no angle step.
/// m trades the switch-on's second difference, (pi/(m+1))^2/2 of the lead,
/// against the lead's shortfall of m/2 solves right after the event, so a
/// ring reading has an interior minimum in m; the scan of m = 4, 8, 16, 32
/// places it at 8 (m = 4 puts j3t's
/// clearing ring above its band).
inline constexpr std::size_t kFrameLeadTaper = 8;

/// The taper's weights, taken once when the table is built so that the step
/// path takes no cosine for them, which keeps the result platform independent.
class FrameLeadTaper {
 public:
  FrameLeadTaper() {
    for (std::size_t j = 1; j <= kFrameLeadTaper; ++j) {
      const double x =
          std::numbers::pi * static_cast<double>(j) / static_cast<double>(kFrameLeadTaper + 1);
      w_.at(j - 1) = 0.5 * (1.0 - util::cosine(x));
    }
  }
  /// The weight on the j-th trapezoidal solve after a CDA pair, j >= 1.
  [[nodiscard]] double weight(std::size_t j) const {
    return j > kFrameLeadTaper ? 1.0 : w_.at(j - 1);
  }
  /// The frame lead [rad] mu w_b dt dw on the j-th trapezoidal solve after
  /// a CDA pair or a step change: tapered
  /// from no lead after a pair (from_s 0), from the old step's lead from_s
  /// after a change without one. With from_s 0 it is the taper's expression,
  /// operation for operation.
  [[nodiscard]] double lead_rad(std::size_t j, double from_s, double dt_s, double wb_rad_s,
                                double dw_pu) const {
    if (from_s == 0.0) {
      return weight(j) * kFrameLead * wb_rad_s * dt_s * dw_pu;
    }
    return kFrameLead * wb_rad_s * (from_s + (weight(j) * (dt_s - from_s))) * dw_pu;
  }

 private:
  std::array<double, kFrameLeadTaper> w_{};
};

class NyquistNullInjection {
 public:
  /// The rest at row 0: every stored sample is the command `raw` at the
  /// angle `turn` (= e^{j theta_0}), so the first mean is that sample.
  void rest(std::complex<double> raw, std::complex<double> turn);
  /// The space vector [pu of i_pk] the pending solve injects: the command
  /// `raw` = Ip - j Iq at `turn` = e^{j theta_n}, over a solve of
  /// phi_rad = w_b dt, a backward-Euler half step when `half_step`.
  [[nodiscard]] std::complex<double> sample(std::complex<double> raw, std::complex<double> turn,
                                            double phi_rad, bool half_step);
  /// After the pending solve (`half_step` as sample() was given it): its
  /// samples become the previous ones; after the second of a CDA pair the
  /// next trapezoidal solve pairs with X = Y_2 + (Y_2 - Y_1); after a
  /// trapezoidal solve the pairing is spent.
  void commit(bool half_step);
  /// Adds `delta` [pu of i_pk] to the pair's X that the last commit formed
  /// (the passive cover's own current in E3).
  /// Error when no pair is pending.
  void adjust_pair(std::complex<double> delta);
  /// The space vector [pu of i_pk] the last sample() formed: the current the
  /// pending solve injects.
  [[nodiscard]] std::complex<double> pending() const {
    return y_pending_;
  }

 private:
  /// kappa(phi) = 1 + j tan(phi / 2), cached for the last phi.
  [[nodiscard]] std::complex<double> kappa(double phi_rad);

  std::complex<double> raw_prev_{};   // I_n-1
  std::complex<double> env_prev_{};   // E_n-1
  std::complex<double> turn_prev_{};  // e^{j theta_n-1}
  std::complex<double> raw_pending_{};
  std::complex<double> env_pending_{};
  std::complex<double> turn_pending_{};
  std::complex<double> y_pending_{};  // the pending solve's injection
  std::complex<double> y_first_{};    // Y_1, the first half step's sample
  std::complex<double> pair_{};       // X, the paired sample
  bool half_open_ = false;            // the last committed solve was a first half step
  bool paired_ = false;               // the next trapezoidal solve pairs with pair_
  double kappa_phi_rad_ = 0.0;
  std::complex<double> kappa_{1.0, 0.0};
};

}  // namespace dommel::devices
