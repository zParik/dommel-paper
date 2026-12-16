#include "devices/nyquist_null.hpp"

#include "dommel/errors.hpp"

#include "util/elementary.hpp"
#include "util/magnitude.hpp"

#include <cmath>
#include <complex>

namespace dommel::devices {

using cd = std::complex<double>;

void NyquistNullInjection::rest(cd raw, cd turn) {
  *this = NyquistNullInjection{};
  raw_prev_ = raw;
  env_prev_ = raw;
  turn_prev_ = turn;
}

cd NyquistNullInjection::kappa(double phi_rad) {
  if (phi_rad != kappa_phi_rad_) {
    // e^{j phi/2} / cos(phi/2) without a complex division, so the bytes do not
    // depend on the platform's division.
    const util::SinCos half = util::sincos(0.5 * phi_rad);
    kappa_ = cd{1.0, half.sin / half.cos};
    kappa_phi_rad_ = phi_rad;
  }
  return kappa_;
}

cd NyquistNullInjection::sample(cd raw, cd turn, double phi_rad, bool half_step) {
  raw_pending_ = raw;
  // `raw` is the command at this
  // solve's time, so the lead of 1/2 centres the mean's envelope on it.
  env_pending_ = raw + (kEnvelopeLead * (raw - raw_prev_));
  turn_pending_ = turn;
  if (half_step) {
    // A half step injects its own sample, with no mean.
    y_pending_ = util::multiply(raw, turn);
    return y_pending_;
  }
  const cd k = kappa(phi_rad);
  const cd before = paired_ ? pair_ : util::multiply(util::multiply(k, env_prev_), turn_prev_);
  // The mean of this solve's sample and the previous one.
  y_pending_ = 0.5 * (util::multiply(util::multiply(k, env_pending_), turn) + before);
  return y_pending_;
}

void NyquistNullInjection::commit(bool half_step) {
  if (half_step && !half_open_) {
    y_first_ = y_pending_;
    half_open_ = true;
  } else if (half_step) {
    // The persistent (-1)^n amplitude c ((d_2 - d_1) - (X - d_2))
    // vanishes for X = d_2 + (d_2 - d_1); at k = 0 the delivered current d is
    // the injected sample Y.
    pair_ = y_pending_ + (y_pending_ - y_first_);
    paired_ = true;
    half_open_ = false;
  } else {
    paired_ = false;
  }
  raw_prev_ = raw_pending_;
  env_prev_ = env_pending_;
  turn_prev_ = turn_pending_;
}

void NyquistNullInjection::adjust_pair(cd delta) {
  if (!paired_) {
    throw Error("NyquistNullInjection::adjust_pair: no CDA pair is pending");
  }
  pair_ += delta;
}

}  // namespace dommel::devices
