#include "devices/nyquist_damper.hpp"

#include "devices/three_phase_math.hpp"

#include <array>
#include <complex>
#include <cstddef>

namespace dommel::devices {

namespace {

using cd = std::complex<double>;

/// The weights of (1 - z^-1)^4 / 16 on v_n-1 .. v_n-5.
constexpr std::array<double, kNyquistDamperOrder + 1> kWeights = {
    1.0 / 16.0, -4.0 / 16.0, 6.0 / 16.0, -4.0 / 16.0, 1.0 / 16.0};

}  // namespace

void NyquistDamper::rest(const std::array<cd, 3>& v_v, double tan_half) {
  const cd r = three_phase::back_turn(tan_half);
  std::array<cd, 3> sample = v_v;  // the phasors turned back to t = -k h
  rest_ = {};
  for (std::size_t k = 0; k <= kNyquistDamperOrder; ++k) {
    for (std::size_t j = 0; j < 3; ++j) {
      v_.at(k).at(j) = sample.at(j).real();
      t_.at(k) = -static_cast<std::int64_t>(k) * kDamperStepUnits;
      sample.at(j) *= r;
      rest_.at(j) += kWeights.at(k) * sample.at(j).real();  // the sample of -(k + 1) h
    }
  }
  held_ = kNyquistDamperOrder + 1;
  skip_ = 0;
}

cd NyquistDamper::admittance_per_siemens(double tan_half) {
  return admittance_at_delay(three_phase::back_turn(tan_half));
}

cd NyquistDamper::admittance_at_delay(cd w) {
  const cd one_minus = 1.0 - w;
  const cd sq = one_minus * one_minus;
  return -w * (sq * sq) / 16.0;
}

three_phase::Vec3 NyquistDamper::rest_current_a(double g_s) const {
  return three_phase::plane_scaled(rest_, g_s);
}

three_phase::Vec3 NyquistDamper::current_for_solve(double g_s, bool half_step, bool initial) const {
  if (half_step) {
    return {};  // no damper on a half step
  }
  return initial ? rest_current_a(g_s) : current_a(g_s);
}

void NyquistDamper::reset() {
  held_ = 0;
  skip_ = 0;
}

void NyquistDamper::restart() {
  held_ = 0;
  skip_ = kRestartSamples;
}

void NyquistDamper::push(const three_phase::Vec3& v_v, std::int64_t t_u) {
  for (std::size_t k = kNyquistDamperOrder; k > 0; --k) {
    v_.at(k) = v_.at(k - 1);
    t_.at(k) = t_.at(k - 1);
  }
  v_.at(0) = v_v;
  t_.at(0) = t_u;
  if (skip_ > 0) {
    --skip_;  // in the window, not held
  } else if (held_ <= kNyquistDamperOrder) {
    ++held_;
  }
}

bool NyquistDamper::equally_spaced() const {
  // Four equal gaps, exactly, in u.
  const std::int64_t gap = t_.at(0) - t_.at(1);
  for (std::size_t k = 1; k < kNyquistDamperOrder; ++k) {
    if (t_.at(k) - t_.at(k + 1) != gap) {
      return false;
    }
  }
  return true;
}

three_phase::Vec3 NyquistDamper::current_a(double g_s) const {
  three_phase::Vec3 d{};
  if (held_ <= kNyquistDamperOrder || !equally_spaced()) {
    return d;  // off after a restart, and over uneven spacing: no injection
  }
  for (std::size_t k = 0; k <= kNyquistDamperOrder; ++k) {
    for (std::size_t j = 0; j < 3; ++j) {
      d.at(j) += kWeights.at(k) * v_.at(k).at(j);
    }
  }
  // The zero-sequence-free part: the inverter is a three-wire source.
  return three_phase::plane_scaled(d, g_s);
}

}  // namespace dommel::devices
