#include "control/gfl_checks.hpp"

#include "dommel/control/params.hpp"
#include "dommel/errors.hpp"

#include "control/wecc_blocks.hpp"
#include "util/finite_checks.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <numbers>
#include <string>
#include <string_view>
#include <variant>

namespace dommel::control {

namespace {

using wecc::require_finite;
using wecc::require_nonnegative;
using wecc::require_positive;

[[noreturn]] void refuse(std::string_view who, const std::string& rule) {
  throw NetlistError(std::string(who) + ": " + rule);
}

/// L_f > 0 and C_f > 0 keep g_L and g_C finite and positive, and the argument
/// that the network has no undamped alternation at the Nyquist frequency
/// (z = -1) rests on both; R_d > 0 because with R_d = 0 the shunt
/// branch's own trapezoidal pole is -1.
void check_filter(const GflFilterParams& f, std::string_view who) {
  require_positive(f.xf, who, "Xf");
  require_nonnegative(f.rf, who, "Rf");
  require_positive(f.bf, who, "Bf");
  if (!util::is_positive_finite(f.rd)) {
    refuse(who, std::format("Rd must be > 0, got {}: with Rd = 0 the Rd-Cf branch's trapezoidal "
                            "pole is -1, an undamped alternation of its current",
                            f.rd));
  }
}

void check_converter(const GflConverterParams& c, std::string_view who) {
  require_positive(c.td_s, who, "Td");
  require_positive(c.m_max, who, "Mmax");
  require_positive(c.m_set, who, "Mset");
}

/// The band 1 < V_off < V_on keeps the chopper off at the rest
/// (sqrt(u) = 1) and gives the comparator its hysteresis; r_ch > 0.
void check_chopper(const GflChopper& c, std::string_view who) {
  require_positive(c.r_pu, who, "Rch");
  if (!(c.voff_pu > 1.0 && c.von_pu > c.voff_pu && std::isfinite(c.von_pu))) {
    refuse(who, std::format("the chopper needs 1 < Voff < Von [pu of Vdc0], got Voff = {}, Von = "
                            "{}: a turn-off at or below the rated DC voltage would hold the link "
                            "below its rest against the DC-voltage loop, and a hysteresis needs "
                            "Voff below Von",
                            c.voff_pu, c.von_pu));
  }
}

void check_dc(const GflDcParams& d, std::string_view who) {
  require_positive(d.vdc0_v, who, "Vdc0");
  if (d.power) {
    require_positive(d.power->tdc_s, who, "Tdc");
    if (!(d.power->eta > 0.0 && d.power->eta <= 1.0)) {
      refuse(who, std::format("eta must be in (0, 1], got {}: it is the conversion efficiency "
                              "p_dc / P_av",
                              d.power->eta));
    }
    // A pickup at or above the rated DC voltage would trip the
    // inverter at its rest, where sqrt(u) = 1.
    if (!(d.power->vuv_pu > 0.0 && d.power->vuv_pu < 1.0)) {
      refuse(who, std::format("Vuv must be in (0, 1) [pu of Vdc0], got {}: the DC undervoltage "
                              "trip's pickup lies below the rated DC voltage, which the link "
                              "holds at rest",
                              d.power->vuv_pu));
    }
    require_nonnegative(d.power->tuv_s, who, "Tuv");
    if (d.power->chopper) {
      check_chopper(*d.power->chopper, who);
    }
  }
}

void check_current(const GflCurrentParams& c, std::string_view who, bool record) {
  require_positive(c.kpc, who, "Kpc");
  require_nonnegative(c.kic, who, "Kic");
  require_nonnegative(c.tim_s, who, "Tim");
  require_nonnegative(c.tff_s, who, "Tff");
  // k_ff lies in [0, 1] in a record.
  if (!(c.kff >= 0.0 && (c.kff <= 1.0 || !record))) {  // an attack may leave [0, 1]
    refuse(who, std::format("kff must be in [0, 1] in the record, got {}", c.kff));
  }
  require_finite(c.xh, who, "Xh");
}

/// A per-axis bound pair, lo < hi (an absent bound is the infinite default;
/// NaN fails the comparison).
void check_bound_pair(double lo, double hi, std::string_view who, std::string_view lo_name,
                      std::string_view hi_name) {
  if (!(lo < hi)) {
    refuse(who, std::format("{} must be below {}, got {} and {}", lo_name, hi_name, lo, hi));
  }
}

void check_limiter(const GflLimiterParams& l, std::string_view who) {
  require_positive(l.imax, who, "Imax");
  check_bound_pair(l.id_min, l.id_max, who, "Idmin", "Idmax");
  check_bound_pair(l.iq_min, l.iq_max, who, "Iqmin", "Iqmax");
}

/// Q* = P_m tan A* needs a finite tan: -pi/2 < A_min < A_max < pi/2.
void check_power_factor(const GflPowerFactorLoop& q, std::string_view who) {
  constexpr double kHalfPi = std::numbers::pi / 2.0;
  if (!(q.amin_rad > -kHalfPi && q.amin_rad < q.amax_rad && q.amax_rad < kHalfPi)) {
    refuse(who, std::format("Amin and Amax must satisfy -pi/2 < Amin < Amax < pi/2 [rad], got {} "
                            "and {}: Q* = P_m tan(A*) needs a finite tan",
                            q.amin_rad, q.amax_rad));
  }
}

void check_d_axis(const GflOuterParams& o, const GflDcParams& dc, std::string_view who) {
  if (const auto* v = std::get_if<GflDcVoltageLoop>(&o.d)) {
    if (!dc.power) {
      refuse(who,
             "d_mode = \"vdc\" with the DC mode \"ideal\": the ideal source holds u = 1, so "
             "the DC-voltage loop's error is identically 0 and Kpv, Kiv and Tv cannot act");
    }
    require_nonnegative(v->kpv, who, "Kpv");
    require_nonnegative(v->kiv, who, "Kiv");
    require_nonnegative(v->tv_s, who, "Tv");
  } else {
    const auto& p = std::get<GflPowerLoop>(o.d);
    require_nonnegative(p.kpp, who, "Kpp");
    require_nonnegative(p.kip, who, "Kip");
  }
}

void check_outer(const GflOuterParams& o, const GflDcParams& dc, std::string_view who) {
  check_d_axis(o, dc, who);
  if (const auto* pf = std::get_if<GflPowerFactorLoop>(&o.q)) {
    check_power_factor(*pf, who);
  }
  require_nonnegative(o.tp_s, who, "Tp");
  require_nonnegative(o.tq_s, who, "Tq");
  require_nonnegative(o.kpq, who, "Kpq");
  require_nonnegative(o.kiq, who, "Kiq");
}

void check_ride_through(const GflRideThroughParams& r, std::string_view who) {
  require_positive(r.vrt1_pu, who, "Vrt1");
  if (!(r.vrt2_pu > r.vrt1_pu) || !std::isfinite(r.vrt2_pu)) {
    refuse(who, std::format("Vrt2 must be finite and above Vrt1, got {} and {}: the release "
                            "threshold above the entry one gives the block its hysteresis",
                            r.vrt2_pu, r.vrt1_pu));
  }
  require_nonnegative(r.thold_s, who, "Thold");
  require_nonnegative(r.krt, who, "Krt");
  require_positive(r.dip_max_per_s, who, "dIpmax");
}

void check_all(const GflParams& p, std::string_view who, bool record) {
  check_filter(p.filter, who);
  check_converter(p.converter, who);
  check_dc(p.dc, who);
  check_current(p.current, who, record);
  check_limiter(p.limiter, who);
  check_outer(p.outer, p.dc, who);
  if (p.ride_through) {
    check_ride_through(*p.ride_through, who);
  }
  require_positive(p.pll.kp, who, "pll Kp");
  require_positive(p.pll.ki, who, "pll Ki");
}

}  // namespace

void check_gfl_params(const GflParams& p, std::string_view who) {
  check_all(p, who, true);
}

void check_gfl_changed(const GflParams& p, std::string_view who) {
  check_all(p, who, false);
}

void check_gfl_delay(const GflParams& p, double dt_s, std::string_view who) {
  if (!(p.converter.td_s >= dt_s)) {
    refuse(who, std::format("Td = {} s is below the EMT step h = {} s: a converter's computation "
                            "and PWM delay is at least one control period, and that period is at "
                            "least the EMT step; Td < h would need the controller inside the "
                            "network solve, which the engine does not build",
                            p.converter.td_s, dt_s));
  }
}

void check_gfl_chopper_step(const GflParams& p, double dt_s, std::string_view who) {
  if (!p.dc.power || !p.dc.power->chopper) {
    return;
  }
  const double tau_s = p.dc.power->tdc_s * p.dc.power->chopper->r_pu;
  if (tau_s < dt_s / 2.0) {
    refuse(who, std::format("the chopper's discharge time constant Tdc Rch = {} s is below half "
                            "the step {} s the DC link is stepped at, where its trapezoidal pole "
                            "alternates",
                            tau_s, dt_s));
  }
}

void check_dc_trip_bound(const GflParams& p, double v_conv0_pu, std::string_view who) {
  if (!p.dc.power) {
    return;
  }
  // |m| is clamped at M_set before the physical M_max, so control is
  // lost at the smaller of the two.
  const double m_lim = std::min(p.converter.m_set, p.converter.m_max);
  const double bound_pu = v_conv0_pu / m_lim;
  if (p.dc.power->vuv_pu < bound_pu) {
    refuse(who,
           std::format("Vuv = {} pu is below the control-loss bound |V_conv0| / min(Mset, Mmax) "
                       "= {} / {} = {} pu of this operating point: the modulator saturates before "
                       "the DC undervoltage trip can act, and a drain can end in the u <= 0 "
                       "collapse instead of a trip",
                       p.dc.power->vuv_pu, v_conv0_pu, m_lim, bound_pu));
  }
}

}  // namespace dommel::control
