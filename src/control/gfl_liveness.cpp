#include "control/gfl_liveness.hpp"

#include "dommel/control/params.hpp"
#include "dommel/errors.hpp"

#include "control/wecc_liveness.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <variant>

namespace dommel::control {

namespace {

using Reason = std::optional<std::string>;

bool d_vdc(const GflParams& p) {
  return std::holds_alternative<GflDcVoltageLoop>(p.outer.d);
}
bool d_power(const GflParams& p) {
  return std::holds_alternative<GflPowerLoop>(p.outer.d);
}
bool q_pf(const GflParams& p) {
  return std::holds_alternative<GflPowerFactorLoop>(p.outer.q);
}
bool q_reactive(const GflParams& p) {
  return std::holds_alternative<GflReactivePowerLoop>(p.outer.q);
}
/// P_m is read by the P loop (d mode "p") and by Q* = P_m tan A* (q mode
/// "pf").
bool reads_pm(const GflParams& p) {
  return d_power(p) || q_pf(p);
}

Reason live(const GflParams& /*p*/) {
  return std::nullopt;
}
Reason needs_vdc_loop(const GflParams& p) {
  return d_vdc(p) ? Reason{}
                  : Reason{
                        "the d axis is not in mode \"vdc\", so the DC-voltage loop "
                        "is absent"};
}
Reason needs_power_loop(const GflParams& p) {
  return d_power(p) ? Reason{} : Reason{"the d axis is not in mode \"p\", so the P loop is absent"};
}
Reason needs_pf_loop(const GflParams& p) {
  return q_pf(p) ? Reason{}
                 : Reason{"the q axis is not in mode \"pf\", so no power-factor angle is held"};
}
Reason needs_ride_through(const GflParams& p) {
  return p.ride_through ? Reason{} : Reason{"the record has no ride-through block"};
}
Reason needs_feedforward(const GflParams& p) {
  return p.current.kff != 0.0 ? Reason{}
                              : Reason{"kff = 0 removes the feedforward, the lag's only reader"};
}
Reason needs_pm_reader(const GflParams& p) {
  return reads_pm(p) ? Reason{}
                     : Reason{
                           "no loop reads P_m (the d axis in mode \"vdc\" and the q axis in "
                           "mode \"q\")"};
}
Reason needs_reactive_pi(const GflParams& p) {
  return p.outer.kpq != 0.0 || p.outer.kiq != 0.0
             ? Reason{}
             : Reason{"Kpq = Kiq = 0, so the reactive PI reads nothing"};
}
Reason needs_decoupling(const GflParams& p) {
  return p.current.xh != 0.0
             ? Reason{}
             : Reason{
                      "Xh = 0: the record holds no decoupling, so an L_f estimate would act "
                      "only through Kpc, which is current.kpc"};
}
Reason needs_power_mode(const GflParams& p) {
  return p.dc.power ? Reason{}
                    : Reason{"the DC side is \"ideal\", so p_dc = eta P_av is not formed"};
}
template <double GflLimiterParams::*M>
Reason needs_bound(const GflParams& p) {
  return std::isinf(p.limiter.*M) ? Reason{"the bound is absent (none in the record)"} : Reason{};
}

/// The member `m` of the alternative `Loop` that `v` holds, or null when it
/// holds another.
template <class Loop, class Variant>
double* variant_member(Variant& v, double Loop::*m) {
  auto* l = std::get_if<Loop>(&v);
  return l != nullptr ? &(l->*m) : nullptr;
}
double* ride_through(GflParams& p, double GflRideThroughParams::*m) {
  return p.ride_through ? &((*p.ride_through).*m) : nullptr;
}

constexpr FieldRole kPole = FieldRole::Pole;
constexpr FieldRole kOther = FieldRole::Other;
constexpr GflFieldKind kPlain = GflFieldKind::Plain;

// The table of controller settings that an attack can name.
// Each accessor is a captureless lambda, so the
// table is constant data.
const std::array<GflField, 33> kFields{{
    {"current.kpc", kOther, kPlain, [](GflParams& p) { return &p.current.kpc; }, live},
    {"current.kic", kOther, kPlain, [](GflParams& p) { return &p.current.kic; }, live},
    {"current.tim_s", kPole, kPlain, [](GflParams& p) { return &p.current.tim_s; }, live},
    {"current.tff_s", kPole, kPlain, [](GflParams& p) { return &p.current.tff_s; },
     needs_feedforward},
    {"current.kff", kOther, kPlain, [](GflParams& p) { return &p.current.kff; }, live},
    {"current.xh", kOther, kPlain, [](GflParams& p) { return &p.current.xh; }, live},
    {"current.lf_est", kOther, GflFieldKind::LfEstimate, [](GflParams& p) { return &p.current.xh; },
     needs_decoupling},
    {"converter.td_s", kOther, kPlain, [](GflParams& p) { return &p.converter.td_s; }, live},
    {"converter.m_set", kOther, kPlain, [](GflParams& p) { return &p.converter.m_set; }, live},
    {"limiter.imax", kOther, kPlain, [](GflParams& p) { return &p.limiter.imax; }, live},
    {"limiter.id_min", kOther, kPlain, [](GflParams& p) { return &p.limiter.id_min; },
     needs_bound<&GflLimiterParams::id_min>},
    {"limiter.id_max", kOther, kPlain, [](GflParams& p) { return &p.limiter.id_max; },
     needs_bound<&GflLimiterParams::id_max>},
    {"limiter.iq_min", kOther, kPlain, [](GflParams& p) { return &p.limiter.iq_min; },
     needs_bound<&GflLimiterParams::iq_min>},
    {"limiter.iq_max", kOther, kPlain, [](GflParams& p) { return &p.limiter.iq_max; },
     needs_bound<&GflLimiterParams::iq_max>},
    {"outer.kpv", kOther, kPlain,
     [](GflParams& p) { return variant_member(p.outer.d, &GflDcVoltageLoop::kpv); },
     needs_vdc_loop},
    {"outer.kiv", kOther, kPlain,
     [](GflParams& p) { return variant_member(p.outer.d, &GflDcVoltageLoop::kiv); },
     needs_vdc_loop},
    {"outer.tv_s", kPole, kPlain,
     [](GflParams& p) { return variant_member(p.outer.d, &GflDcVoltageLoop::tv_s); },
     needs_vdc_loop},
    {"outer.kpp", kOther, kPlain,
     [](GflParams& p) { return variant_member(p.outer.d, &GflPowerLoop::kpp); }, needs_power_loop},
    {"outer.kip", kOther, kPlain,
     [](GflParams& p) { return variant_member(p.outer.d, &GflPowerLoop::kip); }, needs_power_loop},
    {"outer.amin", kOther, kPlain,
     [](GflParams& p) { return variant_member(p.outer.q, &GflPowerFactorLoop::amin_rad); },
     needs_pf_loop},
    {"outer.amax", kOther, kPlain,
     [](GflParams& p) { return variant_member(p.outer.q, &GflPowerFactorLoop::amax_rad); },
     needs_pf_loop},
    {"outer.tp_s", kPole, kPlain, [](GflParams& p) { return &p.outer.tp_s; }, needs_pm_reader},
    {"outer.tq_s", kPole, kPlain, [](GflParams& p) { return &p.outer.tq_s; }, needs_reactive_pi},
    {"outer.kpq", kOther, kPlain, [](GflParams& p) { return &p.outer.kpq; }, live},
    {"outer.kiq", kOther, kPlain, [](GflParams& p) { return &p.outer.kiq; }, live},
    {"rt.vrt1", kOther, kPlain,
     [](GflParams& p) { return ride_through(p, &GflRideThroughParams::vrt1_pu); },
     needs_ride_through},
    {"rt.vrt2", kOther, kPlain,
     [](GflParams& p) { return ride_through(p, &GflRideThroughParams::vrt2_pu); },
     needs_ride_through},
    {"rt.thold_s", kOther, kPlain,
     [](GflParams& p) { return ride_through(p, &GflRideThroughParams::thold_s); },
     needs_ride_through},
    {"rt.krt", kOther, kPlain,
     [](GflParams& p) { return ride_through(p, &GflRideThroughParams::krt); }, needs_ride_through},
    {"rt.dip_max", kOther, kPlain,
     [](GflParams& p) { return ride_through(p, &GflRideThroughParams::dip_max_per_s); },
     needs_ride_through},
    {"pll.kp", kOther, kPlain, [](GflParams& p) { return &p.pll.kp; }, live},
    {"pll.ki", kOther, kPlain, [](GflParams& p) { return &p.pll.ki; }, live},
    {"dc.eta", kOther, kPlain, [](GflParams& p) { return p.dc.power ? &p.dc.power->eta : nullptr; },
     needs_power_mode},
}};

constexpr std::string_view kChopper =
    "the DC chopper, a protection device of the DC link with its comparator and resistor, plant "
    "outside the controller settings";

constexpr std::string_view kPlant =
    "plant, not a cyber channel: a controller holds settings, not filter components or "
    "capacitors";

const std::array<std::pair<std::string_view, std::string_view>, 12> kNonChannels{{
    {"filter.xf", kPlant},
    {"filter.rf", kPlant},
    {"filter.bf", kPlant},
    {"filter.rd", kPlant},
    {"converter.m_max",
     "the modulator's physical limit, plant; the controller's limit is converter.m_set"},
    {"dc.tdc_s", "T_dc is the DC capacitor, plant"},
    {"dc.vdc0_v", "V_dc0 is a per-unit base that no step reads"},
    {"dc.vuv_pu", "a protection setting of the DC undervoltage trip, not a controller setting"},
    {"dc.tuv_s", "a protection setting of the DC undervoltage trip, not a controller setting"},
    {"dc.chopper.von_pu", kChopper},
    {"dc.chopper.voff_pu", kChopper},
    {"dc.chopper.r_pu", kChopper},
}};

double* checked_ref(const GflField& f, GflParams& p) {
  double* x = f.ref(p);
  if (x == nullptr) {
    throw Error(std::format("control::gfl_field: {} is absent from the record ({})", f.name,
                            f.dead(p).value_or("its block is absent")));
  }
  return x;
}

}  // namespace

std::span<const GflField> gfl_fields() {
  return kFields;
}

const GflField* find_gfl_field(std::string_view name) {
  const auto* it = std::ranges::find(kFields, name, &GflField::name);
  return it == kFields.end() ? nullptr : &*it;
}

bool is_fast_loop(const GflField& f) {
  return f.name.starts_with("current.");
}

std::optional<std::string> gfl_non_channel(std::string_view name) {
  const auto* it =
      std::ranges::find(kNonChannels, name, &std::pair<std::string_view, std::string_view>::first);
  return it == kNonChannels.end() ? std::nullopt : std::optional<std::string>(it->second);
}

double gfl_field_value(const GflField& f, const GflParams& p) {
  GflParams copy = p;
  return *checked_ref(f, copy);
}

GflParams scaled_gfl_field(const GflField& f, const GflParams& p, double factor) {
  GflParams out = p;
  double* x = checked_ref(f, out);
  *x *= factor;
  if (f.kind == GflFieldKind::LfEstimate) {
    out.current.kpc *= factor;  // Kpc = L_est / tau_c
  }
  return out;
}

std::optional<std::string> dead_gfl_signal(GflSignal s, const GflParams& p) {
  switch (s) {
    case GflSignal::Vdc:
    case GflSignal::Ip:
    case GflSignal::Iq:
    case GflSignal::PllVq:
    case GflSignal::Ipcmd:
    case GflSignal::Iqcmd:
    case GflSignal::Md:
    case GflSignal::Mq:
      return std::nullopt;
    case GflSignal::Vd:
    case GflSignal::Vq:
      return needs_feedforward(p);
    case GflSignal::P:
      return needs_pm_reader(p);
    case GflSignal::Q:
      return needs_reactive_pi(p);
    case GflSignal::Vm:
      return needs_ride_through(p);
    case GflSignal::Pref:
      return needs_power_loop(p);
    case GflSignal::Qref:
      return q_reactive(p) ? Reason{}
                           : Reason{"the q axis is not in mode \"q\", so Q_ref is not read"};
    case GflSignal::VdcRef:
      return needs_vdc_loop(p);
  }
  throw Error("control::dead_gfl_signal: unreachable GflSignal value");
}

}  // namespace dommel::control
