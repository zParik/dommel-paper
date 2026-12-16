#include "control/wecc_liveness.hpp"

#include "dommel/control/params.hpp"
#include "dommel/errors.hpp"

#include "control/zero_time.hpp"

#include <algorithm>
#include <cstddef>
#include <format>
#include <iterator>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <variant>

namespace dommel::control {

namespace {

using Reason = std::optional<std::string>;
using P = WeccIbrParams;
using S = InverterStart;

// The predicates the field gates and the tap rules share, each read from the
// equations of the WECC models.

/// REPC_A's reactive loop reaches the current: through Qext,
/// which REEC_B reads only with PfFlag = 0.
bool repc_q_reaches(const P& p) {
  return p.repc && !p.reec.pfflag;
}

/// REPC_A's active power path runs: only with Fflag = 1.
bool repc_p_path(const P& p) {
  return p.repc && p.repc->fflag;
}

/// REPC_A's droop acts: the active path runs and Ddn or Dup is nonzero.
bool repc_droop_on(const P& p) {
  return repc_p_path(p) && (p.repc->ddn != 0.0 || p.repc->dup != 0.0);
}

/// REEC_B's Q PI is stepped: only inside the voltage path (QFlag = 1)
/// with VFlag = 1.
bool reec_q_pi_on(const P& p) {
  return p.reec.qflag && p.reec.vflag;
}

/// REPC_A reads Q on a path that reaches the current: its Q regulation
/// (RefFlag = 0) or its reactive droop Kc Q (RefFlag = 1, VcompFlag = 0,
/// Kc nonzero).
bool repc_reads_q(const P& p) {
  if (!repc_q_reaches(p)) {
    return false;
  }
  const RepcAParams& c = *p.repc;
  return !c.refflag || (!c.vcompflag && c.kc != 0.0);
}

Reason live(const P& /*p*/, S /*start*/) {
  return std::nullopt;
}

// REGC_A (src/control/regc_a.cpp).

Reason regc_never(const P& /*p*/, S /*start*/) {
  return "REGC_A checks Accel's range, and no step reads it";
}

Reason regc_lvpl(const P& p, S /*start*/) {
  return p.regc.lvplsw ? Reason{}
                       : "the low-voltage power logic, its only reader, is off (Lvplsw = 0)";
}

Reason regc_volim(const P& p, S /*start*/) {
  return p.regc.khv != 0.0 ? Reason{}
                           : "Khv = 0 multiplies it in the high-voltage current reduction";
}

// The Tfltr state is read by the LVPL limit and, without the measurement
// lag, by the outputs; with the lag they read Vt_m.
Reason regc_tfltr(const P& p, S /*start*/) {
  if (p.regc.lvplsw || p.tvm_s <= kZeroTime) {
    return std::nullopt;
  }
  // The outputs read Vt_m behind the measurement lag.
  return "with Lvplsw = 0 and a measurement lag (tvm_s > 0) no step reads the Tfltr state: the "
         "outputs read the measured voltage";
}

Reason regc_iqrmax(const P& p, S start) {
  if (!(p.regc.iqrmax > 0.0)) {
    return "Iqrmax <= 0 sets no recovery rate limit";
  }
  if (!(start.iq0_pu > 0.0)) {
    return std::format(
        "the recovery rate limit Iqrmax acts only when the initial reactive "
        "current is positive, and it is {} pu",
        start.iq0_pu);
  }
  return std::nullopt;
}

Reason regc_iqrmin(const P& p, S start) {
  if (!(p.regc.iqrmin < 0.0)) {
    return "Iqrmin >= 0 sets no recovery rate limit";
  }
  if (!(start.iq0_pu < 0.0)) {
    return std::format(
        "the recovery rate limit Iqrmin acts only when the initial reactive "
        "current is negative, and it is {} pu",
        start.iq0_pu);
  }
  return std::nullopt;
}

// REEC_B (src/control/reec_b.cpp).

Reason reec_init_only(const P& /*p*/, S /*start*/) {
  return "only REEC_B's initialisation reads Vref0, folding it into the state";
}

Reason reec_deadband(const P& p, S /*start*/) {
  return p.reec.kqv != 0.0 ? Reason{} : "Kqv = 0 multiplies the deadband's output";
}

Reason reec_iq_clamp(const P& p, S /*start*/) {
  if (p.reec.kqv != 0.0 || p.reec.iqll > 0.0 || p.reec.iqhl < 0.0) {
    return std::nullopt;
  }
  return "Kqv = 0 makes the injected current 0, which lies inside [Iqll, Iqhl]";
}

Reason reec_pfflag(const P& p, S /*start*/) {
  return p.reec.pfflag ? Reason{} : "read only with PfFlag = 1";
}

Reason reec_qflag(const P& p, S /*start*/) {
  return p.reec.qflag ? Reason{} : "read only with QFlag = 1-";
}

Reason reec_q_pi(const P& p, S /*start*/) {
  if (reec_q_pi_on(p)) {
    return std::nullopt;
  }
  return std::format(
      "the Q PI is stepped only with QFlag = 1 and VFlag = 1, and here "
      "QFlag = {:d}, VFlag = {:d}",
      p.reec.qflag, p.reec.vflag);
}

Reason reec_not_qflag(const P& p, S /*start*/) {
  return p.reec.qflag ? "read only with QFlag = 0" : Reason{};
}

// REEC_D's added fields (src/control/reec_d.cpp).
// They exist only with [ibr.reec_d]. The compensated voltage
// Vc and its Tr1 lag s7 have one reader, the voltage PI, stepped only with
// QFlag = 1; Vsel adds Vref1 only with VFlag = 0; the
// post-dip hold takes Iqfrz only with Thld < 0.

Reason reec_d_present(const P& p, S /*start*/) {
  return p.reec_d ? Reason{} : "the electrical controls are REEC_B (no [ibr.reec_d])";
}

Reason reec_d_voltage_pi(const P& p, S start) {
  if (Reason why = reec_d_present(p, start)) {
    return why;
  }
  return p.reec.qflag ? Reason{}
                      : "s7, read only by the voltage PI, is stepped only with QFlag = 1 "
                        ",";
}

Reason reec_d_compensation(const P& p, S start, bool wants_vcmpflag) {
  if (Reason why = reec_d_voltage_pi(p, start)) {
    return why;
  }
  if (p.reec_d->vcmpflag == wants_vcmpflag) {
    return std::nullopt;
  }
  return std::format(" reads it only with Vcmpflag = {}, and here Vcmpflag = {}",
                     wants_vcmpflag ? 1 : 0, p.reec_d->vcmpflag ? 1 : 0);
}

Reason reec_d_line_drop(const P& p, S start) {
  return reec_d_compensation(p, start, true);
}

Reason reec_d_kc(const P& p, S start) {
  return reec_d_compensation(p, start, false);
}

Reason reec_d_vref1(const P& p, S start) {
  if (Reason why = reec_d_voltage_pi(p, start)) {
    return why;
  }
  return p.reec.vflag ? "Vsel is the Q PI's output with VFlag = 1, so Vref1 is not added"
                      : Reason{};
}

Reason reec_d_ke(const P& p, S start) {
  if (Reason why = reec_d_present(p, start)) {
    return why;
  }
  // Pord stays in [Pmin, Pmax] and its divisor is positive,
  // so with Pmin >= 0 the free active current is never below -Ke Ipmax <= 0
  // (a parameter change scales Pmin and keeps its sign).
  return p.reec.pmin < 0.0 ? Reason{}
                           : std::format(
                                 "Ipmin = -Ke Ipmax binds only below 0, and with Pmin "
                                 "= {} >= 0 the active current never goes there",
                                 p.reec.pmin);
}

Reason reec_d_iqfrz(const P& p, S start) {
  if (Reason why = reec_d_present(p, start)) {
    return why;
  }
  return p.reec_d->thld < 0.0 ? Reason{} : "the post-dip hold takes Iqfrz only with Thld < 0";
}

// REPC_A (src/control/repc_a.cpp).

Reason repc_present(const P& p, S /*start*/) {
  return p.repc ? Reason{} : "the inverter has no REPC_A";
}

Reason repc_reactive(const P& p, S start) {
  if (auto r = repc_present(p, start)) {
    return r;
  }
  return repc_q_reaches(p) ? Reason{}
                           : "REPC_A's reactive loop feeds Qext, which REEC_B does not read "
                             "with PfFlag = 1";
}

Reason repc_fflag(const P& p, S start) {
  if (auto r = repc_present(p, start)) {
    return r;
  }
  return repc_p_path(p) ? Reason{} : "read only with Fflag = 1, the active power path-";
}

Reason repc_droop_band(const P& p, S start) {
  if (auto r = repc_fflag(p, start)) {
    return r;
  }
  return repc_droop_on(p) ? Reason{}
                          : "the frequency deadband feeds only the droop, and Ddn = Dup = 0";
}

// The compensated voltage is formed only under RefFlag = 1.
Reason repc_compensation(const P& p, S start, bool wants_vcomp) {
  if (auto r = repc_reactive(p, start)) {
    return r;
  }
  if (!p.repc->refflag) {
    return "read only with RefFlag = 1, where the compensated voltage is formed,";
  }
  if (p.repc->vcompflag != wants_vcomp) {
    return std::format("read only with VcompFlag = {:d}", wants_vcomp);
  }
  return std::nullopt;
}

Reason repc_kc(const P& p, S start) {
  return repc_compensation(p, start, false);
}

Reason repc_line_drop(const P& p, S start) {
  return repc_compensation(p, start, true);
}

// The chain's taps: where the step reads each, in the chain and the blocks it
// calls.

Reason read_always(const P& /*p*/) {
  return std::nullopt;
}

Reason p_rule(const P& p) {
  if (p.reec.pfflag || repc_p_path(p)) {
    return std::nullopt;
  }
  return "the step reads P only in REEC_B's Pe filter (PfFlag = 1) and REPC_A's active power "
         "path (Fflag = 1), and neither is on";
}

Reason q_rule(const P& p) {
  if (reec_q_pi_on(p) || repc_reads_q(p)) {
    return std::nullopt;
  }
  return "the step reads Q only in REEC_B's Q PI (QFlag = VFlag = 1) and in REPC_A's Q "
         "regulation (RefFlag = 0) or reactive droop (RefFlag = 1, VcompFlag = 0, Kc nonzero), "
         "whose Qext REEC_B reads with PfFlag = 0 only, and none is on";
}

Reason freq_rule(const P& p) {
  if (repc_droop_on(p)) {
    return std::nullopt;
  }
  return "REPC_A reads the frequency only in its droop, which needs REPC_A with Fflag = 1 and "
         "Ddn or Dup nonzero";
}

Reason qext_rule(const P& p) {
  if (!p.reec.pfflag) {
    return std::nullopt;
  }
  return "with PfFlag = 1 REEC_B takes its Q reference from the power factor and does not read "
         "Qext";
}

Reason plant_pref_rule(const P& p) {
  if (!p.repc) {
    return "the inverter has no REPC_A";
  }
  return repc_p_path(p) ? Reason{}
                        : "REPC_A reads Plant_pref only with Fflag = 1, the active power path";
}

Reason qref_rule(const P& p) {
  if (!p.repc) {
    return "the inverter has no REPC_A";
  }
  if (p.repc->refflag) {
    return "REPC_A reads Qref only with RefFlag = 0, Q regulation";
  }
  return repc_q_reaches(p) ? Reason{}
                           : "REPC_A's Q regulation feeds Qext, which REEC_B does not read with "
                             "PfFlag = 1";
}

using SignalRule = Reason (*)(const P& p);

/// Indexed by ChainSignal: Vt (REEC_B reads it on every step),
/// P, Q, Freq, Pref (REEC_B's ramp input), Qext, Ipcmd and Iqcmd
/// (REGC_A's inputs), Plant_pref, Qref.
constexpr SignalRule kSignalRules[] = {read_always,     p_rule,    q_rule,      freq_rule,
                                       read_always,     qext_rule, read_always, read_always,
                                       plant_pref_rule, qref_rule};
static_assert(std::size(kSignalRules) == kChainSignals);

template <class Rec>
auto& block_of(Rec& p, double RegcAParams::* /*m*/) {
  return p.regc;
}
template <class Rec>
auto& block_of(Rec& p, double ReecBParams::* /*m*/) {
  return p.reec;
}
template <class Rec>
auto& block_of(Rec& p, double ReecDParams::* /*m*/) {
  if (!p.reec_d) {
    throw Error("control::wecc_liveness: a REEC_D field of an inverter with REEC_B");
  }
  return *p.reec_d;
}
template <class Rec>
auto& block_of(Rec& p, double RepcAParams::* /*m*/) {
  if (!p.repc) {
    throw Error("control::wecc_liveness: a REPC_A field of an inverter without REPC_A");
  }
  return *p.repc;
}
template <class Rec>
auto& block_of(Rec& p, double PllParams::* /*m*/) {
  return p.pll;
}
template <class Rec>
auto& block_of(Rec& p, double WeccIbrParams::* /*m*/) {
  return p;
}

/// The field `f` in `p`, const or not.
template <class Rec>
auto& member_of(const WeccField& f, Rec& p) {
  return std::visit([&p](auto m) -> auto& { return block_of(p, m).*m; }, f.member);
}

constexpr FieldRole kPole = FieldRole::Pole;
constexpr FieldRole kZero = FieldRole::Zero;
constexpr FieldRole kOther = FieldRole::Other;

constexpr WeccField kFields[] = {
    {"regc.tg", kPole, &RegcAParams::tg, live},
    {"regc.rrpwr", kOther, &RegcAParams::rrpwr, live},
    {"regc.brkpt", kOther, &RegcAParams::brkpt, regc_lvpl},
    {"regc.zerox", kOther, &RegcAParams::zerox, regc_lvpl},
    {"regc.lvpl1", kOther, &RegcAParams::lvpl1, regc_lvpl},
    {"regc.volim", kOther, &RegcAParams::volim, regc_volim},
    {"regc.lvpnt1", kOther, &RegcAParams::lvpnt1, live},
    {"regc.lvpnt0", kOther, &RegcAParams::lvpnt0, live},
    {"regc.iolim", kOther, &RegcAParams::iolim, live},
    {"regc.tfltr", kPole, &RegcAParams::tfltr, regc_tfltr},
    {"regc.khv", kOther, &RegcAParams::khv, live},
    {"regc.iqrmax", kOther, &RegcAParams::iqrmax, regc_iqrmax},
    {"regc.iqrmin", kOther, &RegcAParams::iqrmin, regc_iqrmin},
    {"regc.accel", kOther, &RegcAParams::accel, regc_never},
    {"reec.vdip", kOther, &ReecBParams::vdip, live},
    {"reec.vup", kOther, &ReecBParams::vup, live},
    {"reec.trv", kPole, &ReecBParams::trv, live},
    {"reec.dbd1", kOther, &ReecBParams::dbd1, reec_deadband},
    {"reec.dbd2", kOther, &ReecBParams::dbd2, reec_deadband},
    {"reec.kqv", kOther, &ReecBParams::kqv, live},
    {"reec.iqhl", kOther, &ReecBParams::iqhl, reec_iq_clamp},
    {"reec.iqll", kOther, &ReecBParams::iqll, reec_iq_clamp},
    {"reec.vref0", kOther, &ReecBParams::vref0, reec_init_only},
    {"reec.tp", kPole, &ReecBParams::tp, reec_pfflag},
    {"reec.qmax", kOther, &ReecBParams::qmax, live},
    {"reec.qmin", kOther, &ReecBParams::qmin, live},
    {"reec.vmax", kOther, &ReecBParams::vmax, reec_qflag},
    {"reec.vmin", kOther, &ReecBParams::vmin, reec_qflag},
    {"reec.kqp", kOther, &ReecBParams::kqp, reec_q_pi},
    {"reec.kqi", kOther, &ReecBParams::kqi, reec_q_pi},
    {"reec.kvp", kOther, &ReecBParams::kvp, reec_qflag},
    {"reec.kvi", kOther, &ReecBParams::kvi, reec_qflag},
    {"reec.tiq", kPole, &ReecBParams::tiq, reec_not_qflag},
    {"reec.dpmax", kOther, &ReecBParams::dpmax, live},
    {"reec.dpmin", kOther, &ReecBParams::dpmin, live},
    {"reec.pmax", kOther, &ReecBParams::pmax, live},
    {"reec.pmin", kOther, &ReecBParams::pmin, live},
    {"reec.imax", kOther, &ReecBParams::imax, live},
    {"reec.tpord", kPole, &ReecBParams::tpord, live},
    {"reec_d.rc", kOther, &ReecDParams::rc, reec_d_line_drop},
    {"reec_d.xc", kOther, &ReecDParams::xc, reec_d_line_drop},
    {"reec_d.tr1", kPole, &ReecDParams::tr1, reec_d_voltage_pi},
    {"reec_d.kc", kOther, &ReecDParams::kc, reec_d_kc},
    {"reec_d.ke", kOther, &ReecDParams::ke, reec_d_ke},
    {"reec_d.vref1", kOther, &ReecDParams::vref1, reec_d_vref1},
    {"reec_d.iqfrz", kOther, &ReecDParams::iqfrz, reec_d_iqfrz},
    {"reec_d.thld", kOther, &ReecDParams::thld, reec_d_present},
    {"reec_d.thld2", kOther, &ReecDParams::thld2, reec_d_present},
    {"reec_d.vblkl", kOther, &ReecDParams::vblkl, reec_d_present},
    {"reec_d.vblkh", kOther, &ReecDParams::vblkh, reec_d_present},
    {"reec_d.tblk_delay", kOther, &ReecDParams::tblk_delay, reec_d_present},
    {"repc.tfltr", kPole, &RepcAParams::tfltr, repc_reactive},
    {"repc.kp", kOther, &RepcAParams::kp, repc_reactive},
    {"repc.ki", kOther, &RepcAParams::ki, repc_reactive},
    {"repc.tft", kZero, &RepcAParams::tft, repc_reactive},
    {"repc.tfv", kPole, &RepcAParams::tfv, repc_reactive},
    {"repc.vfrz", kOther, &RepcAParams::vfrz, repc_reactive},
    {"repc.rc", kOther, &RepcAParams::rc, repc_line_drop},
    {"repc.xc", kOther, &RepcAParams::xc, repc_line_drop},
    {"repc.kc", kOther, &RepcAParams::kc, repc_kc},
    {"repc.emax", kOther, &RepcAParams::emax, repc_reactive},
    {"repc.emin", kOther, &RepcAParams::emin, repc_reactive},
    {"repc.dbd1", kOther, &RepcAParams::dbd1, repc_reactive},
    {"repc.dbd2", kOther, &RepcAParams::dbd2, repc_reactive},
    {"repc.qmax", kOther, &RepcAParams::qmax, repc_reactive},
    {"repc.qmin", kOther, &RepcAParams::qmin, repc_reactive},
    {"repc.kpg", kOther, &RepcAParams::kpg, repc_fflag},
    {"repc.kig", kOther, &RepcAParams::kig, repc_fflag},
    {"repc.tp", kPole, &RepcAParams::tp, repc_fflag},
    {"repc.fdbd1", kOther, &RepcAParams::fdbd1, repc_droop_band},
    {"repc.fdbd2", kOther, &RepcAParams::fdbd2, repc_droop_band},
    {"repc.femax", kOther, &RepcAParams::femax, repc_fflag},
    {"repc.femin", kOther, &RepcAParams::femin, repc_fflag},
    {"repc.pmax", kOther, &RepcAParams::pmax, repc_fflag},
    {"repc.pmin", kOther, &RepcAParams::pmin, repc_fflag},
    {"repc.tlag", kPole, &RepcAParams::tlag, repc_fflag},
    {"repc.ddn", kOther, &RepcAParams::ddn, repc_fflag},
    {"repc.dup", kOther, &RepcAParams::dup, repc_fflag},
    {"pll.kp", kOther, &PllParams::kp, live},  // both fidelities step the PLL
    {"pll.ki", kOther, &PllParams::ki, live},
    {"tvm_s", kPole, &WeccIbrParams::tvm_s, live},
};

}  // namespace

std::span<const WeccField> wecc_fields() {
  return kFields;
}

const WeccField* find_wecc_field(std::string_view name) {
  const auto it = std::ranges::find(kFields, name, &WeccField::name);
  return it == std::end(kFields) ? nullptr : &*it;
}

double field_value(const WeccField& f, const WeccIbrParams& p) {
  return member_of(f, p);
}

void set_field(const WeccField& f, WeccIbrParams& p, double value) {
  member_of(f, p) = value;
}

std::optional<std::string> dead_chain_signal(ChainSignal s, const WeccIbrParams& p) {
  const auto i = static_cast<std::size_t>(s);
  if (i >= std::size(kSignalRules)) {
    throw Error("control::dead_chain_signal: unreachable ChainSignal value");
  }
  return kSignalRules[i](p);
}

namespace {

/// A deadband that an additive offset m on a tapped signal reaches as the
/// shift g m of the band's input, with the band's edges.
struct OffsetBand {
  std::string_view name;
  double gain = 0.0;
  double lo = 0.0;
  double hi = 0.0;
};

/// The one deadband every live reader of `s` passes, or nothing: Q read by
/// REPC_A alone (REEC_B's Q PI off), through the Q error qref - Q (RefFlag =
/// 0, g = -1) or the voltage error vref - (|V| + Kc Q) (RefFlag = 1, g =
/// -Kc), both into the Q error's [dbd1, dbd2]; Qref into the Q error (g = +1);
/// Freq into the droop's frequency error freq_ref - Freq, with its [fdbd1,
/// fdbd2] (g = -1). Each follows the REPC_A equations.
std::optional<OffsetBand> sole_deadband(ChainSignal s, const P& p) {
  if (dead_chain_signal(s, p)) {
    return std::nullopt;
  }
  const RepcAParams* c = p.repc ? &*p.repc : nullptr;
  if (s == ChainSignal::Q && !reec_q_pi_on(p) && c != nullptr) {
    return c->refflag ? OffsetBand{"REPC_A's voltage error deadband, through Kc Q", -c->kc, c->dbd1,
                                   c->dbd2}
                      : OffsetBand{"REPC_A's Q error deadband", -1.0, c->dbd1, c->dbd2};
  }
  if (s == ChainSignal::Qref && c != nullptr) {
    return OffsetBand{"REPC_A's Q error deadband", 1.0, c->dbd1, c->dbd2};
  }
  if (s == ChainSignal::Freq && c != nullptr) {
    return OffsetBand{"REPC_A's frequency deadband", -1.0, c->fdbd1, c->fdbd2};
  }
  return std::nullopt;
}

}  // namespace

std::optional<std::string> offset_held_by_deadband(ChainSignal s, const WeccIbrParams& p, double lo,
                                                   double hi) {
  const std::optional<OffsetBand> band = sole_deadband(s, p);
  if (!band) {
    return std::nullopt;
  }
  const double a = band->gain * lo;
  const double b = band->gain * hi;
  if (std::min(a, b) < band->lo || std::max(a, b) > band->hi) {
    return std::nullopt;
  }
  return std::format(
      "an offset from {} to {} pu moves the input of {} by {} to {} pu, inside the band [{}, {}] "
      "pu at every size, so at the steady state the deadband outputs 0 and the tap acts on "
      "nothing; only a run's own error past the band's remaining width lets it through",
      lo, hi, band->name, std::min(a, b), std::max(a, b), band->lo, band->hi);
}

}  // namespace dommel::control
