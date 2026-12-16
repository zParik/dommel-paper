#include "cyber/target.hpp"

#include "dommel/control/params.hpp"
#include "dommel/cyber/params.hpp"
#include "dommel/errors.hpp"

#include "control/gfl_checks.hpp"
#include "control/gfl_liveness.hpp"
#include "control/wecc_jump.hpp"
#include "control/wecc_liveness.hpp"
#include "control/zero_time.hpp"
#include "cyber/injector.hpp"

#include <format>
#include <optional>
#include <string>
#include <string_view>

namespace dommel::cyber {

namespace {

using Reason = std::optional<std::string>;

bool is_machine_signal(Signal s) {
  return machine_signal(s).has_value();
}

/// The signal kinds: Pref and Qext are REEC_B's
/// references without REPC_A and REPC_A's commands with it; Plant_pref, Qref,
/// Vref and the governor's Pref are references; every other signal is a
/// measurement or a command.
bool is_reference(Signal s, bool plant_controller) {
  if (s == Signal::Pref || s == Signal::Qext) {
    return !plant_controller;
  }
  return s == Signal::PlantPref || s == Signal::Qref || s == Signal::Vref || s == Signal::GovPref;
}

/// Whose signal `s` is, as the possessive the refusals below name it by.
std::string_view owner_phrase(Signal s) {
  if (is_machine_signal(s)) {
    return "a machine's";
  }
  return gfl_signal(s) ? "a GFL-AVG inverter's" : "a WECC inverter's";
}

/// The refusal of a signal of another kind of device than `p`'s, which is
/// `target` ("a machine", "a WECC inverter", "a GFL-AVG inverter").
[[noreturn]] void refuse_wrong_kind(const Params& p, Signal s, std::string_view target) {
  refuse(p, std::format("signal {} is {}, and '{}' is {}", to_string(s), owner_phrase(s), p.device,
                        target));
}

void check_class_on_kind(const Params& p, bool reference) {
  const std::string_view s = to_string(*p.signal);
  if (p.cls == Class::SetPoint && !reference) {
    refuse(p, std::format("a set-point acts on a reference, and {} of '{}' is a measurement or a "
                          "command",
                          s, p.device));
  }
  const bool reads_history = p.cls == Class::Delay || p.cls == Class::Replay;
  if (reference && (p.cls == Class::Bias || reads_history)) {
    refuse(p, std::format("{} of '{}' is a reference, which takes a set-point or a ramp{}", s,
                          p.device,
                          reads_history ? "; a delay or a replay of a reference, constant "
                                          "between set-point changes, is the identity"
                                        : ""));
  }
}

/// A changed Ke must
/// stay in [0, 1], and a changed vblkl or vblkh must keep vblkl < vblkh
/// against the other's record value (one parameter channel at a time),
/// the ranges control::ReecD checks at construction.
void check_reec_d_domain(const Params& p, const control::WeccField& f,
                         const control::WeccIbrParams& ibr, double changed) {
  const auto refuse_at = [&](std::string_view bound) {
    refuse(p,
           std::format("parameter {} of '{}' changes to {}, {}", f.name, p.device, changed, bound));
  };
  if (f.name == "reec_d.ke" && !(changed >= 0.0 && changed <= 1.0)) {
    refuse_at("outside REEC_D's range [0, 1] of Ke");
  }
  if (f.name == "reec_d.vblkl" && !(changed < ibr.reec_d->vblkh)) {
    refuse_at(std::format("at or above vblkh = {}", ibr.reec_d->vblkh));
  }
  if (f.name == "reec_d.vblkh" && !(changed > ibr.reec_d->vblkl)) {
    refuse_at(std::format("at or below vblkl = {}", ibr.reec_d->vblkl));
  }
}

/// The step the pole-step invariant of a parameter change binds a changed pole
/// at, and its name in the refusal:
/// the snapping step, or for a GFL-AVG fast-loop lag the EMT step.
struct PoleStep {
  double step_s;
  std::string_view name;
};

/// The snapping step of `g`: H in a paired run, where the RMS step binds
/// every pole both fidelities step.
PoleStep snapping_step(const Grid& g) {
  return {.step_s = g.snap_s, .name = "the snapping step"};
}

/// A base value of 0 stays 0 for every m, and a changed pole time
/// constant below half the step `at` alternates (invariant 2); refused
/// through refuse() naming field `name` of `p`'s device.
void check_changed_value(const Params& p, std::string_view name, control::FieldRole role,
                         double base, PoleStep at) {
  if (base == 0.0) {
    refuse(p, std::format("parameter {} of '{}' is 0, and theta_0 (1 + m) keeps it at 0 for "
                          "every m",
                          name, p.device));
  }
  const double changed = base * (1.0 + p.magnitude);
  if (role == control::FieldRole::Pole && changed < at.step_s / 2.0) {
    refuse(p, std::format("parameter {} of '{}', a pole's time constant, changes to {} s, below "
                          "half {} {} s, where the trapezoid's discrete pole "
                          "alternates",
                          name, p.device, changed, at.name, at.step_s));
  }
}

void check_parameter(const Params& p, const control::WeccIbrParams& ibr,
                     control::InverterStart start, const Grid& g) {
  if (p.parameter->starts_with("reec_d.vdl")) {
    refuse(p, std::format("parameter {} of '{}': the VDL tables are not attack fields, since a "
                          "change of one coordinate can break the table's order, which REEC_D "
                          "checks only at construction",
                          *p.parameter, p.device));
  }
  const control::WeccField* f = control::find_wecc_field(*p.parameter);
  if (f == nullptr) {
    refuse(p, std::format("parameter '{}' is not a real-valued field of a WECC inverter "
                          "(regc.*, reec.*, reec_d.*, repc.*, pll.*, tvm_s; include/dommel/control/"
                          "params.hpp)",
                          *p.parameter));
  }
  if (const Reason why = f->dead(ibr, start)) {
    refuse(p, std::format("parameter {} of '{}' is a dead axis: {}", f->name, p.device, *why));
  }
  const double base = control::field_value(*f, ibr);
  check_changed_value(p, f->name, f->role, base, snapping_step(g));
  check_reec_d_domain(p, *f, ibr, base * (1.0 + p.magnitude));
}

/// A block whose pole t_s (at or
/// below kZeroTime: no pole) lies below half the step `at` it is stepped at
/// alternates at the Nyquist rate after a jump, which a control-only
/// breakpoint does not damp; refused through refuse() naming the block, t_s
/// and the step.
void refuse_stiff(const Params& p, std::string_view block, double t_s, PoleStep at) {
  if (t_s > control::kZeroTime && t_s < at.step_s / 2.0) {
    refuse(p, std::format("'{}' has {} with a pole of {} s, below half {} {} s "
                          "(a = {}): the trapezoid alternates after a jump there and a "
                          "control-only breakpoint takes no damping",
                          p.device, block, t_s, at.name, at.step_s, at.step_s / (2.0 * t_s)));
  }
}

}  // namespace

bool reaches_network(const Params& p, const control::WeccIbrParams& ibr) {
  if (p.cls == Class::Parameter) {
    return p.parameter && control::find_wecc_field(*p.parameter) != nullptr &&
           control::field_jumps_injection(*p.parameter, ibr);
  }
  const std::optional<control::ChainSignal> s = p.signal ? chain_signal(*p.signal) : std::nullopt;
  return s && control::signal_jumps_injection(*s, ibr);
}

void check_on_inverter(const Params& p, const control::WeccIbrParams& ibr,
                       control::InverterStart start, const Grid& g) {
  for (const control::WeccField& f : control::wecc_fields()) {
    const bool absent = (f.name.starts_with("repc.") && !ibr.repc) ||
                        (f.name.starts_with("reec_d.") && !ibr.reec_d);
    if (f.role == control::FieldRole::Pole && !absent && !f.dead(ibr, start)) {
      refuse_stiff(p, f.name, control::field_value(f, ibr), snapping_step(g));
    }
  }
  if (p.cls == Class::Parameter) {
    check_parameter(p, ibr, start, g);
    return;
  }
  const Signal s = *p.signal;
  if (is_machine_signal(s) || gfl_signal(s)) {
    refuse_wrong_kind(p, s, "a WECC inverter");
  }
  check_class_on_kind(p, is_reference(s, ibr.repc.has_value()));
  if (s == Signal::Vt && ibr.repc && ibr.tvm_s <= control::kZeroTime) {
    refuse(p, std::format("signal vt of '{}' reaches only some of its blocks: with REPC_A and no "
                          "measurement lag (tvm_s = 0) REPC_A reads the voltage phasor, which a "
                          "scalar tap does not reach",
                          p.device));
  }
  if (const Reason why = control::dead_chain_signal(*chain_signal(s), ibr)) {
    refuse(p, std::format("signal {} of '{}' is a dead tap: {}", to_string(s), p.device, *why));
  }
}

void check_on_machine(const Params& p, MachineControls controls, const Grid& g) {
  refuse_stiff(p, "a control block", controls.fastest_pole_s, snapping_step(g));
  if (p.cls == Class::Parameter) {
    refuse(p, std::format("'{}' is a machine; the parameter change covers the WECC inverter's "
                          "chain only",
                          p.device));
  }
  const Signal s = *p.signal;
  if (!is_machine_signal(s)) {
    refuse_wrong_kind(p, s, "a machine");
  }
  check_class_on_kind(p, is_reference(s, false));
  if (s == Signal::GovPref && !controls.governor) {
    refuse(p, std::format("machine '{}' has no governor, whose Pref gov_pref is", p.device));
  }
  if (s != Signal::GovPref && !controls.exciter) {
    refuse(p, std::format("machine '{}' has no exciter, which {} needs; without one an efd tap "
                          "would be fed back as the held Efd and integrate",
                          p.device, to_string(s)));
  }
}

control::WeccIbrParams changed_params(const control::WeccIbrParams& ibr, const Params& p) {
  const control::WeccField* f = p.parameter ? control::find_wecc_field(*p.parameter) : nullptr;
  if (f == nullptr) {
    throw Error(
        std::format("cyber::changed_params: perturbation '{}' names no field of its "
                    "inverter; call check_on_inverter first",
                    p.name));
  }
  control::WeccIbrParams changed = ibr;
  control::set_field(*f, changed, control::field_value(*f, ibr) * (1.0 + p.magnitude));
  return changed;
}

namespace {

/// The record's live poles that `s` steps, each at the step `s` steps it at
/// (the rule per fidelity): every
/// pole at EMT's h, the slow lags alone at the RMS step h_R. In a paired run
/// the common step H places a window's edges only; each fidelity's
/// recursion runs at its own step, which sets a = step / (2 T).
void refuse_gfl_poles(const Params& p, const control::GflParams& gfl, GflStepping s) {
  const PoleStep at = {.step_s = s.step_s,
                       .name = s.steps_fast_loop ? "the EMT step" : "the RMS step"};
  for (const control::GflField& f : control::gfl_fields()) {
    const bool stepped = s.steps_fast_loop || !control::is_fast_loop(f);
    if (f.role == control::FieldRole::Pole && stepped && !f.dead(gfl)) {
      refuse_stiff(p, f.name, control::gfl_field_value(f, gfl), at);
    }
  }
}

/// T_d' in [h, T_d,max], T_d,max =
/// (kMaxInjectorHistorySamples - 2) h, so the ring's ceil(T_d' / h) + 2
/// slots are never more than a delay tap's history.
void check_gfl_delay_domain(const Params& p, const control::GflParams& changed, double h_s,
                            std::string_view who) {
  control::check_gfl_delay(changed, h_s, who);
  const auto max_steps = static_cast<double>(kMaxInjectorHistorySamples - 2);
  if (changed.converter.td_s / h_s > max_steps) {
    refuse(p, std::format("parameter converter.td_s of '{}' changes to {} s, above T_d,max = "
                          "(kMaxInjectorHistorySamples - 2) h = {} s: the delay ring would hold "
                          "more slots than a delay tap's history",
                          p.device, changed.converter.td_s, max_steps * h_s));
  }
}

void check_gfl_parameter(const Params& p, const control::GflParams& gfl, double h_s,
                         const Grid& g) {
  const std::string& name = *p.parameter;
  if (const Reason why = control::gfl_non_channel(name)) {
    refuse(p, std::format("parameter {} of '{}' is not a channel: {}", name, p.device, *why));
  }
  const control::GflField* f = control::find_gfl_field(name);
  if (f == nullptr) {
    refuse(p, std::format("parameter '{}' is not a controller setting of a GFL-AVG inverter "
                          "(current.*, converter.td_s, converter.m_set, limiter.*, outer.*, "
                          "rt.*, pll.*, dc.eta; src/control/gfl_liveness.hpp)",
                          name));
  }
  if (const Reason why = f->dead(gfl)) {
    refuse(p, std::format("parameter {} of '{}' is a dead axis: {}", f->name, p.device, *why));
  }
  // The pole-step invariant at the
  // step that steps the changed lag: a fast-loop lag only EMT steps, at g.dt_s
  // (the RMS form runs its injector rules on the EMT twin's grid, so both
  // fidelities refuse one down-set); every other pole at the snapping step, H
  // in a paired run, where the RMS step binds.
  PoleStep at = snapping_step(g);
  if (control::is_fast_loop(*f)) {
    at = {.step_s = g.dt_s, .name = "the EMT step"};
  }
  check_changed_value(p, f->name, f->role, control::gfl_field_value(*f, gfl), at);
  const control::GflParams changed = control::scaled_gfl_field(*f, gfl, 1.0 + p.magnitude);
  const std::string who = std::format("{}perturbation '{}': the changed set of '{}'",
                                      origin_prefix(p), p.name, p.device);
  check_gfl_delay_domain(p, changed, h_s, who);
  control::check_gfl_changed(changed, who);
}

}  // namespace

void check_on_gfl(const Params& p, const control::GflParams& gfl, double h_s, const Grid& g,
                  GflStepping stepping) {
  refuse_gfl_poles(p, gfl, stepping);
  if (p.cls == Class::Parameter) {
    check_gfl_parameter(p, gfl, h_s, g);
    return;
  }
  const Signal s = *p.signal;
  const std::optional<control::GflSignal> gs = gfl_signal(s);
  if (!gs) {
    refuse_wrong_kind(p, s, "a GFL-AVG inverter");
  }
  check_class_on_kind(p, control::is_reference(*gs));
  if (const Reason why = control::dead_gfl_signal(*gs, gfl)) {
    refuse(p, std::format("signal {} of '{}' is a dead tap: {}", to_string(s), p.device, *why));
  }
}

control::GflParams changed_gfl_params(const control::GflParams& gfl, const Params& p) {
  const control::GflField* f = p.parameter ? control::find_gfl_field(*p.parameter) : nullptr;
  if (f == nullptr) {
    throw Error(
        std::format("cyber::changed_gfl_params: perturbation '{}' names no controller setting "
                    "of its inverter; call check_on_gfl first",
                    p.name));
  }
  return control::scaled_gfl_field(*f, gfl, 1.0 + p.magnitude);
}

}  // namespace dommel::cyber
