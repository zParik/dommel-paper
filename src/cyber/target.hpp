#pragma once

// The checks an injector needs its device for:
// the tap exists on the device, its class suits the signal's kind there,
// the device's step reads it under its flags (the liveness rule), and for a
// parameter change the named field is live and its changed value keeps the
// bounds of the parameter-change invariants. The banks call them in prepare(),
// where the device's record and its initial state are known, for every
// injector, identity or not.

#include "dommel/control/params.hpp"
#include "dommel/cyber/params.hpp"

#include "control/gfl_liveness.hpp"
#include "control/wecc_liveness.hpp"
#include "cyber/injector.hpp"
#include "cyber/signals.hpp"
#include "cyber/tap.hpp"

#include <array>
#include <cstddef>
#include <limits>
#include <optional>
#include <type_traits>
#include <utility>

namespace dommel::cyber {

/// The signals a WECC inverter's chain taps, each with its tap point in the
/// chain's span, matched by name, not by the enumerations' order.
inline constexpr std::array<std::pair<Signal, control::ChainSignal>, control::kChainSignals>
    kChainTaps{{{Signal::Vt, control::ChainSignal::Vt},
                {Signal::P, control::ChainSignal::P},
                {Signal::Q, control::ChainSignal::Q},
                {Signal::Freq, control::ChainSignal::Freq},
                {Signal::Pref, control::ChainSignal::Pref},
                {Signal::Qext, control::ChainSignal::Qext},
                {Signal::Ipcmd, control::ChainSignal::Ipcmd},
                {Signal::Iqcmd, control::ChainSignal::Iqcmd},
                {Signal::PlantPref, control::ChainSignal::PlantPref},
                {Signal::Qref, control::ChainSignal::Qref}}};

/// The signals a GENROU machine's controls tap, each with its tap point.
inline constexpr std::array<std::pair<Signal, MachineSignal>, kMachineSignals> kMachineTaps{
    {{Signal::VtExc, MachineSignal::VtExc},
     {Signal::Efd, MachineSignal::Efd},
     {Signal::Vref, MachineSignal::Vref},
     {Signal::GovPref, MachineSignal::GovPref}}};

/// The signals a GFL-AVG inverter's controller taps, each with its tap
/// point.
inline constexpr std::array<std::pair<Signal, control::GflSignal>, control::kGflSignals> kGflTaps{
    {{Signal::GflVdc, control::GflSignal::Vdc},
     {Signal::GflIp, control::GflSignal::Ip},
     {Signal::GflIq, control::GflSignal::Iq},
     {Signal::GflVd, control::GflSignal::Vd},
     {Signal::GflVq, control::GflSignal::Vq},
     {Signal::GflP, control::GflSignal::P},
     {Signal::GflQ, control::GflSignal::Q},
     {Signal::GflVm, control::GflSignal::Vm},
     {Signal::GflPllVq, control::GflSignal::PllVq},
     {Signal::GflIpcmd, control::GflSignal::Ipcmd},
     {Signal::GflIqcmd, control::GflSignal::Iqcmd},
     {Signal::GflMd, control::GflSignal::Md},
     {Signal::GflMq, control::GflSignal::Mq},
     {Signal::GflPref, control::GflSignal::Pref},
     {Signal::GflQref, control::GflSignal::Qref},
     {Signal::GflVdcRef, control::GflSignal::VdcRef}}};

/// The tap point of `s` in `taps`, or empty when `taps` has none.
template <class Point, std::size_t N>
[[nodiscard]] constexpr std::optional<Point> tap_point(
    const std::array<std::pair<Signal, Point>, N>& taps, Signal s) {
  for (const auto& [signal, point] : taps) {
    if (signal == s) {
      return point;
    }
  }
  return std::nullopt;
}

/// Whether every value of Signal's underlying type is in the table of the
/// side tap_side names for it and in no other, an unnamed value in neither,
/// and the three tables hold kSignalCount entries together: an enumerator
/// added to Signal and named in tap_side but in no table fails here.
[[nodiscard]] constexpr bool taps_cover_every_signal_once() {
  using U = std::underlying_type_t<Signal>;
  for (std::size_t v = 0; v <= std::numeric_limits<U>::max(); ++v) {
    const auto s = static_cast<Signal>(v);
    const std::optional<TapSide> side = tap_side(s);
    const bool chain = tap_point(kChainTaps, s).has_value();
    const bool machine = tap_point(kMachineTaps, s).has_value();
    const bool gfl = tap_point(kGflTaps, s).has_value();
    if (chain != (side == TapSide::Chain) || machine != (side == TapSide::Machine) ||
        gfl != (side == TapSide::Gfl)) {
      return false;
    }
  }
  return kChainTaps.size() + kMachineTaps.size() + kGflTaps.size() == kSignalCount;
}
static_assert(taps_cover_every_signal_once(),
              "each cyber::Signal is tapped by exactly one of the chain, the machine and the "
              "GFL-AVG controller");

/// The index of an inverter signal in the WECC chain's tap span; empty for
/// a machine signal.
[[nodiscard]] constexpr std::optional<control::ChainSignal> chain_signal(Signal s) {
  return tap_point(kChainTaps, s);
}

/// The index of a machine signal in a GENROU machine's tap span; empty for
/// an inverter signal.
[[nodiscard]] constexpr std::optional<MachineSignal> machine_signal(Signal s) {
  return tap_point(kMachineTaps, s);
}

/// The index of a GFL-AVG signal in its controller's tap span; empty for
/// any other signal.
[[nodiscard]] constexpr std::optional<control::GflSignal> gfl_signal(Signal s) {
  return tap_point(kGflTaps, s);
}

/// What a GENROU machine's controls hold (devices::GenrouControls).
struct MachineControls {
  bool exciter = false;
  bool governor = false;
  double fastest_pole_s = std::numeric_limits<double>::infinity();  ///< GenrouControls'
};

/// `NetlistError` naming the injector, the inverter and the reason when `p`
/// cannot act on the WECC inverter `ibr` on grid `g`: a machine signal; Pref or
/// Qext taken as the wrong kind (a reference without REPC_A, a command with
/// it); a tap the inverter lacks or that its step does not read under its flags
/// (`vt` with REPC_A and no measurement lag, `p`, `q`, `freq`, `qext`,
/// `plant_pref`, `qref` where the liveness rules
/// find them dead); for a parameter change, an unknown or dead field
/// (control/wecc_liveness.hpp), a base value of 0, or a changed pole time
/// constant below half the snapping step (the pole-step invariant).
/// The check 1 + m > 0 is cyber::validate's.
/// `start` is the inverter's initial state as the liveness table needs it.
/// Whether `p`'s breakpoints on an
/// inverter with record `ibr` jump its network injection at t_k^+ (a jump
/// that meets no state on some path to REGC_A's output), which makes them
/// network event steps: a parameter change by its field
/// (control::field_jumps_injection), a tap by its chain signal
/// (control::signal_jumps_injection). A signal that is not a chain
/// signal answers false here; check_on_inverter refuses it at bind time.
[[nodiscard]] bool reaches_network(const Params& p, const control::WeccIbrParams& ibr);

void check_on_inverter(const Params& p, const control::WeccIbrParams& ibr,
                       control::InverterStart start, const Grid& g);

/// `NetlistError` naming the injector, the machine and the missing control
/// when `p` cannot act on a GENROU machine: an inverter signal; `vt_exc`,
/// `efd` or `vref` without an exciter, `gov_pref` without a governor (an `efd` tap without an
/// exciter would be fed back as the held Efd and integrate); a parameter change (the class covers
/// the WECC chain only); a control block whose pole lies below half the snapping step of `g`
/// (the trapezoid alternates after a jump there, and a
/// control-only breakpoint takes no damping).
void check_on_machine(const Params& p, MachineControls controls, const Grid& g);

/// The record the alternate chain of the parameter change `p` is built from:
/// `ibr` with the named field theta_0 replaced by theta_0 (1 + m).
/// Call after check_on_inverter.
[[nodiscard]] control::WeccIbrParams changed_params(const control::WeccIbrParams& ibr,
                                                    const Params& p);

/// The blocks of a GFL-AVG inverter that a fidelity steps, and the step it
/// steps them at (the rule per
/// fidelity): EMT steps every block at its own step h; the RMS form steps
/// the slow lags (T_v, T_p, T_q) at h_R and holds the fast loop
/// (control::is_fast_loop) at its quasi-steady state, stepping none of it.
struct GflStepping {
  double step_s = 0.0;           ///< h at EMT, h_R at RMS
  bool steps_fast_loop = false;  ///< true at EMT only
};

/// `NetlistError` naming the injector, the inverter and the reason when `p`
/// cannot act on the GFL-AVG inverter with record `gfl` at EMT step `h_s` on
/// grid `g`: a signal that is not the
/// controller's, a class that does not suit its kind, a dead tap; for a
/// parameter change a plant field or a base (with that reason), an unknown
/// or dead field, a base value of 0, a changed pole time constant below
/// half the snapping step (a fast-loop lag: below half the EMT step `g.dt_s`,
/// the only step that steps it), a changed T_d outside
/// [h, T_d,max], or a changed set that control::check_gfl_changed refuses.
/// A record pole that `stepping` steps, below half `stepping.step_s`, is
/// refused for every injector.
void check_on_gfl(const Params& p, const control::GflParams& gfl, double h_s, const Grid& g,
                  GflStepping stepping);

/// The changed record of the parameter change `p` on a GFL-AVG inverter
/// (control::scaled_gfl_field). Call after check_on_gfl.
[[nodiscard]] control::GflParams changed_gfl_params(const control::GflParams& gfl, const Params& p);

}  // namespace dommel::cyber
