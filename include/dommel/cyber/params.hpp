#pragma once

// Parameter records of the perturbation injectors (src/cyber/):
// one injector of one class acting on one
// named signal of one device, or for the parameter class on one named field
// of a WECC or GFL-AVG inverter, over the window that starts at t0_s and lasts
// duration_s. Public because the case file's [[perturbation]] tables and the
// simulators' add_perturbation carry them; the maps
// themselves (src/cyber/injector.hpp) are internal. Every perturbation
// exists inside the simulation, at control-signal level.

#include <cstdint>
#include <optional>
#include <string>
#include <string_view>

namespace dommel::cyber {

/// The six classes of injector. SetPoint shares
/// Bias's code path; they stay two classes because a set-point acts on a
/// reference and a bias on a measurement or a command.
enum class Class : std::uint8_t { Bias, Ramp, Replay, SetPoint, Parameter, Delay };

/// The tap points, each in pu of its device's base:
/// the WECC inverter's chain signals (Vt to Qref), a GENROU machine's control
/// signals (VtExc to GovPref) and the GFL-AVG inverter's controller signals
/// (GflVdc to GflVdcRef).
enum class Signal : std::uint8_t {
  Vt,         ///< the terminal voltage before the measurement lag
  P,          ///< the command-based active power the controls see
  Q,          ///< the command-based reactive power the controls see
  Freq,       ///< the frequency REPC_A takes
  Pref,       ///< REEC_B's Pref input
  Qext,       ///< REEC_B's Qext input
  Ipcmd,      ///< REEC_B's active current command as REGC_A receives it
  Iqcmd,      ///< REEC_B's reactive current command as REGC_A receives it
  PlantPref,  ///< REPC_A's Plant_pref reference
  Qref,       ///< REPC_A's Qref reference
  VtExc,      ///< the exciter's terminal-voltage input
  Efd,        ///< the exciter's output as the machine receives it
  Vref,       ///< the SEXS reference
  GovPref,    ///< the governor's Pref reference
  GflVdc,     ///< the GFL-AVG controller's DC voltage measurement sqrt(u_m)
  GflIp,      ///< its current measurement's Ip
  GflIq,      ///< its current measurement's Iq
  GflVd,      ///< the terminal voltage's d component as the feedforward reads it
  GflVq,      ///< the terminal voltage's q component as the feedforward reads it
  GflP,       ///< the instantaneous P the P_m lag reads
  GflQ,       ///< the instantaneous Q the Q_m lag reads
  GflVm,      ///< V_m as the ride-through block reads it
  GflPllVq,   ///< the PLL's v_q input
  GflIpcmd,   ///< the limited Ip* as the inner loop receives it
  GflIqcmd,   ///< the limited Iq* as the inner loop receives it
  GflMd,      ///< the index m's d component written into the delay ring
  GflMq,      ///< the index m's q component written into the delay ring
  GflPref,    ///< the P loop's reference P_ref
  GflQref,    ///< the Q loop's reference Q_ref
  GflVdcRef,  ///< the DC-voltage loop's reference V_dc,ref
};

/// The replay's source window, starting at start_s and lasting length_s
/// (snapped to the run's snapping grid).
struct ReplaySource {
  double start_s = 0.0;
  double length_s = 0.0;
};

/// One injector. `magnitude` is in the tapped signal's unit for bias,
/// set-point and ramp (the ramp's value at the window's end), the blend
/// weight in [0, 1] for replay, and the relative change m of
/// theta = theta_0 (1 + m) for a parameter change; a delay takes `tau_s`
/// instead and leaves `magnitude` at 0. `signal` is given for every class but
/// the parameter change, `parameter` for the parameter change only (a field
/// of control::WeccIbrParams by its member path, e.g. "reec.kqv",
/// "repc.tlag", "tvm_s", or of control::GflParams by the paths of
/// control/gfl_liveness.hpp, e.g. "current.kpc"), `tau_s` for the delay
/// only and `source` for the replay only. `rise_s`, given for an offset class only (bias,
/// set-point, ramp), makes the window a trapezoid: a bias or
/// set-point rises linearly from 0 over rise_s after t0 and falls back to 0 over rise_s before t0 +
/// duration_s; a ramp rises to m at t0 + duration_s - rise_s and falls back to 0 over rise_s.
/// Absent, the window is the rectangle (a ramp's release a step). cyber::validate refuses any other
/// combination. `origin` says where the record came from and begins every refusal of it ("<origin>:
/// perturbation '<name>': ..."): the case file's "<file>:<line>" of its
/// [[perturbation]] table (io::read_grid_case), so an error the engine's
/// prepare() raises names the line as the reader's own errors do; empty for
/// a record built in code, whose refusals then start at "perturbation".
struct Params {
  std::string name;
  std::string origin;
  Class cls = Class::Bias;
  std::string device;
  std::optional<Signal> signal;
  std::optional<std::string> parameter;
  double t0_s = 0.0;
  double duration_s = 0.0;
  double magnitude = 0.0;
  std::optional<double> tau_s;
  std::optional<ReplaySource> source;
  std::optional<double> rise_s;
};

/// One injector's window as a run snapped it:
/// reported, not refused. The window acts on the solves whose
/// targets lie in (k_on, k_off] steps of the snapping grid of step
/// `snap_s` (the common step H of a paired run, else the run's own step).
struct SnappedWindow {
  std::string name;
  std::int64_t k_on = 0;
  std::int64_t k_off = 0;
  double snap_s = 0.0;
  bool onset_off_grid = false;  ///< t0 lay off the snapping grid
  bool end_off_grid = false;    ///< t0 + duration lay off it
  bool cut_at_end = false;      ///< the window runs past the run's end
  /// The injector installs nothing: an identity magnitude, or a
  /// window that snaps to no length (k_on == k_off).
  bool no_op = false;
};

/// The class's name ("bias", "ramp", "replay", "set_point", "parameter",
/// "delay"); `Error` for a value outside the enumeration.
[[nodiscard]] std::string_view to_string(Class c);

/// The signal's name as the table of taps spells it ("vt", "p", ..., "gov_pref");
/// `Error` for a value outside the enumeration.
[[nodiscard]] std::string_view to_string(Signal s);

/// The injector as a plot and the attack list name it: "bias vt 32_G +0.05",
/// and for a delay (which has no magnitude) its delay, "delay q 32_G 0.1 s".
[[nodiscard]] std::string describe(const Params& p);

/// The class and the signal that to_string spells `name`, or nothing: the
/// case file's `class` and `signal` keys, read with the one spelling table.
[[nodiscard]] std::optional<Class> class_named(std::string_view name);
[[nodiscard]] std::optional<Signal> signal_named(std::string_view name);

}  // namespace dommel::cyber
