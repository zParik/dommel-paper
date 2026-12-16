#pragma once

// One GENROU machine's controls (genrou.hpp, "Controls"): a SEXS exciter, a
// GAST, TGOV1 or HYGOV governor and an IEEEST stabiliser, each optional,
// stepped in the order the EMT device steps them: the stabiliser on the
// speed deviation (and the terminal voltage for VCU/VCL), the exciter on the
// terminal voltage and the stabiliser's output Vs, the governor on the speed
// deviation. A value type, copyable and allocation-free to step, so the RMS
// machine can step a copy per inner pass and
// keep the one that converged. An input marked external (set_external; the
// external I/O device of external_io.hpp) keeps its control initialised, and
// checked, but no longer stepped: step() then returns the held input.
//
// Signal taps: step() takes one tap per
// cyber::MachineSignal, or none. `vt_exc` acts on the exciter's Vt input
// only (the stabiliser's VCU/VCL input reads the untapped Vt), `efd` on the
// field voltage as the machine receives it, `vref` and `gov_pref` on the
// references the exciter's and the governor's steps read (an offset; the
// stored references are not changed). The efd tap acts on the output
// whether an exciter produced it or the hold was returned, so on a machine
// without an exciter it would be fed back through the hold and integrate:
// cyber::check_on_machine refuses it there. Outputs::x keeps every signal
// before its tap.

#include "dommel/control/params.hpp"

#include "control/blocks.hpp"
#include "control/gast.hpp"
#include "control/hygov.hpp"
#include "control/ieeest.hpp"
#include "control/sexs.hpp"
#include "control/tgov1.hpp"
#include "cyber/tap.hpp"

#include <array>
#include <cstdint>
#include <limits>
#include <optional>
#include <span>
#include <string_view>
#include <variant>

namespace dommel::devices {

class GenrouControls {
 public:
  /// A machine input an external controller can drive.
  enum class Input : std::uint8_t { Efd, Pm };

  /// The signals before their taps, by cyber::MachineSignal: the exciter's
  /// Vt input, Efd as the exciter output it (or the hold without one), Vref
  /// and the governor's Pref as stored (0 without the control, where a tap
  /// is refused).
  using Signals = std::array<double, cyber::kMachineSignals>;

  /// The controls' outputs after one step [pu, machine base].
  struct Outputs {
    double efd_pu = 0.0;
    double pm_pu = 0.0;
    double vs_pu = 0.0;
    Signals x{};
  };

  /// No controls: step() returns its held inputs and Vs = 0.
  GenrouControls() = default;
  /// Constructs the models of the given records; their parameter checks'
  /// `NetlistError`s propagate.
  GenrouControls(const std::optional<control::SexsParams>& exciter,
                 const std::optional<control::GovernorParams>& governor,
                 const std::optional<control::IeeestParams>& stabiliser);

  /// Initialises every control at the machine's steady state (Vt0, Efd0,
  /// Pm0, speed deviation 0) so its output holds that value. A control that
  /// cannot (SEXS: Efd0 outside [EMIN, EMAX]; GAST: Pm0 outside [VMIN,
  /// VMAX] or above AT; TGOV1: Pm0 outside [VMIN, VMAX]; HYGOV: its rest
  /// gate outside [GMIN, GMAX]) throws
  /// `SolverError` "<name>: control initialisation: <its message>".
  void initialise(double vt0_pu, double efd0_pu, double pm0_pu, std::string_view name);

  /// One step of `h_s` under `rule` (the blocks halve h themselves under
  /// BackwardEulerHalf, control/blocks.hpp) from terminal voltage `vt_pu`
  /// and speed deviation `dw_pu`. An input whose control is absent or
  /// external comes back as its held value. `mean` is how the exciter's
  /// trapezoid takes the stabiliser's clamped output over the step:
  /// EndPoints for the EMT device,
  /// Exact for the RMS machine. `taps`: empty, or one per
  /// cyber::MachineSignal (`Error` otherwise), applied where the header
  /// comment says.
  [[nodiscard]] Outputs step(double vt_pu, double dw_pu, double h_s, control::Rule rule,
                             double efd_hold_pu, double pm_hold_pu, control::ClampMean mean,
                             std::span<const cyber::Tap> taps = {});

  /// The signals before their taps at the steady state initialise() set
  /// (terminal voltage `vt0_pu`, field voltage `efd0_pu`): the x of a step
  /// at rest.
  [[nodiscard]] Signals signals_at_rest(double vt0_pu, double efd0_pu) const;

  /// The SEXS reference [pu]; `Error` "<name>: vref(): the machine has no
  /// exciter" without one.
  [[nodiscard]] double vref(std::string_view name) const;
  /// Replaces the SEXS reference from the next step on; `Error` naming
  /// `name` without an exciter, or when the field voltage is external (the
  /// exciter is then no longer stepped).
  void set_vref(double vref_pu, std::string_view name);
  /// The governor's reference Pref (GAST, TGOV1: pu power on the machine
  /// base; HYGOV: pu speed);
  /// `Error` "<name>: pref(): the machine has no governor" without one.
  [[nodiscard]] double pref(std::string_view name) const;
  /// Replaces the governor's Pref from the next step on; `Error` naming
  /// `name` without a governor, or when the mechanical power is external
  /// (the governor is then no longer stepped).
  void set_pref(double pref_pu, std::string_view name);
  /// Input `in` comes from outside from now on: its control is no longer
  /// stepped.
  void set_external(Input in);
  /// Which controls the machine has (the machine taps' refusals,
  /// cyber::check_on_machine).
  [[nodiscard]] bool has_exciter() const {
    return exciter_.has_value();
  }
  [[nodiscard]] bool has_governor() const {
    return !std::holds_alternative<std::monostate>(governor_);
  }
  /// The shortest pole time constant of the controls' blocks [s], infinity
  /// without one: SEXS's lead-lag
  /// and lag, the governor's lags (HYGOV: Tf, Tg and its droop loop's two
  /// poles), IEEEST's filters, lead-lags and
  /// washout.
  [[nodiscard]] double fastest_pole_s() const {
    return fastest_pole_s_;
  }

 private:
  /// No governor, or the model of the governor record.
  using Governor = std::variant<std::monostate, control::Gast, control::Tgov1, control::Hygov>;

  /// The governor's Pref, 0 without one (Signals' convention).
  [[nodiscard]] double stored_pref() const;

  double fastest_pole_s_ = std::numeric_limits<double>::infinity();
  std::optional<control::Sexs> exciter_;
  Governor governor_;
  std::optional<control::Ieeest> pss_;
  bool efd_external_ = false;
  bool pm_external_ = false;
};

}  // namespace dommel::devices
