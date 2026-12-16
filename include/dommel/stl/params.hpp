#pragma once

// The specification records of the STL robustness monitors (src/stl/):
// one of the four templates with every
// constant the record may set, its unit in the field's name. Public because
// the case file's [[specification]] tables and the simulators'
// add_specification carry them; the operators and the monitors themselves
// are internal. A monitor only reads signals the engines already compute:
// it adds no event step and changes no waveform.

#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::stl {

/// The four specification templates.
enum class Template : std::uint8_t { FrequencyBand, Rocof, Envelope, Damping };

/// The damping template's signal kinds:
/// each machine's speed (and a named inverter's
/// freq) less the centre-of-inertia speed, in Hz, or the one-cycle voltage
/// transducer vt_fund at a bus, in pu.
enum class DampingSignal : std::uint8_t { SpeedCoi, VtFund };

/// The grid a rocof or envelope record is scored on:
/// the common grid H at both
/// fidelities (Common, the default), or each engine's own step (Native: the EMT
/// step h at EMT, H at RMS), each with its own sampling bound.
enum class Resolution : std::uint8_t { Common, Native };

/// A fault of the run, as the templates need it: its onset and its clearing
/// time [s] (snapped on the common grid by the monitor). A fault not cleared
/// within the run has t_off_s at or past t_end (infinity is accepted).
struct Fault {
  double t_on_s = 0.0;
  double t_off_s = 0.0;
};

/// One specification. Every optional constant left empty takes its
/// default, tagged in the run summary as such (stl::constants); a value set
/// here is reported as set by the case. `t_a_s` and `t_b_s` bound the range
/// scored (defaults 0 and t_end); `machines` and `inverters` name the
/// devices whose signals the frequency band, the RoCoF and the speed_coi
/// damping instance score (empty optional: every machine, every inverter of
/// the run, except that the speed_coi instance takes no inverter unless
/// the record names it: the centre-of-inertia deviation is a machines'
/// quantity);
/// `buses` the buses of the envelope (required) and of the
/// vt_fund damping instance (required here; the case reader fills it with
/// every inverter's bus when the table leaves it out), and of a rocof
/// record that scores each bus's frequency f_bus instead of devices
/// (with `resolution` native and no
/// `machines` or `inverters`). `faults` are the
/// run's faults: the RoCoF's exclusions and the damping template's clearing
/// time t_c come from them (io::read_grid_case fills them from the case's
/// bus_fault events). `origin` begins every refusal of the record: the case
/// file's "<file>:<line>" of its table, empty for a record built in code.
struct Params {
  std::string name;
  std::string origin;
  Template kind = Template::FrequencyBand;
  std::optional<double> t_a_s;
  std::optional<double> t_b_s;
  std::optional<std::vector<std::string>> machines;
  std::optional<std::vector<std::string>> inverters;
  std::vector<int> buses;
  std::vector<Fault> faults;
  // frequency_band
  std::optional<double> f_lo_hz;
  std::optional<double> f_hi_hz;
  // rocof and envelope
  std::optional<Resolution> resolution;
  // rocof
  std::optional<double> rocof_max_hz_per_s;
  std::optional<double> t_r_s;
  // A rocof record that lists buses: the clearance's end T_x [s] after each
  // fault's clearing, a
  // positive multiple of the common step H at most T_f. Required for such a
  // record and refused by the monitor at prepare() when absent; taken by no
  // other record.
  std::optional<double> clearance_s;
  // envelope
  std::optional<std::vector<double>> under_pu;
  std::optional<std::vector<double>> under_s;
  std::optional<std::vector<double>> over_pu;
  std::optional<std::vector<double>> over_s;
  // damping
  std::optional<DampingSignal> signal;
  std::optional<double> zeta_min;
  std::optional<double> f_m_hz;
  std::optional<double> t_w_s;
  std::optional<double> eps_hz;
  std::optional<double> eps_pu;
  std::optional<double> t_ref_s;
};

/// The template's spelling in a case file: "frequency_band", "rocof",
/// "envelope", "damping".
[[nodiscard]] std::string_view to_string(Template t);
[[nodiscard]] std::optional<Template> template_named(std::string_view name);
/// "speed_coi", "vt_fund".
[[nodiscard]] std::string_view to_string(DampingSignal s);
[[nodiscard]] std::optional<DampingSignal> damping_signal_named(std::string_view name);
/// "common", "native".
[[nodiscard]] std::string_view to_string(Resolution r);
[[nodiscard]] std::optional<Resolution> resolution_named(std::string_view name);

/// The rules of the specification record
/// that the record decides alone: a name; the
/// fields its template takes and no other; finite numbers; f_lo_hz < f_hi_hz;
/// positive rocof_max_hz_per_s, t_r_s, f_m_hz and pu thresholds; nonnegative
/// eps_hz, eps_pu and band times; zeta_min in (0, 1); t_w_s >= 1 / f_m_hz (the
/// premise of the decay bound); band arrays
/// nonempty and of equal length; t_a_s >= 0 and t_a_s <= t_b_s; a damping
/// record's signal given, with the eps of its own unit only; a non-empty bus
/// list where the template needs one; `resolution` on rocof and envelope only;
/// a rocof record with buses native and without devices; `clearance_s` positive
/// and on a rocof record that lists buses only. `NetlistError` "<origin>:
/// specification '<name>': <rule>" otherwise. What needs the run (the horizon,
/// the devices, the clearing time) is refused at prepare().
void validate(const Params& p);

/// One constant in force for a record, as the run summary prints it:
/// "<template> <field> = <value> (<tag>; default)", "(set by the case)",
/// or, for a derived constant the record cannot set, "(<tag>)".
struct Constant {
  std::string field;
  std::string value;
  std::string tag;
  bool set_by_case = false;
  bool settable = true;
};

/// Every constant of `p`'s template in force, settable or derived (kappa and
/// sigma_min of the damping template), in a fixed order per template.
[[nodiscard]] std::vector<Constant> constants(const Params& p);

}  // namespace dommel::stl
