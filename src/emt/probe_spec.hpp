#pragma once

#include <array>
#include <optional>
#include <string_view>

namespace dommel::emt::detail {

struct ProbeSpec {
  std::string_view kind;
  std::string_view name;
};

/// The Simulator's own probe kinds (Simulator::probe): a node voltage, an
/// element current, a bus voltage magnitude, a perturbation's applied
/// value and its tap's input, and the
/// transducers: a bus's one-cycle
/// fundamental voltage (positive sequence, smallest and largest phase), a
/// machine's or an inverter's six-cycle frequency mean, and a bus's frequency.
/// Every other kind is a device probe kind.
inline constexpr std::string_view kNodeVoltageProbe = "v";
inline constexpr std::string_view kCurrentProbe = "i";
inline constexpr std::string_view kBusVoltageProbe = "vt";
inline constexpr std::string_view kInjectorProbe = "inj";
inline constexpr std::string_view kInjectorInputProbe = "inj_x";
inline constexpr std::string_view kFundamentalProbe = "vt_fund";
inline constexpr std::string_view kFundamentalMinProbe = "vt_fund_min";
inline constexpr std::string_view kFundamentalMaxProbe = "vt_fund_max";
inline constexpr std::string_view kFrequencyMeanProbe = "f_meas";
inline constexpr std::string_view kBusFrequencyProbe = "f_bus";

/// The device probe kinds a frequency mean f_meas(<name>) reads, in the
/// order they are tried: a GENROU machine's rotor speed and rotor angle,
/// then a WECC inverter's frequency and PLL angle offset; the frequencies in
/// pu of f0, the angles in rad.
inline constexpr std::string_view kMachineSpeedKind = "speed";
inline constexpr std::string_view kMachineAngleKind = "angle";
inline constexpr std::string_view kInverterFrequencyKind = "freq";
inline constexpr std::string_view kInverterAngleKind = "pll_delta";

/// The device probe kinds of a WECC inverter's switch flags (1 or 0), the
/// switches the fidelity trace records:
/// the four limiters' and the electrical controls' voltage dip,
/// block and hold (src/devices/wecc_chain.hpp).
inline constexpr std::array<std::string_view, 7> kTraceFlagKinds = {
    "ilim", "reec_lim", "regc_lim", "repc_lim", "reec_dip", "reec_blk", "reec_hold"};

/// The device probe kinds of a GFL-AVG inverter's switch flags (1 or 0), the
/// switches the fidelity trace records as it records a WECC inverter's;
/// EMT store only. gfl_ilim the
/// current limiter bound; gfl_pid_lim and gfl_piq_lim an outer PI's
/// output limit (in a dip, the Iq* clamp); gfl_tan_lim the [tan A_min,
/// tan A_max] clamp of mode "pf"; gfl_rt_dip and gfl_rt_rec the ride-through
/// state the step ran in; gfl_mset_lim the controller's M_set clamp
/// and gfl_mmax_lim the physical M_max clamp; gfl_chop the DC
/// chopper's switch; gfl_dc_trip the DC undervoltage trip's
/// decision. Each holds its value of the last grid solve's step.
inline constexpr std::array<std::string_view, 10> kGflTraceFlagKinds = {
    "gfl_ilim",   "gfl_pid_lim",  "gfl_piq_lim",  "gfl_tan_lim", "gfl_rt_dip",
    "gfl_rt_rec", "gfl_mset_lim", "gfl_mmax_lim", "gfl_chop",    "gfl_dc_trip"};

/// Whether `kind` is one of the three fundamental-voltage transducer kinds.
[[nodiscard]] constexpr bool is_fundamental_probe_kind(std::string_view kind) {
  return kind == kFundamentalProbe || kind == kFundamentalMinProbe || kind == kFundamentalMaxProbe;
}

/// Whether `kind` is one of the Simulator's own probe kinds (so an external
/// controller cannot export a perturbation's probe, nor a
/// transducer's).
[[nodiscard]] constexpr bool is_simulator_probe_kind(std::string_view kind) {
  return kind == kNodeVoltageProbe || kind == kCurrentProbe || kind == kBusVoltageProbe ||
         kind == kInjectorProbe || kind == kInjectorInputProbe || is_fundamental_probe_kind(kind) ||
         kind == kFrequencyMeanProbe || kind == kBusFrequencyProbe;
}

/// The unit of a probe kind as the user documentation states it ("Sign
/// Conventions and Probe Names" and the GFL-AVG probe list; pu bases are on
/// those pages and the display shows the short unit), or nullopt for a kind
/// the documentation lists without a unit. One table: the terminal view reads it, it keeps
/// no copy.
struct ProbeUnit {
  std::string_view kind;
  std::string_view unit;
};
inline constexpr std::array<ProbeUnit, 47> kProbeUnits = {{
    {"v", "V"},
    {"i", "A"},
    {"vt", "pu"},
    {"vt_fund", "pu"},
    {"vt_fund_min", "pu"},
    {"vt_fund_max", "pu"},
    {"f_meas", "Hz"},
    {"f_bus", "Hz"},
    {"speed", "pu"},
    {"angle", "rad"},
    {"pe", "pu"},
    {"qe", "pu"},
    {"efd", "pu"},
    {"pm", "pu"},
    {"vterm", "pu"},
    {"vs", "pu"},
    {"te", "pu"},
    {"ia", "A"},
    {"ib", "A"},
    {"ic", "A"},
    {"vf", "pu"},
    {"pe_cmd", "pu"},
    {"qe_cmd", "pu"},
    {"vterm_filt", "pu"},
    {"vterm_meas", "pu"},
    {"ip", "pu"},
    {"iq", "pu"},
    {"ip_lag", "pu"},
    {"iq_lag", "pu"},
    {"ipcmd", "pu"},
    {"iqcmd", "pu"},
    {"pref", "pu"},
    {"qext", "pu"},
    {"freq", "pu"},
    {"vd", "pu"},
    {"vq", "pu"},
    {"pll_x", "pu"},
    {"pll_delta", "rad"},
    {"vang", "rad"},
    {"vdc", "pu"},
    {"pconv", "pu"},
    {"md", "pu"},
    {"mq", "pu"},
    {"rt_mode", "state"},
    {"dc_trip", "flag"},
    {"ilim", "flag"},
    {"reec_dip", "flag"},
}};

[[nodiscard]] constexpr std::optional<std::string_view> probe_unit(std::string_view kind) {
  for (const ProbeUnit& u : kProbeUnits) {
    if (u.kind == kind) {
      return u.unit;
    }
  }
  return std::nullopt;
}

/// The bus number a `vt(<bus>)` probe names: `text` in canonical decimal
/// (digits only, no sign, no leading zero, so "07" and "-7" are refused
/// although from_chars would read them: the EMT engine builds node names
/// from the text), or nullopt. Shared by both engines' vt probes.
[[nodiscard]] std::optional<int> parse_bus_number(std::string_view text);

/// Splits "<kind>(<name>)" (Simulator::probe's grammar: kind a lower-case
/// letter then lower-case letters, digits or '_'; name non-empty, no
/// parentheses, no leading or trailing whitespace); nullopt otherwise. The
/// views point into `spec`.
[[nodiscard]] std::optional<ProbeSpec> split_probe_spec(std::string_view spec);

}  // namespace dommel::emt::detail
