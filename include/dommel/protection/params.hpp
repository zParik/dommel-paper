#pragma once

// The relay records of the protection layer (src/protection/):
// one relay per relayed device, a GENROU
// machine's (the generator relay: 27, 59, 81U, 81O, the PRC-024-3 frequency
// curves as definite-time elements) or a WECC
// inverter's (the ride-through trip: the PRC-029-1 voltage and frequency
// elements and the RoCoF element of requirement R3),
// every setting optional with a default.
// Public because the case file's [[relay]] tables and the simulators' add_relay
// carry them; the elements and relays themselves are internal. A relay reads
// signals the engines already compute and decides inside the run; its trip acts
// through each engine's own event path.

#include "dommel/stl/params.hpp"

#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::protection {

/// The generator relay (PRC-024-3) or the
/// inverter's ride-through trip (PRC-029-1). The
/// kind decides each element's direction, from its standard's cells: a
/// generator's undervoltage cells are strict (<), its overvoltage and frequency
/// cells non-strict (>=, <=); an inverter's cells are all strict.
enum class RelayKind : std::uint8_t { Generator, Inverter };

/// The frequency an inverter relay's RoCoF element differentiates:
/// the device's
/// own six-cycle f_meas (the PLL's angle for an inverter),
/// or the bus-frequency estimate f_bus
/// at the relay's bus, the high side of the
/// main power transformer where PRC-029-1 measures the System frequency (R3 and
/// M3, page 4 of 14). TOML "f_meas" and "f_bus".
enum class RocofSignal : std::uint8_t { DeviceFrequency, BusFrequency };

/// One relay. `device` is the relayed device, "<bus>_<id>", which the build
/// must list in build::Options::relayed (its breaker exists only if the build
/// put it there); `bus` the bus its voltage elements measure, the high side of
/// the device's step-up transformer where it has one.
/// Every optional setting left empty takes the default,
/// reported as such in the run summary with its
/// citation: `breaker_time_s` T_b (default 0); `under_pu`/`under_s` and
/// `over_pu`/`over_s` the voltage elements' pickups [pu] and delays [s];
/// `f_under_hz`/`f_under_s` and `f_over_hz`/`f_over_s` the frequency elements'
/// pickups [Hz] and delays [s], read on the device's six-cycle f_meas;
/// `rocof_max_hz_per_s` the inverter's RoCoF pickup; `curve_kappa` the lateness
/// factor kappa of the generator's curve elements (default 1.22).
/// `faults` are the run's faults (the RoCoF element's exclusion D_r);
/// io::make_simulator fills them from the case's bus_fault events. `origin`
/// begins every refusal of the record: the case file's "<file>:<line>" of its
/// table, empty for a record built in code.
struct RelayParams {
  std::string device;
  std::string origin;
  RelayKind kind = RelayKind::Generator;
  int bus = 0;
  std::optional<double> breaker_time_s;
  std::optional<std::vector<double>> under_pu;
  std::optional<std::vector<double>> under_s;
  std::optional<std::vector<double>> over_pu;
  std::optional<std::vector<double>> over_s;
  std::optional<std::vector<double>> f_under_hz;
  std::optional<std::vector<double>> f_under_s;
  std::optional<std::vector<double>> f_over_hz;
  std::optional<std::vector<double>> f_over_s;
  std::optional<double> rocof_max_hz_per_s;
  /// Absent: RocofSignal::DeviceFrequency, the behaviour before the key.
  std::optional<RocofSignal> rocof_signal;
  /// The clearance time T_x [s], for rocof_signal
  /// "f_bus" only and required there (refused at prepare() when absent): the clearance's end that
  /// the relay and a rocof record on its bus exclude alike, measured per case by the criterion.
  std::optional<double> clearance_s;
  std::optional<double> curve_kappa;
  std::vector<stl::Fault> faults;
};

/// "f_meas", "f_bus".
[[nodiscard]] std::string_view to_string(RocofSignal s);
/// "generator", "inverter".
[[nodiscard]] std::string_view to_string(RelayKind k);
[[nodiscard]] std::optional<RelayKind> relay_kind_named(std::string_view name);

/// The rules the record decides alone: a device name and a positive bus;
/// finite numbers; a breaker time >= 0; each pickup and delay array pair
/// given together, nonempty, of one length, pickups positive, delays >= 0,
/// no row twice; `rocof_max_hz_per_s` (positive) and `rocof_signal` for an
/// inverter only;
/// `curve_kappa` (above 1) for a generator only; each fault with 0 <= t_on
/// <= t_off. `NetlistError` "<origin>: relay on '<device>': <rule>"
/// otherwise. What needs the run (the grid, the device, the bus, the count
/// bound) is refused at prepare(), with the same prefix.
void validate(const RelayParams& p);

/// The refusal of record `p`: `NetlistError` "<origin>: relay on
/// '<device>': <rule>", the one format of every refusal of a relay.
[[noreturn]] void refuse(const RelayParams& p, std::string_view rule);

}  // namespace dommel::protection
