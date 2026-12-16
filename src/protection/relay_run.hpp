#pragma once

// What both engines do around their relays and monitors, written once and
// templated on each engine's own lookups:
// a relay's inputs registered with the transducers
// and the monitors' and relays' sample at a common
// instant. The rules themselves live in the relay, the elements, the
// transducers and the monitors; this is the order in which an engine calls
// them.

#include "dommel/errors.hpp"
#include "dommel/protection/params.hpp"

#include "emt/probe_spec.hpp"
#include "protection/relay.hpp"
#include "protection/transducer.hpp"
#include "stl/monitor.hpp"

#include <algorithm>
#include <cstddef>
#include <format>
#include <string>

namespace dommel::protection {

/// The min and max |V| a relay reads at its bus: both the same one-cycle
/// mean at RMS, vt_fund_min and vt_fund_max at EMT.
struct BusExtremes {
  const double* min = nullptr;
  const double* max = nullptr;
};

/// Relay `p`'s inputs, registered with the engine's transducers before
/// prepare_transducers() sizes them (one evaluation path with the probes).
/// `device_value(spec, kind, device)` is the engine's device lookup (null
/// when the device has no such value); `bus_extremes(spec, bus)` registers
/// the bus with the voltage transducers and throws `NetlistError` for a bus
/// the engine cannot measure, which is refused at `p`'s origin;
/// `frequency_means` takes the device's angle and frequency through the same
/// lookup; `bus_frequency(spec, bus)`
/// registers the bus with the frequency transducer
/// and returns its
/// output, asked only for a relay whose RoCoF element reads f_bus
/// (RocofSignal::BusFrequency): the choice is resolved here, at
/// registration, and the step reads a pointer. The refusals in order, each
/// at `p`'s origin: the device's kind (check_device_kind), the bus, a device
/// with a frequency but no angle, then the bus frequency's bus.
template <class DeviceValue, class BusLookup, class BusFrequencyLookup>
[[nodiscard]] RelayInputs relay_inputs(const RelayParams& p, const DeviceValue& device_value,
                                       const BusLookup& bus_extremes,
                                       const BusFrequencyLookup& bus_frequency,
                                       FrequencyMeans& frequency_means) {
  const std::string who = "of relay '" + p.device + "'";
  const double* speed = device_value(who, emt::detail::kMachineSpeedKind, p.device);
  const double* freq = device_value(who, emt::detail::kInverterFrequencyKind, p.device);
  check_device_kind(p, speed != nullptr, freq != nullptr);
  const std::string spec = std::format("vt_fund_min({}) {}", p.bus, who);
  BusExtremes v;
  try {
    v = bus_extremes(spec, p.bus);
  } catch (const NetlistError& e) {
    refuse(p, stl::bus_refusal(p.bus, e.what()));
  }
  const std::string mean_spec = "f_meas(" + p.device + ") " + who;
  const double* f_meas = nullptr;
  try {
    f_meas = frequency_means.add(mean_spec, p.device, [&](std::string_view kind) {
      return device_value(mean_spec, kind, p.device);
    });
  } catch (const NetlistError& e) {
    refuse(p, e.what());
  }
  const BusFrequencyOutput* f_bus = nullptr;
  if (p.rocof_signal == RocofSignal::BusFrequency) {
    try {
      f_bus = bus_frequency(std::format("f_bus({}) {}", p.bus, who), p.bus);
    } catch (const NetlistError& e) {
      refuse(p, stl::bus_refusal(p.bus, e.what()));
    }
  }
  return {.v_min = v.min, .v_max = v.max, .f_meas = f_meas, .f_bus = f_bus};
}

/// The index of relay `p`'s device in an engine's list of relayed devices
/// (each element has a `device` name; add_relay checked that it is there).
template <class Relayed>
[[nodiscard]] std::size_t relayed_index(const Relayed& list, const RelayParams& p) {
  return static_cast<std::size_t>(std::ranges::find(list, p.device, &Relayed::value_type::device) -
                                  list.begin());
}

/// The monitors and then the relays at the run's step `n`, after the
/// transducers took the full step and the row was recorded: nothing unless
/// n is a common instant n = j M (`stride` = M) with a monitor or a relay
/// to sample; then `before()` (the EMT engine forms the voltage magnitudes
/// a row did not), the monitors at j, and the relays' decisions at j, each
/// through `schedule(r, k)`, which returns whether k is past the run.
template <class Before, class Schedule>
void sample_common(std::size_t n, std::size_t stride, stl::Monitor& monitor, Relays& relays,
                   const Before& before, const Schedule& schedule) {
  if ((monitor.empty() && relays.empty()) || n % stride != 0) {
    return;
  }
  before();
  const std::size_t j = n / stride;
  if (!monitor.empty()) {
    monitor.sample(j);
  }
  if (!relays.empty()) {
    relays.decide(j, stride, schedule);
  }
}

}  // namespace dommel::protection
