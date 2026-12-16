#pragma once

// Access to an EMT run's fidelity trace:
// a verifier asks a simulator to record
// its monitors' signals at the judged instants, and takes the record after the
// run. Internal: the trace's types are the monitors' own (src/stl/).

#include "dommel/emt/simulator.hpp"

#include "stl/monitor.hpp"

namespace dommel::emt::detail {

struct SimulatorFidelityAccess {
  /// Records the fidelity trace with record step `s0_s`: the native monitor's
  /// rows every s0_s / dt steps (a whole number, at least one; NetlistError
  /// at prepare() otherwise), the common monitor's at every common sample.
  /// Before prepare(); Error after it or for a step that is not finite and
  /// above 0.
  static void set_trace(Simulator& sim, double s0_s);
  /// The record of a run whose trace was set: its monitors' replicas and
  /// traces, the rows recorded so far (a failed run's stop before its last
  /// row). Error for a run without a trace or not prepared. Allocates.
  [[nodiscard]] static stl::FidelityRecord record(const Simulator& sim);
  /// Whether prepare() has completed: a run whose prepare() threw has no
  /// record to take.
  [[nodiscard]] static bool prepared(const Simulator& sim) noexcept;
};

}  // namespace dommel::emt::detail
