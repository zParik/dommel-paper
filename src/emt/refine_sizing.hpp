#pragma once

// The refinement's sizing at prepare():
// the scheduled switch events and their ports, and what each switching
// injects at its port.

#include "dommel/emt/refine.hpp"

#include "emt/circuit.hpp"
#include "emt/mode_count.hpp"
#include "emt/refine_policy.hpp"

#include <array>
#include <cstddef>
#include <functional>
#include <memory>
#include <span>
#include <utility>
#include <vector>

namespace dommel {
class Netlist;
}

namespace dommel::emt::detail {

class DeviceStore;
class LoopNetwork;

/// One switch an event toggles.
struct SwitchPort {
  std::size_t index = 0;  // into Circuit::switches
  int a = -1;             // node ids, -1 ground
  int b = -1;
  double g_on_s = 0.0;  // the closed conductance
  bool closing = false;
};

/// A scheduled switch event: its step, the switch states before and after
/// it, and the switches it toggles.
struct SizingEvent {
  std::size_t step = 0;
  std::vector<char> before;
  std::vector<char> after;
  std::vector<SwitchPort> ports;
};

/// The switch events of `replay` (detail::scheduled_switch_states of `c`),
/// in step order, replayed from `initial` (the switch states the run starts
/// in). Each entry toggles at least one switch.
[[nodiscard]] std::vector<SizingEvent> sizing_events(
    const Circuit& c, std::span<const char> initial,
    std::span<const std::pair<std::size_t, std::vector<char>>> replay);

/// Each port's 60 Hz amplitude I_sym [V for a closing, A for an
/// opening, peak], from the discrete steady state of the pre-event topology
/// at `f0_hz` (solve_steady_state with every switch as `e.before` leaves
/// it and the devices' phasor stamps). Allocates; prepare() only.
[[nodiscard]] std::vector<double> port_amplitudes(const Circuit& c, const Netlist& net,
                                                  double f0_hz, std::span<const PhasorStamp> stamps,
                                                  const SizingEvent& e);

/// A bus whose vt_fund a specification reads: its phase nodes,
/// its peak phase-to-ground base [V] and the transducer's read window
/// (protection::CycleWindow).
struct ScoredBus {
  int bus = 0;
  std::array<int, 3> nodes{};
  double base_v = 0.0;
  std::size_t read_steps = 0;  // N_p, the oldest sample's age [h steps]: N, or ceil(N)
  double weight_steps = 0.0;   // the largest per-sample weight is 2 / weight_steps (N when integer)
  double gain_extra = 0.0;     // added to the ring gain G_p by a window of non-integer N
};

/// What the sizing of a schedule reads.
struct SizingInputs {
  const Circuit& c;
  const Netlist& net;
  std::span<const std::unique_ptr<DeviceStore>> devices;
  std::span<const PhasorStamp> stamps;  // the devices' steady-state stamps
  std::span<const SizingEvent> events;
  std::span<const ScoredBus> probes;
  double f0_hz = 0.0;
  std::size_t run_steps = 0;
  bool klu = true;
  /// The loop network's solve threads (Options::threads).
  std::size_t threads = 1;
  PolicyConstants k{};
  /// Runs its last argument on the loop
  /// network at h / r of the switch states after the event at the given
  /// step, every store at h / r with the window's certified damper gains.
  /// Required when a store has certified terminals.
  std::function<void(std::size_t, std::span<const char>, unsigned,
                     const std::function<void(LoopNetwork&)>&)>
      at_level{};
  /// The cost reports' clock (util::monotonic_seconds in a run): the
  /// sizing reads no clock of its own, and none of its results depends on
  /// this one. Required.
  double (*clock_s)() = nullptr;
};

/// The reactive history states of `c` and `devices`, the mode
/// table's bound. NetlistError for a device with no loop model or above
/// kMaxModeTable, naming the need and the limit.
[[nodiscard]] std::size_t mode_table_bound(const Circuit& c,
                                           std::span<const std::unique_ptr<DeviceStore>> devices);

/// Counts the order n_1 of `net`'s counted function at z = 1 (on
/// its present sequence network) on the box of half width kUnitBoxHalfWidth
/// about z = 1, divides it out of counted_audit() (LoopNetwork::set_unit_order)
/// and returns it.
/// SolverError from the count. Allocates; prepare only.
int divide_unit_order(LoopNetwork& net);

/// SolverError unless `f_divided`, the counted function with the
/// order n_1 counted at z = 1 divided out, winds 0 on that box (so that
/// winding_F(box) - winding_Fa(box) = n_1). Prepare only.
void check_unit_order(const AnalyticFn& f_divided, int n_1);

/// The mode table's limit.
inline constexpr std::size_t kMaxModeTable = std::size_t{1} << 16U;

/// The policy of every event in `in.events` and the schedule's
/// windows: the modes of each post-event topology (one search per distinct
/// topology), their residues at the scored probes and at the next event's
/// ports, the port bounds, the policy of each event, the inner-circle
/// bound and the replay of the schedule. Allocates; prepare()
/// only.
[[nodiscard]] RefinePolicy size_schedule(const SizingInputs& in);

}  // namespace dommel::emt::detail
