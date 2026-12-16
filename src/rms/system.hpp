#pragma once

// What the RMS Simulator is built from: the case
// topology and the resolved events (shared with the EMT builder through
// src/build/case_topology.hpp), the network, the device stores
// and the power-flow voltages the run starts from. make_system is
// the one place the stores are made.
// Internal to src/rms.

#include "dommel/build/three_phase.hpp"
#include "dommel/emt/snapped_event.hpp"
#include "dommel/grid/case.hpp"
#include "dommel/grid/dynamics.hpp"
#include "dommel/pf/power_flow.hpp"
#include "dommel/rms/simulator.hpp"

#include "build/case_topology.hpp"
#include "rms/device.hpp"
#include "rms/network.hpp"

#include <complex>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace dommel::rms::detail {

/// One change of Y_aug's values and the time it is active: a
/// fault's y_f from its on time to its off time, a from-end breaker's
/// opening (Network::branch_open_change) from an open toggle to the close
/// that follows it (or the rest of the run), a tripped machine's -y_m from
/// its trip time on. The
/// times are snapped to steps by schedule_changes, which knows the grid.
/// A relayed machine's run-time slot is a
/// GenTrip with no on time: never active until a relay writes its on step.
struct TimedChange {
  enum class Kind : std::uint8_t { BusFault, BranchOpen, GenTrip };
  Kind kind;
  Change change;
  std::optional<double> t_on_s;
  std::optional<double> t_off_s;
  /// The name an off-grid request is reported under in
  /// Simulator::snapped_events(): "bus_fault <bus>", "branch <from>-<to>#
  /// <id>" (build::detail::branch_label) or "gen_trip <name>" (the
  /// machine's device name). The EMT builder renders each of these events
  /// as three per-phase switches ("<bus>.fault<index>.a", "<label>.brk.a",
  /// ...), names a phasor run has no element for; these labels name the
  /// [[event]] table the request came from, which is what a reader of the
  /// report matches it to.
  std::string element;
  /// The opened branch (Case::branches index) of a BranchOpen, kNoBranch
  /// for the other kinds: the event-time network's topology
  /// (src/rms/switching_network.hpp) counts closed branches by index, so
  /// one of two parallel circuits opened leaves their buses joined.
  std::size_t branch;
};

struct System {
  build::detail::Topology topo;
  /// The scenario events, resolved and validated as the EMT builder's.
  build::detail::ResolvedEvents events;
  /// Those events as network changes, in the order faults, branch
  /// open intervals, machine trips (the trips are added with the GENROU
  /// store, whose y_m they remove, in its device order, a relayed machine's
  /// run-time slot among them).
  std::vector<TimedChange> changes;
  Network network;
  std::vector<std::unique_ptr<DeviceStore>> stores;
  /// The power-flow voltage of every slot [pu], Vm e^{j va}.
  std::vector<std::complex<double>> v0_pu;
  /// The in-service generators at built buses, each of which a store must
  /// represent (check_generator_coverage): `store` is the index into
  /// `stores` of the one that claimed it in add_store, -1 until then.
  struct BuiltGenerator {
    int bus;
    std::string id;
    int slot;
    int store;
  };
  std::vector<BuiltGenerator> generators;
  /// The generators the GENROU store and the WECC inverter store claimed
  /// (add_device_stores): what Simulator::machine_count() and
  /// inverter_count() report.
  std::size_t machine_count = 0;
  std::size_t inverter_count = 0;
  /// The relayed devices (build::Options::relayed), by device name, in the
  /// order both engines share (build::detail::relayed_device_names, the
  /// builder's device order), each with the index in `changes`
  /// of its run-time slot (a GENROU machine's -y_m at the position its
  /// scheduled trip would take, so the active set's sum has the scheduled
  /// order), or kNoChange (an inverter, whose
  /// trip changes no admittance).
  struct Relayed {
    std::string device;
    std::size_t change;
  };
  std::vector<Relayed> relayed = {};

  /// Adds `store` and its admittances to the network's base diagonal, and
  /// records it as the device model of the generators `covered` (indices
  /// into `generators`). The builder knows which generator records it made
  /// devices from, so the claim is made here, at build time, and the store
  /// interface carries no generator knowledge. Throws Error for an index
  /// out of range, a generator another store already claimed, or a claim
  /// by a store with no device at the generator's slot (a builder bug, not
  /// an input error).
  void add_store(std::unique_ptr<DeviceStore> store, std::span<const std::size_t> covered);
};

/// grid::validate, the topology, check_build_inputs("rms"), the resolved
/// events, the network with its loads (none in it with
/// `build.loads_as_zip`), the power-flow voltages, the fault and breaker
/// changes, then the device stores of the dynamics records (a
/// GenrouRmsStore for the generators with a machine record, with the trip
/// changes of its machines, a WeccIbrRmsStore for those with an [[ibr]]
/// record, a GflAvgRmsStore for those with an [[ibr_gfl]] record at the
/// steps `gfl`) and, with `build.loads_as_zip`, a ZipLoadRmsStore for
/// every built load. Throws NetlistError for a `sol` not sized to
/// the case (taps included), for every input build::three_phase refuses,
/// and for a builder option this engine does not carry: externals. With
/// `build.relayed`, a run-time slot in `changes` per relayed machine (none
/// for an inverter) and System::relayed.
/// The steps a GFL-AVG inverter's RMS form needs:
/// the RMS step its chain runs at, and the EMT step
/// its fast-loop probe evaluates (rms::Options::gfl_probe_dt_s).
struct GflSteps {
  double dt_s = 0.0;
  double probe_dt_s = 0.0;
};

[[nodiscard]] System make_system(const grid::Case& c, const pf::Solution& sol,
                                 const grid::Dynamics* dyn, const build::Options& build,
                                 const GflSteps& gfl = {});

/// A TimedChange on the grid: in the active set at every event step k
/// with on_step <= k < off_step (kNoOffStep: for the rest of the run).
struct ScheduledChange {
  Change change;
  std::size_t on_step;
  std::size_t off_step;
  TimedChange::Kind kind;
  std::size_t branch;  // TimedChange::branch
};

inline constexpr std::size_t kNoOffStep = std::numeric_limits<std::size_t>::max();

/// System::Relayed::change of a relayed inverter: no run-time slot.
inline constexpr std::size_t kNoChange = std::numeric_limits<std::size_t>::max();

/// Whether `sc` is in the active set at event step `k`, on_step <= k <
/// off_step: the one test the network's values (Simulator::
/// handle_event) and the event-time network's topology (solve_event) share.
[[nodiscard]] inline bool active_at(const ScheduledChange& sc, std::size_t k) {
  return sc.on_step <= k && k < sc.off_step;
}

/// The run's changes on the grid of `dt_s` over `n_steps`. A run-time slot
/// (a TimedChange with no on time) has on_step = off_step = kNoOffStep: in
/// no active set and adding no event step until a relay sets on_step.
struct Schedule {
  std::vector<ScheduledChange> changes;
  /// Every step k < n_steps at which the network changes, sorted and
  /// unique: a fault's or trip's on and off steps, and a breaker's steps
  /// with an odd number of its toggles (the EMT engine's toggle parity).
  /// The network's event steps; the stores add their own.
  std::vector<std::size_t> steps;
  /// Every on or off time inside emt::detail::event_window that is off the
  /// grid (emt::detail::report_snapped), in the order of `changes`, on before
  /// off.
  std::vector<emt::SnappedEvent> snapped;
};

/// Snaps every change's times with emt::detail::snap_step. A fault
/// whose on and off times snap to one step is a no-op with no event step,
/// as the EMT engine's switch toggled twice on one step; its off-grid times are reported. A
/// breaker's toggles that snap to one step collapse by parity as the EMT engine's switch toggles
/// do: an open and the close that follows it (or a close and the reopening) on one step leave the
/// breaker as it was and that step is not an event step on their account;
/// three toggles are one. A change whose on step is at or past `n_steps`
/// is inert.
[[nodiscard]] Schedule schedule_changes(std::span<const TimedChange> changes, double dt_s,
                                        std::size_t n_steps);

/// Every in-service generator at a built bus was claimed by a store in
/// add_store; NetlistError naming the first that was not (the RMS engine
/// has no ideal-source generator model, so a generator without a device
/// would leave its bus without its injection). The claim is per generator,
/// not per bus: another device at the same bus (a ZIP load) does not stand
/// in for a missing machine or inverter. NetlistError too when no
/// generator is built at all: the power flow needs none at the slack bus
/// (src/pf/network.hpp), but Y_aug has a source only through the generator
/// devices, so every voltage would solve to zero (measured: about 1e-30 pu
/// after row 0 on the 9-bus case with its generators out of service).
void check_generator_coverage(const System& sys);

}  // namespace dommel::rms::detail
