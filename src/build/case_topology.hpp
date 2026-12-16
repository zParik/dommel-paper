#pragma once

// What a builder reads out of a solved grid case before it renders a single
// element, at either fidelity: which buses and branches are built
// (Topology), the scenario events resolved against them (ResolvedEvents),
// the dynamics records of each generator and the parameter aggregates made
// from them, and the constant-impedance load law.
// The EMT builder (three_phase.cpp) calls these and the RMS builder will, so
// one copy of every rule and every error message exists. Internal to
// src/build; not part of the public API.

#include "dommel/build/three_phase.hpp"
#include "dommel/control/params.hpp"
#include "dommel/errors.hpp"
#include "dommel/grid/case.hpp"
#include "dommel/grid/dynamics.hpp"
#include "dommel/netlist.hpp"
#include "dommel/pf/power_flow.hpp"

#include <complex>
#include <cstddef>
#include <cstdint>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::build::detail {

/// Which buses and branches the builder builds. A bus is skipped when it is
/// isolated (`BusType::Isolated`, type 4) or has no in-service element
/// attached (no built branch, in-service load or generator, nor fixed
/// shunt): its phase nodes would float. A branch is built when
/// grid::branch_active() (in service, neither end bus isolated), the rule
/// `pf::solve` applies too. Loads, generators and shunts at a skipped
/// bus are skipped with it (only an isolated bus can have any).
struct Topology {
  std::vector<bool> bus;     // indexed like Case::buses
  std::vector<bool> branch;  // indexed like Case::branches
};

[[nodiscard]] Topology built_topology(const grid::Case& c);

/// The events of `build::Options`, resolved against the case and validated.
struct ResolvedEvents {
  /// Breaker toggle times per branch index (branches with events only).
  std::map<std::size_t, std::vector<double>> branch_toggles;
  /// Trip time per generator index.
  std::map<std::size_t, double> gen_trips;
  /// Bus faults with their index in Options::events.
  std::vector<std::pair<std::size_t, BusFault>> faults;
  /// The relayed generators (Options::relayed) by generator index
  /// (resolve_relayed).
  std::set<std::size_t> relayed;
};

/// "<from>-<to>#<id>", the label of a branch in messages and element names.
[[nodiscard]] std::string branch_label(int from, int to, const std::string& id);

/// "bus <bus> id '<id>'", the label of a generator or a record in messages.
[[nodiscard]] std::string gen_label(int bus, const std::string& id);

/// "<bus>_<id>", the name of the device built from a generator (a machine or
/// an inverter) at either fidelity, so the probe names of the two engines
/// coincide; the EMT builder's rule, bus
/// number then id.
[[nodiscard]] std::string generator_name(int bus, const std::string& id);

/// Whether a builder represents `load`: in service, at a bus `topo` builds
/// (a load at a skipped bus is skipped with it). The one definition both
/// builders and the RMS network use, so the loads of the two fidelities are
/// the same set.
[[nodiscard]] bool load_is_built(const grid::Case& c, const Topology& topo, const grid::Load& load);

/// Whether a builder represents `gen`: in service, at a bus `topo` builds.
/// The one definition behind the EMT builder's generator walk, the RMS
/// builder's, the one-generator-per-bus check and the gen_trip lookup, so
/// the generators of the two fidelities are the same set.
[[nodiscard]] bool generator_is_built(const grid::Case& c, const Topology& topo,
                                      const grid::Generator& gen);

/// Resolves and validates `events` (three_phase()'s Throws paragraph lists
/// every refusal): a bus fault at a built bus with finite nonnegative t and
/// positive duration and r_pu; a branch event naming exactly one branch,
/// in service and built, its toggles in time order with each open finding
/// the breaker closed and each close finding it open; a gen_trip only with
/// `machines` (a dynamics build), of an in-service generator at a built bus,
/// at most once per generator. Throws `NetlistError` naming the event.
[[nodiscard]] ResolvedEvents resolve_events(const grid::Case& c, const Topology& topo,
                                            const std::vector<Event>& events, bool machines);

/// Resolves Options::relayed into `events.relayed`: each a generator of
/// the case in service at a built bus (the gen_trip lookup's rule), named
/// once, only with `machines` (a dynamics build), and without a gen_trip
/// in `events` (the scheduled toggle of its breaker would reclose a breaker
/// a relay opened, and the RMS network would hold two -y_m changes of one
/// machine). Throws `NetlistError` naming
/// the generator.
void resolve_relayed(const grid::Case& c, const Topology& topo,
                     const std::vector<RelayedGenerator>& relayed, bool machines,
                     ResolvedEvents& events);

/// The device names (generator_name) of `events.relayed` in the builder's
/// device order, the generators in case order: the one order both engines
/// give their relayed devices (EMT: Netlist::relayed_devices, filled from
/// this list; RMS: rms::detail::System::relayed), so a relayed device's
/// index means the same device at both fidelities.
[[nodiscard]] std::vector<std::string> relayed_device_names(const grid::Case& c,
                                                            const ResolvedEvents& events);

/// The GENROU parameters of generator `gen` at `bus` from its machine record
/// (mbase from the record, else `grid::Generator::mbase`; vbase_kv the bus
/// base kV; f_hz the case's).
[[nodiscard]] GenrouParams genrou_params(const grid::MachineDynamics& md,
                                         const grid::Generator& gen, const grid::Bus& bus,
                                         double f_hz);

/// The WECC inverter parameters of generator `gen` at `bus` from its [[ibr]]
/// record (mbase from the record, else the generator's; the bus base kV; the
/// case frequency; `tvm` absent is no measurement lag).
[[nodiscard]] control::WeccIbrParams wecc_ibr_params(const grid::IbrDynamics& rec,
                                                     const grid::Generator& gen,
                                                     const grid::Bus& bus, double f_hz);

/// The [[ibr]] record of generator `gen`, or null.
[[nodiscard]] const grid::IbrDynamics* ibr_record(const grid::Dynamics& dyn,
                                                  const grid::Generator& gen);

/// The [[ibr_gfl]] record of generator `gen`, or null.
[[nodiscard]] const grid::GflDynamics* gfl_record(const grid::Dynamics& dyn,
                                                  const grid::Generator& gen);

/// The machine record of generator `gen` in `dyn`, or throws naming it
/// (missing, or duplicated).
[[nodiscard]] const grid::MachineDynamics& machine_record(const grid::Dynamics& dyn,
                                                          const grid::Generator& gen);

/// Every record of `dyn` must name a machine / generator that exists: a
/// machine record names a generator of the case; an [[ibr]] record names a
/// generator, once, that has no machine record; an [[ibr_gfl]] record names
/// a generator, once, that has neither a machine nor an [[ibr]] record;
/// every exciter, governor and stabiliser record names a machine record.
void check_dynamics_against_case(const grid::Case& c, const grid::Dynamics& dyn);

/// Whether a builder takes several built in-service generators on one bus.
/// The EMT builder does when the case has dynamics: each unit is then its own
/// device (a GENROU Norton stamp or an inverter current injection) at its
/// own terminal on the bus, with its own P and Q from the solution. Ideal
/// sources cannot share a bus (two on one node pair leave the network
/// singular), and the RMS builder has not been checked with shared buses.
enum class SharedBus : std::uint8_t { Refuse, AllowWithDynamics };

/// Checks a build's inputs beyond grid::validate: the solution's sizes
/// (`p_gen`/`q_gen` only with `dynamics`), at most one built in-service
/// generator per bus unless `shared` allows several, and, with `dynamics`,
/// check_dynamics_against_case(). `who` prefixes each refusal with the
/// builder's name ("three_phase" from the EMT builder, "rms" from the RMS
/// one).
void check_build_inputs(const grid::Case& c, const pf::Solution& solution,
                        const grid::Dynamics* dynamics, const Topology& topo, std::string_view who,
                        SharedBus shared);

/// The controls of one generator in a `grid::Dynamics`: its SEXS, its GAST
/// or TGOV1 and its IEEEST records, each at most once. A builder adds them
/// in this order (the exciter first, because a stabiliser feeds it).
struct GeneratorControls {
  std::optional<control::SexsParams> sexs;
  std::optional<control::GovernorParams> governor;
  std::optional<control::IeeestParams> ieeest;
};

/// The controls of `gen` in `dyn`. A second record of one role for the
/// generator throws `NetlistError` naming the role and the generator (the
/// dynamics reader refuses that at read time; this covers records built in
/// memory, which the Netlist would otherwise refuse one add_* call later).
[[nodiscard]] GeneratorControls controls_of(const grid::Dynamics& dyn, const grid::Generator& gen);

/// The load's own power S0 = (p + ip V0 + yp V0^2) + j (q + iq V0 + yq V0^2)
/// [pu on the system base] at the solved voltage magnitude `v0_pu`: the law
/// `pf::solve` holds the load to, and the one both builders start from.
[[nodiscard]] std::complex<double> load_power_at(const grid::Load& load, double v0_pu);

/// The constant admittance y_L = conj(S0) / |V0|^2 [pu on the system
/// base] that draws S0 at V0. The EMT builder forms its per-phase impedance
/// from the same S0 as |V0|^2 / conj(S0) Zbase, not as 1 / y_L: the two
/// differ in the last bit (complex division rounds differently in each
/// order), and the EMT waveforms are pinned byte for byte.
[[nodiscard]] std::complex<double> load_admittance_pu(const grid::Load& load, double v0_pu);

/// "<bus>.load#<id>", the name of the device built from a load at either
/// fidelity (the EMT builder's rule), so the probe names of the two engines
/// coincide.
[[nodiscard]] std::string load_name(int bus, const std::string& id);

/// The ZIP device of `load` at `bus` on the case base `base_mva` at `f_hz`
/// (three_phase()'s loads_as_zip bullet): P0 = p + ip + yp and Q0 = q + iq
/// + yq, the load's power at 1 pu, the split pz = yp / P0, pi = ip / P0,
/// pp = p / P0 (Q likewise; pp = 1 when every component is 0), the break
/// kZipBreakPu, and `v0_pu`, the bus's solved voltage magnitude, as the
/// point the EMT device's steady-state admittance is linearised at. Throws
/// `NetlistError` naming the load when components are nonzero but cancel at
/// 1 pu (no split exists) and when `v0_pu` is at or below kZipBreakPu (the
/// load could not start at the power flow).
[[nodiscard]] ZipLoadParams zip_load_params(const grid::Load& load, const grid::Bus& bus,
                                            double base_mva, double f_hz, double v0_pu);

/// PSS/E's PQBRAK default [pu]: below it a ZIP load is constant impedance
/// (src/devices/zip_law.hpp).
inline constexpr double kZipBreakPu = 0.7;

/// Re(Z) = |V0|^2 P0 / |S0|^2 has the sign of P0, so a load with P0 < 0 (net
/// generation folded into the load record) cannot be a passive impedance.
/// Throws `NetlistError` ("load <bus>/<id>: negative real power (P = ... pu)
/// cannot be represented as a constant impedance; use loads_as_zip") rather
/// than letting a builder stamp a negative resistor or drop the load.
void require_passive_load(const grid::Load& load, double v0_pu);

}  // namespace dommel::build::detail
