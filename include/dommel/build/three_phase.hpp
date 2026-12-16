#pragma once

#include "dommel/emt/simulator.hpp"
#include "dommel/grid/case.hpp"
#include "dommel/grid/dynamics.hpp"
#include "dommel/netlist.hpp"
#include "dommel/pf/power_flow.hpp"

#include <cstdint>
#include <map>
#include <string>
#include <variant>
#include <vector>

namespace dommel::build {

/// How the generators' electrical behaviour is represented in the built
/// network: `IdealSource` from the three_phase() overload without dynamics,
/// `Genrou` from the overload taking `grid::Dynamics`: a GENROU device with
/// its controls for each generator with a machine record, and a WECC
/// inverter (Netlist::add_wecc_ibr; its name in `Built::ibr_names`, not
/// `Built::generator_names`) for each generator with an `[[ibr]]` record.
/// Recorded in `Built::generator_model`.
struct GeneratorModel {
  enum class Kind : std::uint8_t { IdealSource, Genrou } kind = Kind::IdealSource;
};

/// A bolted (or resistive) three-phase-to-ground fault at bus `bus`: three
/// switches, one per phase, from the bus phase nodes to ground, R_on =
/// `r_pu` Zbase(bus) [ohm], R_off = 1e9 ohm, closing at `t` and opening at
/// `t + duration` [s].
struct BusFault {
  int bus = 0;
  double t = 0.0;
  double duration = 0.0;
  double r_pu = 0.0;
};

/// Opens (BranchOpen) or closes (BranchClose) at `t` [s] the three-phase
/// breaker the builder inserts at the from end of the in-service branch
/// `from`-`to` with id `id` (`grid::Branch::from`/`to`/`id`, exactly).
struct BranchOpen {
  int from = 0;
  int to = 0;
  std::string id;
  double t = 0.0;
};
struct BranchClose {
  int from = 0;
  int to = 0;
  std::string id;
  double t = 0.0;
};

/// Trips the device (a GENROU machine or a WECC inverter) of the in-service
/// generator `bus`/`id` at `t` [s] (dynamics builds only).
struct GenTrip {
  int bus = 0;
  std::string id;
  double t = 0.0;
};

/// A scenario event.
using Event = std::variant<BusFault, BranchOpen, BranchClose, GenTrip>;

/// The in-service generator `bus`/`id`, whose device a relay may trip
/// during the run: the network cannot gain
/// a breaker after the build, so the builder gives the device the breaker
/// a gen_trip would, with no scheduled toggle, and each engine reserves a
/// run-time slot for its trip. Dynamics builds only.
struct RelayedGenerator {
  int bus = 0;
  std::string id;
};

/// Builder options.
struct Options {
  /// false (default): every load becomes a constant-impedance series R-L
  /// (R-C if its reactive power at the solved voltage is negative). true: a
  /// ZIP / constant-power load device (Netlist::add_zip_load, src/devices/
  /// zip_load.hpp) per load instead, with the load's own ZIP split.
  bool loads_as_zip = false;
  /// Scenario events, in any order (see three_phase()).
  std::vector<Event> events = {};
  /// The generators a relay may trip during the run, in any order (see
  /// three_phase()).
  std::vector<RelayedGenerator> relayed = {};
  /// External controllers (Netlist::add_external_io), added to the netlist
  /// after the generators, so their imports name GENROU machines
  /// "<bus>_<id>".
  std::vector<ExternalIo> externals = {};
};

/// The three-phase network built from a solved power-flow case, plus what a
/// consumer needs to start and probe it.
struct Built {
  Netlist netlist;
  /// Every phase node's power-flow steady-state phasor at `solved_case.
  /// f_hz` (bus a = Vm<theta, b = Vm<theta - 120deg, c = Vm<theta + 120deg,
  /// peak = sqrt(2) Vm Vbase / sqrt(3), Vbase = the bus's base_kv in volts).
  /// For reference/diagnostics only: starting the simulation should use
  /// `Simulator::set_steady_state()` (the discretised network's own steady
  /// state, which is what `advance()` actually continues without a
  /// transient), not these raw power-flow phasors -- see
  /// `Simulator::set_initial_phasors()`'s doc comment for why the two
  /// differ by O((omega dt)^2).
  emt::InitialPhasors phasors;
  /// Generator (machine) names, "<bus>_<id>" (`grid::Generator::id`,
  /// already trimmed by the reader), one per in-service generator, in
  /// `solved_case.generators` order: the ideal sources' name prefix, or the
  /// GENROU devices' names (the name in speed(<name>) etc.); machines and
  /// ideal sources, not inverters.
  std::vector<std::string> generator_names;
  /// Inverter names, "<bus>_<id>", one per in-service generator with an
  /// [[ibr]] record, in `solved_case.generators` order (the name in
  /// pe(<name>), freq(<name>) etc.).
  std::vector<std::string> ibr_names;
  /// Which generator representation was built.
  GeneratorModel generator_model;
  /// Peak phase-to-ground base voltage [V] per bus number (every built bus
  /// of `solved_case`; see three_phase() for the buses that are skipped),
  /// for `Simulator::set_bus_bases()` (`vt(<bus>)` probes).
  std::map<int, double> bus_base_peak_v;
};

/// Builds a three-phase EMT netlist from a solved power-flow case:
///
///  - Every bus becomes three nodes "<bus>.a", "<bus>.b", "<bus>.c" (`<bus>`
///    is `grid::Bus::number` as a decimal string), except a bus that is
///    isolated (`BusType::Isolated`, type 4) or has no in-service element
///    attached (no built branch, in-service load or generator, nor fixed
///    shunt): its nodes would float, so it is skipped with everything at
///    it. An in-service branch with an isolated end bus is skipped too (it
///    is out of service in effect, exactly as `pf::solve` treats it).
///    "In-service" below means in service and not skipped.
///  - An in-service, non-transformer branch becomes a per-phase nominal pi:
///    series R-L plus shunt C/2 at each end, SI from the from-bus base kV
///    (Zbase = kV^2 / base_mva; R = r_pu Zbase; L = x_pu Zbase / omega; the
///    branch's total shunt susceptance b_pu / Zbase splits C/2 = (b_pu /
///    Zbase) / (2 omega) to each end); phases are uncoupled, using the
///    branch's own (positive-sequence) r/x/b on every phase.
///  - An in-service transformer branch becomes a per-phase ideal ratio n =
///    tap * (from-bus base kV / to-bus base kV) plus series R-L leakage on
///    the from side, R = tap^2 r_pu Zbase(from), L = tap^2 x_pu Zbase(from)
///    / omega -- the tap^2 factor is what makes the from-side-referred
///    leakage reproduce the power flow's own from-side-tap two-port model
///    (Yff = y/tap^2, Yft = Ytf = -y/tap, Ytt = y, `pf::solve`'s
///    `branch_flow`): referring an impedance across an ideal transformer of
///    ratio n scales it by n^2, and n^2 Zbase(to) = tap^2 Zbase(from). At
///    tap == 1 (every line's implicit tap, and every transformer in
///    cases/ieee9) this is the same plain r_pu/x_pu * Zbase(from) a line
///    uses; wye-grounded both sides, no phase shift (`grid::Branch` carries
///    none). A transformer branch's own `b` (magnetizing/charging
///    susceptance; 0 for every transformer the RAW reader emits, which puts
///    MAG1/MAG2 on the winding-1 bus shunt instead, but not always 0 in a
///    MATPOWER file, which does not reserve the branch matrix's `b` column
///    for lines only) becomes shunt capacitors the same way as a line's,
///    split the same asymmetric way as the leakage: C(from) = b_pu / (2
///    tap^2 Zbase(from) omega), C(to) = b_pu / (2 Zbase(to) omega) (equal
///    only when tap == 1 and Zbase(from) == Zbase(to); a transformer's two
///    buses can be, and in the 118-bus MATPOWER case are, on different base
///    kV even at tap == 1).
///  - An in-service load becomes, per phase, a constant impedance to ground
///    Z = |V0|^2 / conj(S0) * Zbase(load's bus), V0 the solved per-unit
///    voltage magnitude at the load's bus and S0 = (p + ip V0 + yp V0^2) +
///    j(q + iq V0 + yq V0^2) the load's own P, Q at V0 (its ZIP components
///    evaluated at the solved voltage rather than 1 pu, the same law
///    pf::solve holds the load to); series R-L if
///    Im(Z) >= 0, R-C if Im(Z) < 0. A load with S0 = 0 contributes nothing.
///    Re(Z) has the same sign as P0 (Re(Z) = |V0|^2 P0 / |S0|^2), so a load
///    with P0 < 0 cannot be a passive impedance; see Throws below rather
///    than silently dropping or negating it.
///  - A bus with a nonzero fixed shunt (`Bus::gs`/`bs`) becomes, per phase,
///    a resistor to ground for `gs` (R = Zbase / gs) in parallel with a
///    capacitor (`bs` > 0, C = (bs / Zbase) / omega) or inductor (`bs` < 0,
///    L = -Zbase / (omega bs)) -- `Zbase` here is the bus's own base, not a
///    from-bus base. `gs` < 0 throws (see Throws below): a negative-Gs shunt
///    is a negative resistor, not representable passively either.
///  - An in-service generator becomes an ideal three-phase sinusoidal
///    voltage source directly at its bus's phase nodes (`Sine` at the
///    power-flow phasor: peak = sqrt(2) Vm Vbase / sqrt(3) on every phase,
///    phase 'a' at the bus angle, 'b' shifted -120deg, 'c' shifted +120deg;
///    named "<bus>_<id>.<phase>"), or, with `grid::Dynamics` (the second
///    overload), a GENROU device with its controls (see there). At most one
///    in-service generator per bus is supported (see Throws below).
///  - With `Options::loads_as_zip`, each in-service load is instead a ZIP
///    device "<bus>.load#<id>" at the bus phase nodes (Netlist::
///    add_zip_load) on the case base MVA and the bus base kV, with P0 = p +
///    ip + yp and Q0 = q + iq + yq (its power at 1 pu) and the split pz =
///    yp / P0, pi = ip / P0, pp = p / P0 (Q likewise; pp = 1 when every
///    component is 0), PQBRAK 0.7. A load whose components are nonzero but
///    cancel at 1 pu (|p + ip + yp| <= 1e-9 (|p| + |ip| + |yp|), or the same
///    for Q) throws `NetlistError` (no split exists).
///  - Events (`Options::events`):
///    - `BusFault` k (k its index in `Options::events`): switches
///      "<bus>.fault<k>.<phase>" from the bus phase nodes to ground, open,
///      toggling at t and t + duration, R_on = r_pu Zbase(bus), R_off =
///      1e9 ohm;
///    - `BranchOpen` / `BranchClose`: the branch gets a three-phase breaker
///      "<from>-<to>#<id>.brk.<phase>" (closed at t = 0, R_on = 1e-7
///      Zbase(from bus), R_off 1e9 ohm) from the from-bus phase node to a new node
///      "<from>-<to>#<id>.f.<phase>", which takes the branch's from end
///      (series element and from-side shunt). Its events toggle it in time
///      order: each BranchOpen must find it closed and each BranchClose
///      open;
///    - `GenTrip` (dynamics builds): the machine or inverter sits on its
///      own terminal nodes "<bus>_<id>.term.<phase>", joined to the bus
///      phase nodes by a breaker "<bus>_<id>.brk.<phase>" (closed, R_on =
///      1e-7 Zbase(bus), R_off 1e9 ohm) that opens at t, and the device
///      trips at t (Netlist::trip_genrou, Netlist::trip_wecc_ibr: no
///      injection, frozen states -- src/devices/genrou.hpp,
///      src/devices/wecc_ibr.hpp).
///    Every node a breaker adds gets its bus's power-flow phasor in
///    `Built::phasors`. Events snap to the step grid like any switch
///    toggle (Simulator::snapped_events()).
///  - Relayed generators (`Options::relayed`, dynamics builds): the machine
///    or inverter sits behind the same breaker as for a gen_trip, with no
///    scheduled toggle, and is registered with Netlist::
///    add_relayed_device, so the Simulator can trip it at a step decided
///    during the run. The breaker's R_on
///    changes the waveform of a run in which it never opens by a drop of
///    |I| x 1e-7 pu.
///
/// Every element name is documented at its construction site in
/// three_phase.cpp; in particular, a line's series current is named
/// "<from>-<to>#<id>.<phase>.l" (the id is `grid::Branch::id`) and probed
/// with `Simulator::probe_current()` like any other inductor, and a
/// transformer's `i(<from>-<to>#<id>.<phase>)` is already its primary
/// (from-side) current.
///
/// `solution.vm`/`va_rad` must be sized to `solved_case.buses` (same count,
/// same order -- i.e. `solution` must be `pf::solve`'s own return value for
/// this case, or `with_solution`'s input); a mismatch throws `NetlistError`.
/// (`solution.p_gen`/`q_gen` are read, and size-checked the same way, only
/// by the GENROU overload; `flows` is never read.) More than one in-service
/// generator at the same bus throws `NetlistError` naming the bus (two
/// independent ideal sources tied to the same node pair leave the MNA
/// matrix singular, and pf::solve credits a bus's whole output to one
/// generator, so there is no per-machine split either). A load whose real power at the solved
/// voltage is negative (P0 < 0, so Re(Z) < 0 -- see the load bullet above)
/// throws `NetlistError` ("load <bus>/<id>: negative real power (P = ...
/// pu) cannot be represented as a constant impedance; use loads_as_zip"),
/// naming the bus and load id, rather than silently dropping the load or
/// stamping a negative resistor (with `loads_as_zip` such a
/// load is a ZIP device and is accepted). A bus fixed shunt with `gs` <
/// 0 throws `NetlistError` naming the bus, for the same reason (a negative
/// resistor). Calls `grid::validate(solved_case)` first, so a structurally
/// invalid case throws too. An invalid event throws `NetlistError` naming
/// it: a bus fault at an unknown or skipped bus, with t < 0, duration <= 0
/// or r_pu <= 0 (or not finite); a branch event naming no in-service
/// branch (or a skipped one), or out of open/close sequence, or two events
/// of one branch at the same time; a
/// gen_trip naming no in-service generator, a second trip of one machine,
/// or any gen_trip in this (ideal-source) overload. A relayed generator
/// naming no in-service generator, named twice, with a gen_trip too, or
/// in this overload throws `NetlistError` naming it.
[[nodiscard]] Built three_phase(const grid::Case& solved_case, const pf::Solution& solution,
                                const Options& options = {});

/// As above, with every in-service generator that has an `[[ibr]]` record a
/// WECC inverter (Netlist::add_wecc_ibr, src/devices/wecc_ibr.hpp) and every
/// other in-service generator a GENROU machine (Netlist::add_genrou,
/// src/devices/genrou.hpp), each named "<bus>_<id>" at its bus's
/// phase nodes (or its own terminal nodes, with a gen_trip), and its SEXS /
/// GAST / TGOV1 / IEEEST controls (Netlist::add_sexs etc.) from `dynamics`:
/// GenrouParams from the generator's `grid::MachineDynamics` (mbase from
/// the record, else `grid::Generator::mbase`; vbase_kv the bus base kV;
/// f_hz the case's), the power-flow output P + jQ = `solution.p_gen`/
/// `q_gen` of that generator (pu on `solved_case.base_mva`) and terminal
/// voltage Vm<theta (pu, the a-phase peak phasor) for its initial state.
/// An inverter takes its record's `mbase`, else the generator's, the bus's
/// base kV and the case's frequency, at the same operating point. The
/// machine records of out-of-service generators, and their controls, are
/// ignored. Throws `NetlistError` naming the bus and id for an in-service
/// generator with no machine record, a machine record or an `[[ibr]]`
/// record with no generator of that bus and id in the case, and any control
/// the Netlist
/// rejects (e.g. a stabiliser without an exciter); `solution.p_gen`/`q_gen`
/// not sized to `solved_case.generators` throws too.
[[nodiscard]] Built three_phase(const grid::Case& solved_case, const pf::Solution& solution,
                                const grid::Dynamics& dynamics, const Options& options = {});

}  // namespace dommel::build
