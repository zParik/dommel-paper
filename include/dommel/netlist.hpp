#pragma once

#include "dommel/control/params.hpp"
#include "dommel/waveform.hpp"

#include <array>
#include <complex>
#include <cstddef>
#include <optional>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace dommel {

using NodeId = int;
inline constexpr NodeId ground = -1;

struct Resistor {
  std::string name;
  NodeId a;
  NodeId b;
  double r;
};

struct Inductor {
  std::string name;
  NodeId a;
  NodeId b;
  double l;
};

struct Capacitor {
  std::string name;
  NodeId a;
  NodeId b;
  double c;
};

struct VoltageSource {
  std::string name;
  NodeId pos;
  NodeId neg;
  Waveform w;
};

struct CurrentSource {
  std::string name;
  NodeId from;
  NodeId to;
  Waveform w;
};

struct Switch {
  std::string name;
  NodeId a;
  NodeId b;
  bool initially_closed;
  std::vector<double> toggle_times;
  double r_on;
  double r_off;
};

/// Lossless Bergeron traveling-wave line, both ends terminated to ground.
struct Line {
  std::string name;
  NodeId a;
  NodeId b;
  double zc;
  double tau;
};

struct Transformer {
  std::string name;
  NodeId p1;
  NodeId p2;
  NodeId s1;
  NodeId s2;
  double ratio;
  double l_leak;
  double r_winding;
};

/// N-winding (1 <= N <= 3) coupled inductance. Winding k spans `from[k]` to
/// `to[k]`; `l` is the N x N self/mutual inductance matrix, row-major,
/// symmetric and positive definite.
struct CoupledInductor {
  std::string name;
  std::vector<NodeId> from;
  std::vector<NodeId> to;
  std::vector<double> l;
};

/// PSS/E GENROU (round rotor, Xq'' = Xd'') parameters, per unit on the
/// machine base: `mbase_mva` (three-phase MVA) and `vbase_kv` (line-to-line
/// RMS kV) at the rated frequency `f_hz`. H [MW s/MVA] and D (pu power per
/// pu speed deviation) on mbase; time constants in seconds; `S10`, `S12` the
/// saturation factors S(1.0), S(1.2) (both 0: no saturation).
struct GenrouParams {
  double mbase_mva, vbase_kv, f_hz, H, D, Ra, Xd, Xq, Xdp, Xqp, Xdpp, Xl, Td0p, Td0pp, Tq0p, Tq0pp,
      S10 = 0, S12 = 0;
};

/// A GENROU machine connected to the phase nodes `nodes` (a, b, c), neutral
/// solidly grounded. `s_init_pu_sys` is its power-flow output P + jQ
/// (generator convention) in pu on `sys_base_mva`. `v_init_pu`, when given,
/// is its power-flow terminal voltage: the a-phase peak phasor in the cosine
/// convention, in pu of the peak phase base sqrt(2/3) vbase_kv (angle
/// relative to the simulation's t = 0 reference). Simulator::
/// set_steady_state() needs it (see src/devices/genrou.hpp). `trip_time`,
/// when set (Netlist::trip_genrou), is the time [s] at which the machine
/// trips: from that grid step on it injects nothing and its states freeze.
struct GenrouMachine {
  std::string name;
  std::array<NodeId, 3> nodes;
  GenrouParams p;
  std::complex<double> s_init_pu_sys;
  double sys_base_mva;
  std::optional<std::complex<double>> v_init_pu;
  std::optional<double> trip_time = std::nullopt;
};

/// A SEXS exciter driving the field voltage of the GENROU machine named
/// `machine` (see src/control/sexs.hpp and src/devices/genrou.hpp).
struct SexsExciter {
  std::string machine;
  control::SexsParams p;
};

/// A GAST governor driving the mechanical power of GENROU machine `machine`.
struct GastGovernor {
  std::string machine;
  control::GastParams p;
};

/// A TGOV1 governor driving the mechanical power of GENROU machine `machine`.
struct Tgov1Governor {
  std::string machine;
  control::Tgov1Params p;
};

/// A HYGOV governor driving the mechanical power of GENROU machine `machine`.
struct HygovGovernor {
  std::string machine;
  control::HygovParams p;
};

/// An IEEEST stabiliser on GENROU machine `machine`, whose output feeds that
/// machine's SEXS exciter (its voltage-error summing junction).
struct IeeestStabiliser {
  std::string machine;
  control::IeeestParams p;
};

/// Values per exchanged frame: an external exports at most
/// kMaxExternalSignals - 1 signals (value 0 of a request is the solve's
/// rule) and imports at most kMaxExternalSignals (src/rt/frame.hpp).
inline constexpr std::size_t kMaxExternalSignals = 16;

/// An input of a GENROU machine that an external controller drives:
/// `signal` "efd" (field voltage [pu]) or "pm" (mechanical power [pu,
/// machine base]).
struct ExternalImport {
  std::string signal;
  std::string machine;
};

/// A controller outside the simulator (src/devices/external_io.hpp):
/// after every solve it receives the device
/// probes `exports` in order; its reply sets `imports` from the next solve
/// on. An imported input's in-process control (SEXS for efd, GAST or TGOV1
/// for pm) stays in the netlist, initialised, but is no longer stepped. The
/// imported value is taken as it is: EMIN/EMAX and VMIN/VMAX apply only
/// inside the in-process blocks, not to an external Efd or Pm.
struct ExternalIo {
  std::string name;
  std::vector<std::string> exports;
  std::vector<ExternalImport> imports;
};

/// ZIP / constant-power load parameters, per unit on `base_mva` at the
/// load's own rated line-to-line RMS voltage `vbase_kv` and nominal
/// frequency `f_hz` (see src/devices/zip_load.hpp). `p0_pu`/`q0_pu` are the
/// total three-phase real/reactive power drawn at v = 1 pu (load-convention
/// sign: positive consumes); `pz/pi/pp` and `qz/qi/qp` are the
/// ZIP fractions of P and Q (conventionally summing to 1 each, not
/// enforced). Below `v_break` pu (PSS/E PQBRAK, default 0.7) the load is
/// held at the constant-impedance value implied at the break point (value-
/// continuous, not enforced smooth). `v_pf_pu` is the load bus's power-flow
/// voltage magnitude, pu: `Simulator::set_steady_state()` linearises the
/// device at this magnitude (not at the rated v = 1) so the initial steady
/// state lands at the case's actual operating point instead of the rated
/// one; the default 1.0 reproduces the load's rated-point behaviour exactly
/// when the true operating voltage is not known or not needed (every other
/// use of the device, and the earlier revision of this fix, does this).
struct ZipLoadParams {
  double base_mva = 0.0;
  double vbase_kv = 0.0;
  double f_hz = 0.0;
  double p0_pu = 0.0;
  double q0_pu = 0.0;
  double pz = 0.0, pi = 0.0, pp = 1.0;
  double qz = 0.0, qi = 0.0, qp = 1.0;
  double v_break = 0.7;
  double v_pf_pu = 1.0;
};

/// A ZIP / constant-power load connected to the phase nodes `nodes`
/// (a, b, c), each to the grounded neutral.
struct ZipLoad {
  std::string name;
  std::array<NodeId, 3> nodes;
  ZipLoadParams p;
};

/// A WECC generic inverter (REGC_A + REEC_B + optional REPC_A, with a PLL)
/// at the phase nodes `nodes`: a current injection with no stamp, the mean
/// of two samples of its command with the Nyquist damper's current
/// src/devices/wecc_ibr.hpp).
/// `s_init_pu_sys` is its power-flow output P + jQ (generator convention)
/// in pu on `sys_base_mva`; `v_init_pu`, when given, its power-flow
/// terminal voltage as for GenrouMachine (Simulator::set_steady_state()
/// needs it). `trip_time`, when set (Netlist::trip_wecc_ibr), is the time
/// [s] at which the inverter trips: from that grid step on it injects
/// nothing and its controls freeze (src/devices/wecc_ibr.hpp).
/// `cover_pin`, when set (Netlist::pin_wecc_ibr_cover), fixes the damper the
/// inverter runs with instead of the certificate's choice: true puts its
/// terminal on the passive cover, false keeps the explicit damper even where
/// the certificate fails (a diagnostic that holds one model across steps).
struct WeccIbr {
  std::string name;
  std::array<NodeId, 3> nodes;
  control::WeccIbrParams p;
  std::complex<double> s_init_pu_sys;
  double sys_base_mva;
  std::optional<std::complex<double>> v_init_pu;
  std::optional<double> trip_time = std::nullopt;
  std::optional<bool> cover_pin = std::nullopt;
};

/// The ratings of a GFL-AVG inverter: its MVA base S_b,
/// the line-to-line RMS base voltage of its terminal [kV] and its
/// rated frequency [Hz].
struct GflAvgRating {
  double mbase_mva = 0.0;
  double vbase_kv = 0.0;
  double f_hz = 0.0;
};

/// A GFL-AVG averaged grid-following inverter
/// (src/devices/gfl_avg.hpp) at the phase nodes `nodes`, its terminal f: the
/// constant stamp (g_L + g_C)(I - 1 1^T / 3) and a Norton source. The
/// power-flow point and `trip_time` mean what they mean for WeccIbr; a trip
/// needs the device's breaker to open at the same time
/// (Netlist::trip_gfl_avg).
struct GflAvg {
  std::string name;
  std::array<NodeId, 3> nodes;
  control::GflParams p;
  GflAvgRating rating;
  std::complex<double> s_init_pu_sys;
  double sys_base_mva;
  std::optional<std::complex<double>> v_init_pu;
  std::optional<double> trip_time = std::nullopt;
};

/// A device a relay may trip during the run:
/// the GENROU machine, WECC inverter or GFL-AVG inverter `device`, and the three
/// switches of its
/// breaker (phases a, b, c), closed and with no scheduled toggle, which the
/// Simulator opens at the trip's event step. The network cannot gain a
/// breaker after the build, so the record exists before the Simulator.
struct RelayedDevice {
  std::string device;
  std::array<std::string, 3> breaker;
};

/// Circuit topology: named nodes plus the elements that connect them.
/// `add_*` validates its arguments and throws `NetlistError` on failure;
/// on success the element is appended and its name is reserved so no other
/// element (of any kind) may reuse it.
class Netlist {
 public:
  /// Returns the id of the node named `name`, creating it if it does not
  /// already exist. `"0"`, `"gnd"` and `"ground"` all alias `ground`.
  NodeId node(std::string_view name);

  [[nodiscard]] std::optional<NodeId> find_node(std::string_view name) const;
  [[nodiscard]] std::size_t node_count() const;
  [[nodiscard]] const std::string& node_name(NodeId id) const;

  void add_resistor(std::string name, NodeId a, NodeId b, double r);
  void add_inductor(std::string name, NodeId a, NodeId b, double l);
  void add_capacitor(std::string name, NodeId a, NodeId b, double c);
  void add_voltage_source(std::string name, NodeId pos, NodeId neg, Waveform w);
  void add_current_source(std::string name, NodeId from, NodeId to, Waveform w);
  void add_switch(std::string name, NodeId a, NodeId b, bool initially_closed,
                  std::vector<double> toggle_times, double r_on = 1e-6, double r_off = 1e9);
  void add_line(std::string name, NodeId a, NodeId b, double zc, double tau);
  void add_transformer(std::string name, NodeId p1, NodeId p2, NodeId s1, NodeId s2, double ratio,
                       double l_leak, double r_winding = 0.0);
  /// `l` is N x N row-major (N = from.size() = to.size(), 1 <= N <= 3),
  /// finite, symmetric within 1e-12 * max|l| and positive definite (checked
  /// by Cholesky). Each winding's own two terminals must be distinct nodes;
  /// windings may otherwise share nodes with each other.
  void add_coupled_inductor(std::string name, std::vector<NodeId> from, std::vector<NodeId> to,
                            std::vector<double> l);
  /// Pi-section line built from R, L, C elements named
  /// `<name>.s<k>.{r,l,ca,cb}`, with internal junction nodes `<name>.n<k>`
  /// and internal R-L mid nodes `<name>.s<k>.m`. r_per_m may be 0 (lossless):
  /// then no `.r` resistor or `.m` mid node is created and each `.l` joins
  /// the section's junctions directly.
  void add_pi_line(std::string name, NodeId a, NodeId b, double r_per_m, double l_per_m,
                   double c_per_m, double length_m, int sections);
  /// A GENROU synchronous machine (a device record, compiled by the
  /// Simulator into a Norton-injection device; see GenrouMachine). Throws
  /// `NetlistError` naming the machine unless: the three nodes are distinct
  /// and not ground; mbase_mva, vbase_kv, f_hz, H, every reactance, every
  /// time constant and sys_base_mva are finite and positive; D, Ra, S10 and
  /// S12 are finite and nonnegative; 0 < Xl < Xdpp <= Xdp <= Xd,
  /// Xdpp <= Xqp <= Xq, Td0pp < Td0p and Tq0pp < Tq0p; saturation, when S10
  /// or S12 is nonzero, has S12 >= 1.2 S10 (so the quadratic fit
  /// Se = B (psi - A)^2 / psi has 0 <= A < 1); `s_pf` is finite; and
  /// `v_pf_pu`, when given, is finite and nonzero.
  void add_genrou(std::string name, std::array<NodeId, 3> abc, GenrouParams p,
                  std::complex<double> s_pf, double sys_base_mva,
                  std::optional<std::complex<double>> v_pf_pu = std::nullopt);
  /// A ZIP / constant-power load (a device record, compiled by the
  /// Simulator into a Norton-injection device; see ZipLoad). Throws
  /// `NetlistError` naming the load unless: the three nodes are distinct and
  /// not ground; base_mva, vbase_kv, f_hz and v_pf_pu are finite and
  /// positive; v_break is finite and in (0, 1]; p0_pu, q0_pu and every ZIP
  /// coefficient are finite.
  void add_zip_load(std::string name, std::array<NodeId, 3> abc, ZipLoadParams p);

  /// A WECC generic inverter (a device record, compiled by the Simulator
  /// into a current injection with no stamp;
  /// see WeccIbr). Throws `NetlistError` naming the inverter unless: the three
  /// nodes are distinct and not ground; mbase_mva, vbase_kv, f_hz and
  /// sys_base_mva are finite and positive; `s_pf` is finite; `v_pf_pu`,
  /// when given, is finite and nonzero; and the REGC_A, REEC_B, REPC_A and
  /// PLL constructors accept their parameters (their message follows the
  /// inverter's name). A throw leaves the Netlist unchanged.
  void add_wecc_ibr(std::string name, std::array<NodeId, 3> abc, control::WeccIbrParams p,
                    std::complex<double> s_pf, double sys_base_mva,
                    std::optional<std::complex<double>> v_pf_pu = std::nullopt);

  /// A GFL-AVG inverter (a device record, compiled by the Simulator into
  /// devices::GflAvgStore; see GflAvg). Throws `NetlistError` naming the
  /// inverter unless: the three nodes are distinct and not ground; the
  /// rating's mbase_mva, vbase_kv and f_hz and sys_base_mva are finite and
  /// positive; `s_pf` is finite; `v_pf_pu`, when given, is finite and
  /// nonzero; and control::check_gfl_params accepts `p` (its message follows
  /// the inverter's name). The rule T_d >= h needs the step: the store
  /// checks it. A throw leaves the Netlist unchanged.
  void add_gfl_avg(std::string name, std::array<NodeId, 3> abc, control::GflParams p,
                   GflAvgRating rating, std::complex<double> s_pf, double sys_base_mva,
                   std::optional<std::complex<double>> v_pf_pu = std::nullopt);

  /// Control records of GENROU machines (not elements: they take no element
  /// name; see src/devices/genrou.hpp for how they couple to the machine).
  /// Each throws `NetlistError` naming the machine unless `machine` names a
  /// GENROU machine already added and it has no control of that role yet
  /// (one exciter, one governor -- GAST, TGOV1 or HYGOV --, one stabiliser per
  /// machine), and the parameters are valid: every field is finite except
  /// that a limit (EMIN/EMAX, VMIN/VMAX, LSMIN/LSMAX) may be infinite, and
  /// the model's own constructor accepts them (src/control/*.hpp: e.g.
  /// K > 0, R > 0, nonnegative time constants, lower limit <= upper).
  /// add_ieeest also needs the machine's exciter to be added first: the
  /// stabiliser's output enters the SEXS voltage error.
  void add_sexs(std::string machine, control::SexsParams p);
  void add_gast(std::string machine, control::GastParams p);
  void add_tgov1(std::string machine, control::Tgov1Params p);
  void add_hygov(std::string machine, control::HygovParams p);
  void add_ieeest(std::string machine, control::IeeestParams p);
  /// Trips GENROU machine `machine` at time `t` [s] (GenrouMachine::
  /// trip_time; the event snaps to the grid like a switch toggle). Throws
  /// `NetlistError` for an unknown machine, a machine already given a trip
  /// time, a relayed machine (add_relayed_device: the scheduled toggle of
  /// its breaker would reclose a breaker the relay opened), or `t` not
  /// finite and nonnegative.
  void trip_genrou(std::string_view machine, double t);
  /// Trips WECC inverter `inverter` at time `t` [s] (WeccIbr::trip_time),
  /// with trip_genrou's rules and refusals.
  void trip_wecc_ibr(std::string_view inverter, double t);
  /// Pins WECC inverter `inverter`'s damper (WeccIbr::cover_pin): on the
  /// passive cover when `on_cover`, else on the explicit damper whatever the
  /// certificate finds: the rule that a terminal failing the certificate at
  /// prepare() runs on the passive cover is then not applied to it.
  /// Throws `NetlistError` for
  /// an unknown inverter or one pinned already.
  void pin_wecc_ibr_cover(std::string_view inverter, bool on_cover);
  /// Trips GFL-AVG inverter `inverter` at time `t` [s] (GflAvg::trip_time),
  /// with trip_genrou's rules and refusals, and one more: each phase node of
  /// the inverter must end a switch that starts closed and toggles at
  /// exactly `t` (its breaker, as the builder adds for a gen_trip). The
  /// inverter keeps its stamp after the trip (a device never restamps), so
  /// without its breaker open the network would see that conductance
  /// (src/devices/gfl_avg.hpp).
  void trip_gfl_avg(std::string_view inverter, double t);
  /// Registers `device`, a GENROU machine, a WECC inverter or a GFL-AVG
  /// inverter, as one a
  /// relay may trip during the run, behind the switches `breaker`
  /// (RelayedDevice). Throws `NetlistError` naming the device unless it is
  /// a machine or an inverter with no trip time that is not relayed
  /// already, and each breaker switch exists, is the device's own (switch
  /// j ends at the device's phase-j node), is closed, has no toggle times
  /// and belongs to no other relayed device. trip_genrou and
  /// trip_wecc_ibr refuse a relayed device in turn: the breaker's scheduled
  /// toggle would reclose a breaker the relay opened.
  void add_relayed_device(std::string device, std::array<std::string, 3> breaker);

  /// Adds an external controller. Throws NetlistError naming it for an
  /// empty or repeated name, no exports, more than kMaxExternalSignals - 1
  /// exports or kMaxExternalSignals imports, an import signal other than
  /// "efd" and "pm", an import naming no GENROU machine, or a (machine,
  /// signal) imported twice across all externals; a throw leaves the
  /// Netlist unchanged. Exports are resolved when the Simulator is built
  /// (an unknown probe throws there).
  void add_external_io(ExternalIo e);

  [[nodiscard]] const std::vector<Resistor>& resistors() const;
  [[nodiscard]] const std::vector<Inductor>& inductors() const;
  [[nodiscard]] const std::vector<Capacitor>& capacitors() const;
  [[nodiscard]] const std::vector<VoltageSource>& voltage_sources() const;
  [[nodiscard]] const std::vector<CurrentSource>& current_sources() const;
  [[nodiscard]] const std::vector<Switch>& switches() const;
  [[nodiscard]] const std::vector<Line>& lines() const;
  [[nodiscard]] const std::vector<Transformer>& transformers() const;
  [[nodiscard]] const std::vector<CoupledInductor>& coupled_inductors() const;
  [[nodiscard]] const std::vector<GenrouMachine>& genrou_machines() const;
  [[nodiscard]] const std::vector<ZipLoad>& zip_loads() const;
  [[nodiscard]] const std::vector<WeccIbr>& wecc_ibrs() const;
  [[nodiscard]] const std::vector<GflAvg>& gfl_avgs() const;
  [[nodiscard]] const std::vector<SexsExciter>& sexs_exciters() const;
  [[nodiscard]] const std::vector<GastGovernor>& gast_governors() const;
  [[nodiscard]] const std::vector<Tgov1Governor>& tgov1_governors() const;
  [[nodiscard]] const std::vector<HygovGovernor>& hygov_governors() const;
  [[nodiscard]] const std::vector<IeeestStabiliser>& ieeest_stabilisers() const;
  [[nodiscard]] const std::vector<ExternalIo>& external_ios() const;
  [[nodiscard]] const std::vector<RelayedDevice>& relayed_devices() const;

  /// True if any element, of any kind, is named `name`.
  [[nodiscard]] bool has_element(std::string_view name) const;

 private:
  void check_name(const std::string& name) const;
  void check_node(NodeId id, const std::string& owner, std::string_view what) const;
  /// A device's phase nodes: each an existing node, none ground, all distinct.
  void check_phase_nodes(const std::array<NodeId, 3>& abc, const std::string& owner) const;
  [[nodiscard]] std::size_t genrou_index(std::string_view machine, std::string_view role) const;
  /// Whether GENROU machine `machine` has a governor record of any model.
  [[nodiscard]] bool has_governor(std::string_view machine) const;
  /// add_relayed_device's checks of breaker switch `name` of `device` for
  /// `phase` (0, 1, 2: a, b, c), which must end at the device's node `node`
  /// of that phase.
  void check_relay_breaker(const std::string& device, const std::string& name, std::size_t phase,
                           NodeId node) const;
  /// The trip time and the phase nodes of the GENROU machine or WECC
  /// inverter `device` (a relay's), NetlistError when it is neither.
  struct RelayTerminal {
    std::optional<double> trip_time;
    std::array<NodeId, 3> nodes;
  };
  [[nodiscard]] RelayTerminal relay_terminal(const std::string& device) const;
  /// trip_genrou's and trip_wecc_ibr's checks of a trip of `device` at `t`
  /// whose trip time is `trip_time`.
  void check_trip(const std::string& device, const std::optional<double>& trip_time,
                  double t) const;
  /// The (machine, signal) keys of `imports` of external `owner`, after
  /// checking each signal, machine and that no key repeats here or in an
  /// earlier external.
  [[nodiscard]] std::vector<std::pair<std::string, std::string>> checked_imports(
      const std::string& owner, const std::vector<ExternalImport>& imports) const;

  std::vector<std::string> node_names_;
  std::unordered_map<std::string, NodeId> node_index_;
  std::unordered_set<std::string> element_names_;

  std::vector<Resistor> resistors_;
  std::vector<Inductor> inductors_;
  std::vector<Capacitor> capacitors_;
  std::vector<VoltageSource> voltage_sources_;
  std::vector<CurrentSource> current_sources_;
  std::vector<Switch> switches_;
  std::vector<Line> lines_;
  std::vector<Transformer> transformers_;
  std::vector<CoupledInductor> coupled_inductors_;
  std::vector<GenrouMachine> genrou_machines_;
  std::vector<ZipLoad> zip_loads_;
  std::vector<WeccIbr> wecc_ibrs_;
  std::vector<GflAvg> gfl_avgs_;
  std::vector<SexsExciter> sexs_exciters_;
  std::vector<GastGovernor> gast_governors_;
  std::vector<Tgov1Governor> tgov1_governors_;
  std::vector<HygovGovernor> hygov_governors_;
  std::vector<IeeestStabiliser> ieeest_stabilisers_;
  std::vector<ExternalIo> external_ios_;
  std::vector<RelayedDevice> relayed_devices_;
  // (machine, signal) of every import of external_ios_.
  std::vector<std::pair<std::string, std::string>> imported_;
};

}  // namespace dommel
