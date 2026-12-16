#include "dommel/netlist.hpp"

#include "dommel/control/params.hpp"
#include "dommel/errors.hpp"

#include "control/gast.hpp"
#include "control/gfl_checks.hpp"
#include "control/hygov.hpp"
#include "control/ieeest.hpp"
#include "control/pll.hpp"
#include "control/reec_b.hpp"
#include "control/reec_d.hpp"
#include "control/regc_a.hpp"
#include "control/repc_a.hpp"
#include "control/sexs.hpp"
#include "control/tgov1.hpp"
#include "control/wecc_checks.hpp"
#include "devices/genrou_checks.hpp"
#include "util/finite_checks.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <format>
#include <initializer_list>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel {

using util::check_nonnegative_finite;
using util::check_positive_finite;

namespace {

bool is_ground_alias(std::string_view name) {
  return name == "0" || name == "gnd" || name == "ground";
}

void check_distinct(NodeId a, NodeId b, const std::string& owner, std::string_view what) {
  if (a == b) {
    throw NetlistError(owner + ": " + std::string(what) + " must be different nodes");
  }
}

/// An inverter's rating (MVA, kV, Hz) and the system base it is on: each
/// finite and positive, checked in this order.
void check_rating(const std::string& owner, double mbase_mva, double vbase_kv, double f_hz,
                  double sys_base_mva) {
  check_positive_finite(mbase_mva, owner, "mbase_mva");
  check_positive_finite(vbase_kv, owner, "vbase_kv");
  check_positive_finite(f_hz, owner, "f_hz");
  check_positive_finite(sys_base_mva, owner, "sys_base_mva");
}

/// A device's power-flow operating point: S finite, V (when given) finite
/// and nonzero.
void check_power_flow_point(std::complex<double> s_pf,
                            const std::optional<std::complex<double>>& v_pf_pu,
                            const std::string& owner) {
  if (!util::finite(s_pf)) {
    throw NetlistError(owner + ": power-flow output s_pf must be finite");
  }
  if (v_pf_pu && (!util::finite(*v_pf_pu) || *v_pf_pu == 0.0)) {
    throw NetlistError(owner + ": power-flow terminal voltage v_pf_pu must be finite and nonzero");
  }
}

}  // namespace

NodeId Netlist::node(std::string_view name) {
  if (is_ground_alias(name)) {
    return ground;
  }
  std::string key(name);
  auto it = node_index_.find(key);
  if (it != node_index_.end()) {
    return it->second;
  }
  const auto id = static_cast<NodeId>(node_names_.size());
  node_names_.push_back(key);
  node_index_.emplace(std::move(key), id);
  return id;
}

std::optional<NodeId> Netlist::find_node(std::string_view name) const {
  if (is_ground_alias(name)) {
    return ground;
  }
  auto it = node_index_.find(std::string(name));
  if (it == node_index_.end()) {
    return std::nullopt;
  }
  return it->second;
}

std::size_t Netlist::node_count() const {
  return node_names_.size();
}

const std::string& Netlist::node_name(NodeId id) const {
  if (id < 0 || static_cast<std::size_t>(id) >= node_names_.size()) {
    throw Error("node_name: node id out of range");
  }
  return node_names_.at(static_cast<std::size_t>(id));
}

void Netlist::check_name(const std::string& name) const {
  if (name.empty()) {
    throw NetlistError(": element name must not be empty");
  }
  if (element_names_.contains(name)) {
    throw NetlistError(name + ": duplicate element name");
  }
}

void Netlist::check_node(NodeId id, const std::string& owner, std::string_view what) const {
  if (id == ground) {
    return;
  }
  if (id < 0 || static_cast<std::size_t>(id) >= node_names_.size()) {
    throw NetlistError(owner + ": " + std::string(what) + " is not a valid node");
  }
}

void Netlist::check_phase_nodes(const std::array<NodeId, 3>& abc, const std::string& owner) const {
  constexpr std::array<std::string_view, 3> kPhase = {"node a", "node b", "node c"};
  for (std::size_t k = 0; k < 3; ++k) {
    check_node(abc.at(k), owner, kPhase.at(k));
    if (abc.at(k) == ground) {
      throw NetlistError(owner + ": " + std::string(kPhase.at(k)) + " must not be ground");
    }
  }
  check_distinct(abc.at(0), abc.at(1), owner, "phase nodes a and b");
  check_distinct(abc.at(1), abc.at(2), owner, "phase nodes b and c");
  check_distinct(abc.at(0), abc.at(2), owner, "phase nodes a and c");
}

void Netlist::add_resistor(std::string name, NodeId a, NodeId b, double r) {
  check_name(name);
  check_node(a, name, "node a");
  check_node(b, name, "node b");
  check_distinct(a, b, name, "terminals");
  check_positive_finite(r, name, "resistance");
  element_names_.insert(name);
  resistors_.push_back(Resistor{.name = std::move(name), .a = a, .b = b, .r = r});
}

void Netlist::add_inductor(std::string name, NodeId a, NodeId b, double l) {
  check_name(name);
  check_node(a, name, "node a");
  check_node(b, name, "node b");
  check_distinct(a, b, name, "terminals");
  check_positive_finite(l, name, "inductance");
  element_names_.insert(name);
  inductors_.push_back(Inductor{.name = std::move(name), .a = a, .b = b, .l = l});
}

void Netlist::add_capacitor(std::string name, NodeId a, NodeId b, double c) {
  check_name(name);
  check_node(a, name, "node a");
  check_node(b, name, "node b");
  check_distinct(a, b, name, "terminals");
  check_positive_finite(c, name, "capacitance");
  element_names_.insert(name);
  capacitors_.push_back(Capacitor{.name = std::move(name), .a = a, .b = b, .c = c});
}

void Netlist::add_voltage_source(std::string name, NodeId pos, NodeId neg, Waveform w) {
  check_name(name);
  check_node(pos, name, "node pos");
  check_node(neg, name, "node neg");
  check_distinct(pos, neg, name, "terminals");
  validate(w, name);
  element_names_.insert(name);
  voltage_sources_.push_back(
      VoltageSource{.name = std::move(name), .pos = pos, .neg = neg, .w = std::move(w)});
}

void Netlist::add_current_source(std::string name, NodeId from, NodeId to, Waveform w) {
  check_name(name);
  check_node(from, name, "node from");
  check_node(to, name, "node to");
  check_distinct(from, to, name, "terminals");
  validate(w, name);
  element_names_.insert(name);
  current_sources_.push_back(
      CurrentSource{.name = std::move(name), .from = from, .to = to, .w = std::move(w)});
}

void Netlist::add_switch(std::string name, NodeId a, NodeId b, bool initially_closed,
                         std::vector<double> toggle_times, double r_on, double r_off) {
  check_name(name);
  check_node(a, name, "node a");
  check_node(b, name, "node b");
  check_distinct(a, b, name, "terminals");
  check_positive_finite(r_on, name, "r_on");
  check_positive_finite(r_off, name, "r_off");
  for (std::size_t i = 0; i < toggle_times.size(); ++i) {
    if (!util::is_nonnegative_finite(toggle_times.at(i))) {
      throw NetlistError(name + ": toggle times must be finite and nonnegative");
    }
    if (i > 0 && toggle_times.at(i) < toggle_times.at(i - 1)) {
      throw NetlistError(name + ": toggle times must be sorted");
    }
  }
  element_names_.insert(name);
  switches_.push_back(Switch{.name = std::move(name),
                             .a = a,
                             .b = b,
                             .initially_closed = initially_closed,
                             .toggle_times = std::move(toggle_times),
                             .r_on = r_on,
                             .r_off = r_off});
}

void Netlist::add_line(std::string name, NodeId a, NodeId b, double zc, double tau) {
  check_name(name);
  check_node(a, name, "node a");
  check_node(b, name, "node b");
  check_distinct(a, b, name, "terminals");
  check_positive_finite(zc, name, "zc");
  check_positive_finite(tau, name, "tau");
  element_names_.insert(name);
  lines_.push_back(Line{.name = std::move(name), .a = a, .b = b, .zc = zc, .tau = tau});
}

void Netlist::add_transformer(std::string name, NodeId p1, NodeId p2, NodeId s1, NodeId s2,
                              double ratio, double l_leak, double r_winding) {
  check_name(name);
  check_node(p1, name, "node p1");
  check_node(p2, name, "node p2");
  check_node(s1, name, "node s1");
  check_node(s2, name, "node s2");
  check_distinct(p1, p2, name, "primary terminals");
  check_distinct(s1, s2, name, "secondary terminals");
  check_positive_finite(ratio, name, "ratio");
  check_nonnegative_finite(l_leak, name, "l_leak");
  check_nonnegative_finite(r_winding, name, "r_winding");
  element_names_.insert(name);
  transformers_.push_back(Transformer{.name = std::move(name),
                                      .p1 = p1,
                                      .p2 = p2,
                                      .s1 = s1,
                                      .s2 = s2,
                                      .ratio = ratio,
                                      .l_leak = l_leak,
                                      .r_winding = r_winding});
}

// Validation: 1 <= n <= 3 windings, `to` and `l`
// sized to match, every entry finite, `l` symmetric within 1e-12 * max|l|
// (same scale used below for the Cholesky pivot floor, so an all-zero or
// numerically negligible matrix is rejected the same way a genuinely
// indefinite one is) and positive definite. Each winding's own terminals
// must differ; windings are otherwise free to share nodes.
void Netlist::add_coupled_inductor(std::string name, std::vector<NodeId> from,
                                   std::vector<NodeId> to, std::vector<double> l) {
  check_name(name);
  const std::size_t n = from.size();
  if (n < 1 || n > 3) {
    throw NetlistError(name + ": winding count must be 1..3, got " + std::to_string(n));
  }
  if (to.size() != n) {
    throw NetlistError(name + ": 'to' must have " + std::to_string(n) + " entries, got " +
                       std::to_string(to.size()));
  }
  if (l.size() != n * n) {
    throw NetlistError(name + ": 'l' must have " + std::to_string(n * n) + " entries, got " +
                       std::to_string(l.size()));
  }
  for (std::size_t k = 0; k < n; ++k) {
    check_node(from.at(k), name, "node from[" + std::to_string(k) + "]");
    check_node(to.at(k), name, "node to[" + std::to_string(k) + "]");
    check_distinct(from.at(k), to.at(k), name, "winding " + std::to_string(k) + " terminals");
  }
  double lmax = 0.0;
  for (const double v : l) {
    if (!std::isfinite(v)) {
      throw NetlistError(name + ": 'l' entries must be finite");
    }
    lmax = std::max(lmax, std::abs(v));
  }
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = i + 1; j < n; ++j) {
      if (std::abs(l.at((i * n) + j) - l.at((j * n) + i)) > 1e-12 * lmax) {
        throw NetlistError(name + ": 'l' must be symmetric");
      }
    }
  }
  // Positive definiteness via Cholesky (n <= 3, so a fixed 3x3 scratch
  // buffer suffices): a pivot at or below the same 1e-12 * lmax floor used
  // for the symmetry check means L is not (numerically) SPD.
  std::array<std::array<double, 3>, 3> ch{};
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j <= i; ++j) {
      double sum = l.at((i * n) + j);
      for (std::size_t k = 0; k < j; ++k) {
        sum -= ch.at(i).at(k) * ch.at(j).at(k);
      }
      if (i == j) {
        if (sum <= 1e-12 * lmax) {
          throw NetlistError(name + ": 'l' must be positive definite");
        }
        ch.at(i).at(j) = std::sqrt(sum);
      } else {
        ch.at(i).at(j) = sum / ch.at(j).at(j);
      }
    }
  }
  element_names_.insert(name);
  coupled_inductors_.push_back(CoupledInductor{
      .name = std::move(name), .from = std::move(from), .to = std::move(to), .l = std::move(l)});
}

void Netlist::add_genrou(std::string name, std::array<NodeId, 3> abc, GenrouParams p,
                         std::complex<double> s_pf, double sys_base_mva,
                         std::optional<std::complex<double>> v_pf_pu) {
  check_name(name);
  check_phase_nodes(abc, name);
  devices::check_genrou_params(p, sys_base_mva, name);
  check_power_flow_point(s_pf, v_pf_pu, name);
  element_names_.insert(name);
  genrou_machines_.push_back(GenrouMachine{.name = std::move(name),
                                           .nodes = abc,
                                           .p = p,
                                           .s_init_pu_sys = s_pf,
                                           .sys_base_mva = sys_base_mva,
                                           .v_init_pu = v_pf_pu});
}

void Netlist::add_zip_load(std::string name, std::array<NodeId, 3> abc, ZipLoadParams p) {
  check_name(name);
  check_phase_nodes(abc, name);
  check_positive_finite(p.base_mva, name, "base_mva");
  check_positive_finite(p.vbase_kv, name, "vbase_kv");
  check_positive_finite(p.f_hz, name, "f_hz");
  check_positive_finite(p.v_pf_pu, name, "v_pf_pu");
  if (!util::is_positive_finite(p.v_break) || p.v_break > 1.0) {
    throw NetlistError(name + ": v_break must be finite and in (0, 1]");
  }
  const std::array<std::pair<double, std::string_view>, 8> finite = {{
      {p.p0_pu, "p0_pu"},
      {p.q0_pu, "q0_pu"},
      {p.pz, "pz"},
      {p.pi, "pi"},
      {p.pp, "pp"},
      {p.qz, "qz"},
      {p.qi, "qi"},
      {p.qp, "qp"},
  }};
  for (const auto& [value, what] : finite) {
    if (!std::isfinite(value)) {
      throw NetlistError(name + ": " + std::string(what) + " must be finite");
    }
  }
  element_names_.insert(name);
  zip_loads_.push_back(ZipLoad{.name = std::move(name), .nodes = abc, .p = p});
}

std::size_t Netlist::genrou_index(std::string_view machine, std::string_view role) const {
  const auto it = std::ranges::find_if(genrou_machines_,
                                       [&](const GenrouMachine& g) { return g.name == machine; });
  if (it == genrou_machines_.end()) {
    throw NetlistError(std::string(role) + " for machine '" + std::string(machine) +
                       "': no GENROU machine of that name (add the machine first)");
  }
  return static_cast<std::size_t>(it - genrou_machines_.begin());
}

namespace {

/// Every value finite; `limits` may also be +-infinity (not NaN).
void check_control_values(const std::string& owner,
                          std::initializer_list<std::pair<double, std::string_view>> values,
                          std::initializer_list<std::pair<double, std::string_view>> limits) {
  for (const auto& [value, what] : values) {
    if (!std::isfinite(value)) {
      throw NetlistError(owner + ": " + std::string(what) + " must be finite");
    }
  }
  for (const auto& [value, what] : limits) {
    if (std::isnan(value)) {
      throw NetlistError(owner + ": " + std::string(what) + " must not be NaN");
    }
  }
}

/// Runs a control model's constructor on `args` for its validation,
/// prefixing the owner to any NetlistError it throws.
template <class Model, class... Args>
void check_control_model(const std::string& owner, const Args&... args) {
  try {
    [[maybe_unused]] const Model m(args...);
  } catch (const NetlistError& e) {
    throw NetlistError(owner + ": " + e.what());
  }
}

/// The inverter's block constructors validate its parameters; each error
/// carries the inverter's name.
void check_wecc_models(const std::string& owner, const control::WeccIbrParams& p) {
  check_control_model<control::RegcA>(owner, p.regc);
  if (p.reec_d) {
    check_control_model<control::ReecD>(owner, p.reec, *p.reec_d);
  } else {
    check_control_model<control::ReecB>(owner, p.reec);
  }
  if (p.repc) {
    check_control_model<control::RepcA>(owner, *p.repc);
  }
  check_control_model<control::Pll>(owner, p.pll, p.f_hz);
}

template <class Rec>
bool has_machine(const std::vector<Rec>& recs, std::string_view machine) {
  return std::ranges::any_of(recs, [&](const Rec& r) { return r.machine == machine; });
}

}  // namespace

void Netlist::add_sexs(std::string machine, control::SexsParams p) {
  (void)genrou_index(machine, "SEXS exciter");
  const std::string owner = "SEXS exciter of " + machine;
  if (has_machine(sexs_exciters_, machine)) {
    throw NetlistError(owner + ": the machine already has an exciter");
  }
  // Sexs::Sexs checks every field by name (finite, K > 0, TR >= 0).
  check_control_model<control::Sexs>(owner, p);
  sexs_exciters_.push_back(SexsExciter{.machine = std::move(machine), .p = p});
}

bool Netlist::has_governor(std::string_view machine) const {
  return has_machine(gast_governors_, machine) || has_machine(tgov1_governors_, machine) ||
         has_machine(hygov_governors_, machine);
}

void Netlist::add_gast(std::string machine, control::GastParams p) {
  (void)genrou_index(machine, "GAST governor");
  const std::string owner = "GAST governor of " + machine;
  if (has_governor(machine)) {
    throw NetlistError(owner + ": the machine already has a governor");
  }
  check_control_values(owner,
                       {{p.r, "R"},
                        {p.t1, "T1"},
                        {p.t2, "T2"},
                        {p.t3, "T3"},
                        {p.at, "AT"},
                        {p.kt, "KT"},
                        {p.dturb, "DTURB"}},
                       {{p.vmin, "VMIN"}, {p.vmax, "VMAX"}});
  check_control_model<control::Gast>(owner, p);
  gast_governors_.push_back(GastGovernor{.machine = std::move(machine), .p = p});
}

void Netlist::add_tgov1(std::string machine, control::Tgov1Params p) {
  (void)genrou_index(machine, "TGOV1 governor");
  const std::string owner = "TGOV1 governor of " + machine;
  if (has_governor(machine)) {
    throw NetlistError(owner + ": the machine already has a governor");
  }
  check_control_values(owner, {{p.r, "R"}, {p.t1, "T1"}, {p.t2, "T2"}, {p.t3, "T3"}, {p.dt, "DT"}},
                       {{p.vmin, "VMIN"}, {p.vmax, "VMAX"}});
  if (!util::is_nonnegative_finite(p.vmin_tol_pu)) {
    throw NetlistError(
        std::format("{}: the initial tolerance below VMIN must be finite and >= 0, got {}", owner,
                    p.vmin_tol_pu));
  }
  check_control_model<control::Tgov1>(owner, p);
  tgov1_governors_.push_back(Tgov1Governor{.machine = std::move(machine), .p = p});
}

void Netlist::add_hygov(std::string machine, control::HygovParams p) {
  (void)genrou_index(machine, "HYGOV governor");
  const std::string owner = "HYGOV governor of " + machine;
  if (has_governor(machine)) {
    throw NetlistError(owner + ": the machine already has a governor");
  }
  check_control_values(owner,
                       {{p.r_perm, "R"},
                        {p.r_temp, "r"},
                        {p.tr, "Tr"},
                        {p.tf, "Tf"},
                        {p.tg, "Tg"},
                        {p.velm, "VELM"},
                        {p.gmax, "GMAX"},
                        {p.gmin, "GMIN"},
                        {p.tw, "TW"},
                        {p.at, "At"},
                        {p.dturb, "Dturb"},
                        {p.qnl, "qNL"}},
                       {});
  check_control_model<control::Hygov>(owner, p);
  hygov_governors_.push_back(HygovGovernor{.machine = std::move(machine), .p = p});
}

void Netlist::add_ieeest(std::string machine, control::IeeestParams p) {
  (void)genrou_index(machine, "IEEEST stabiliser");
  const std::string owner = "IEEEST stabiliser of " + machine;
  if (has_machine(ieeest_stabilisers_, machine)) {
    throw NetlistError(owner + ": the machine already has a stabiliser");
  }
  if (!has_machine(sexs_exciters_, machine)) {
    throw NetlistError(owner +
                       ": the machine has no exciter (its output enters the SEXS voltage error; "
                       "add the exciter first)");
  }
  check_control_values(owner,
                       {{p.a1, "A1"},
                        {p.a2, "A2"},
                        {p.a3, "A3"},
                        {p.a4, "A4"},
                        {p.a5, "A5"},
                        {p.a6, "A6"},
                        {p.t1, "T1"},
                        {p.t2, "T2"},
                        {p.t3, "T3"},
                        {p.t4, "T4"},
                        {p.t5, "T5"},
                        {p.t6, "T6"},
                        {p.ks, "KS"},
                        {p.vcu, "VCU"},
                        {p.vcl, "VCL"}},
                       {{p.lsmin, "LSMIN"}, {p.lsmax, "LSMAX"}});
  check_control_model<control::Ieeest>(owner, p);
  ieeest_stabilisers_.push_back(IeeestStabiliser{.machine = std::move(machine), .p = p});
}

void Netlist::add_wecc_ibr(std::string name, std::array<NodeId, 3> abc, control::WeccIbrParams p,
                           std::complex<double> s_pf, double sys_base_mva,
                           std::optional<std::complex<double>> v_pf_pu) {
  check_name(name);
  check_phase_nodes(abc, name);
  check_rating(name, p.mbase_mva, p.vbase_kv, p.f_hz, sys_base_mva);
  check_power_flow_point(s_pf, v_pf_pu, name);
  check_wecc_models(name, p);
  control::check_wecc_chain(p, name);
  element_names_.insert(name);
  wecc_ibrs_.push_back(WeccIbr{.name = std::move(name),
                               .nodes = abc,
                               .p = std::move(p),
                               .s_init_pu_sys = s_pf,
                               .sys_base_mva = sys_base_mva,
                               .v_init_pu = v_pf_pu});
}

void Netlist::add_gfl_avg(std::string name, std::array<NodeId, 3> abc, control::GflParams p,
                          GflAvgRating rating, std::complex<double> s_pf, double sys_base_mva,
                          std::optional<std::complex<double>> v_pf_pu) {
  check_name(name);
  check_phase_nodes(abc, name);
  check_rating(name, rating.mbase_mva, rating.vbase_kv, rating.f_hz, sys_base_mva);
  check_power_flow_point(s_pf, v_pf_pu, name);
  control::check_gfl_params(p, name);
  element_names_.insert(name);
  gfl_avgs_.push_back(GflAvg{.name = std::move(name),
                             .nodes = abc,
                             .p = std::move(p),
                             .rating = rating,
                             .s_init_pu_sys = s_pf,
                             .sys_base_mva = sys_base_mva,
                             .v_init_pu = v_pf_pu});
}

namespace {

bool relayed(const std::vector<RelayedDevice>& list, std::string_view device) {
  return std::ranges::any_of(list, [&](const RelayedDevice& r) { return r.device == device; });
}

}  // namespace

void Netlist::check_trip(const std::string& device, const std::optional<double>& trip_time,
                         double t) const {
  if (trip_time) {
    throw NetlistError(device + ": the device already has a trip time");
  }
  if (relayed(relayed_devices_, device)) {
    throw NetlistError(device +
                       ": the device is relayed (a scheduled toggle of its breaker would reclose "
                       "a breaker the relay opened)");
  }
  if (!util::is_nonnegative_finite(t)) {
    throw NetlistError(device + ": trip time must be finite and nonnegative");
  }
}

void Netlist::trip_genrou(std::string_view machine, double t) {
  GenrouMachine& g = genrou_machines_.at(genrou_index(machine, "trip"));
  check_trip(g.name, g.trip_time, t);
  g.trip_time = t;
}

void Netlist::trip_wecc_ibr(std::string_view inverter, double t) {
  const auto it = std::ranges::find(wecc_ibrs_, inverter, &WeccIbr::name);
  if (it == wecc_ibrs_.end()) {
    throw NetlistError("trip for inverter '" + std::string(inverter) +
                       "': no WECC inverter of that name (add the inverter first)");
  }
  check_trip(it->name, it->trip_time, t);
  it->trip_time = t;
}

void Netlist::pin_wecc_ibr_cover(std::string_view inverter, bool on_cover) {
  const auto it = std::ranges::find(wecc_ibrs_, inverter, &WeccIbr::name);
  if (it == wecc_ibrs_.end()) {
    throw NetlistError("cover pin for inverter '" + std::string(inverter) +
                       "': no WECC inverter of that name");
  }
  if (it->cover_pin) {
    throw NetlistError("cover pin for inverter '" + std::string(inverter) + "': pinned already");
  }
  it->cover_pin = on_cover;
}

void Netlist::trip_gfl_avg(std::string_view inverter, double t) {
  const auto it = std::ranges::find(gfl_avgs_, inverter, &GflAvg::name);
  if (it == gfl_avgs_.end()) {
    throw NetlistError("trip for inverter '" + std::string(inverter) +
                       "': no GFL-AVG inverter of that name (add the inverter first)");
  }
  check_trip(it->name, it->trip_time, t);
  for (std::size_t k = 0; k < it->nodes.size(); ++k) {
    const NodeId node = it->nodes.at(k);
    const bool opens = std::ranges::any_of(switches_, [&](const Switch& sw) {
      return (sw.a == node || sw.b == node) && sw.initially_closed &&
             std::ranges::find(sw.toggle_times, t) != sw.toggle_times.end();
    });
    if (!opens) {
      throw NetlistError(std::format(
          "{}: a trip at t = {} s needs a breaker that opens then at the inverter's phase-{} "
          "node: the inverter keeps its stamp after the trip, which only an open breaker takes "
          "out of the network (src/devices/gfl_avg.hpp)",
          it->name, t, "abc"[k]));
    }
  }
  it->trip_time = t;
}

void Netlist::check_relay_breaker(const std::string& device, const std::string& name,
                                  std::size_t phase, NodeId node) const {
  const auto sw = std::ranges::find(switches_, name, &Switch::name);
  if (sw == switches_.end()) {
    throw NetlistError(device + ": relay breaker switch '" + name + "': no switch of that name");
  }
  if (sw->a != node && sw->b != node) {
    throw NetlistError(device + ": relay breaker switch '" + name +
                       "' does not end at the device's phase-" + std::string(1, "abc"[phase]) +
                       " node, so it is not the device's breaker");
  }
  if (!sw->initially_closed || !sw->toggle_times.empty()) {
    throw NetlistError(device + ": relay breaker switch '" + name +
                       "' must start closed with no toggle times (the relay opens it once)");
  }
  for (const RelayedDevice& r : relayed_devices_) {
    if (std::ranges::find(r.breaker, name) != r.breaker.end()) {
      throw NetlistError(device + ": relay breaker switch '" + name +
                         "' is already the breaker of relayed device '" + r.device + "'");
    }
  }
}

Netlist::RelayTerminal Netlist::relay_terminal(const std::string& device) const {
  if (const auto g = std::ranges::find(genrou_machines_, device, &GenrouMachine::name);
      g != genrou_machines_.end()) {
    return {.trip_time = g->trip_time, .nodes = g->nodes};
  }
  if (const auto w = std::ranges::find(wecc_ibrs_, device, &WeccIbr::name); w != wecc_ibrs_.end()) {
    return {.trip_time = w->trip_time, .nodes = w->nodes};
  }
  if (const auto g = std::ranges::find(gfl_avgs_, device, &GflAvg::name); g != gfl_avgs_.end()) {
    return {.trip_time = g->trip_time, .nodes = g->nodes};
  }
  throw NetlistError("relay for device '" + device +
                     "': no GENROU machine, WECC inverter or GFL-AVG inverter of that name (add "
                     "the device first)");
}

void Netlist::add_relayed_device(std::string device, std::array<std::string, 3> breaker) {
  const RelayTerminal terminal = relay_terminal(device);
  if (terminal.trip_time) {
    throw NetlistError(device +
                       ": the device has a trip time, so its relay is refused (a scheduled toggle "
                       "of its breaker would reclose a breaker the relay opened)");
  }
  if (relayed(relayed_devices_, device)) {
    throw NetlistError(device + ": already relayed (one relay per device)");
  }
  for (std::size_t i = 0; i < breaker.size(); ++i) {
    check_relay_breaker(device, breaker.at(i), i, terminal.nodes.at(i));
    for (std::size_t j = 0; j < i; ++j) {
      if (breaker.at(j) == breaker.at(i)) {
        throw NetlistError(device + ": relay breaker switch '" + breaker.at(i) + "' named twice");
      }
    }
  }
  relayed_devices_.push_back({.device = std::move(device), .breaker = std::move(breaker)});
}

std::vector<std::pair<std::string, std::string>> Netlist::checked_imports(
    const std::string& owner, const std::vector<ExternalImport>& imports) const {
  std::vector<std::pair<std::string, std::string>> keys;
  for (const ExternalImport& in : imports) {
    if (in.signal != "efd" && in.signal != "pm") {
      throw NetlistError(owner + ": signal '" + in.signal + "' cannot be imported (efd or pm)");
    }
    static_cast<void>(genrou_index(in.machine, owner + " import"));
    std::pair<std::string, std::string> key(in.machine, in.signal);
    if (std::ranges::find(imported_, key) != imported_.end() ||
        std::ranges::find(keys, key) != keys.end()) {
      throw NetlistError(owner + ": " + in.signal + "(" + in.machine + ") is imported twice");
    }
    keys.push_back(std::move(key));
  }
  return keys;
}

void Netlist::add_external_io(ExternalIo e) {
  if (e.name.empty()) {
    throw NetlistError("external: the name must not be empty");
  }
  const std::string owner = "external '" + e.name + "'";
  if (std::ranges::any_of(external_ios_, [&](const ExternalIo& x) { return x.name == e.name; })) {
    throw NetlistError(owner + ": defined twice");
  }
  if (e.exports.empty() || e.exports.size() >= kMaxExternalSignals) {
    throw NetlistError(owner + ": needs 1 to " + std::to_string(kMaxExternalSignals - 1) +
                       " exports, got " + std::to_string(e.exports.size()));
  }
  if (e.imports.size() > kMaxExternalSignals) {
    throw NetlistError(owner + ": has more than " + std::to_string(kMaxExternalSignals) +
                       " imports");
  }
  // Every check first, then the records: a throw leaves the Netlist
  // unchanged.
  const auto keys = checked_imports(owner, e.imports);
  imported_.insert(imported_.end(), keys.begin(), keys.end());
  external_ios_.push_back(std::move(e));
}

// `name` matches the by-value signature shared by every add_* method (see
// netlist.hpp); unlike the others it is never stored verbatim (only as a
// prefix for generated sub-element and node names), so it is never moved
// from here.
// NOLINTNEXTLINE(performance-unnecessary-value-param)
void Netlist::add_pi_line(std::string name, NodeId a, NodeId b, double r_per_m, double l_per_m,
                          double c_per_m, double length_m, int sections) {
  if (name.empty()) {
    throw NetlistError(": element name must not be empty");
  }
  check_node(a, name, "node a");
  check_node(b, name, "node b");
  check_distinct(a, b, name, "terminals");
  check_nonnegative_finite(r_per_m, name, "r_per_m");
  check_positive_finite(l_per_m, name, "l_per_m");
  check_positive_finite(c_per_m, name, "c_per_m");
  check_positive_finite(length_m, name, "length_m");
  if (sections < 1) {
    throw NetlistError(name + ": sections must be at least 1");
  }

  const auto section_count = static_cast<std::size_t>(sections);
  const double r_section = r_per_m * length_m / sections;
  const double l_section = l_per_m * length_m / sections;
  const double c_half = c_per_m * length_m / sections / 2.0;

  std::vector<NodeId> junctions(section_count + 1);
  junctions.front() = a;
  junctions.back() = b;
  for (int k = 1; k < sections; ++k) {
    junctions.at(static_cast<std::size_t>(k)) = node(name + ".n" + std::to_string(k));
  }

  for (int k = 0; k < sections; ++k) {
    const std::string prefix = name + ".s" + std::to_string(k);
    const NodeId j0 = junctions.at(static_cast<std::size_t>(k));
    const NodeId j1 = junctions.at(static_cast<std::size_t>(k) + 1);
    if (r_section > 0.0) {
      const NodeId mid = node(prefix + ".m");
      add_resistor(prefix + ".r", j0, mid, r_section);
      add_inductor(prefix + ".l", mid, j1, l_section);
    } else {  // lossless: no series resistor, so no R-L mid node
      add_inductor(prefix + ".l", j0, j1, l_section);
    }
    add_capacitor(prefix + ".ca", j0, ground, c_half);
    add_capacitor(prefix + ".cb", j1, ground, c_half);
  }
}

const std::vector<Resistor>& Netlist::resistors() const {
  return resistors_;
}

const std::vector<Inductor>& Netlist::inductors() const {
  return inductors_;
}

const std::vector<Capacitor>& Netlist::capacitors() const {
  return capacitors_;
}

const std::vector<VoltageSource>& Netlist::voltage_sources() const {
  return voltage_sources_;
}

const std::vector<CurrentSource>& Netlist::current_sources() const {
  return current_sources_;
}

const std::vector<Switch>& Netlist::switches() const {
  return switches_;
}

const std::vector<Line>& Netlist::lines() const {
  return lines_;
}

const std::vector<Transformer>& Netlist::transformers() const {
  return transformers_;
}

const std::vector<CoupledInductor>& Netlist::coupled_inductors() const {
  return coupled_inductors_;
}

const std::vector<GenrouMachine>& Netlist::genrou_machines() const {
  return genrou_machines_;
}

const std::vector<ZipLoad>& Netlist::zip_loads() const {
  return zip_loads_;
}

const std::vector<WeccIbr>& Netlist::wecc_ibrs() const {
  return wecc_ibrs_;
}

const std::vector<GflAvg>& Netlist::gfl_avgs() const {
  return gfl_avgs_;
}

const std::vector<SexsExciter>& Netlist::sexs_exciters() const {
  return sexs_exciters_;
}

const std::vector<GastGovernor>& Netlist::gast_governors() const {
  return gast_governors_;
}

const std::vector<Tgov1Governor>& Netlist::tgov1_governors() const {
  return tgov1_governors_;
}

const std::vector<HygovGovernor>& Netlist::hygov_governors() const {
  return hygov_governors_;
}

const std::vector<IeeestStabiliser>& Netlist::ieeest_stabilisers() const {
  return ieeest_stabilisers_;
}

const std::vector<ExternalIo>& Netlist::external_ios() const {
  return external_ios_;
}

const std::vector<RelayedDevice>& Netlist::relayed_devices() const {
  return relayed_devices_;
}

bool Netlist::has_element(std::string_view name) const {
  return element_names_.contains(std::string(name));
}

}  // namespace dommel
