#include "dommel/build/three_phase.hpp"
#include "dommel/build/tile.hpp"
#include "dommel/control/params.hpp"
#include "dommel/cyber/params.hpp"
#include "dommel/errors.hpp"
#include "dommel/grid/case.hpp"
#include "dommel/grid/dynamics.hpp"
#include "dommel/io/grid_case.hpp"
#include "dommel/io/matpower.hpp"
#include "dommel/io/psse_raw.hpp"
#include "dommel/netlist.hpp"
#include "dommel/pf/power_flow.hpp"
#include "dommel/protection/params.hpp"
#include "dommel/rms/simulator.hpp"
#include "dommel/rt/config.hpp"
#include "dommel/stl/params.hpp"

#include "control/gfl_checks.hpp"
#include "cyber/injector.hpp"
#include "emt/grid_time.hpp"
#include "io/capped_file.hpp"
#include "io/gfl_toml.hpp"
#include "io/perturbation_toml.hpp"
#include "io/relay_toml.hpp"
#include "io/rt_choices.hpp"
#include "io/rt_transport.hpp"
#include "io/simulation_toml.hpp"
#include "io/specification_toml.hpp"
#include "io/tiling_toml.hpp"
#include "io/toml_fields.hpp"
#include "protection/relay.hpp"
#include "stl/monitor.hpp"
#include "util/finite_checks.hpp"
#include <toml++/toml.hpp>

#include <algorithm>
#include <array>
#include <climits>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <format>
#include <iterator>
#include <map>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

namespace dommel::io {

namespace {

using detail::fail;
using detail::Fields;
using detail::format_error;
using detail::kModes;
using detail::kPolicies;
using detail::kSchedulings;
using detail::kWaits;
using detail::name_char;

// ---------------------------------------------------------------------------
// dynamics.toml
// ---------------------------------------------------------------------------

using MachineKey = std::pair<int, std::string>;

/// The `[[<key>]]` array's tables, each checked to be a table.
std::vector<const toml::table*> record_tables(Fields& top, std::string_view key,
                                              std::string_view source_name) {
  std::vector<const toml::table*> out;
  if (const auto* arr = top.array_opt(key)) {
    for (auto&& item : *arr) {
      const auto* t = item.as_table();
      if (t == nullptr) {
        fail(item, source_name,
             std::string(key) + ": must be a table (use [[" + std::string(key) + "]])");
      }
      out.push_back(t);
    }
  }
  return out;
}

/// Reads `model`, `bus` and `id`; checks the model is one of `models`.
struct RecordHead {
  std::string model;
  MachineKey key;
};

RecordHead read_head(Fields& f, const toml::table& t, std::string_view source_name,
                     std::string_view role, std::initializer_list<std::string_view> models) {
  RecordHead h;
  h.model = f.string("model");
  // Read bus/id before validating the model, so an unknown-model error can
  // still name the bus and id (rather than a validation failure that
  // leaves those fields unread).
  h.key.first = f.integer("bus");
  h.key.second = f.string("id");
  f.set_context(std::string(role) + " " + h.model + " at bus " + std::to_string(h.key.first) +
                " id '" + h.key.second + "'");
  if (std::ranges::find(models, std::string_view(h.model)) == models.end()) {
    std::string known;
    for (const auto m : models) {
      known += known.empty() ? "" : ", ";
      known += m;
    }
    fail(*t.get("model"), source_name,
         std::string(role) + " at bus " + std::to_string(h.key.first) + " id '" + h.key.second +
             "': unknown model '" + h.model + "' (supported: " + known + ")");
  }
  return h;
}

/// Records `key` for `role`, failing on a duplicate.
void claim(std::map<MachineKey, const toml::table*>& seen, const MachineKey& key,
           const toml::table& t, std::string_view source_name, std::string_view role) {
  if (!seen.emplace(key, &t).second) {
    fail(t, source_name,
         std::string(role) + " at bus " + std::to_string(key.first) + " id '" + key.second +
             "': a second " + std::string(role) + " record for this machine");
  }
}

/// The parameters of a governor record of `model` (one read_head accepted):
/// PSS/E's keys, case-sensitive (HYGOV's R and r are two keys). A model with
/// no branch here fails at the record's `model` key, so a name added to
/// read_head's list without a reader is never read with another model's
/// keys.
control::GovernorParams read_governor_params(Fields& f, const toml::table& t,
                                             std::string_view source_name, std::string_view model) {
  if (model == "GAST") {
    return control::GastParams{.r = f.number("R"),
                               .t1 = f.number("T1"),
                               .t2 = f.number("T2"),
                               .t3 = f.number("T3"),
                               .at = f.number("AT"),
                               .kt = f.number("KT"),
                               .vmax = f.number("VMAX"),
                               .vmin = f.number("VMIN"),
                               .dturb = f.number("DTURB")};
  }
  if (model == "TGOV1") {
    return control::Tgov1Params{.r = f.number("R"),
                                .t1 = f.number("T1"),
                                .vmax = f.number("VMAX"),
                                .vmin = f.number("VMIN"),
                                .t2 = f.number("T2"),
                                .t3 = f.number("T3"),
                                .dt = f.number("DT")};
  }
  if (model == "HYGOV") {
    return control::HygovParams{.r_perm = f.number("R"),
                                .r_temp = f.number("r"),
                                .tr = f.number("Tr"),
                                .tf = f.number("Tf"),
                                .tg = f.number("Tg"),
                                .velm = f.number("VELM"),
                                .gmax = f.number("GMAX"),
                                .gmin = f.number("GMIN"),
                                .tw = f.number("TW"),
                                .at = f.number("At"),
                                .dturb = f.number("Dturb"),
                                .qnl = f.number("qNL")};
  }
  fail(*t.get("model"), source_name,
       "governor model '" + std::string(model) + "' has no parameter reader");
}

/// A flag: the integer 0 or 1.
bool read_flag(Fields& f, const toml::table& t, std::string_view key,
               std::string_view source_name) {
  const std::int64_t v = f.integer64(key);
  if (v != 0 && v != 1) {
    fail(*t.get(key), source_name, std::string(key) + " must be 0 or 1, got " + std::to_string(v));
  }
  return v == 1;
}

control::RegcAParams read_regc_a(const toml::table& t, std::string_view source_name) {
  Fields f(t, source_name, "regc_a");
  control::RegcAParams p;
  p.lvplsw = read_flag(f, t, "Lvplsw", source_name);
  p.tg = f.number("Tg");
  p.rrpwr = f.number("Rrpwr");
  p.brkpt = f.number("Brkpt");
  p.zerox = f.number("Zerox");
  p.lvpl1 = f.number("Lvpl1");
  p.volim = f.number("Volim");
  p.lvpnt1 = f.number("Lvpnt1");
  p.lvpnt0 = f.number("Lvpnt0");
  p.iolim = f.number("Iolim");
  p.tfltr = f.number("Tfltr");
  p.khv = f.number("Khv");
  p.iqrmax = f.number("Iqrmax");
  p.iqrmin = f.number("Iqrmin");
  p.accel = f.number("Accel");
  f.finish();
  return p;
}

/// The REEC_B keys, which REEC_D shares (a converted
/// record is a table rename plus the added keys).
control::ReecBParams read_reec_shared(Fields& f, const toml::table& t,
                                      std::string_view source_name) {
  control::ReecBParams p;
  p.pfflag = read_flag(f, t, "PFFLAG", source_name);
  p.vflag = read_flag(f, t, "VFLAG", source_name);
  p.qflag = read_flag(f, t, "QFLAG", source_name);
  p.pqflag = read_flag(f, t, "PQFLAG", source_name);
  p.vdip = f.number("Vdip");
  p.vup = f.number("Vup");
  p.trv = f.number("Trv");
  p.dbd1 = f.number("dbd1");
  p.dbd2 = f.number("dbd2");
  p.kqv = f.number("Kqv");
  p.iqhl = f.number("Iqhl");
  p.iqll = f.number("Iqll");
  p.vref0 = f.number("Vref0");
  p.tp = f.number("Tp");
  p.qmax = f.number("Qmax");
  p.qmin = f.number("Qmin");
  p.vmax = f.number("Vmax");
  p.vmin = f.number("Vmin");
  p.kqp = f.number("Kqp");
  p.kqi = f.number("Kqi");
  p.kvp = f.number("Kvp");
  p.kvi = f.number("Kvi");
  p.tiq = f.number("Tiq");
  p.dpmax = f.number("dPmax");
  p.dpmin = f.number("dPmin");
  p.pmax = f.number("Pmax");
  p.pmin = f.number("Pmin");
  p.imax = f.number("Imax");
  p.tpord = f.number("Tpord");
  return p;
}

control::ReecBParams read_reec_b(const toml::table& t, std::string_view source_name) {
  Fields f(t, source_name, "reec_b");
  control::ReecBParams p = read_reec_shared(f, t, source_name);
  f.finish();
  return p;
}

/// An optional VDL table, an array of [v, i]
/// pairs; its order and size are control::ReecD's checks.
std::optional<control::VdlCurve> read_vdl(Fields& f, std::string_view key,
                                          std::string_view source_name) {
  const toml::array* a = f.array_opt(key);
  if (a == nullptr) {
    return std::nullopt;  // an absent table is no bound
  }
  if (a->size() > control::kVdlMaxPoints) {
    fail(*a, source_name,
         std::format("{} has {} points; at most {}", key, a->size(), control::kVdlMaxPoints));
  }
  control::VdlCurve c;
  for (const toml::node& n : *a) {
    const toml::array* pair = n.as_array();
    const bool is_pair = pair != nullptr && pair->size() == 2;
    const std::optional<double> v = is_pair ? (*pair)[0].value<double>() : std::optional<double>{};
    const std::optional<double> i = is_pair ? (*pair)[1].value<double>() : std::optional<double>{};
    if (!v || !i) {
      fail(n, source_name,
           std::format("{} point {} must be a pair [v, i] of numbers", key, c.size + 1));
    }
    c.points.at(c.size++) = {*v, *i};
  }
  return c;
}

struct ReecDRecord {
  control::ReecBParams shared;
  control::ReecDParams added;
};

ReecDRecord read_reec_d(const toml::table& t, std::string_view source_name) {
  Fields f(t, source_name, "reec_d");
  ReecDRecord r{.shared = read_reec_shared(f, t, source_name), .added = {}};
  control::ReecDParams& d = r.added;
  if (read_flag(f, t, "Pflag", source_name)) {
    fail(*t.get("Pflag"), source_name,
         "Pflag = 1 multiplies Pref by the generator speed, which no Dommel model supplies "
         "to an inverter");
  }
  d.vcmpflag = read_flag(f, t, "Vcmpflag", source_name);
  d.rc = f.number("Rc");
  d.xc = f.number("Xc");
  d.tr1 = f.number("Tr1");
  d.kc = f.number("Kc");
  d.ke = f.number("Ke");
  d.vref1 = f.number("Vref1");
  d.iqfrz = f.number("Iqfrz");
  d.thld = f.number("Thld");
  d.thld2 = f.number("Thld2");
  d.vblkl = f.number("Vblkl");
  d.vblkh = f.number("Vblkh");
  d.tblk_delay = f.number("Tblkdelay");
  d.vdlq = read_vdl(f, "VDLq", source_name);
  d.vdlp = read_vdl(f, "VDLp", source_name);
  f.finish();
  return r;
}

control::RepcAParams read_repc_a(const toml::table& t, std::string_view source_name) {
  Fields f(t, source_name, "repc_a");
  control::RepcAParams p;
  p.refflag = read_flag(f, t, "RefFlag", source_name);
  p.vcompflag = read_flag(f, t, "VcompFlag", source_name);
  p.fflag = read_flag(f, t, "Fflag", source_name);
  p.tfltr = f.number("Tfltr");
  p.kp = f.number("Kp");
  p.ki = f.number("Ki");
  p.tft = f.number("Tft");
  p.tfv = f.number("Tfv");
  p.vfrz = f.number("Vfrz");
  p.rc = f.number("Rc");
  p.xc = f.number("Xc");
  p.kc = f.number("Kc");
  p.emax = f.number("emax");
  p.emin = f.number("emin");
  p.dbd1 = f.number("dbd1");
  p.dbd2 = f.number("dbd2");
  p.qmax = f.number("Qmax");
  p.qmin = f.number("Qmin");
  p.kpg = f.number("Kpg");
  p.kig = f.number("Kig");
  p.tp = f.number("Tp");
  p.fdbd1 = f.number("fdbd1");
  p.fdbd2 = f.number("fdbd2");
  p.femax = f.number("femax");
  p.femin = f.number("femin");
  p.pmax = f.number("Pmax");
  p.pmin = f.number("Pmin");
  p.tlag = f.number("Tlag");
  p.ddn = f.number("Ddn");
  p.dup = f.number("Dup");
  f.finish();
  return p;
}

grid::IbrDynamics read_ibr(const toml::table& t, std::string_view source_name) {
  Fields f(t, source_name, "ibr");
  grid::IbrDynamics r;
  r.bus = f.integer("bus");
  r.id = f.string("id");
  f.set_context("ibr at bus " + std::to_string(r.bus) + " id '" + r.id + "'");
  r.mbase = f.number_opt("mbase");
  r.tvm = f.number_opt("tvm");
  r.regc = read_regc_a(f.table("regc_a"), source_name);
  const toml::table* reec_b = f.table_opt("reec_b");
  const toml::table* reec_d = f.table_opt("reec_d");
  if ((reec_b == nullptr) == (reec_d == nullptr)) {
    fail(t, source_name,
         std::format("ibr at bus {} id '{}': {} of [ibr.reec_b] and [ibr.reec_d]; exactly one "
                     "is required (the electrical controls are REEC_B or REEC_D)",
                     r.bus, r.id, reec_b == nullptr ? "neither" : "both"));
  }
  if (reec_b != nullptr) {
    r.reec = read_reec_b(*reec_b, source_name);
  } else {
    ReecDRecord d = read_reec_d(*reec_d, source_name);
    r.reec = d.shared;
    r.reec_d = d.added;
  }
  if (const toml::table* repc = f.table_opt("repc_a")) {
    r.repc = read_repc_a(*repc, source_name);
  }
  r.pll = detail::read_pll(f.table("pll"), source_name);
  f.finish();
  return r;
}

/// The [[ibr]] records; a key that also has a [[machine]] record, or a
/// second [[ibr]] record, is an error at that record.
std::vector<grid::IbrDynamics> read_ibrs(Fields& top, std::string_view source_name,
                                         const std::map<MachineKey, const toml::table*>& machines) {
  std::vector<grid::IbrDynamics> out;
  std::map<MachineKey, const toml::table*> seen;
  for (const toml::table* t : record_tables(top, "ibr", source_name)) {
    grid::IbrDynamics r = read_ibr(*t, source_name);
    const MachineKey key{r.bus, r.id};
    if (machines.contains(key)) {
      fail(*t, source_name,
           "bus " + std::to_string(r.bus) + " id '" + r.id +
               "': both a [[machine]] and an [[ibr]] record (a generator is one or the other)");
    }
    claim(seen, key, *t, source_name, "ibr");
    out.push_back(std::move(r));
  }
  return out;
}

/// The [[ibr_gfl]] records (detail::read_gfl); a key that also has a
/// [[machine]] or an [[ibr]] record, or a second [[ibr_gfl]] record, is an
/// error at that record.
std::vector<grid::GflDynamics> read_gfls(Fields& top, std::string_view source_name,
                                         const std::map<MachineKey, const toml::table*>& machines,
                                         const std::vector<grid::IbrDynamics>& ibrs) {
  std::vector<grid::GflDynamics> out;
  std::map<MachineKey, const toml::table*> seen;
  for (const toml::table* t : record_tables(top, "ibr_gfl", source_name)) {
    grid::GflDynamics r = detail::read_gfl(*t, source_name);
    const MachineKey key{r.bus, r.id};
    const bool is_ibr = std::ranges::any_of(
        ibrs, [&](const grid::IbrDynamics& o) { return o.bus == r.bus && o.id == r.id; });
    if (machines.contains(key) || is_ibr) {
      fail(*t, source_name,
           "bus " + std::to_string(r.bus) + " id '" + r.id + "': both a [[" +
               (is_ibr ? "ibr" : "machine") +
               "]] and an [[ibr_gfl]] record (a generator is one or the other)");
    }
    claim(seen, key, *t, source_name, "ibr_gfl");
    out.push_back(std::move(r));
  }
  return out;
}

grid::Dynamics build_dynamics(const toml::table& doc, std::string_view source_name) {
  grid::Dynamics d;
  Fields top(doc, source_name, "dynamics");
  std::map<MachineKey, const toml::table*> machines, exciters, governors, stabilisers;

  for (const toml::table* t : record_tables(top, "machine", source_name)) {
    Fields f(*t, source_name, "machine");
    const RecordHead h = read_head(f, *t, source_name, "machine", {"GENROU"});
    grid::MachineDynamics m;
    m.bus = h.key.first;
    m.id = h.key.second;
    m.mbase = f.number_opt("mbase");
    m.H = f.number("H");
    m.D = f.number("D");
    m.Ra = f.number("Ra");
    m.Xd = f.number("Xd");
    m.Xq = f.number("Xq");
    m.Xdp = f.number("Xdp");
    m.Xqp = f.number("Xqp");
    m.Xdpp = f.number("Xdpp");
    m.Xl = f.number("Xl");
    m.Td0p = f.number("Td0p");
    m.Td0pp = f.number("Td0pp");
    m.Tq0p = f.number("Tq0p");
    m.Tq0pp = f.number("Tq0pp");
    m.S10 = f.number("S10");
    m.S12 = f.number("S12");
    f.finish();
    claim(machines, h.key, *t, source_name, "machine");
    d.machines.push_back(std::move(m));
  }

  for (const toml::table* t : record_tables(top, "exciter", source_name)) {
    Fields f(*t, source_name, "exciter");
    const RecordHead h = read_head(f, *t, source_name, "exciter", {"SEXS"});
    control::SexsParams p;
    p.ta_over_tb = f.number("TA_TB");
    p.tb = f.number("TB");
    p.k = f.number("K");
    p.te = f.number("TE");
    p.emin = f.number("EMIN");
    p.emax = f.number("EMAX");
    p.tr = f.number("TR", 0.0);
    f.finish();
    claim(exciters, h.key, *t, source_name, "exciter");
    d.exciters.push_back({.bus = h.key.first, .id = h.key.second, .sexs = p});
  }

  for (const toml::table* t : record_tables(top, "governor", source_name)) {
    Fields f(*t, source_name, "governor");
    const RecordHead h = read_head(f, *t, source_name, "governor", {"GAST", "TGOV1", "HYGOV"});
    grid::GovernorDynamics g{.bus = h.key.first,
                             .id = h.key.second,
                             .params = read_governor_params(f, *t, source_name, h.model)};
    f.finish();
    claim(governors, h.key, *t, source_name, "governor");
    d.governors.push_back(std::move(g));
  }

  for (const toml::table* t : record_tables(top, "stabiliser", source_name)) {
    Fields f(*t, source_name, "stabiliser");
    const RecordHead h = read_head(f, *t, source_name, "stabiliser", {"IEEEST"});
    control::IeeestParams p;
    p.a1 = f.number("A1");
    p.a2 = f.number("A2");
    p.a3 = f.number("A3");
    p.a4 = f.number("A4");
    p.a5 = f.number("A5");
    p.a6 = f.number("A6");
    p.t1 = f.number("T1");
    p.t2 = f.number("T2");
    p.t3 = f.number("T3");
    p.t4 = f.number("T4");
    p.t5 = f.number("T5");
    p.t6 = f.number("T6");
    p.ks = f.number("KS");
    p.lsmax = f.number("LSMAX");
    p.lsmin = f.number("LSMIN");
    p.vcu = f.number("VCU");
    p.vcl = f.number("VCL");
    f.finish();
    claim(stabilisers, h.key, *t, source_name, "stabiliser");
    d.stabilisers.push_back({.bus = h.key.first, .id = h.key.second, .ieeest = p});
  }
  d.ibrs = read_ibrs(top, source_name, machines);
  d.gfls = read_gfls(top, source_name, machines, d.ibrs);
  top.finish();

  // Every control belongs to a machine record of this file.
  for (const auto* role : {&exciters, &governors, &stabilisers}) {
    for (const auto& [key, t] : *role) {
      if (!machines.contains(key)) {
        fail(*t, source_name,
             "bus " + std::to_string(key.first) + " id '" + key.second +
                 "': control record without a [[machine]] record for this bus and id");
      }
    }
  }
  return d;
}

// ---------------------------------------------------------------------------
// case.toml
// ---------------------------------------------------------------------------

/// `[power_flow.print_precision]`: half a unit of each printed field of the
/// network file (pf::PrintPrecision), every key required, positive and
/// finite.
pf::PrintPrecision read_print_precision(const toml::table& t, std::string_view source_name) {
  Fields f(t, source_name, "power_flow.print_precision");
  const auto positive = [&](std::string_view key) {
    const double x = f.number(key);
    if (!util::is_positive_finite(x)) {
      fail(*t.get(key), source_name,
           "power_flow.print_precision: '" + std::string(key) + "' must be positive and finite");
    }
    return x;
  };
  pf::PrintPrecision p{.vm_pu = positive("vm_pu"),
                       .va_deg = positive("va_deg"),
                       .power_pu = positive("power_pu"),
                       .shunt_pu = positive("shunt_pu"),
                       .branch_rel = positive("branch_rel")};
  f.finish();
  return p;
}

/// The `[power_flow]` table: `tap_adjustment` ("lock" or "adjust"; absent
/// leaves it unset, which pf::solve rejects for a case with enabled tap
/// controls), `enforce_q_limits` (default false), and `operating_point`
/// ("solve", the default, or "case" with its required `max_mismatch_pu`,
/// which `result` records).
pf::Options read_power_flow(const toml::table& t, std::string_view source_name, GridCase& result) {
  Fields f(t, source_name, "power_flow");
  pf::Options options;
  const std::string point = f.string("operating_point", "solve");
  if (point == "case") {
    const double bound = f.number("max_mismatch_pu");
    if (!util::is_positive_finite(bound)) {
      fail(*t.get("max_mismatch_pu"), source_name,
           "power_flow: 'max_mismatch_pu' must be positive and finite");
    }
    result.case_state_max_mismatch_pu = bound;
    if (const toml::table* pp = f.table_opt("print_precision")) {
      result.case_state_print = read_print_precision(*pp, source_name);
    }
  } else if (point != "solve") {
    fail(*t.get("operating_point"), source_name,
         R"(power_flow: 'operating_point' must be "solve" or "case", got ")" + point + "\"");
  }
  if (t.contains("tap_adjustment")) {
    const std::string s = f.string("tap_adjustment");
    if (s == "lock") {
      options.tap_adjustment = pf::TapAdjustment::Lock;
    } else if (s == "adjust") {
      options.tap_adjustment = pf::TapAdjustment::Adjust;
    } else {
      fail(*t.get("tap_adjustment"), source_name,
           R"(power_flow: 'tap_adjustment' must be "lock" or "adjust", got ")" + s + "\"");
    }
  }
  options.enforce_q_limits = f.boolean("enforce_q_limits", false);
  f.finish();
  return options;
}

void check_time(const toml::table& t, std::string_view source_name, const std::string& what,
                double value) {
  if (!util::is_nonnegative_finite(value)) {
    fail(t, source_name, what + ": 't' must be finite and nonnegative");
  }
}

build::Event read_event(const toml::table& t, std::string_view source_name, const grid::Case& net) {
  Fields f(t, source_name, "event");
  const std::string type = f.string("type");
  const std::string what = "event '" + type + "'";
  f.set_context(what);
  const auto has_bus = [&](int bus) {
    return std::ranges::any_of(net.buses, [&](const grid::Bus& b) { return b.number == bus; });
  };
  if (type == "bus_fault") {
    const int bus = f.integer("bus");
    const double te = f.number("t");
    const double r_pu = f.number("r_pu");
    const auto duration = f.number_opt("duration");
    const auto cycles = f.number_opt("cycles");
    f.finish();
    if (duration.has_value() == cycles.has_value()) {
      fail(t, source_name, what + ": exactly one of 'duration' [s] or 'cycles' is required");
    }
    const double dur = duration ? *duration : *cycles / net.f_hz;
    if (!has_bus(bus)) {
      fail(t, source_name, what + ": no bus " + std::to_string(bus) + " in the network");
    }
    check_time(t, source_name, what, te);
    if (!util::is_positive_finite(dur)) {
      fail(t, source_name, what + ": the duration must be finite and positive");
    }
    if (!util::is_positive_finite(r_pu)) {
      fail(t, source_name, what + ": 'r_pu' must be finite and positive");
    }
    return build::BusFault{.bus = bus, .t = te, .duration = dur, .r_pu = r_pu};
  }
  if (type == "branch_open" || type == "branch_close") {
    const int from = f.integer("from");
    const int to = f.integer("to");
    std::string id = f.string("id");
    const double te = f.number("t");
    f.finish();
    const bool exists = std::ranges::any_of(net.branches, [&](const grid::Branch& b) {
      return b.from == from && b.to == to && b.id == id;
    });
    if (!exists) {
      fail(t, source_name,
           what + ": no branch " + std::to_string(from) + "-" + std::to_string(to) + " id '" + id +
               "' in the network");
    }
    check_time(t, source_name, what, te);
    if (type == "branch_open") {
      return build::BranchOpen{.from = from, .to = to, .id = std::move(id), .t = te};
    }
    return build::BranchClose{.from = from, .to = to, .id = std::move(id), .t = te};
  }
  if (type == "gen_trip") {
    const int bus = f.integer("bus");
    std::string id = f.string("id");
    const double te = f.number("t");
    f.finish();
    const bool exists = std::ranges::any_of(
        net.generators, [&](const grid::Generator& g) { return g.bus == bus && g.id == id; });
    if (!exists) {
      fail(t, source_name,
           what + ": no generator at bus " + std::to_string(bus) + " id '" + id +
               "' in the network");
    }
    check_time(t, source_name, what, te);
    return build::GenTrip{.bus = bus, .id = std::move(id), .t = te};
  }
  fail(*t.get("type"), source_name,
       "event: unknown type '" + type +
           "' (supported: bus_fault, branch_open, branch_close, gen_trip)");
}

/// `name` (a `[case]` path) resolved against `base_dir`; fails at the key if
/// the file does not exist.
std::filesystem::path case_file(const toml::table& case_table, std::string_view key,
                                const std::string& name, const std::filesystem::path& base_dir,
                                std::string_view source_name) {
  std::filesystem::path p(name);
  if (p.is_relative()) {
    p = base_dir / p;
  }
  if (!std::filesystem::is_regular_file(p)) {
    fail(*case_table.get(key), source_name,
         "case: '" + std::string(key) + "' file not found: " + p.string());
  }
  return p;
}

/// The network file named by `[case].network`: PSS/E .raw or MATPOWER .m.
grid::Case read_network(const toml::table& c, const std::string& network,
                        const std::filesystem::path& net_path, std::string_view source_name) {
  const std::string ext = net_path.extension().string();
  if (ext == ".raw") {
    return read_psse_raw(net_path);
  }
  if (ext == ".m") {
    return read_matpower(net_path);
  }
  fail(*c.get("network"), source_name,
       "case: 'network' must be a PSS/E .raw or MATPOWER .m file, got '" + network + "'");
}

/// The `[case]` table: network, dynamics, loads_as_zip, f_hz.
void read_case_table(Fields& top, const std::filesystem::path& base_dir,
                     std::string_view source_name, GridCase& result) {
  const toml::table& c = top.table("case");
  Fields f(c, source_name, "case");
  const std::string network = f.string("network");
  const std::optional<std::string> dynamics =
      c.contains("dynamics") ? std::optional(f.string("dynamics")) : std::nullopt;
  result.build.loads_as_zip = f.boolean("loads_as_zip", false);
  const std::optional<double> f_hz = f.number_opt("f_hz");
  f.finish();
  if (f_hz && !util::is_positive_finite(*f_hz)) {
    fail(*c.get("f_hz"), source_name, "case: 'f_hz' must be finite and positive");
  }
  const std::filesystem::path net_path = case_file(c, "network", network, base_dir, source_name);
  result.source_files.push_back(net_path);
  result.network = read_network(c, network, net_path, source_name);
  // Before the events are read: a fault given in cycles uses it.
  if (f_hz) {
    result.network.f_hz = *f_hz;
  }
  if (dynamics) {
    const std::filesystem::path dynamics_path =
        case_file(c, "dynamics", *dynamics, base_dir, source_name);
    result.source_files.push_back(dynamics_path);
    result.dynamics = read_dynamics(dynamics_path);
  }
}

// ---------------------------------------------------------------------------
// [realtime]
// ---------------------------------------------------------------------------

// Keys that only a paced [realtime] table may hold.
constexpr std::array<std::string_view, 10> kPacedKeys = {
    "scheduling",  "priority",   "cpu",         "io_cpu",       "wait",
    "miss_policy", "max_misses", "lock_memory", "trace_solves", "allow_unthrottled_cpu"};

void read_fifo_keys(Fields& f, const toml::table& t, std::string_view source_name,
                    rt::PacedConfig& p) {
  if (p.scheduling == rt::Scheduling::Fifo) {
    p.priority = f.int32("priority");
    if (t.contains("allow_unthrottled_cpu")) {
      p.allow_unthrottled_cpu = f.boolean("allow_unthrottled_cpu");
    }
    return;
  }
  for (const char* key : {"priority", "allow_unthrottled_cpu"}) {
    if (const toml::node* n = t.get(key)) {
      fail(*n, source_name,
           "realtime: '" + std::string(key) + "' applies only to scheduling = \"fifo\"");
    }
  }
}

rt::PacedConfig read_paced(Fields& f, const toml::table& t, std::string_view source_name) {
  rt::PacedConfig p;
  p.scheduling = f.choice("scheduling", kSchedulings);
  read_fifo_keys(f, t, source_name, p);
  p.cpu = f.int32("cpu");
  if (t.contains("io_cpu")) {
    p.io_cpu = f.int32("io_cpu");
  }
  p.wait = f.choice("wait", kWaits);
  p.miss_policy = f.choice("miss_policy", kPolicies);
  p.max_misses = f.count("max_misses");
  p.lock_memory = f.boolean("lock_memory");
  p.trace_solves = f.count("trace_solves");
  return p;
}

void reject_paced_keys(const toml::table& t, std::string_view source_name) {
  for (const std::string_view key : kPacedKeys) {
    if (const toml::node* n = t.get(key)) {
      fail(*n, source_name,
           "realtime: '" + std::string(key) + "' applies only to mode = \"paced\"");
    }
  }
}

/// The `[realtime]` table, validated by rt::validate (errors at the table).
std::optional<rt::RealtimeConfig> read_realtime(Fields& top, std::string_view source_name) {
  const toml::table* t = top.table_opt("realtime");
  if (t == nullptr) {
    return std::nullopt;
  }
  if (const toml::node* n = t->get("record_every")) {
    fail(*n, source_name,
         "realtime: 'record_every' is a [simulation] key (it sets the waveform stride of every "
         "mode); move it to [simulation]");
  }
  Fields f(*t, source_name, "realtime");
  rt::RealtimeConfig cfg;
  cfg.mode = f.choice("mode", kModes);
  if (cfg.mode == rt::Mode::Paced) {
    cfg.paced = read_paced(f, *t, source_name);
  } else {
    reject_paced_keys(*t, source_name);
  }
  cfg.reply_timeout_s = f.number_opt("reply_timeout_s");
  f.finish();
  try {
    rt::validate(cfg);
  } catch (const NetlistError& e) {
    fail(*t, source_name, e.what());
  }
  return cfg;
}

// ---------------------------------------------------------------------------
// [[external]]
// ---------------------------------------------------------------------------

/// One `import` entry: an inline table { signal, machine }.
ExternalImport read_import(const toml::node& item, std::string_view source_name,
                           const std::string& context) {
  const auto* t = item.as_table();
  if (t == nullptr) {
    fail(item, source_name, context + ": 'import' entries must be tables { signal, machine }");
  }
  Fields f(*t, source_name, context + " import");
  ExternalImport in{.signal = f.string("signal"), .machine = f.string("machine")};
  f.finish();
  return in;
}

/// udp endpoints: parseable, and loopback unless allowed (the bridge never
/// reaches a real interface by default; io::check_loopback is the one
/// statement of the rule).
void check_udp(const toml::table& t, std::string_view source_name, const rt::ExternalSpec& spec) {
  for (const auto& [key, text] :
       {std::pair{"endpoint", &spec.endpoint}, std::pair{"bind", &spec.bind}}) {
    try {
      check_loopback(parse_ipv4_endpoint(*text), spec.allow_non_loopback);
    } catch (const NetlistError& err) {
      fail(*t.get(key), source_name, "external '" + spec.name + "': " + err.what());
    }
  }
}

/// shm endpoints: "/<name>" (io::check_shm_name).
void check_shm(const toml::table& t, std::string_view source_name, const rt::ExternalSpec& spec) {
  try {
    check_shm_name(spec.endpoint);
  } catch (const NetlistError& err) {
    fail(*t.get("endpoint"), source_name, "external '" + spec.name + "': " + err.what());
  }
}

/// The udp-only keys, read for udp and refused (named, not as unknown keys)
/// for shm.
void read_udp_keys(Fields& f, const toml::table& t, std::string_view source_name,
                   rt::ExternalSpec& spec) {
  if (spec.transport == rt::Transport::Udp) {
    spec.bind = f.string("bind");
    spec.allow_non_loopback = f.boolean("allow_non_loopback", false);
    return;
  }
  for (const char* key : {"bind", "allow_non_loopback"}) {
    if (const toml::node* n = t.get(key)) {
      fail(*n, source_name,
           "external '" + spec.name + "': '" + key + "' applies only to transport = \"udp\"");
    }
  }
}

rt::Transport read_transport(Fields& f, const toml::table& t, std::string_view source_name) {
  const std::string value = f.string("transport");
  if (value == "shm") {
    return rt::Transport::Shm;
  }
  if (value == "udp") {
    return rt::Transport::Udp;
  }
  fail(*t.get("transport"), source_name, R"(external: 'transport' must be "shm" or "udp")");
}

/// `controller_files`: the files the controller reads, each resolved
/// against `base_dir` and required to exist (they join the config hash).
std::vector<std::filesystem::path> read_controller_files(Fields& f, const toml::table& t,
                                                         const std::filesystem::path& base_dir,
                                                         std::string_view source_name,
                                                         const std::string& context) {
  std::vector<std::filesystem::path> files;
  for (const std::string& name : f.string_array("controller_files")) {
    std::filesystem::path p(name);
    if (p.is_relative()) {
      p = base_dir / p;
    }
    if (!std::filesystem::is_regular_file(p)) {
      fail(*t.get("controller_files"), source_name,
           context + ": controller file not found: " + p.string());
    }
    files.push_back(std::move(p));
  }
  return files;
}

/// An external's name is part of a file name (<prefix>.io.<name>.hist.csv),
/// so it must not leave the prefix's directory or need quoting.
void check_external_name(const toml::table& t, std::string_view source_name,
                         const std::string& name) {
  if (name.empty() || !std::ranges::all_of(name, name_char)) {
    fail(*t.get("name"), source_name,
         "external: 'name' must be letters, digits, '_' or '-' (it names the file "
         "<prefix>.io.<name>.hist.csv), got \"" +
             name + "\"");
  }
}

/// One `[[external]]` table: its link, its netlist record and the files
/// its controller reads.
struct ExternalTable {
  rt::ExternalSpec spec;
  ExternalIo record;
  std::vector<std::filesystem::path> controller_files;
};

ExternalTable read_external(const toml::table& t, const std::filesystem::path& base_dir,
                            std::string_view source_name) {
  Fields f(t, source_name, "external");
  ExternalTable e;
  rt::ExternalSpec& spec = e.spec;
  spec.name = f.string("name");
  check_external_name(t, source_name, spec.name);
  const std::string context = "external '" + spec.name + "'";
  f.set_context(context);
  spec.transport = read_transport(f, t, source_name);
  spec.endpoint = f.string("endpoint");
  read_udp_keys(f, t, source_name, spec);
  e.record = {.name = spec.name, .exports = f.string_array("export"), .imports = {}};
  for (auto&& item : f.array("import")) {
    e.record.imports.push_back(read_import(item, source_name, context));
  }
  e.controller_files = read_controller_files(f, t, base_dir, source_name, context);
  f.finish();
  if (spec.transport == rt::Transport::Udp) {
    check_udp(t, source_name, spec);
  } else {
    check_shm(t, source_name, spec);
  }
  return e;
}

/// The `[[external]]` tables, in file order.
void read_externals(Fields& top, const std::filesystem::path& base_dir,
                    std::string_view source_name, GridCase& result) {
  for (const toml::table* t : record_tables(top, "external", source_name)) {
    ExternalTable e = read_external(*t, base_dir, source_name);
    if (std::ranges::contains(result.externals, e.spec.name, &rt::ExternalSpec::name)) {
      fail(*t->get("name"), source_name,
           "external '" + e.spec.name +
               "': the name is already used by an earlier [[external]] "
               "table");
    }
    result.externals.push_back(std::move(e.spec));
    result.build.externals.push_back(std::move(e.record));
    std::ranges::move(e.controller_files, std::back_inserter(result.source_files));
  }
}

/// Controllers need a [realtime] table, and rt::validate(cfg, externals)
/// ties reply_timeout_s to them (errors at the table that fails).
void check_realtime_against_externals(const toml::table& doc, std::string_view source_name,
                                      const GridCase& result) {
  if (!result.realtime) {
    if (!result.externals.empty()) {
      fail(*doc.get("external"), source_name,
           "[[external]] controllers need a [realtime] table (mode = \"lockstep\" or "
           "\"paced\")");
    }
    return;
  }
  try {
    rt::validate(*result.realtime, result.externals);
  } catch (const NetlistError& e) {
    fail(*doc.get("realtime"), source_name, e.what());
  }
}

// ---------------------------------------------------------------------------
// [[perturbation]]
// ---------------------------------------------------------------------------

/// The `[[perturbation]]` tables, in file order (detail::read_perturbation),
/// with each name used once (cyber::check_name_unused, at the second
/// table, naming the first).
void read_perturbations(Fields& top, std::string_view source_name, GridCase& result) {
  for (const toml::table* t : record_tables(top, "perturbation", source_name)) {
    cyber::Params p = detail::read_perturbation(*t, source_name);
    cyber::check_name_unused(result.perturbations, p);
    result.perturbations.push_back(std::move(p));
  }
}

/// Hard constraint 2's read-time rule for a table that may not share a case
/// with the controller-in-the-loop bridge: `refuse` (which throws) gets "a
/// case with <the bridge's table> (<its origin>)" when the case has one.
/// The [[external]] check comes first: such a case has a [realtime] table
/// too, and the error names the table that carries the bridge.
template <class Refuse>
void refuse_with_bridge(const toml::table& doc, std::string_view source_name,
                        const GridCase& result, const Refuse& refuse) {
  const auto a_case_with = [&](std::string_view table, const toml::node& at) {
    return "a case with " + std::string(table) + " (" +
           detail::source_origin(at.source(), source_name) + ")";
  };
  if (!result.externals.empty()) {
    refuse(a_case_with("an [[external]] controller", *doc.get("external")->as_array()->get(0)));
  }
  if (result.realtime) {
    refuse(a_case_with("a [realtime] table", *doc.get("realtime")));
  }
}

/// No perturbation shares a case with the controller-in-the-loop bridge, so
/// no injected value can reach a frame of src/io/rt_transport.hpp: attacks
/// stay inside the simulation. Refused at the
/// first [[perturbation]].
void refuse_perturbations_with_bridge(const toml::table& doc, std::string_view source_name,
                                      const GridCase& result) {
  if (result.perturbations.empty()) {
    return;
  }
  refuse_with_bridge(doc, source_name, result, [&](const std::string& a_case_with) {
    cyber::refuse(result.perturbations.front(),
                  a_case_with +
                      " takes no [[perturbation]] table: perturbations stay inside the "
                      "simulation, off the controller-in-the-loop bridge");
  });
}

// ---------------------------------------------------------------------------
// [[specification]]
// ---------------------------------------------------------------------------

/// The `[[specification]]` tables, in file order (detail::read_specification),
/// each name once (stl::add_checked, at the second table, naming the
/// first). A case with one needs an `[rms]` table: its dt is the common grid
/// H the monitors score on at both fidelities,
/// refused at the first table.
void read_specifications(Fields& top, std::string_view source_name, GridCase& result) {
  for (const toml::table* t : record_tables(top, "specification", source_name)) {
    stl::Params p = detail::read_specification(*t, source_name, result.dynamics);
    if (!result.rms) {
      fail(*t, source_name,
           "specification '" + p.name +
               "': a case with [[specification]] tables needs an [rms] table, whose dt is the "
               "common grid H both fidelities score on");
    }
    stl::add_checked(result.specifications, std::move(p));
  }
}

// ---------------------------------------------------------------------------
// [[relay]]
// ---------------------------------------------------------------------------

/// The read-time rules a [[relay]] table and the case decide:
/// an in-service generator of the network that has no
/// scheduled gen_trip (its breaker's scheduled toggle would reclose a breaker
/// the relay opened, and the RMS network would hold two -y_m changes of one
/// machine), one relay per device (naming the first), an [rms] table (its dt
/// is the common grid H the relays decide on), and the case's EMT step and
/// H in whole cycles with M = H / dt an integer (protection::relay_grid, the
/// rule prepare() applies again with the run's t_end).
void check_relay_against_case(const protection::RelayParams& p, const GridCase& result) {
  const detail::GeneratorName g = detail::generator_of(p);
  const bool in_service = std::ranges::any_of(result.network.generators, [&](const auto& gen) {
    return gen.bus == g.bus && gen.id == g.id && gen.in_service;
  });
  if (!in_service) {
    protection::refuse(p, std::format("no in-service generator at bus {} with id '{}' in the "
                                      "network",
                                      g.bus, g.id));
  }
  for (const build::Event& e : result.build.events) {
    if (const auto* trip = std::get_if<build::GenTrip>(&e);
        trip != nullptr && trip->bus == g.bus && trip->id == g.id) {
      protection::refuse(
          p, std::format("the device also has a scheduled gen_trip ([[event]] type = \"gen_trip\", "
                         "bus = {}, id = \"{}\", t = {} s): its breaker's scheduled toggle would "
                         "reclose a breaker the relay opened",
                         trip->bus, trip->id, trip->t));
    }
  }
  protection::check_relay_added(p, result.relays, true);
  if (!result.rms) {
    protection::refuse(p,
                       "a case with [[relay]] tables needs an [rms] table, whose dt is the common "
                       "grid H the relays decide on at both fidelities");
  }
  const double dt = result.options.dt;
  (void)protection::relay_grid(std::span(&p, 1), emt::detail::step_count(result.options.t_end, dt),
                               dt, result.rms->dt_s, result.options.t_end, result.network.f_hz,
                               true);
}

/// The `[[relay]]` tables, in file order (detail::read_relay), each checked
/// against the case (check_relay_against_case); each device becomes a
/// relayed generator of the build (build::Options::relayed), so the builder
/// gives it the breaker a trip opens.
void read_relays(Fields& top, std::string_view source_name, GridCase& result) {
  for (const toml::table* t : record_tables(top, "relay", source_name)) {
    protection::RelayParams p = detail::read_relay(*t, source_name);
    check_relay_against_case(p, result);
    const detail::GeneratorName g = detail::generator_of(p);
    result.build.relayed.push_back({.bus = g.bus, .id = g.id});
    result.relays.push_back(std::move(p));
  }
}

/// No relay shares a case with the controller-in-the-loop bridge, whose
/// real-time session checks its solves against the count fixed at prepare(),
/// which a relay's run-time event steps break.
/// Refused at the first [[relay]].
void refuse_relays_with_bridge(const toml::table& doc, std::string_view source_name,
                               const GridCase& result) {
  if (result.relays.empty()) {
    return;
  }
  refuse_with_bridge(doc, source_name, result, [&](const std::string& a_case_with) {
    protection::refuse(result.relays.front(),
                       a_case_with +
                           " takes no [[relay]] table: a relay's trips stay inside the "
                           "simulation, off the controller-in-the-loop bridge");
  });
}

/// The `[tiling]` table, checked against the network (build::check_spec)
/// with errors at the table.
std::optional<build::TileSpec> read_tiling(Fields& top, std::string_view source_name,
                                           const grid::Case& network) {
  const toml::table* t = top.table_opt("tiling");
  if (t == nullptr) {
    return std::nullopt;
  }
  const build::TileSpec spec = detail::read_tile_spec(*t, source_name);
  try {
    build::check_spec(network, spec);
  } catch (const NetlistError& e) {
    fail(*t, source_name, e.what());
  }
  return spec;
}

/// Amendment A2: a paced run's waveform stride has no default, so a long
/// run cannot preallocate a row per step by omission.
void require_paced_stride(const toml::table& sim, std::string_view source_name,
                          const detail::SimulationTable& table, const GridCase& result) {
  if (result.realtime && result.realtime->paced && !table.record_every_given) {
    fail(sim, source_name,
         "simulation: a paced [realtime] table needs 'record_every' here (no default: 0 records "
         "only the initial row, N >= 1 every Nth step)");
  }
}

/// The `[rms]` table: `dt` (required) and `stator_dc_terms` (optional; it
/// defaults to rms::Options's own default, so the product default is
/// written once), with the run length, backend, CDA and stride of the
/// `[simulation]` options `simulation`, so the two fidelities of one case
/// run the same span and rows. Checked by the solver's own rules
/// (rms::validate: the shared step texts, and the RMS step bound kMaxRmsStepS
/// of the RMS solver note), with the errors at
/// the table. `freq_filter_s`, the filter of the bus frequency the RMS
/// inverter read before it stepped its PLL, is refused at its own line with
/// the reason: no inverter reads it, and a
/// key that changes nothing must not look as if it did.
rms::Options read_rms_table(const toml::table& t, std::string_view source_name,
                            const emt::Options& simulation) {
  if (const toml::node* n = t.get("freq_filter_s")) {
    // No inverter reads the bus-frequency filter.
    fail(*n, source_name,
         "rms: 'freq_filter_s' is not read: the RMS inverter's REPC_A reads its PLL's frequency"
         "; remove the key");
  }
  Fields f(t, source_name, "rms");
  rms::Options options{
      .dt_s = f.number("dt"),
      .t_end_s = simulation.t_end,
      .backend = simulation.backend,
      .cda = simulation.cda,
      .record_every = simulation.record_every,
      .stator_dc_terms = f.boolean("stator_dc_terms", rms::Options{}.stator_dc_terms),
      .gfl_probe_dt_s = simulation.dt};
  f.finish();
  try {
    rms::validate(options);
  } catch (const NetlistError& e) {
    fail(t, source_name, e.what());
  }
  return options;
}

/// Each [[ibr_gfl]] record's T_d against the case's EMT step, which only the
/// case file holds.
void check_gfl_delays(const GridCase& result) {
  if (result.dynamics) {
    for (const grid::GflDynamics& g : result.dynamics->gfls) {
      control::check_gfl_delay(g.params, result.options.dt, g.who());
    }
  }
}

GridCase build_grid_case(const toml::table& doc, const std::filesystem::path& base_dir,
                         std::string_view source_name) {
  GridCase result;
  Fields top(doc, source_name, "grid case");
  read_case_table(top, base_dir, source_name, result);
  const toml::table& sim = top.table("simulation");
  result.simulation_origin = detail::source_origin(sim.source(), source_name);
  const detail::SimulationTable simulation = detail::read_simulation_table(sim, source_name);
  if (simulation.steady_state_hz) {
    fail(*sim.get("steady_state_hz"), source_name,
         "simulation: 'steady_state_hz' is a plain-case key; a grid case always starts from the "
         "exact steady state at its [case] frequency (io::make_simulator); remove the key");
  }
  result.options = simulation.options;
  check_gfl_delays(result);
  if (const auto* rms_table = top.table_opt("rms")) {
    result.rms = read_rms_table(*rms_table, source_name, result.options);
  }
  if (const auto* events = top.array_opt("event")) {
    for (auto&& item : *events) {
      const auto* et = item.as_table();
      if (et == nullptr) {
        fail(item, source_name, "event: must be a table (use [[event]])");
      }
      result.build.events.push_back(read_event(*et, source_name, result.network));
    }
  }
  if (const auto* pf_table = top.table_opt("power_flow")) {
    result.power_flow = read_power_flow(*pf_table, source_name, result);
  }
  if (const auto* out = top.table_opt("output")) {
    Fields f(*out, source_name, "output");
    result.probes = f.string_array("probes");
    f.finish();
  }
  result.realtime = read_realtime(top, source_name);
  require_paced_stride(sim, source_name, simulation, result);
  result.tiling = read_tiling(top, source_name, result.network);
  read_externals(top, base_dir, source_name, result);
  check_realtime_against_externals(doc, source_name, result);
  read_perturbations(top, source_name, result);
  refuse_perturbations_with_bridge(doc, source_name, result);
  read_specifications(top, source_name, result);
  read_relays(top, source_name, result);
  refuse_relays_with_bridge(doc, source_name, result);
  top.finish();
  return result;
}

}  // namespace

grid::Dynamics parse_dynamics(std::string_view text, std::string_view source_name) {
  try {
    const toml::table doc = toml::parse(text, source_name);
    return build_dynamics(doc, source_name);
  } catch (const toml::parse_error& e) {
    throw NetlistError(format_error(e.source(), source_name, e.description()));
  }
}

grid::Dynamics read_dynamics(const std::filesystem::path& path) {
  const std::string path_str = path.string();
  try {
    const toml::table doc = toml::parse(detail::read_capped(path, detail::kTomlFile), path_str);
    return build_dynamics(doc, path_str);
  } catch (const toml::parse_error& e) {
    throw NetlistError(format_error(e.source(), path_str, e.description()));
  }
}

GridCase parse_grid_case(std::string_view text, const std::filesystem::path& base_dir,
                         std::string_view source_name) {
  try {
    const toml::table doc = toml::parse(text, source_name);
    return build_grid_case(doc, base_dir, source_name);
  } catch (const toml::parse_error& e) {
    throw NetlistError(format_error(e.source(), source_name, e.description()));
  }
}

GridCase read_grid_case(const std::filesystem::path& path) {
  const std::string path_str = path.string();
  try {
    const toml::table doc = toml::parse(detail::read_capped(path, detail::kTomlFile), path_str);
    GridCase result = build_grid_case(doc, path.parent_path(), path_str);
    result.source_files.insert(result.source_files.begin(), path);
    return result;
  } catch (const toml::parse_error& e) {
    throw NetlistError(format_error(e.source(), path_str, e.description()));
  }
}

}  // namespace dommel::io
