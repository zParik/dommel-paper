#include "io/case_inventory.hpp"

#include "dommel/control/params.hpp"
#include "dommel/errors.hpp"
#include "dommel/grid/case.hpp"
#include "dommel/grid/dynamics.hpp"

#include "io/format_text.hpp"
#include "io/text_file.hpp"

#include <format>
#include <initializer_list>
#include <optional>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <variant>
#include <vector>

namespace dommel::io {

namespace {

constexpr std::string_view kWhat = "case inventory";

/// One CSV row being assembled: fields joined by commas.
class Row {
 public:
  Row& num(double v) {
    return add(detail::number_text(v));
  }
  Row& num(int v) {
    return add(std::to_string(v));
  }
  Row& flag(bool v) {
    return add(v ? "1" : "0");
  }
  /// A field that is not data (a model name).
  Row& literal(std::string_view text) {
    return add(text);
  }
  Row& opt(std::optional<double> v) {
    return add(detail::optional_text(v));
  }
  /// `text` as one field; `owner` names the record in the error.
  Row& text(std::string_view text, std::string_view owner, std::string_view field) {
    if (text.find_first_of(",\"\r\n") != std::string_view::npos) {
      throw NetlistError(std::format(R"({}: {}: {} "{}" cannot be written unquoted to CSV)", kWhat,
                                     owner, field, text));
    }
    return add(text);
  }
  [[nodiscard]] std::string line() const {
    return text_ + "\n";
  }

 private:
  Row& add(std::string_view field) {
    text_ += first_ ? "" : ",";
    text_ += field;
    first_ = false;
    return *this;
  }
  std::string text_;
  bool first_ = true;
};

std::string at_bus(std::string_view what, int bus) {
  return std::string(what) + " at bus " + std::to_string(bus);
}

std::string case_text(const grid::Case& c) {
  return "base_mva,f_hz\n" + Row().num(c.base_mva).num(c.f_hz).line();
}

std::string buses_text(const grid::Case& c) {
  std::string out = "number,name,type,base_kv,vm,va_deg\n";
  for (const grid::Bus& b : c.buses) {
    out += Row()
               .num(b.number)
               .text(b.name, "bus " + std::to_string(b.number), "name")
               .num(static_cast<int>(b.type))
               .num(b.base_kv)
               .num(b.vm)
               .num(b.va_deg)
               .line();
  }
  return out;
}

std::string shunts_text(const grid::Case& c) {
  std::string out = "bus,gs,bs\n";
  for (const grid::Bus& b : c.buses) {
    if (b.gs != 0.0 || b.bs != 0.0) {
      out += Row().num(b.number).num(b.gs).num(b.bs).line();
    }
  }
  return out;
}

std::string generators_text(const grid::Case& c) {
  std::string out = "bus,id,pg,qg,vg,mbase,in_service\n";
  for (const grid::Generator& g : c.generators) {
    // The columns carry no regulated bus and no wind control mode, so a
    // generator with either would lose it.
    if (g.reg_bus != 0 || g.wind_mode != 0) {
      throw NetlistError(std::format(
          "{}: {} id '{}' has reg_bus {} and wind_mode {}; generators.csv has no columns for "
          "a remote regulated bus or a wind control mode",
          kWhat, at_bus("generator", g.bus), g.id, g.reg_bus, g.wind_mode));
    }
    out += Row()
               .num(g.bus)
               .text(g.id, at_bus("generator", g.bus), "id")
               .num(g.pg)
               .num(g.qg)
               .num(g.vg)
               .num(g.mbase)
               .flag(g.in_service)
               .line();
  }
  return out;
}

std::string branches_text(const grid::Case& c) {
  std::string out = "from,to,id,r,x,b,tap,is_transformer,in_service\n";
  for (const grid::Branch& br : c.branches) {
    out += Row()
               .num(br.from)
               .num(br.to)
               .text(br.id, std::format("branch {}-{}", br.from, br.to), "id")
               .num(br.r)
               .num(br.x)
               .num(br.b)
               .num(br.tap)
               .flag(br.is_transformer)
               .flag(br.in_service)
               .line();
  }
  return out;
}

std::string loads_text(const grid::Case& c) {
  std::string out = "bus,id,p,q,ip,iq,yp,yq,in_service\n";
  for (const grid::Load& l : c.loads) {
    out += Row()
               .num(l.bus)
               .text(l.id, at_bus("load", l.bus), "id")
               .num(l.p)
               .num(l.q)
               .num(l.ip)
               .num(l.iq)
               .num(l.yp)
               .num(l.yq)
               .flag(l.in_service)
               .line();
  }
  return out;
}

/// `bus,id` of a dynamics record, the start of its row.
Row record_row(int bus, std::string_view id, std::string_view what) {
  Row r;
  r.num(bus).text(id, at_bus(what, bus), "id");
  return r;
}

Row& nums(Row& r, std::initializer_list<double> values) {
  for (const double v : values) {
    r.num(v);
  }
  return r;
}

std::string machines_text(const grid::Dynamics& d) {
  std::string out = "bus,id,mbase,H,D,Ra,Xd,Xq,Xdp,Xqp,Xdpp,Xl,Td0p,Td0pp,Tq0p,Tq0pp,S10,S12\n";
  for (const grid::MachineDynamics& m : d.machines) {
    Row r = record_row(m.bus, m.id, "machine");
    r.opt(m.mbase);
    out += nums(r, {m.H, m.D, m.Ra, m.Xd, m.Xq, m.Xdp, m.Xqp, m.Xdpp, m.Xl, m.Td0p, m.Td0pp, m.Tq0p,
                    m.Tq0pp, m.S10, m.S12})
               .line();
  }
  return out;
}

std::string exciters_text(const grid::Dynamics& d) {
  std::string out = "bus,id,model,TA_TB,TB,K,TE,EMIN,EMAX\n";
  for (const grid::ExciterDynamics& e : d.exciters) {
    Row r = record_row(e.bus, e.id, "exciter");
    r.literal("SEXS");
    const control::SexsParams& p = e.sexs;
    // The file's columns are the hand-off format of the ParaEMT converter,
    // which has no input transducer key: refused, not dropped.
    if (p.tr != 0.0) {
      throw NetlistError(std::format("{}: {}: TR = {} has no column in exciters.csv", kWhat,
                                     at_bus("exciter", e.bus), p.tr));
    }
    out += nums(r, {p.ta_over_tb, p.tb, p.k, p.te, p.emin, p.emax}).line();
  }
  return out;
}

/// A governor row: R,T1,T2,T3,AT,KT,VMAX,VMIN,DTURB,DT, empty where the
/// model has no such key; one overload per alternative of
/// control::GovernorParams, given the record `g` for its refusal.
Row& governor_fields(Row& r, const control::GastParams& p, const grid::GovernorDynamics& /*g*/) {
  r.literal("GAST");
  return nums(r, {p.r, p.t1, p.t2, p.t3, p.at, p.kt, p.vmax, p.vmin, p.dturb}).opt(std::nullopt);
}
Row& governor_fields(Row& r, const control::Tgov1Params& p, const grid::GovernorDynamics& /*g*/) {
  r.literal("TGOV1");
  nums(r, {p.r, p.t1, p.t2, p.t3}).opt(std::nullopt).opt(std::nullopt);
  return nums(r, {p.vmax, p.vmin}).opt(std::nullopt).num(p.dt);
}
/// HYGOV has twelve parameters and none of the columns above but R, so its
/// record is refused rather than written into columns it does not fit.
Row& governor_fields(Row& /*r*/, const control::HygovParams& /*p*/,
                     const grid::GovernorDynamics& g) {
  throw NetlistError(
      std::format("{}: HYGOV {} id '{}' has no columns in governors.csv (GAST and "
                  "TGOV1 only)",
                  kWhat, at_bus("governor", g.bus), g.id));
}

std::string governors_text(const grid::Dynamics& d) {
  std::string out = "bus,id,model,R,T1,T2,T3,AT,KT,VMAX,VMIN,DTURB,DT\n";
  for (const grid::GovernorDynamics& g : d.governors) {
    Row r = record_row(g.bus, g.id, "governor");
    out += std::visit([&](const auto& p) -> Row& { return governor_fields(r, p, g); }, g.params)
               .line();
  }
  return out;
}

std::string stabilisers_text(const grid::Dynamics& d) {
  std::string out = "bus,id,model,A1,A2,A3,A4,A5,A6,T1,T2,T3,T4,T5,T6,KS,LSMAX,LSMIN,VCU,VCL\n";
  for (const grid::StabiliserDynamics& s : d.stabilisers) {
    Row r = record_row(s.bus, s.id, "stabiliser");
    r.literal("IEEEST");
    const control::IeeestParams& p = s.ieeest;
    out += nums(r, {p.a1, p.a2, p.a3, p.a4, p.a5, p.a6, p.t1, p.t2, p.t3, p.t4, p.t5, p.t6, p.ks,
                    p.lsmax, p.lsmin, p.vcu, p.vcl})
               .line();
  }
  return out;
}

using Files = std::vector<std::pair<std::string_view, std::string>>;

/// Every file of the inventory with its text: assembled before the first
/// file is written, so a name CSV cannot hold leaves no partial inventory.
Files inventory(const grid::Case& c, const std::optional<grid::Dynamics>& d) {
  if (d && !d->ibrs.empty()) {
    throw NetlistError(std::format(
        "{}: the case has {} inverter ([[ibr]]) records; the inventory has no files for them",
        kWhat, d->ibrs.size()));
  }
  if (d && !d->gfls.empty()) {
    throw NetlistError(std::format(
        "{}: the case has {} GFL-AVG inverter ([[ibr_gfl]]) records; the inventory has no "
        "files for them",
        kWhat, d->gfls.size()));
  }
  Files files = {{"case.csv", case_text(c)},         {"buses.csv", buses_text(c)},
                 {"shunts.csv", shunts_text(c)},     {"generators.csv", generators_text(c)},
                 {"branches.csv", branches_text(c)}, {"loads.csv", loads_text(c)}};
  if (d) {
    files.emplace_back("machines.csv", machines_text(*d));
    files.emplace_back("exciters.csv", exciters_text(*d));
    files.emplace_back("governors.csv", governors_text(*d));
    files.emplace_back("stabilisers.csv", stabilisers_text(*d));
  }
  return files;
}

}  // namespace

void write_case_inventory(const std::filesystem::path& dir, const PreparedCase& p,
                          const GridCase& gc) {
  const Files files = inventory(p.solved, gc.dynamics);
  std::error_code ec;
  std::filesystem::create_directories(dir, ec);
  if (ec) {
    throw Error(std::format("{}: cannot create {}: {}", kWhat, dir.string(), ec.message()));
  }
  for (const auto& [name, text] : files) {
    detail::write_text(dir / name, text, kWhat);
  }
}

}  // namespace dommel::io
