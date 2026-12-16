#include "io/gfl_toml.hpp"

#include "dommel/control/params.hpp"
#include "dommel/grid/dynamics.hpp"

#include "control/gfl_checks.hpp"
#include "io/toml_fields.hpp"
#include "util/finite_checks.hpp"
#include <toml++/toml.hpp>

#include <array>
#include <cmath>
#include <cstdint>
#include <string>
#include <string_view>
#include <utility>

namespace dommel::io::detail {

namespace {

enum class DcMode : std::uint8_t { Ideal, Power };
enum class DMode : std::uint8_t { DcVoltage, Power };
enum class QMode : std::uint8_t { PowerFactor, ReactivePower };

constexpr Choices<DcMode, 2> kDcModes{{{"ideal", DcMode::Ideal}, {"power", DcMode::Power}}};
constexpr Choices<DMode, 2> kDModes{{{"vdc", DMode::DcVoltage}, {"p", DMode::Power}}};
constexpr Choices<QMode, 2> kQModes{{{"pf", QMode::PowerFactor}, {"q", QMode::ReactivePower}}};
constexpr Choices<control::GflPriority, 2> kPriorities{
    {{"p", control::GflPriority::P}, {"q", control::GflPriority::Q}}};

/// One sub-table of a record: the table and the record's name ("ibr_gfl at
/// bus <b> id '<id>'"), which begins the context of every key error.
struct Section {
  const toml::table& t;
  std::string_view source_name;
  const std::string& name;

  [[nodiscard]] Fields fields(std::string_view table) const {
    return {t, source_name, name + " " + std::string(table)};
  }
};

/// A grid-side inductor is the transformer's leakage in the network
/// data, not a field of the record.
void refuse_grid_inductor(const Section& s) {
  if (const toml::node* n = s.t.get("Xg")) {
    // An Xg beside a measured node keeps a free alternation there.
    fail(*n, s.source_name,
         s.name +
             " filter: 'Xg' is not a field of the record: a grid-side inductor with no node "
             "between it and the transformer is merged into the transformer's leakage in the "
             "network data, exact for every branch current; with a "
             "measured node between them that node keeps a free alternation, which the engine "
             "does not build");
  }
}

control::GflFilterParams read_filter(const Section& s) {
  refuse_grid_inductor(s);
  Fields f = s.fields("filter");
  control::GflFilterParams p{
      .xf = f.number("Xf"), .rf = f.number("Rf"), .bf = f.number("Bf"), .rd = f.number("Rd")};
  f.finish();
  return p;
}

control::GflConverterParams read_converter(const Section& s) {
  Fields f = s.fields("converter");
  control::GflConverterParams p{
      .td_s = f.number("Td"), .m_max = f.number("Mmax"), .m_set = f.number("Mset")};
  f.finish();
  return p;
}

/// The chopper's turn-on and turn-off levels when the record names
/// none, Herzog, Roeder and De Doncker, Forsch Ingenieurwes 87 (2023)
/// 219-226, Sec. 3: U_DC,on = 1.13 U_DC,N and U_DC,off = 1.07 U_DC,N.
constexpr double kChopperVonPu = 1.13;
constexpr double kChopperVoffPu = 1.07;
/// The excess power the default resistor dissipates at V_off, the
/// inverter's rating on its own base, so r_ch = V_off^2 / 1 (the same
/// paper's R_B,max, Sec. 4.2, with the export of a bolted fault at 0).
constexpr double kChopperRatedExcessPu = 1.0;

control::GflChopper read_chopper(const Section& s) {
  Fields f = s.fields("chopper");
  control::GflChopper c;
  c.von_pu = f.number("Von", kChopperVonPu);
  c.voff_pu = f.number("Voff", kChopperVoffPu);
  c.r_pu = f.number("Rch", (c.voff_pu * c.voff_pu) / kChopperRatedExcessPu);
  f.finish();
  return c;
}

control::GflDcParams read_dc(const Section& s) {
  Fields f = s.fields("dc");
  control::GflDcParams p;
  const DcMode mode = f.choice("mode", kDcModes);
  p.vdc0_v = f.number("Vdc0");
  if (mode == DcMode::Power) {
    p.power = control::GflDcPower{.tdc_s = f.number("Tdc"),
                                  .eta = f.number("eta"),
                                  .vuv_pu = f.number("Vuv"),
                                  .tuv_s = f.number("Tuv")};
  }
  f.finish();
  return p;
}

control::GflCurrentParams read_current(const Section& s) {
  Fields f = s.fields("current");
  control::GflCurrentParams p{.kpc = f.number("Kpc"),
                              .kic = f.number("Kic"),
                              .tim_s = f.number("Tim"),
                              .tff_s = f.number("Tff"),
                              .kff = f.number("kff"),
                              .xh = f.number("Xh")};
  f.finish();
  return p;
}

control::GflLimiterParams read_limiter(const Section& s) {
  Fields f = s.fields("limiter");
  control::GflLimiterParams p;
  p.imax = f.number("Imax");
  p.priority = f.choice("priority", kPriorities);
  p.id_min = f.number("Idmin", control::kNoLower);
  p.id_max = f.number("Idmax", control::kNoUpper);
  p.iq_min = f.number("Iqmin", control::kNoLower);
  p.iq_max = f.number("Iqmax", control::kNoUpper);
  f.finish();
  return p;
}

void read_outer_axes(Fields& f, control::GflOuterParams& p) {
  if (f.choice("d_mode", kDModes) == DMode::DcVoltage) {
    p.d = control::GflDcVoltageLoop{
        .kpv = f.number("Kpv"), .kiv = f.number("Kiv"), .tv_s = f.number("Tv")};
  } else {
    p.d = control::GflPowerLoop{.kpp = f.number("Kpp"), .kip = f.number("Kip")};
  }
  if (f.choice("q_mode", kQModes) == QMode::PowerFactor) {
    p.q = control::GflPowerFactorLoop{.amin_rad = f.number("Amin"), .amax_rad = f.number("Amax")};
  } else {
    p.q = control::GflReactivePowerLoop{};
  }
}

control::GflOuterParams read_outer(const Section& s) {
  Fields f = s.fields("outer");
  control::GflOuterParams p;
  read_outer_axes(f, p);
  p.tp_s = f.number("Tp");
  p.tq_s = f.number("Tq");
  p.kpq = f.number("Kpq");
  p.kiq = f.number("Kiq");
  f.finish();
  return p;
}

control::GflRideThroughParams read_ride_through(const Section& s) {
  Fields f = s.fields("ride_through");
  control::GflRideThroughParams p{.vrt1_pu = f.number("Vrt1"),
                                  .vrt2_pu = f.number("Vrt2"),
                                  .thold_s = f.number("Thold"),
                                  .krt = f.number("Krt"),
                                  .dip_max_per_s = f.number("dIpmax")};
  f.finish();
  return p;
}

}  // namespace

control::PllParams read_pll(const toml::table& t, std::string_view source_name) {
  Fields f(t, source_name, "pll");
  control::PllParams p{.kp = f.number("Kp"), .ki = f.number("Ki")};
  f.finish();
  return p;
}

grid::GflDynamics read_gfl(const toml::table& t, std::string_view source_name) {
  Fields f(t, source_name, "ibr_gfl");
  grid::GflDynamics r;
  r.bus = f.integer("bus");
  r.id = f.string("id");
  const std::string name = r.who();  // no origin yet: the key errors carry their own
  r.origin = source_origin(t.source(), source_name);
  f.set_context(name);
  r.mbase = f.number_opt("mbase");
  if (r.mbase && !util::is_positive_finite(*r.mbase)) {
    fail(*t.get("mbase"), source_name,
         name + ": mbase must be > 0, got " + std::to_string(*r.mbase));
  }
  const auto section = [&](std::string_view key) {
    return Section{.t = f.table(key), .source_name = source_name, .name = name};
  };
  r.params.filter = read_filter(section("filter"));
  r.params.converter = read_converter(section("converter"));
  r.params.dc = read_dc(section("dc"));
  if (const toml::table* ch = f.table_opt("chopper")) {
    if (!r.params.dc.power) {
      fail(*ch, source_name,
           name +
               ": a [ibr_gfl.chopper] table needs DC mode \"power\": in mode \"ideal\" u = 1 is "
               "held and no chopper acts");
    }
    r.params.dc.power->chopper =
        read_chopper(Section{.t = *ch, .source_name = source_name, .name = name});
  }
  r.params.current = read_current(section("current"));
  r.params.limiter = read_limiter(section("limiter"));
  r.params.outer = read_outer(section("outer"));
  if (const toml::table* rt = f.table_opt("ride_through")) {
    r.params.ride_through =
        read_ride_through(Section{.t = *rt, .source_name = source_name, .name = name});
  }
  r.params.pll = read_pll(f.table("pll"), source_name);
  f.finish();
  control::check_gfl_params(r.params, r.who());
  return r;
}

}  // namespace dommel::io::detail
