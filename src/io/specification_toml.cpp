#include "io/specification_toml.hpp"

#include "dommel/errors.hpp"
#include "dommel/grid/dynamics.hpp"
#include "dommel/stl/params.hpp"

#include "io/toml_fields.hpp"
#include <toml++/toml.hpp>

#include <algorithm>
#include <climits>
#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::io::detail {

namespace {

/// The record's name becomes part of the summary lines, so it takes the
/// characters of a perturbation's name.
void check_name(const toml::table& t, std::string_view source_name, const std::string& name) {
  if (name.empty() || !std::ranges::all_of(name, name_char)) {
    fail(*t.get("name"), source_name,
         "specification: 'name' must be letters, digits, '_' or '-', got \"" + name + "\"");
  }
}

stl::Template read_template(Fields& f, const toml::table& t, std::string_view source_name,
                            const std::string& context) {
  const std::string value = f.string("template");
  if (const std::optional<stl::Template> k = stl::template_named(value)) {
    return *k;
  }
  fail(*t.get("template"), source_name,
       context +
           ": 'template' must be one of \"frequency_band\", \"rocof\", \"envelope\", "
           "\"damping\", got \"" +
           value + "\"");
}

std::optional<std::vector<std::string>> read_names(Fields& f, const toml::table& t,
                                                   std::string_view key) {
  if (!t.contains(key)) {
    (void)f.array_opt(key);
    return std::nullopt;
  }
  return f.string_array(key);
}

std::optional<std::vector<double>> read_numbers(Fields& f, const toml::table& t,
                                                std::string_view key) {
  if (!t.contains(key)) {
    (void)f.array_opt(key);
    return std::nullopt;
  }
  return f.number_array(key);
}

std::vector<int> read_buses(Fields& f, std::string_view source_name, const std::string& context) {
  std::vector<int> out;
  if (const toml::array* a = f.array_opt("buses")) {
    for (auto&& item : *a) {
      const std::optional<std::int64_t> v = item.value_exact<std::int64_t>();
      if (!v || *v <= 0 || *v > INT_MAX) {
        fail(item, source_name, context + ": 'buses' entries must be positive bus numbers");
      }
      out.push_back(static_cast<int>(*v));
    }
  }
  return out;
}

/// The word `key` names, looked up by `named` (stl::damping_signal_named and
/// the like), or nothing when the table leaves it out; a word `named` does
/// not know fails naming `spellings`.
template <class Named>
auto read_word(Fields& f, const toml::table& t, std::string_view source_name,
               const std::string& context, std::string_view key, const Named& named,
               std::string_view spellings) -> decltype(named(std::string_view())) {
  if (!t.contains(key)) {
    (void)f.number_opt(key);
    return std::nullopt;
  }
  const std::string value = f.string(key);
  if (const auto v = named(value)) {
    return v;
  }
  fail(*t.get(key), source_name,
       context + ": '" + std::string(key) + "' must be " + std::string(spellings) + ", got \"" +
           value + "\"");
}

/// Every [[ibr]] record's bus, then every [[ibr_gfl]] record's, each once: the
/// vt_fund damping instance's default.
std::vector<int> inverter_buses(const std::optional<grid::Dynamics>& dynamics) {
  std::vector<int> out;
  const auto add = [&out](const auto& records) {
    for (const auto& r : records) {
      if (std::ranges::find(out, r.bus) == out.end()) {
        out.push_back(r.bus);
      }
    }
  };
  if (dynamics) {
    add(dynamics->ibrs);
    add(dynamics->gfls);
  }
  return out;
}

}  // namespace

stl::Params read_specification(const toml::table& t, std::string_view source_name,
                               const std::optional<grid::Dynamics>& dynamics) {
  Fields f(t, source_name, "specification");
  stl::Params p;
  p.origin = source_origin(t.source(), source_name);
  p.name = f.string("name");
  check_name(t, source_name, p.name);
  const std::string context = "specification '" + p.name + "'";
  f.set_context(context);
  p.kind = read_template(f, t, source_name, context);
  p.t_a_s = f.number_opt("t_a_s");
  p.t_b_s = f.number_opt("t_b_s");
  p.machines = read_names(f, t, "machines");
  p.inverters = read_names(f, t, "inverters");
  p.buses = read_buses(f, source_name, context);
  p.f_lo_hz = f.number_opt("f_lo_hz");
  p.f_hi_hz = f.number_opt("f_hi_hz");
  p.resolution = read_word(f, t, source_name, context, "resolution", stl::resolution_named,
                           R"("common" or "native")");
  p.rocof_max_hz_per_s = f.number_opt("rocof_max_hz_per_s");
  p.t_r_s = f.number_opt("t_r_s");
  p.clearance_s = f.number_opt("clearance_s");
  p.under_pu = read_numbers(f, t, "under_pu");
  p.under_s = read_numbers(f, t, "under_s");
  p.over_pu = read_numbers(f, t, "over_pu");
  p.over_s = read_numbers(f, t, "over_s");
  p.signal = read_word(f, t, source_name, context, "signal", stl::damping_signal_named,
                       R"("speed_coi" or "vt_fund")");
  p.zeta_min = f.number_opt("zeta_min");
  p.f_m_hz = f.number_opt("f_m_hz");
  p.t_w_s = f.number_opt("t_w_s");
  p.eps_hz = f.number_opt("eps_hz");
  p.eps_pu = f.number_opt("eps_pu");
  p.t_ref_s = f.number_opt("t_ref_s");
  f.finish();
  if (p.kind == stl::Template::Damping && p.signal == stl::DampingSignal::VtFund &&
      p.buses.empty()) {
    p.buses = inverter_buses(dynamics);
  }
  stl::validate(p);
  return p;
}

}  // namespace dommel::io::detail
