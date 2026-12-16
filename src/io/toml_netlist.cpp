#include "dommel/errors.hpp"
#include "dommel/io/toml.hpp"

#include "io/capped_file.hpp"
#include "io/simulation_toml.hpp"
#include "io/toml_fields.hpp"
#include <toml++/toml.hpp>

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <type_traits>
#include <unordered_set>
#include <utility>
#include <vector>

namespace dommel::io {

namespace {

using detail::fail;
using detail::Fields;
using detail::format_error;

std::vector<std::pair<double, double>> read_pwl_points(Fields& wf_fields,
                                                       std::string_view source_name,
                                                       const std::string& owner) {
  const auto& pts = wf_fields.array("points");
  std::vector<std::pair<double, double>> out;
  out.reserve(pts.size());
  for (auto&& item : pts) {
    const auto* row = item.as_array();
    if (row == nullptr || row->size() != 2) {
      fail(item, source_name,
           "element '" + owner + "' waveform: 'points' entries must be [t, v] pairs");
    }
    const auto t = row->get(0)->value<double>();
    if (!t) {
      fail(item, source_name, "element '" + owner + "' waveform: 'points' entries must be numbers");
    }
    const auto v = row->get(1)->value<double>();
    if (!v) {
      fail(item, source_name, "element '" + owner + "' waveform: 'points' entries must be numbers");
    }
    out.emplace_back(*t, *v);
  }
  return out;
}

Waveform read_waveform(const toml::table& wf, std::string_view source_name,
                       const std::string& owner) {
  Fields f(wf, source_name, "element '" + owner + "' waveform");
  const std::string kind = f.string("kind");
  if (kind == "dc") {
    const double value = f.number("value");
    f.finish();
    return Dc{.value = value};
  }
  if (kind == "step") {
    const double amplitude = f.number("amplitude");
    const double t0 = f.number("t0");
    f.finish();
    return Step{.amplitude = amplitude, .t0 = t0};
  }
  if (kind == "sine") {
    const double amplitude = f.number("amplitude");
    const double freq_hz = f.number("freq_hz");
    const double phase_rad = f.number("phase_rad", 0.0);
    const double offset = f.number("offset", 0.0);
    f.finish();
    return Sine{
        .amplitude = amplitude, .freq_hz = freq_hz, .phase_rad = phase_rad, .offset = offset};
  }
  if (kind == "ramp") {
    const double slope = f.number("slope");
    const double t0 = f.number("t0");
    f.finish();
    return Ramp{.slope = slope, .t0 = t0};
  }
  if (kind == "pwl") {
    auto points = read_pwl_points(f, source_name, owner);
    f.finish();
    return Pwl{.points = std::move(points)};
  }
  fail(*wf.get("kind"), source_name,
       "element '" + owner + "' waveform: unknown kind '" + kind + "'");
}

/// Runs `make` and, if it throws `NetlistError` (a semantic error from
/// `Netlist::add_*`, e.g. a non-positive parameter or duplicate name),
/// rethrows it tagged with `elem`'s file and line so every error out of the
/// reader has the same "<file>:<line>: <reason>" shape.
template <class Fn>
void commit(const toml::table& elem, std::string_view source_name, Fn&& make) {
  try {
    std::forward<Fn>(make)();
  } catch (const NetlistError& e) {
    fail(elem, source_name, e.what());
  }
}

void read_element(Netlist& net, const toml::table& elem, std::string_view source_name) {
  Fields f(elem, source_name, "element");
  const std::string type = f.string("type");
  const std::string name = f.string("name");
  f.set_context("element '" + name + "'");

  if (type == "resistor") {
    const auto nodes = f.node_list("nodes", 2);
    const double r = f.number("r");
    f.finish();
    const NodeId a = net.node(nodes.at(0));
    const NodeId b = net.node(nodes.at(1));
    commit(elem, source_name, [&] { net.add_resistor(name, a, b, r); });
  } else if (type == "inductor") {
    const auto nodes = f.node_list("nodes", 2);
    const double l = f.number("l");
    f.finish();
    const NodeId a = net.node(nodes.at(0));
    const NodeId b = net.node(nodes.at(1));
    commit(elem, source_name, [&] { net.add_inductor(name, a, b, l); });
  } else if (type == "capacitor") {
    const auto nodes = f.node_list("nodes", 2);
    const double c = f.number("c");
    f.finish();
    const NodeId a = net.node(nodes.at(0));
    const NodeId b = net.node(nodes.at(1));
    commit(elem, source_name, [&] { net.add_capacitor(name, a, b, c); });
  } else if (type == "voltage_source") {
    const auto nodes = f.node_list("nodes", 2);
    const Waveform w = read_waveform(f.table("waveform"), source_name, name);
    f.finish();
    const NodeId pos = net.node(nodes.at(0));
    const NodeId neg = net.node(nodes.at(1));
    commit(elem, source_name, [&] { net.add_voltage_source(name, pos, neg, w); });
  } else if (type == "current_source") {
    const auto nodes = f.node_list("nodes", 2);
    const Waveform w = read_waveform(f.table("waveform"), source_name, name);
    f.finish();
    const NodeId from = net.node(nodes.at(0));
    const NodeId to = net.node(nodes.at(1));
    commit(elem, source_name, [&] { net.add_current_source(name, from, to, w); });
  } else if (type == "switch") {
    const auto nodes = f.node_list("nodes", 2);
    const bool initially_closed = f.boolean("initially_closed");
    auto toggle_times = f.number_array("toggle_times", {});
    const double r_on = f.number("r_on", 1e-6);
    const double r_off = f.number("r_off", 1e9);
    f.finish();
    const NodeId a = net.node(nodes.at(0));
    const NodeId b = net.node(nodes.at(1));
    commit(elem, source_name, [&] {
      net.add_switch(name, a, b, initially_closed, std::move(toggle_times), r_on, r_off);
    });
  } else if (type == "line") {
    const auto nodes = f.node_list("nodes", 2);
    const double zc = f.number("zc");
    const double tau = f.number("tau");
    f.finish();
    const NodeId a = net.node(nodes.at(0));
    const NodeId b = net.node(nodes.at(1));
    commit(elem, source_name, [&] { net.add_line(name, a, b, zc, tau); });
  } else if (type == "transformer") {
    const auto nodes = f.node_list("nodes", 4);
    const double ratio = f.number("ratio");
    const double l_leak = f.number("l_leak");
    const double r_winding = f.number("r_winding", 0.0);
    f.finish();
    const NodeId p1 = net.node(nodes.at(0));
    const NodeId p2 = net.node(nodes.at(1));
    const NodeId s1 = net.node(nodes.at(2));
    const NodeId s2 = net.node(nodes.at(3));
    commit(elem, source_name,
           [&] { net.add_transformer(name, p1, p2, s1, s2, ratio, l_leak, r_winding); });
  } else if (type == "coupled_inductor") {
    const auto nodes_from = f.string_array("nodes_from");
    const auto nodes_to = f.string_array("nodes_to");
    auto l = f.number_array("l");
    f.finish();
    std::vector<NodeId> from, to;
    from.reserve(nodes_from.size());
    to.reserve(nodes_to.size());
    for (const auto& nm : nodes_from) {
      from.push_back(net.node(nm));
    }
    for (const auto& nm : nodes_to) {
      to.push_back(net.node(nm));
    }
    commit(elem, source_name,
           [&] { net.add_coupled_inductor(name, std::move(from), std::move(to), std::move(l)); });
  } else if (type == "pi_line") {
    const auto nodes = f.node_list("nodes", 2);
    const double r_per_m = f.number("r_per_m");
    const double l_per_m = f.number("l_per_m");
    const double c_per_m = f.number("c_per_m");
    const double length_m = f.number("length_m");
    const int sections = f.integer("sections");
    f.finish();
    const NodeId a = net.node(nodes.at(0));
    const NodeId b = net.node(nodes.at(1));
    commit(elem, source_name,
           [&] { net.add_pi_line(name, a, b, r_per_m, l_per_m, c_per_m, length_m, sections); });
  } else {
    fail(*elem.get("type"), source_name, "element '" + name + "': unknown type '" + type + "'");
  }
}

Case build_case(const toml::table& doc, std::string_view source_name) {
  Case result;
  Fields top(doc, source_name, "case");

  const detail::SimulationTable simulation =
      detail::read_simulation_table(top.table("simulation"), source_name);
  result.options = simulation.options;
  result.steady_state_hz = simulation.steady_state_hz;

  if (const auto* elements = top.array_opt("element")) {
    for (auto&& item : *elements) {
      const auto* et = item.as_table();
      if (et == nullptr) {
        fail(item, source_name, "element: must be a table (use [[element]])");
      }
      read_element(result.netlist, *et, source_name);
    }
  }

  if (const auto* out = top.table_opt("output")) {
    Fields f(*out, source_name, "output");
    result.probes = f.string_array("probes");
    f.finish();
  }

  top.finish();
  return result;
}

}  // namespace

Case parse_toml(std::string_view text, std::string_view source_name) {
  try {
    const toml::table doc = toml::parse(text, source_name);
    return build_case(doc, source_name);
  } catch (const toml::parse_error& e) {
    throw NetlistError(format_error(e.source(), source_name, e.description()));
  }
}

Case read_toml(const std::filesystem::path& path) {
  const std::string path_str = path.string();
  try {
    const toml::table doc = toml::parse(detail::read_capped(path, detail::kTomlFile), path_str);
    return build_case(doc, path_str);
  } catch (const toml::parse_error& e) {
    throw NetlistError(format_error(e.source(), path_str, e.description()));
  }
}

}  // namespace dommel::io
