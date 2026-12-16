#include "ui/diagram_cmd.hpp"

#include "dommel/errors.hpp"

#include "ui/convert.hpp"
#include "ui/run_dir.hpp"
#include "util/sha256.hpp"

#include <algorithm>
#include <charconv>
#include <format>
#include <fstream>
#include <map>
#include <sstream>
#include <system_error>
#include <type_traits>
#include <variant>

namespace dommel::ui {

namespace {

// A cached layout file is a few kB per hundred buses; 64 MiB guards a
// corrupt or foreign file far above the 4096-bus layout limit.
constexpr std::size_t kMaxLayoutFileBytes = std::size_t{64} << 20U;

std::string slurp(const std::filesystem::path& p) {
  std::error_code ec;
  const auto size = std::filesystem::file_size(p, ec);
  if (ec || size > kMaxLayoutFileBytes) {
    throw std::runtime_error(
        std::format("{}: unreadable or larger than {} bytes", p.string(), kMaxLayoutFileBytes));
  }
  std::ifstream f(p, std::ios::binary);
  std::ostringstream s;
  s << f.rdbuf();
  if (!f && !f.eof()) {
    throw std::runtime_error(p.string() + ": read failed");
  }
  return s.str();
}

std::size_t nearest_row(const RunTable& run, double t_s) {
  if (run.time.empty()) {
    throw std::invalid_argument("diagram: the run has no rows");
  }
  const auto it = std::ranges::lower_bound(run.time, t_s);
  if (it == run.time.end()) {
    return run.time.size() - 1;
  }
  const auto r = static_cast<std::size_t>(it - run.time.begin());
  return (r > 0 && t_s - run.time[r - 1] < *it - t_s) ? r - 1 : r;
}

struct DiagramArgs {
  std::string_view case_path;
  std::optional<std::string_view> run;
  std::optional<double> t_s;
  DiagramColour colour = DiagramColour::None;
  bool colour_set = false;
  std::optional<std::string_view> layout;
  Theme theme = Theme::Light;
  std::string_view out;
};

constexpr std::string_view kUsage =
    "usage: dommel diagram <case.toml> [--run <run-dir> --t <s>] [--colour voltage|state|none]\n"
    "                      [--layout <csv>] [--theme light|dark] --out <file.svg|.pdf|.png>\n";

bool parse_value(DiagramArgs& a, std::string_view key, std::string_view v, std::ostream& err) {
  if (key == "--run") {
    a.run = v;
  } else if (key == "--t") {
    double t = 0.0;
    const auto [end, ec] = std::from_chars(v.data(), v.data() + v.size(), t);
    if (ec != std::errc{} || end != v.data() + v.size()) {
      err << "dommel: error: diagram: --t takes a time in s, got '" << v << "'\n";
      return false;
    }
    a.t_s = t;
  } else if (key == "--colour") {
    a.colour_set = true;
    if (v == "voltage") {
      a.colour = DiagramColour::Voltage;
    } else if (v == "state") {
      a.colour = DiagramColour::State;
    } else if (v == "none") {
      a.colour = DiagramColour::None;
    } else {
      err << "dommel: error: diagram: --colour takes voltage, state or none, got '" << v << "'\n";
      return false;
    }
  } else if (key == "--layout") {
    a.layout = v;
  } else if (key == "--theme") {
    if (v != "light" && v != "dark") {
      err << "dommel: error: diagram: --theme takes light or dark, got '" << v << "'\n";
      return false;
    }
    a.theme = v == "dark" ? Theme::Dark : Theme::Light;
  } else if (key == "--out") {
    a.out = v;
  } else {
    err << "dommel: error: diagram: unknown option '" << key << "'\n" << kUsage;
    return false;
  }
  return true;
}

std::optional<DiagramArgs> parse(std::span<const std::string_view> args, std::ostream& err) {
  DiagramArgs a;
  for (std::size_t i = 0; i < args.size(); ++i) {
    const std::string_view x = args[i];
    if (!x.starts_with("--")) {
      if (!a.case_path.empty()) {
        err << "dommel: error: diagram takes one case file, got a second: " << x << '\n';
        return std::nullopt;
      }
      a.case_path = x;
      continue;
    }
    if (i + 1 >= args.size()) {
      err << "dommel: error: diagram: " << x << " needs a value\n";
      return std::nullopt;
    }
    if (!parse_value(a, x, args[++i], err)) {
      return std::nullopt;
    }
  }
  if (a.case_path.empty() || a.out.empty()) {
    err << "dommel: error: diagram needs a case file and --out\n" << kUsage;
    return std::nullopt;
  }
  if (a.t_s && !a.run) {
    err << "dommel: error: diagram: --t needs --run (the run whose values are drawn)\n";
    return std::nullopt;
  }
  if (a.colour != DiagramColour::None && !a.run) {
    err << "dommel: error: diagram: --colour needs --run (the run whose values are drawn)\n";
    return std::nullopt;
  }
  if (a.run && !a.colour_set) {
    a.colour = DiagramColour::Voltage;
  }
  return a;
}

}  // namespace

Network network_of(const io::GridCase& gc) {
  Network net;
  for (const grid::Bus& b : gc.network.buses) {
    net.buses.push_back({.number = b.number, .name = b.name});
  }
  for (const grid::Branch& b : gc.network.branches) {
    if (grid::branch_active(gc.network, b)) {
      net.branches.push_back(
          {.from = b.from, .to = b.to, .id = b.id, .transformer = b.is_transformer});
    }
  }
  std::vector<std::string> inverters;
  if (gc.dynamics) {
    for (const grid::IbrDynamics& d : gc.dynamics->ibrs) {
      inverters.push_back(std::format("{}_{}", d.bus, d.id));
    }
    for (const grid::GflDynamics& d : gc.dynamics->gfls) {
      inverters.push_back(std::format("{}_{}", d.bus, d.id));
    }
  }
  for (const grid::Generator& g : gc.network.generators) {
    const std::string name = std::format("{}_{}", g.bus, g.id);
    const bool inverter = std::ranges::find(inverters, name) != inverters.end();
    net.devices.push_back({.bus = g.bus,
                           .name = name,
                           .kind = inverter ? DeviceKind::Inverter : DeviceKind::Machine});
  }
  for (const grid::Load& l : gc.network.loads) {
    net.devices.push_back(
        {.bus = l.bus, .name = std::format("{}_{}", l.bus, l.id), .kind = DeviceKind::Load});
  }
  return net;
}

DiagramMarks case_marks(const io::GridCase& gc) {
  DiagramMarks m;
  for (const build::Event& e : gc.build.events) {
    std::visit(
        [&](const auto& ev) {
          using T = std::decay_t<decltype(ev)>;
          if constexpr (std::is_same_v<T, build::BusFault>) {
            m.faults.emplace_back(
                ev.bus, std::format("fault {:.3f} to {:.3f} s", ev.t, ev.t + ev.duration));
          } else if constexpr (std::is_same_v<T, build::GenTrip>) {
            m.tripped.push_back(std::format("{}_{}", ev.bus, ev.id));
          } else if constexpr (std::is_same_v<T, build::BranchOpen>) {
            m.opened.emplace_back(ev.from, ev.to);
          }
        },
        e);
  }
  for (const cyber::Params& p : gc.perturbations) {
    m.attacked.push_back(p.device);
  }
  return m;
}

Layout cached_layout(const Network& net, const std::filesystem::path& cache_dir,
                     std::string& note) {
  const std::string key = util::sha256_hex(topology_text(net));
  const std::filesystem::path file = cache_dir / (key + ".csv");
  std::error_code ec;
  if (std::filesystem::is_regular_file(file, ec)) {
    return read_layout_csv(net, slurp(file), file.string());
  }
  Layout l = stress_layout(net);
  std::filesystem::create_directories(cache_dir, ec);
  std::ofstream f(file, std::ios::binary);
  if (ec || !(f << layout_csv(net, l)) || !f.flush()) {
    note = std::format("layout cache {} not written", file.string());
  }
  return l;
}

void colour_from_run(DiagramView& view, const RunTable& run, double t_s) {
  const std::size_t r = nearest_row(run, t_s);
  std::map<std::string, std::size_t, std::less<>> col;
  for (std::size_t c = 0; c < run.names.size(); ++c) {
    col.emplace(run.names[c], c);
  }
  colour_view(view, run.time[r], [&](std::string_view name) -> std::optional<double> {
    const auto it = col.find(name);
    return it == col.end() ? std::nullopt : std::optional<double>(run.values[it->second][r]);
  });
}

int diagram_command(std::span<const std::string_view> args, std::ostream& out, std::ostream& err) {
  const std::optional<DiagramArgs> a = parse(args, err);
  if (!a) {
    return 2;
  }
  const std::optional<FigureFormat> format = figure_format(a->out);
  if (!format) {
    err << "dommel: error: diagram: --out must end in .svg, .pdf or .png, got '" << a->out << "'\n";
    return 2;
  }
  try {
    const io::GridCase gc = io::read_grid_case(std::filesystem::path(a->case_path));
    const Network net = network_of(gc);
    std::string note;
    const Layout layout =
        a->layout ? read_layout_csv(net, slurp(std::filesystem::path(*a->layout)),
                                    std::string(*a->layout))
                  : cached_layout(net, std::filesystem::path("dommel-out") / "layout", note);
    DiagramView view{.net = &net,
                     .layout = &layout,
                     .colour = a->colour,
                     .marks = case_marks(gc),
                     .title = std::filesystem::path(a->case_path).filename().string()};
    if (a->run) {
      const RunPaths paths = run_paths(std::filesystem::path(*a->run));
      const RunTable run = read_run_table(paths.csv);
      colour_from_run(view, run, a->t_s.value_or(run.time.empty() ? 0.0 : run.time.back()));
    }
    std::string conv;
    write_figure(svg_file(render_diagram_svg(view, a->theme)), std::filesystem::path(a->out),
                 *format, conv);
    if (!note.empty()) {
      out << "note: " << note << '\n';
    }
    out << "wrote " << a->out << (conv.empty() ? "" : " (" + conv + ")") << '\n';
    return 0;
  } catch (const std::exception& e) {
    err << "dommel: error: diagram: " << e.what() << '\n';
    return 2;
  }
}

}  // namespace dommel::ui
