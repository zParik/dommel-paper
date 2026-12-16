#include "ui/plot_cmd.hpp"

#include "dommel/errors.hpp"
#include "dommel/io/grid_case.hpp"

#include "cli/live_layout.hpp"
#include "ui/convert.hpp"
#include "ui/figure.hpp"
#include "ui/run_dir.hpp"
#include "ui/run_table.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <format>
#include <optional>
#include <ostream>
#include <stdexcept>
#include <system_error>

namespace dommel::ui {

namespace {

constexpr std::string_view kUsage =
    "usage: dommel plot <run.csv | run-dir> [--signals <glob>[,<glob>...]]\n"
    "                   [--preset frequency|voltage|machines|power|inverters]\n"
    "                   [--t0 <s>] [--t1 <s>] [--theme light|dark] --out <fig.svg|.pdf|.png>\n";

struct PlotArgs {
  std::filesystem::path run;
  std::vector<std::string> globs;
  std::optional<double> t0_s;
  std::optional<double> t1_s;
  Theme theme = Theme::Light;
  std::filesystem::path out;
};

std::vector<std::string> split_list(std::string_view text) {
  std::vector<std::string> items;
  while (!text.empty()) {
    const std::size_t comma = text.find(',');
    if (comma != 0) {
      items.emplace_back(text.substr(0, comma));
    }
    text = comma == std::string_view::npos ? std::string_view{} : text.substr(comma + 1);
  }
  return items;
}

std::optional<double> parse_seconds(std::string_view v) {
  double x = 0.0;
  const auto [end, ec] = std::from_chars(v.data(), v.data() + v.size(), x);
  if (ec != std::errc{} || end != v.data() + v.size()) {
    return std::nullopt;
  }
  return x;
}

// Applies one option with a value; false (and a message) on a bad value.
bool apply_option(std::string_view opt, std::string_view v, PlotArgs& a, std::ostream& err) {
  if (opt == "--signals") {
    for (std::string& g : split_list(v)) {
      a.globs.push_back(std::move(g));
    }
  } else if (opt == "--preset") {
    const std::vector<std::string> kinds = named_preset(v);
    if (kinds.empty()) {
      err << "dommel: error: plot: --preset takes frequency, voltage, machines, power or "
             "inverters, got '"
          << v << "'\n";
      return false;
    }
    for (const std::string& k : kinds) {
      a.globs.push_back(k + "(*)");
    }
  } else if (opt == "--t0" || opt == "--t1") {
    const std::optional<double> s = parse_seconds(v);
    if (!s) {
      err << "dommel: error: plot: " << opt << " takes a time in s, got '" << v << "'\n";
      return false;
    }
    (opt == "--t0" ? a.t0_s : a.t1_s) = s;
  } else if (opt == "--theme") {
    if (v != "light" && v != "dark") {
      err << "dommel: error: plot: --theme takes light or dark, got '" << v << "'\n";
      return false;
    }
    a.theme = v == "dark" ? Theme::Dark : Theme::Light;
  } else {
    a.out = std::filesystem::path(v);
  }
  return true;
}

std::optional<PlotArgs> parse(std::span<const std::string_view> args, std::ostream& err) {
  constexpr std::array<std::string_view, 6> kValued = {"--signals", "--preset", "--t0",
                                                       "--t1",      "--theme",  "--out"};
  PlotArgs a;
  for (std::size_t i = 0; i < args.size(); ++i) {
    const std::string_view x = args[i];
    if (std::ranges::find(kValued, x) != kValued.end()) {
      if (i + 1 >= args.size()) {
        err << "dommel: error: plot: " << x << " needs a value\n" << kUsage;
        return std::nullopt;
      }
      if (!apply_option(x, args[++i], a, err)) {
        return std::nullopt;
      }
    } else if (x.starts_with("--")) {
      err << "dommel: error: plot: unknown option '" << x << "'\n" << kUsage;
      return std::nullopt;
    } else if (a.run.empty()) {
      a.run = std::filesystem::path(x);
    } else {
      err << "dommel: error: plot: takes one run, got a second: " << x << '\n';
      return std::nullopt;
    }
  }
  if (a.run.empty() || a.out.empty()) {
    err << "dommel: error: plot needs a run and --out\n" << kUsage;
    return std::nullopt;
  }
  return a;
}

std::string plot_svg(const PlotArgs& a, const RunPaths& paths, std::ostream& out) {
  const RunTable table = read_run_table(paths.csv);
  const LiveLayout layout = table_layout(table);
  const double t0 = a.t0_s.value_or(table.time.front());
  const double t1 = a.t1_s.value_or(table.time.back());
  if (!(t1 > t0)) {
    throw std::runtime_error(std::format("the window [{}, {}] s is empty", t0, t1));
  }
  const std::vector<Group> groups = folded_groups(layout, a.globs, t0, t1, table.time.size());
  if (groups.empty()) {
    throw std::runtime_error(
        std::format("no recorded column of {} matches the selection (dommel show {} lists them)",
                    paths.csv.string(), paths.csv.string()));
  }
  std::string note;
  PaneContext c;
  c.marks = run_marks(paths.dir, note);
  c.t0_s = t0;
  c.t1_s = t1;
  if (!note.empty()) {
    out << "note: " << note << '\n';
  }
  std::vector<PlotSpec> specs;
  specs.reserve(groups.size());
  for (const Group& g : groups) {
    specs.push_back(svg_plot_spec(g, c, kPanelBox.width_px));
  }
  return stack_svg(specs, a.theme, kPanelBox);
}

}  // namespace

std::vector<std::string> named_preset(std::string_view name) {
  constexpr std::array<std::string_view, 5> kNames = {"frequency", "voltage", "machines", "power",
                                                      "inverters"};
  const auto it = std::ranges::find(kNames, name);
  if (it == kNames.end()) {
    return {};
  }
  return preset_kinds(static_cast<int>(it - kNames.begin()) + 1);
}

std::vector<LiveMark> run_marks(const std::filesystem::path& run_dir, std::string& note) {
  note.clear();
  const std::filesystem::path manifest = run_dir / "manifest.json";
  std::error_code ec;
  if (!std::filesystem::is_regular_file(manifest, ec)) {
    note = std::format("no manifest.json in {}; event marks not drawn", run_dir.string());
    return {};
  }
  const std::optional<std::string> case_path =
      json_string_field(read_text(manifest, kMaxRunFileBytes), "case");
  if (!case_path) {
    note = std::format("{} names no case; event marks not drawn", manifest.string());
    return {};
  }
  try {
    return cli::marks_of(io::read_grid_case(*case_path));
  } catch (const Error& e) {
    note = std::format("the run's case {} did not read ({}); event marks not drawn", *case_path,
                       e.what());
    return {};
  }
}

int plot_command(std::span<const std::string_view> args, std::ostream& out, std::ostream& err) {
  const std::optional<PlotArgs> a = parse(args, err);
  if (!a) {
    return 2;
  }
  const std::optional<FigureFormat> format = figure_format(a->out);
  if (!format) {
    err << "dommel: error: plot: --out must end in .svg, .pdf or .png, got " << a->out.string()
        << '\n';
    return 2;
  }
  try {
    const std::string svg = svg_file(plot_svg(*a, run_paths(a->run), out));
    std::string note;
    write_figure(svg, a->out, *format, note);
    out << "wrote " << a->out.string() << (note.empty() ? "" : " (" + note + ")") << '\n';
    return 0;
  } catch (const std::exception& e) {
    err << "dommel: error: plot: " << e.what() << '\n';
    return 2;
  }
}

}  // namespace dommel::ui
