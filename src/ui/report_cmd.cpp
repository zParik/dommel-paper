#include "ui/report_cmd.hpp"

#include "dommel/io/grid_case.hpp"

#include "cli/live_layout.hpp"
#include "ui/diagram_cmd.hpp"
#include "ui/figure.hpp"
#include "ui/report.hpp"
#include "ui/run_dir.hpp"
#include "ui/run_table.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <fstream>
#include <limits>
#include <map>
#include <ostream>
#include <set>
#include <stdexcept>

namespace dommel::ui {

namespace {

// At most this many attacked devices get their own P and Q plot; a case
// attacking more is summarised by the events table.
constexpr std::size_t kMaxAttackPlots = 4;

struct Inputs {
  std::filesystem::path dir;
  std::string manifest;
  RunTable run;
  std::optional<io::GridCase> grid;
  std::string grid_error;
  ReportTable requirements;
  ReportTable protection;
  ReportTable fleet;
  ReportTable events;
};

Inputs read_inputs(const std::filesystem::path& dir) {
  for (const std::string_view f : kReportInputs) {
    if (!std::filesystem::is_regular_file(dir / f)) {
      throw std::runtime_error(
          std::format("{}: missing {} (press w in dommel tui to write it)", dir.string(), f));
    }
  }
  Inputs in;
  in.dir = dir;
  in.manifest = read_text(dir / "manifest.json", kMaxRunFileBytes);
  in.run = read_run_table(dir / "run.csv");
  in.requirements = read_tsv(read_text(dir / "requirements.tsv", kMaxRunFileBytes));
  in.protection = read_tsv(read_text(dir / "protection.tsv", kMaxRunFileBytes));
  in.fleet = read_tsv(read_text(dir / "fleet.tsv", kMaxRunFileBytes));
  in.events = read_tsv(read_text(dir / "events.tsv", kMaxRunFileBytes));
  if (in.run.time.empty()) {
    throw std::runtime_error((dir / "run.csv").string() + ": no rows");
  }
  const std::optional<std::string> case_path = json_string_field(in.manifest, "case");
  if (!case_path) {
    throw std::runtime_error((dir / "manifest.json").string() + ": no \"case\" field");
  }
  try {
    in.grid = io::read_grid_case(std::filesystem::path(*case_path));
  } catch (const std::exception& e) {
    in.grid_error = e.what();
  }
  return in;
}

std::string field_or(const std::string& json, std::string_view key) {
  return json_string_field(json, key).value_or("not recorded");
}

std::string case_title(const std::string& manifest) {
  const std::filesystem::path p(json_string_field(manifest, "case").value_or("run"));
  return p.has_parent_path() ? p.parent_path().filename().string() + "/" + p.filename().string()
                             : p.filename().string();
}

std::vector<std::pair<std::string, std::string>> facts(const Inputs& in) {
  const RunTable& r = in.run;
  const bool rms = in.manifest.find("\"--fidelity\", \"rms\"") != std::string::npos;
  std::vector<std::pair<std::string, std::string>> out = {
      {"case", json_string_field(in.manifest, "case").value_or("not recorded")},
      {"fidelity", rms ? "RMS" : "EMT"},
      {"recorded step",
       r.time.size() > 1 ? std::format("{:.6g} s", r.time[1] - r.time[0]) : "one row"},
      {"run end", std::format("{:.6g} s", r.time.back())},
      {"written (UTC)", field_or(in.manifest, "written_utc")},
      {"git SHA", field_or(in.manifest, "git_sha")},
      {"binary SHA-256", field_or(in.manifest, "binary_sha256")},
  };
  return out;
}

// "54 formulas in 1 requirement: 54 UNDECIDED" from the requirements
// table: every verdict is counted as written, so an undecided run never
// reads as a pass.
std::string requirements_summary(const ReportTable& t) {
  std::set<std::string> specs;
  std::map<std::string, std::size_t> verdicts;
  for (const std::vector<std::string>& row : t.rows) {
    if (row.size() > 2) {
      specs.insert(row[0]);
      ++verdicts[row[2]];
    }
  }
  if (specs.empty()) {
    return "no requirements in this case";
  }
  std::string tally;
  for (const auto& [verdict, n] : verdicts) {
    tally += std::format("{}{} {}", tally.empty() ? "" : ", ", n, verdict);
  }
  const std::size_t formulas = t.rows.size();
  return std::format("{} formula{} in {} requirement{}: {}", formulas, formulas == 1 ? "" : "s",
                     specs.size(), specs.size() == 1 ? "" : "s", tally);
}

// "3 inverters: 2 normal, 1 current limited" from a table's `column`.
std::string count_summary(const ReportTable& t, std::string_view column, std::string_view noun) {
  const auto it = std::ranges::find(t.header, column);
  if (t.rows.empty() || it == t.header.end()) {
    return {};
  }
  const auto c = static_cast<std::size_t>(it - t.header.begin());
  std::map<std::string, std::size_t> n;
  for (const std::vector<std::string>& row : t.rows) {
    ++n[c < row.size() ? row[c] : std::string()];
  }
  std::string out = std::format("{} {}:", t.rows.size(), noun);
  bool first = true;
  for (const auto& [value, count] : n) {
    out += std::format("{} {} {}", first ? "" : ",", count, value);
    first = false;
  }
  return out;
}

// The instant of the lowest recorded vt, else the binding sample of the
// smallest-margin formula, else the end of the run; with the rule's name.
std::pair<double, std::string> worst_instant(const Inputs& in) {
  double lowest = std::numeric_limits<double>::infinity();
  double at = 0.0;
  std::string bus;
  for (std::size_t c = 0; c < in.run.names.size(); ++c) {
    if (!in.run.names[c].starts_with("vt(")) {
      continue;
    }
    for (std::size_t r = 0; r < in.run.time.size(); ++r) {
      const double v = in.run.values[c][r];
      if (std::isfinite(v) && v < lowest) {
        lowest = v;
        at = in.run.time[r];
        bus = in.run.names[c];
      }
    }
  }
  if (std::isfinite(lowest)) {
    return {at, std::format("the lowest recorded bus voltage, {} = {:.4g} pu", bus, lowest)};
  }
  constexpr std::size_t kSampleColumn = 5;
  if (!in.requirements.rows.empty() && in.requirements.rows.front().size() > kSampleColumn &&
      !in.requirements.rows.front()[kSampleColumn].empty()) {
    return {std::stod(in.requirements.rows.front()[kSampleColumn]),
            "the binding sample of the smallest-margin formula (no bus voltage recorded)"};
  }
  return {in.run.time.back(), "the end of the run (no bus voltage and no requirement recorded)"};
}

std::optional<ReportFigure> group_figure(const Inputs& in, const LiveLayout& layout,
                                         std::vector<std::string> globs, PaneContext c,
                                         std::string caption) {
  const std::vector<Group> groups =
      folded_groups(layout, globs, c.t0_s, c.t1_s, in.run.time.size());
  if (groups.empty()) {
    return std::nullopt;
  }
  std::vector<PlotSpec> specs;
  for (const Group& g : groups) {
    specs.push_back(svg_plot_spec(g, c, kPanelBox.width_px));
  }
  return ReportFigure{.caption = std::move(caption),
                      .svg = stack_svg(specs, Theme::Light, kPanelBox)};
}

// The two buses whose recorded vt falls lowest, lowest first.
std::vector<std::string> lowest_buses(const LiveLayout& layout, const Inputs& in, double t0,
                                      double t1) {
  const std::vector<std::string> vt = {"vt(*)"};
  const std::vector<Group> g = folded_groups(layout, vt, t0, t1, in.run.time.size());
  if (g.empty()) {
    return {};
  }
  std::vector<std::pair<double, std::string>> lows;
  for (const GroupSeries& s : g.front().series) {
    if (const std::optional<Bucket> e = extent(s.fold.buckets())) {
      lows.emplace_back(e->min, s.element);
    }
  }
  std::ranges::sort(lows);
  std::vector<std::string> out;
  constexpr std::size_t kLowest = 2;
  for (std::size_t i = 0; i < lows.size() && i < kLowest; ++i) {
    out.push_back(lows[i].second);
  }
  return out;
}

std::vector<ReportFigure> plots(const Inputs& in, const std::vector<LiveMark>& marks) {
  std::vector<ReportFigure> out;
  if (std::filesystem::is_regular_file(in.dir / "binding.svg")) {
    std::string svg = read_text(in.dir / "binding.svg", kMaxRunFileBytes);
    const std::size_t open = svg.find("<svg");
    out.push_back({.caption = "The signal the binding requirement scores, with its bands, as the "
                              "terminal view drew it.",
                   .svg = open == std::string::npos ? svg : svg.substr(open)});
  }
  const LiveLayout layout = table_layout(in.run);
  PaneContext c;
  c.marks = marks;
  c.t0_s = in.run.time.front();
  c.t1_s = in.run.time.back();
  if (auto f = group_figure(in, layout, {"freq(*)", "f_bus(*)", "speed(*)"}, c,
                            "Frequency and machine speed, every recorded column.")) {
    out.push_back(std::move(*f));
  }
  PaneContext v = c;
  v.prefer = lowest_buses(layout, in, c.t0_s, c.t1_s);
  v.prefer_why = {"(lowest)", "(second lowest)"};
  if (auto f = group_figure(in, layout, {"vt(*)"}, v,
                            "Bus voltages: the two lowest buses as lines, the other buses as "
                            "their min..max band.")) {
    out.push_back(std::move(*f));
  }
  if (in.grid) {
    std::vector<std::string> globs;
    for (const cyber::Params& p : in.grid->perturbations) {
      if (globs.size() < 2 * kMaxAttackPlots &&
          std::ranges::find(globs, "pe(" + p.device + ")") == globs.end()) {
        globs.push_back("pe(" + p.device + ")");
        globs.push_back("qe(" + p.device + ")");
      }
    }
    if (!globs.empty()) {
      if (auto f = group_figure(in, layout, globs, c,
                                "Active and reactive power of the attacked "
                                "devices that the run recorded.")) {
        out.push_back(std::move(*f));
      }
    }
  }
  return out;
}

std::optional<ReportFigure> diagram(const Inputs& in, const std::filesystem::path& layout_dir) {
  if (!in.grid) {
    return std::nullopt;
  }
  const Network net = network_of(*in.grid);
  std::string note;
  const Layout layout = cached_layout(net, layout_dir, note);
  const auto [t, rule] = worst_instant(in);
  DiagramView view{.net = &net,
                   .layout = &layout,
                   .colour = DiagramColour::Voltage,
                   .marks = case_marks(*in.grid),
                   .title = case_title(in.manifest)};
  colour_from_run(view, in.run, t);
  return ReportFigure{
      .caption = std::format("The network at t = {:.4f} s, {}.", view.t_s.value_or(t), rule),
      .svg = render_diagram_svg(view, Theme::Light)};
}

}  // namespace

std::string build_report(const std::filesystem::path& dir,
                         const std::filesystem::path& layout_dir) {
  const Inputs in = read_inputs(dir);
  RunReport r{
      .title = case_title(in.manifest),
      .facts = facts(in),
      .requirements_summary = requirements_summary(in.requirements),
      .requirements = in.requirements,
      .protection_summary = count_summary(in.protection, "relay", "relay elements by relay"),
      .protection = in.protection,
      .fleet_summary = count_summary(in.fleet, "state", "inverters by state"),
      .fleet = in.fleet,
      .plots = {},
      .diagram = diagram(in, layout_dir),
      .events = in.events};
  if (!in.grid) {
    r.facts.emplace_back("case read", in.grid_error);
  }
  r.plots = plots(in, in.grid ? cli::marks_of(*in.grid) : std::vector<LiveMark>{});
  return render_report_html(r);
}

int report_command(std::span<const std::string_view> args, std::ostream& out, std::ostream& err) {
  std::optional<std::filesystem::path> dir;
  std::optional<std::filesystem::path> file;
  for (std::size_t i = 0; i < args.size(); ++i) {
    if (args[i] == "--out" && i + 1 < args.size()) {
      file = std::filesystem::path(args[++i]);
    } else if (!args[i].starts_with("--") && !dir) {
      dir = std::filesystem::path(args[i]);
    } else {
      err << "dommel: error: report: unexpected argument '" << args[i]
          << "' (dommel report <run-dir> [--out <file.html>])\n";
      return 2;
    }
  }
  if (!dir) {
    err << "dommel: error: report needs a run directory (dommel report <run-dir>)\n";
    return 2;
  }
  const std::filesystem::path target = file.value_or(*dir / "report.html");
  try {
    const std::string html = build_report(*dir, std::filesystem::path("dommel-out") / "layout");
    std::ofstream f(target, std::ios::binary);
    f << html;
    if (!f) {
      throw std::runtime_error("failed writing " + target.string());
    }
    out << "wrote " << target.string() << '\n';
    return 0;
  } catch (const std::exception& e) {
    err << "dommel: error: report: " << e.what() << '\n';
    return 2;
  }
}

}  // namespace dommel::ui
