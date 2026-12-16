#include "ui/live_plots.hpp"

#include "emt/probe_spec.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <map>
#include <stdexcept>
#include <string_view>

namespace dommel::ui {

namespace {

struct KindInfo {
  std::string_view kind;
  std::string_view title;
  std::string_view element_word;
};

// Titles of the kinds the presets and the hero plot use; any other kind is
// titled by its own name.
constexpr std::array<KindInfo, 19> kKinds = {{
    {"vt", "Bus voltage", "buses"},
    {"vt_fund", "Bus voltage, fundamental", "buses"},
    {"vt_fund_min", "Bus voltage, fundamental (lowest phase)", "buses"},
    {"vt_fund_max", "Bus voltage, fundamental (highest phase)", "buses"},
    {"speed", "Machine speed", "machines"},
    {"angle", "Machine angle", "machines"},
    {"pe", "Electrical power", "devices"},
    {"qe", "Reactive power", "devices"},
    {"freq", "Inverter PLL frequency", "inverters"},
    {"ip", "Inverter active current", "inverters"},
    {"iq", "Inverter reactive current", "inverters"},
    {"ipcmd", "Inverter active current command", "inverters"},
    {"iqcmd", "Inverter reactive current command", "inverters"},
    {"vterm", "Terminal voltage", "devices"},
    {"vdc", "DC voltage", "inverters"},
    {"f_meas", "Measured frequency (six-cycle)", "devices"},
    {"f_bus", "Bus frequency", "buses"},
    {"efd", "Field voltage", "machines"},
    {"pll_delta", "PLL angle", "inverters"},
}};

const KindInfo* info_of(std::string_view kind) {
  const auto it = std::ranges::find(kKinds, kind, &KindInfo::kind);
  return it == kKinds.end() ? nullptr : &*it;
}

// The monitor's derived signals (src/stl/monitor.cpp): the damping
// template's "q - A of <kind>" is in the unit of <kind>, and a device's
// "<name> - coi" deviation from the centre of inertia is a frequency.
constexpr std::string_view kDampingPrefix = "q - A of ";
constexpr std::string_view kCoiSuffix = " - coi";

std::string unit_of(std::string_view kind) {
  if (kind.starts_with(kDampingPrefix)) {
    return unit_of(kind.substr(kDampingPrefix.size()));
  }
  if (kind.ends_with(kCoiSuffix)) {
    return "Hz";
  }
  const std::optional<std::string_view> u = emt::detail::probe_unit(kind);
  return u ? std::string(*u) : "unit not listed";
}

std::string title_of(std::string_view kind) {
  if (const KindInfo* k = info_of(kind)) {
    return std::string(k->title);
  }
  if (kind.starts_with(kDampingPrefix)) {
    return "Damping margin";
  }
  return kind.ends_with(kCoiSuffix) ? std::string("Deviation from the centre of inertia")
                                    : std::string(kind);
}

Group make_group(std::string_view kind) {
  const KindInfo* k = info_of(kind);
  return {.title = title_of(kind),
          .kind = std::string(kind),
          .unit = unit_of(kind),
          .element_word = k != nullptr ? std::string(k->element_word) : "devices",
          .signals = {},
          .series = {}};
}

double swing(const BucketFold& f) {
  const std::optional<Bucket> e = extent(f.buckets());
  return e ? e->max - e->min : -1.0;
}

constexpr std::array<Token, kMaxPlotLines> kLineTokens = {Token::Rose, Token::Accent, Token::Amber,
                                                          Token::AccentDeep};

}  // namespace

std::string mark_text(const LiveMark& m) {
  // Rule P3's label, from the record: a fault names its clearing time and
  // length, an attack its window (the record holds no other end).
  if (m.attack) {
    return std::format("{}, {} to {}", m.label, time_text(m.t_s), time_text(m.t_s + m.duration_s));
  }
  if (m.duration_s > 0.0) {
    return std::format("{} at {}, cleared {} ({})", m.label, time_text(m.t_s),
                       time_text(m.t_s + m.duration_s), duration_text(m.duration_s));
  }
  return std::format("{} at {}", m.label, time_text(m.t_s));
}

std::string time_text(double t_s) {
  return std::format("{:.3f} s", t_s);  // times for people: 3 decimals (1 ms)
}

std::vector<std::string> preset_kinds(int preset) {
  switch (preset) {
    case 1:
      return {"speed", "freq"};
    case 2:
      return {"vt"};
    case 3:
      return {"speed", "angle"};
    case 4:
      return {"pe", "qe"};
    case 5:
      return {"ip", "iq"};
    default:
      throw std::out_of_range(std::format("preset_kinds: no preset {}", preset));
  }
}

std::string preset_name(int preset) {
  constexpr std::array<std::string_view, 5> kNames = {
      "Frequency", "Bus voltages", "Machine speeds and angles", "Active and reactive power",
      "Inverter currents"};
  if (preset < 1 || preset > 5) {
    throw std::out_of_range(std::format("preset_name: no preset {}", preset));
  }
  return std::string(kNames.at(static_cast<std::size_t>(preset - 1)));
}

std::optional<ProbeName> split_probe_name(std::string_view name) {
  const std::size_t open = name.find('(');
  if (open == std::string_view::npos || open == 0 || !name.ends_with(')')) {
    return std::nullopt;
  }
  return ProbeName{.kind = std::string(name.substr(0, open)),
                   .element = std::string(name.substr(open + 1, name.size() - open - 2))};
}

std::vector<Group> column_groups(const LiveLayout& layout) {
  std::vector<Group> out;
  std::map<std::string, std::size_t> at;
  for (const LiveColumn& c : layout.columns) {
    const std::optional<ProbeName> p = split_probe_name(c.name);
    if (!p) {
      continue;
    }
    auto [it, fresh] = at.try_emplace(p->kind, out.size());
    if (fresh) {
      out.push_back(make_group(p->kind));
    }
    Group& g = out[it->second];
    if (g.series.size() >= kMaxPlotSeries) {
      ++g.omitted;
      continue;
    }
    g.series.push_back({.element = p->element,
                        .view = {.data = c.data,
                                 .stride = 1,
                                 .time = layout.time,
                                 .row_step_s = 0.0,
                                 .states = nullptr,
                                 .present_bit = kLivePresent},
                        .fold = {}});
  }
  return out;
}

std::vector<Group> trace_groups(const LiveLayout& layout, std::size_t spec) {
  std::vector<Group> out;
  for (std::size_t t = 0; t < layout.traces.size(); ++t) {
    const LiveTraceView& v = layout.traces[t];
    for (std::size_t i = 0; i < v.signals.size(); ++i) {
      const LiveTraceSignal& s = v.signals[i];
      if (s.spec != spec) {
        continue;
      }
      const std::string kind = s.rule == LiveTraceRule::EnvelopeMin   ? "vt_fund_min"
                               : s.rule == LiveTraceRule::EnvelopeMax ? "vt_fund_max"
                               : split_probe_name(s.label) ? split_probe_name(s.label)->kind
                                                           : s.label;
      auto g =
          std::ranges::find_if(out, [&](const Group& x) { return x.kind == kind && x.trace == t; });
      if (g == out.end()) {
        out.push_back(make_group(kind));
        g = std::prev(out.end());
        g->trace = t;
        g->spec = spec;
        g->rule = s.rule;
      }
      if (g->series.size() >= kMaxPlotSeries) {
        ++g->omitted;
        continue;
      }
      const std::optional<ProbeName> p = split_probe_name(s.label);
      g->signals.push_back(i);
      g->series.push_back({.element = s.rule != LiveTraceRule::Other ? std::to_string(s.bus)
                                      : p                            ? p->element
                                                                     : s.label,
                           .view = {.data = v.values + i,
                                    .stride = v.signals.size(),
                                    .time = nullptr,
                                    .row_step_s = v.row_step_s,
                                    .states = v.states + i,
                                    .present_bit = kLivePresent},
                           .fold = {}});
    }
  }
  return out;
}

void reset_folds(Group& g, const LiveLayout& /*layout*/, double t0_s, double t1_s) {
  for (GroupSeries& s : g.series) {
    s.fold = BucketFold(s.view, t0_s, t1_s);
  }
}

void fold_published(Group& g, const LiveFeed& feed) {
  const std::size_t rows = g.trace == Group::kNoTrace ? feed.rows() : feed.trace_rows(g.trace);
  for (GroupSeries& s : g.series) {
    s.fold.fold(rows);
  }
}

WindowCsv window_csv(const Group& g, std::span<const std::size_t> series, std::size_t rows,
                     double t0_s, double t1_s, std::size_t cap) {
  WindowCsv out;
  if (series.empty()) {
    return out;
  }
  const SeriesView& clock = g.series.at(series.front()).view;
  out.text = "t [s]";
  for (const std::size_t i : series) {
    out.text += std::format(",{} [{}]", g.series.at(i).element, g.unit);
  }
  out.text += '\n';
  bool full = false;
  for (std::size_t r = 0; r < rows; ++r) {
    const double t =
        clock.time != nullptr ? clock.time[r] : static_cast<double>(r) * clock.row_step_s;
    if (t < t0_s || t > t1_s) {
      continue;
    }
    ++out.in_all;
    if (full) {
      continue;
    }
    std::string line = std::format("{:.9g}", t);
    for (const std::size_t i : series) {
      const SeriesView& v = g.series.at(i).view;
      const bool present = v.states == nullptr || (v.states[r * v.stride] & v.present_bit) != 0;
      line += present ? std::format(",{:.9g}", v.data[r * v.stride]) : std::string(",");
    }
    full = out.text.size() + line.size() + 1 > cap;
    if (!full) {
      out.text += line + '\n';
      ++out.rows;
    }
  }
  return out;
}

std::vector<LinePick> pick_lines(const Group& g, std::span<const std::string> prefer,
                                 std::span<const std::string> prefer_why) {
  std::vector<LinePick> out;
  if (g.series.size() <= kMaxPlotLines) {
    for (std::size_t i = 0; i < g.series.size(); ++i) {
      out.push_back({.index = i, .why = ""});
    }
    return out;
  }
  constexpr std::size_t kRelevant = 2;
  for (std::size_t k = 0; k < prefer.size() && out.size() < kRelevant; ++k) {
    const auto it = std::ranges::find(g.series, prefer[k], &GroupSeries::element);
    const auto i = static_cast<std::size_t>(it - g.series.begin());
    if (it != g.series.end() && std::ranges::find(out, i, &LinePick::index) == out.end()) {
      out.push_back({.index = i, .why = k < prefer_why.size() ? prefer_why[k] : ""});
    }
  }
  std::vector<std::size_t> by_swing(g.series.size());
  for (std::size_t i = 0; i < by_swing.size(); ++i) {
    by_swing[i] = i;
  }
  std::ranges::stable_sort(by_swing, [&](std::size_t a, std::size_t b) {
    return swing(g.series[a].fold) > swing(g.series[b].fold);
  });
  for (const std::size_t i : by_swing) {
    if (out.size() >= kRelevant) {
      break;
    }
    if (std::ranges::find(out, i, &LinePick::index) == out.end()) {
      out.push_back({.index = i, .why = out.empty() ? "(largest swing)" : "(second)"});
    }
  }
  return out;
}

PlotSpec build_plot(const Group& g, const PaneContext& c, std::size_t width) {
  return build_plot_columns(g, c, dot_columns(width));
}

PlotSpec build_plot_columns(const Group& g, const PaneContext& c, std::size_t columns) {
  PlotSpec p;
  const std::size_t n = g.series.size() + g.omitted;
  const std::string count =
      n == 0 ? std::string()
             : std::format("  {} {}{}", n, n == 1 ? std::string_view("element") : g.element_word,
                           g.omitted > 0 ? std::format(" (first {} plotted)", g.series.size())
                                         : std::string());
  p.title = std::format("{}  {} [{}]{}{}", g.title, g.kind, g.unit, count,
                        c.title_suffix.empty() ? "" : "  " + c.title_suffix);
  p.unit = g.unit;
  p.t0_s = c.t0_s;
  p.t1_s = c.t1_s;
  const std::vector<LinePick> picks = pick_lines(g, c.prefer, c.prefer_why);
  for (std::size_t k = 0; k < picks.size(); ++k) {
    const GroupSeries& s = g.series[picks[k].index];
    const std::string name = g.element_word == "buses" ? "bus " + s.element : s.element;
    p.lines.push_back({.columns = to_columns(s.fold.buckets(), columns),
                       .token = kLineTokens.at(k),
                       .legend = picks[k].why.empty() ? name : name + " " + picks[k].why});
    if (c.cursor_s) {
      const std::optional<double> v = s.fold.value_at(*c.cursor_s);
      p.cursor_values.push_back(v ? std::format("{} {:.5g}", name, *v) : name + " -");
    }
  }
  if (picks.size() < g.series.size()) {
    std::vector<Bucket> others(columns);
    for (std::size_t i = 0; i < g.series.size(); ++i) {
      if (std::ranges::find(picks, i, &LinePick::index) != picks.end()) {
        continue;
      }
      const std::vector<Bucket> col = to_columns(g.series[i].fold.buckets(), columns);
      for (std::size_t x = 0; x < columns; ++x) {
        if (!col[x].any) {
          continue;
        }
        Bucket& o = others[x];
        o.min = o.any ? std::min(o.min, col[x].min) : col[x].min;
        o.max = o.any ? std::max(o.max, col[x].max) : col[x].max;
        o.any = true;
      }
    }
    p.group = std::move(others);
    p.group_legend =
        std::format(": {} other {}, min..max", g.series.size() - picks.size(), g.element_word);
  }
  for (const LiveBand& b : c.bands) {
    p.bands.push_back({.level = b.level, .label = b.label});
  }
  for (const LiveMark& m : c.marks) {
    p.marks.push_back(
        {.t_s = m.t_s, .duration_s = m.duration_s, .label = mark_text(m), .now = false});
  }
  if (c.now_s) {
    p.marks.push_back(
        {.t_s = *c.now_s, .duration_s = 0.0, .label = "now " + time_text(*c.now_s), .now = true});
  }
  p.cursor_t_s = c.cursor_s;
  p.caption = c.note;
  return p;
}

StyledLine fact_line(const Group& g, double t_end_s) {
  // The element whose extreme lies farthest from its end value: the
  // largest excursion; for bus voltages the lowest value.
  const bool voltage = g.kind == "vt" || g.kind.starts_with("vt_fund");
  std::optional<std::size_t> best;
  double best_score = 0.0;
  double best_value = 0.0;
  double best_at_s = 0.0;
  for (std::size_t i = 0; i < g.series.size(); ++i) {
    const std::span<const Bucket> b = g.series[i].fold.buckets();
    const std::optional<double> end = g.series[i].fold.value_at(t_end_s);
    for (std::size_t k = 0; k < b.size(); ++k) {
      if (!b[k].any || !end) {
        continue;
      }
      const bool use_max = !voltage && std::abs(b[k].max - *end) > std::abs(b[k].min - *end);
      const double v = use_max ? b[k].max : b[k].min;
      const double score = voltage ? -v : std::abs(v - *end);
      if (!best || score > best_score) {
        best = i;
        best_score = score;
        best_value = v;
        best_at_s = use_max ? b[k].t_max_s : b[k].t_min_s;
      }
    }
  }
  if (!best) {
    return {{.text = std::format("{}  {}: no rows yet", g.title, g.kind), .token = Token::Dim}};
  }
  const GroupSeries& s = g.series[*best];
  const BucketFold& f = s.fold;
  const std::optional<double> end = f.value_at(t_end_s);
  const std::string what = voltage ? "lowest " + g.title : "largest " + g.title + " excursion";
  return {
      {.text = what, .token = Token::Text},
      {.text = std::format("   {}({})  {:.5g} {} at {}", g.kind, s.element, best_value, g.unit,
                           time_text(best_at_s)),
       .token = Token::Accent},
      {.text = std::format("   at {}: {:.5g} {}", time_text(t_end_s), end.value_or(0.0), g.unit),
       .token = Token::Dim}};
}

}  // namespace dommel::ui
