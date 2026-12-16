#include "ui/tui_view.hpp"

#include "ui/style.hpp"
#include "ui/text.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <format>
#include <string_view>
#include <utility>

namespace dommel::ui {

namespace {

using ftxui::Element;

constexpr std::size_t kHeaderRows = 1;
constexpr std::size_t kFooterRows = 2;  // status line and key bar
constexpr std::size_t kBorderRows = 2;  // a box's top and bottom
constexpr std::size_t kBorderCols = 2;
constexpr std::size_t kTallRows = 40;      // from here the strip has three text rows
constexpr std::size_t kHugeColumns = 230;  // from 230x60 a third plot and the log
constexpr std::size_t kHugeRows = 60;
constexpr std::size_t kLogRowsHuge = 8;
constexpr double kHeroShare = 0.55;        // the hero plot's share of the plot rows
constexpr std::size_t kOverlayMargin = 4;  // columns left of an overlay box
// Rows an overlay leaves free: the header, the box's borders, the status
// line and the key bar.
constexpr std::size_t kOverlayChromeRows = 4;
constexpr double kMicro = 1e6;
constexpr double kMilli = 1e3;

// `line` cut or padded to exactly `width` glyphs.
StyledLine plain(std::string text, Token token = Token::Text, bool bold = false) {
  return {{.text = std::move(text), .token = token, .bold = bold}};
}

std::string repeat(std::string_view glyph, std::size_t n) {
  std::string out;
  for (std::size_t i = 0; i < n; ++i) {
    out += glyph;
  }
  return out;
}

// A box of `inner` lines `width` glyphs wide in all, `title` in its top edge.
std::vector<StyledLine> boxed(const std::string& title, std::vector<StyledLine> inner,
                              std::size_t width, std::size_t rows) {
  std::vector<StyledLine> out;
  const std::size_t in_w = width - kBorderCols;
  const std::string head = title.empty() ? "" : " " + title + " ";
  const std::size_t head_n = std::min(glyph_count(head), in_w - 1);
  out.push_back({{.text = "┌─", .token = Token::Rule},
                 {.text = ellipsize(head, head_n), .token = Token::Accent, .bold = true},
                 {.text = repeat("─", in_w - 1 - head_n) + "┐", .token = Token::Rule}});
  for (std::size_t r = 0; r < rows; ++r) {
    StyledLine l{{.text = "│", .token = Token::Rule}};
    StyledLine body = r < inner.size() ? fit(std::move(inner[r]), in_w) : fit({}, in_w);
    l.insert(l.end(), body.begin(), body.end());
    l.push_back({.text = "│", .token = Token::Rule});
    out.push_back(std::move(l));
  }
  out.push_back(plain("└" + repeat("─", in_w) + "┘", Token::Rule));
  return out;
}

std::string step_text(double dt_s) {
  if (dt_s <= 0.0) {
    return "";
  }
  return dt_s < 1e-3 ? std::format("h {:g} us", std::round(dt_s * kMicro * 100) / 100)
                     : std::format("h {:g} ms", std::round(dt_s * kMilli * 100) / 100);
}

std::vector<StyledLine> header(const ScreenInputs& in, std::size_t width) {
  const std::string fidelity = in.layout != nullptr ? in.layout->fidelity
                               : in.model->rms()    ? "RMS"
                                                    : "EMT";
  const std::string step = in.layout != nullptr ? "  " + step_text(in.layout->dt_s) : "";
  const std::string stem = std::filesystem::path(in.case_label).filename().string();
  // The header always shows case, fidelity, step, state and count; on a
  // narrow screen the progress detail goes first, then the brand and the
  // case's folder, so those five stay.
  const std::array<std::pair<std::string, std::string>, 3> candidates = {{
      {" Dommel  " + in.case_label + "  " + fidelity + step, header_state(in, false)},
      {" Dommel  " + in.case_label + "  " + fidelity + step, header_state(in, true)},
      {" " + stem + "  " + fidelity + step, header_state(in, true)},
  }};
  std::size_t pick = 0;
  while (pick + 1 < candidates.size() &&
         glyph_count(candidates[pick].first) + glyph_count(candidates[pick].second) + 2 > width) {
    ++pick;
  }
  const std::string& left = candidates[pick].first;
  const std::string right = candidates[pick].second + " ";
  const std::size_t gap = width > glyph_count(left) + glyph_count(right)
                              ? width - glyph_count(left) - glyph_count(right)
                              : 1;
  const RunState st = in.model->state();
  const Token state_token = st == RunState::Failed      ? Token::Error
                            : st == RunState::Cancelled ? Token::Amber
                            : st == RunState::Running   ? Token::Accent
                                                        : Token::Text;
  return {fit({{.text = left, .token = Token::Accent, .bold = true},
               {.text = std::string(gap, ' '), .token = Token::Text},
               {.text = right, .token = state_token, .bold = true}},
              width)};
}

std::vector<StyledLine> strip(const ScreenInputs& in, std::size_t width, std::size_t rows) {
  const std::size_t in_w = width - kBorderCols;
  if (in.layout == nullptr) {
    const std::size_t n = in.case_facts.specifications;
    const std::string line = n == 0
                                 ? "no requirements in this case; r runs it"
                                 : std::format("not run  {} requirement{} in this case; r runs it",
                                               n, n == 1 ? "" : "s");
    return boxed("Requirements", {plain(line, Token::Dim)}, width, rows);
  }
  if (in.layout->specs.empty()) {
    return boxed("Facts (no pass or fail: the case has no [[specification]])", in.facts, width,
                 rows);
  }
  return boxed("Requirements",
               strip_lines(*in.layout, in.verdicts, in.scores, in.bounds, in.model->state(), in_w,
                           rows, in.baseline_verdicts),
               width, rows);
}

// A plot in a box of `rows` lines in all: its title goes into the top border.
std::vector<StyledLine> plot_box(const PlotSpec* spec, std::size_t width, std::size_t rows) {
  if (spec == nullptr) {
    return boxed("", {}, width, rows - kBorderRows);
  }
  std::vector<StyledLine> body = render_plot(*spec, width - kBorderCols, rows - 1);
  std::string title = plain_text(body.front());
  while (!title.empty() && title.back() == ' ') {
    title.pop_back();
  }
  body.erase(body.begin());
  return boxed(title, std::move(body), width, rows - kBorderRows);
}

std::vector<StyledLine> side_by_side(const std::vector<StyledLine>& a,
                                     const std::vector<StyledLine>& b) {
  std::vector<StyledLine> out;
  for (std::size_t r = 0; r < std::max(a.size(), b.size()); ++r) {
    StyledLine l = r < a.size() ? a[r] : StyledLine{};
    if (r < b.size()) {
      l.insert(l.end(), b[r].begin(), b[r].end());
    }
    out.push_back(std::move(l));
  }
  return out;
}

// The notes pane (230x60 and up): the protection summary and the plain
// sentences of the engine's notes, newest last. Raw engine lines are only
// in the engine log overlay (`l`).
std::vector<StyledLine> notes_box(const ScreenInputs& in, std::size_t width, std::size_t rows) {
  std::vector<StyledLine> lines;
  if (!in.protection_summary.empty()) {
    lines.push_back(plain(in.protection_summary));
  }
  const Ring<std::string>& notes = in.model->notes();
  const std::size_t room = rows > lines.size() ? rows - lines.size() : 0;
  for (std::size_t i = notes.size() > room ? notes.size() - room : 0; i < notes.size(); ++i) {
    lines.push_back(plain(notes.at(i), Token::Dim));
  }
  return boxed("Notes (p relays, l engine log)", std::move(lines), width, rows);
}

std::string key_bar(const ScreenGeometry& g, std::size_t width) {
  if (width >= kHugeColumns / 2) {
    return g.lower_rows > 0
               ? " r run  c cancel  o open  s signals  1-5 presets  z zoom  t cursor  v verdict  "
                 "p relays  l log  y/Y copy  m mouse  w write  ? keys  q quit"
               : " r run  c cancel  o open  z zoom  t cursor  v verdict  p relays  l log  y/Y copy "
                 " "
                 "m mouse  ? keys  q quit";
  }
  return g.lower_rows > 0
             ? " r run  o open  s signals  z zoom  p relays  y copy  m mouse  ? keys  q quit"
             : " r run  o open  z zoom  v verdict  p relays  y copy  ? keys  q quit";
}

std::string status_text(const ScreenInputs& in) {
  if (!in.model->status().empty()) {
    return " " + in.model->status();
  }
  if (!in.model->mouse_on()) {
    return " mouse: select text (drag, then Ctrl+Shift+C); m gives the view its clicks back";
  }
  if (in.layout != nullptr && !in.layout->trace_note.empty() && !in.layout->specs.empty()) {
    return " " + in.layout->trace_note;
  }
  return "";
}

// An overlay box over `screen`, from row 2, kOverlayMargin columns in.
void overlay(std::vector<StyledLine>& screen, const std::string& title,
             std::vector<StyledLine> body, std::size_t width) {
  const std::size_t w = width - (2 * kOverlayMargin);
  const std::size_t rows = std::min(body.size(), screen.size() - kHeaderRows - kOverlayChromeRows);
  const std::vector<StyledLine> box = boxed(title, std::move(body), w, rows);
  for (std::size_t r = 0; r < box.size() && r + kHeaderRows + 1 < screen.size(); ++r) {
    StyledLine l{{.text = std::string(kOverlayMargin, ' '), .token = Token::Text}};
    l.insert(l.end(), box[r].begin(), box[r].end());
    l.push_back({.text = std::string(kOverlayMargin, ' '), .token = Token::Text});
    screen[r + kHeaderRows + 1] = fit(std::move(l), width);
  }
}

std::vector<StyledLine> picker_lines(const ScreenInputs& in) {
  const TuiModel& m = *in.model;
  std::vector<StyledLine> out;
  out.push_back(
      plain(std::format("filter: {}_   options: fidelity {} (Tab)  backend {} (F2)  "
                        "CDA {} (F3)   enter runs, esc closes",
                        m.filter(), m.rms() ? "RMS" : "EMT", m.backend(), m.cda() ? "on" : "off"),
            Token::Dim));
  out.push_back(plain(
      std::format("  {:<44}{:>8}{:>8}{:>8}{:>8}", "case", "events", "specs", "probes", "attacks"),
      Token::Dim));
  for (const PickerRow& p : in.picker) {
    if (p.row.header) {
      out.push_back(plain(" " + p.row.text + "/", Token::AccentDeep, true));
      continue;
    }
    const bool at = p.row.case_index == m.picker_cursor();
    out.push_back(plain(
        std::format("{} {:<43}{:>8}{:>8}{:>8}{:>8}", at ? " >" : "  ", p.row.text, p.facts.events,
                    p.facts.specifications, p.facts.probes, p.facts.perturbations),
        at ? Token::Accent : Token::Text, at));
  }
  return out;
}

std::vector<StyledLine> help_lines() {
  return {
      plain("r      run the selected case (rerun after a run)"),
      plain("c      cancel at the next chunk end"),
      plain("o      case picker: type to filter, up/down, enter runs; Tab F2 F3 set the options"),
      plain("s      signal picker: up/down, space toggles a recorded column, enter plots"),
      plain("1-5    the second plot's preset: 1 frequency  2 bus voltages  3 machines  "
            "4 power  5 inverter currents"),
      plain("z      zoom: full run, event window, binding window; left/right pan when zoomed"),
      plain("t      time cursor; left/right move it"),
      plain("v      every formula's margin, worst first; up/down move"),
      plain("p      relays: one row per relay, binding element first; enter expands"),
      plain("l      engine log: the run's raw stderr, for developers"),
      plain("y      copy the focused item: requirement, relay, inverter, log line, or the"),
      plain("       cursor readout (t); Y copies the whole pane (table as TSV, plot as CSV)"),
      plain("       through OSC 52, at most 100 kB"),
      plain("m      mouse off: the terminal selects text (Ctrl+Shift+C copies); m again"),
      plain("       restores clicks. kitty also selects with Shift+drag while the view has it"),
      plain("w      write run.csv, manifest.json, tables and report.html to dommel-out/<case>/"),
      plain("g      save the top plot as SVG in dommel-out/<case>/plots/"),
      plain("n      network: arrows pan, + - zoom, [ ] move the time, 0 resets"),
      plain("i      inverter fleet: state from the recorded mode columns, worst first; < > sort,"),
      plain("       / filter, enter plots the inverter's terminal voltage"),
      plain("b      batch: the picker's cases one after another, a results table and a TL;DR"),
      plain("a      attacks: space on/off, n new, e edit, x remove, S save, L load"),
      plain("       (dommel-out/<case>/attacks.toml); r runs the baseline, then the attacked run"),
      plain("q      quit (cancels a running run first)"),
      plain("Ctrl+C cancels a running run (as c); when nothing runs it quits"),
  };
}

std::vector<StyledLine> rows_of(std::span<const std::string> rows) {
  std::vector<StyledLine> out;
  for (const std::string& r : rows) {
    out.push_back(plain(r));
  }
  return out;
}

// The failed run's reason in full, wrapped to the box (never cut), over
// the plots until Esc.
void failure_overlay(std::vector<StyledLine>& screen, const ScreenInputs& in, std::size_t width) {
  const std::size_t inner = width - (2 * kOverlayMargin) - kBorderCols;
  std::vector<StyledLine> body;
  for (std::string& l : wrap(in.model->error(), inner)) {
    body.push_back(plain(std::move(l), Token::Error));
  }
  body.push_back(plain(""));
  body.push_back(
      plain("esc closes this box   l engine log   y copies the reason   r runs again", Token::Dim));
  overlay(screen, std::format("Run failed at t {:.3f} s", in.model->end_t_s()), std::move(body),
          width);
}

void draw_overlay(std::vector<StyledLine>& screen, const ScreenInputs& in, std::size_t width) {
  switch (in.model->overlay()) {
    case Overlay::Cases:
      overlay(screen, "Open a case", picker_lines(in), width);
      break;
    case Overlay::Signals:
      overlay(screen, "Signals (recorded columns; space toggles, enter plots, esc closes)",
              rows_of(in.signal_rows), width);
      break;
    case Overlay::Help:
      overlay(screen, "Keys", help_lines(), width);
      break;
    case Overlay::Verdicts: {
      std::vector<std::string> rows;
      for (std::size_t i = 0; i < in.verdict_rows.size(); ++i) {
        rows.push_back((i == in.model->list_cursor() ? "> " : "  ") + in.verdict_rows[i]);
      }
      overlay(screen, "Every formula, worst margin first (y copies a row, Y all)", rows_of(rows),
              width);
      break;
    }
    case Overlay::Log: {
      std::vector<StyledLine> rows;
      for (std::string& l : log_rows(*in.model, screen.size() - kHeaderRows - kOverlayChromeRows)) {
        rows.push_back(plain(std::move(l), Token::Dim));
      }
      overlay(screen, "Engine log: raw stderr, for developers (y copies a line, Y all)",
              std::move(rows), width);
      break;
    }
    case Overlay::Attacks:
    case Overlay::Fleet:
    case Overlay::Protection:
      overlay(screen, in.overlay_title, rows_of(in.overlay_rows), width);
      break;
    case Overlay::Network:
      overlay(screen, in.overlay_title, in.overlay_lines, width);
      break;
    case Overlay::None:
      if (in.model->failure_open()) {
        failure_overlay(screen, in, width);
      }
      break;
  }
}

}  // namespace

std::vector<std::string> log_rows(const TuiModel& m, std::size_t rows) {
  const Ring<std::string>& log = m.log();
  const std::size_t cursor = std::min(m.list_cursor(), log.size() > 0 ? log.size() - 1 : 0);
  const std::size_t first = cursor >= rows ? cursor + 1 - rows : 0;
  std::vector<std::string> out;
  for (std::size_t i = first; i < log.size() && i < first + rows; ++i) {
    out.push_back((i == cursor ? "> " : "  ") + log.at(i));
  }
  if (out.empty()) {
    out.emplace_back("  (empty: no run yet)");
  }
  return out;
}

ScreenGeometry screen_geometry(std::size_t width, std::size_t height) {
  ScreenGeometry g;
  g.fits = width >= kMinColumns && height >= kMinRows;
  if (!g.fits) {
    return g;
  }
  g.strip_rows = height >= kTallRows ? 3 : 2;
  const bool huge = width >= kHugeColumns && height >= kHugeRows;
  g.log_rows = huge ? kLogRowsHuge : 0;
  const std::size_t fixed = kHeaderRows + kFooterRows + g.strip_rows + kBorderRows +
                            (huge ? g.log_rows + kBorderRows : 0);
  const std::size_t plots = height - fixed;
  // Below kTallRows the hero takes every plot row (the 80x24 mockup): split
  // in two, neither plot keeps room for its band labels.
  g.hero_rows = height < kTallRows
                    ? plots
                    : static_cast<std::size_t>(std::floor(static_cast<double>(plots) * kHeroShare));
  g.lower_rows = plots - g.hero_rows;
  g.plot_width = width - kBorderCols;
  g.third = huge;
  g.lower_width = (huge ? width / 2 : width) - kBorderCols;
  return g;
}

std::string header_state(const ScreenInputs& in, bool compact) {
  const TuiModel& m = *in.model;
  std::string count;
  if (in.layout != nullptr && !in.layout->specs.empty()) {
    count = "   " + requirements_count(in.verdicts, m.state());
  } else if (in.layout != nullptr) {
    count = compact ? "" : "   no requirements in this case";
  }
  switch (m.state()) {
    case RunState::Idle:
      return "IDLE";
    case RunState::Running: {
      if (in.preparing) {
        return (compact ? std::string("PREPARING")
                        : std::format("PREPARING  {:.1f} s", in.wall_s)) +
               count;
      }
      const double pct = in.t_end_s > 0.0 ? 100.0 * in.t_s / in.t_end_s : 0.0;
      if (compact) {
        return std::format("RUNNING {:.0f}%", std::floor(pct)) + count;
      }
      std::string s =
          std::format("RUNNING  {}  {:.0f}%", running_time_text(in.t_s, in.t_end_s, in.wall_s),
                      std::floor(pct));
      if (in.eta_s >= 0.0) {
        s += std::format("  ~{:.1f} s left", in.eta_s);
      }
      return s + count;
    }
    case RunState::Finished:
      return (compact ? std::string("FINISHED")
                      : "FINISHED  " + run_time_text(in.t_end_s, in.wall_s)) +
             count;
    case RunState::Cancelled:
      return std::format("CANCELLED at t {:.2f} s", m.end_t_s()) + count;
    case RunState::Failed:
      return std::format("FAILED at t {:.2f} s: {}", m.end_t_s(), m.error());
  }
  return "";
}

std::vector<StyledLine> compose_screen(const ScreenInputs& in, std::size_t width,
                                       std::size_t height) {
  const ScreenGeometry g = screen_geometry(width, height);
  std::vector<StyledLine> screen;
  if (!g.fits) {
    screen.push_back(fit(plain(std::format(" dommel tui needs at least {}x{}; this terminal is "
                                           "{}x{}",
                                           kMinColumns, kMinRows, width, height),
                               Token::Amber),
                         width));
    while (screen.size() < height) {
      screen.push_back(fit({}, width));
    }
    return screen;
  }
  for (StyledLine& l : header(in, width)) {
    screen.push_back(std::move(l));
  }
  for (StyledLine& l : strip(in, width, g.strip_rows)) {
    screen.push_back(std::move(l));
  }
  const auto plot_at = [&](std::size_t i) { return i < in.plots.size() ? &in.plots[i] : nullptr; };
  for (StyledLine& l : plot_box(plot_at(0), width, g.hero_rows)) {
    screen.push_back(std::move(l));
  }
  std::vector<StyledLine> lower;
  if (g.lower_rows > 0) {
    lower = plot_box(plot_at(1), g.lower_width + kBorderCols, g.lower_rows);
  }
  if (g.third) {
    lower = side_by_side(lower,
                         plot_box(plot_at(2), width - g.lower_width - kBorderCols, g.lower_rows));
  }
  for (StyledLine& l : lower) {
    screen.push_back(fit(std::move(l), width));
  }
  if (g.log_rows > 0) {
    for (StyledLine& l : notes_box(in, width, g.log_rows)) {
      screen.push_back(std::move(l));
    }
  }
  screen.push_back(fit(plain(status_text(in), Token::Amber), width));
  screen.push_back(fit(plain(key_bar(g, width), Token::Dim), width));
  screen.resize(height, fit({}, width));
  draw_overlay(screen, in, width);
  return screen;
}

Element to_element(const std::vector<StyledLine>& lines) {
  ftxui::Elements rows;
  for (const StyledLine& line : lines) {
    ftxui::Elements spans;
    for (const Span& s : line) {
      const Rgb rgb = token_color(s.token).rgb;
      Element e = ftxui::text(s.text) | ftxui::color(ftxui::Color(rgb.r, rgb.g, rgb.b));
      spans.push_back(s.bold ? e | ftxui::bold : e);
    }
    rows.push_back(ftxui::hbox(std::move(spans)));
  }
  return ftxui::vbox(std::move(rows));
}

}  // namespace dommel::ui
