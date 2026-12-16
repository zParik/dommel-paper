#include "ui/show.hpp"

#include "ui/chart.hpp"
#include "ui/csv_scan.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <format>
#include <fstream>
#include <optional>
#include <ostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace dommel::ui {

namespace {

constexpr std::size_t kMaxPlotSignals = 4;
constexpr std::size_t kChartRows = 12;
constexpr std::size_t kMinTerminalWidth = 60;
constexpr std::size_t kSparkMinWidth = 8;
constexpr std::size_t kSparkMaxWidth = 40;
constexpr std::size_t kNumberWidth = 10;

struct ShowArgs {
  std::string_view path;
  std::string filter;
  std::string kind;
  std::vector<std::string> plot;
  std::optional<std::size_t> width;
};

std::optional<std::size_t> parse_width(std::string_view text) {
  std::size_t value = 0;
  const auto [end, ec] = std::from_chars(text.data(), text.data() + text.size(), value);
  if (ec != std::errc{} || end != text.data() + text.size() || value < kMinTerminalWidth) {
    return std::nullopt;
  }
  return value;
}

std::vector<std::string> split_list(std::string_view text) {
  std::vector<std::string> items;
  while (!text.empty()) {
    const std::size_t comma = text.find(',');
    items.emplace_back(text.substr(0, comma));
    text = comma == std::string_view::npos ? std::string_view{} : text.substr(comma + 1);
  }
  return items;
}

std::optional<ShowArgs> parse_args(std::span<const std::string_view> args, std::ostream& err) {
  ShowArgs parsed;
  for (std::size_t i = 0; i < args.size(); ++i) {
    const std::string_view arg = args[i];
    const bool is_option = arg.starts_with("--");
    if (!is_option) {
      if (!parsed.path.empty()) {
        err << "dommel: error: show takes one CSV file, got a second: " << arg << '\n';
        return std::nullopt;
      }
      parsed.path = arg;
      continue;
    }
    if (i + 1 == args.size()) {
      err << "dommel: error: " << arg << " needs a value\n";
      return std::nullopt;
    }
    const std::string_view value = args[++i];
    if (arg == "--filter") {
      parsed.filter = value;
    } else if (arg == "--kind") {
      if (value != "v" && value != "i" && value != "other") {
        err << "dommel: error: --kind takes v, i or other, got '" << value << "'\n";
        return std::nullopt;
      }
      parsed.kind = value;
    } else if (arg == "--plot") {
      parsed.plot = split_list(value);
    } else if (arg == "--width") {
      parsed.width = parse_width(value);
      if (!parsed.width) {
        err << "dommel: error: --width takes a number of at least " << kMinTerminalWidth
            << ", got '" << value << "'\n";
        return std::nullopt;
      }
    } else {
      err << "dommel: error: unknown option '" << arg << "' for show\n";
      return std::nullopt;
    }
  }
  if (parsed.path.empty()) {
    err << "dommel: error: show needs a result CSV (dommel show <out.csv>)\n";
    return std::nullopt;
  }
  return parsed;
}

bool wanted(const ShowArgs& a, std::string_view name) {
  if (!a.filter.empty() && !glob_match(a.filter, name)) {
    return false;
  }
  return a.kind.empty() || kind_of(name) == a.kind;
}

std::string pad_right(std::string text, std::size_t width) {
  // Counts code points, not bytes: signal names are ASCII, glyphs are not.
  std::size_t shown = 0;
  for (const char c : text) {
    shown += (static_cast<unsigned char>(c) & 0xC0) != 0x80 ? 1 : 0;
  }
  if (shown < width) {
    text.append(width - shown, ' ');
  }
  return text;
}

std::string pad_left(std::string text, std::size_t width) {
  return text.size() < width ? std::string(width - text.size(), ' ') + text : text;
}

void print_plain(std::ostream& out, const ScanResult& scan) {
  out << "signal\tkind\tmin\tmax\tfinal\n";
  for (const SignalSummary& s : scan.signals) {
    out << s.name << '\t' << kind_of(s.name) << '\t' << std::format("{:.9g}", s.min) << '\t'
        << std::format("{:.9g}", s.max) << '\t' << std::format("{:.9g}", s.final_value) << '\n';
  }
}

void print_pretty(std::ostream& out, const Painter& paint, const ScanResult& scan,
                  std::size_t width) {
  std::size_t name_w = std::string_view("signal").size();
  for (const SignalSummary& s : scan.signals) {
    name_w = std::max(name_w, s.name.size());
  }
  name_w = std::min<std::size_t>(name_w, 28);
  const std::size_t fixed = name_w + 3 * (kNumberWidth + 1) + 2;
  const std::size_t spark_w =
      width > fixed + kSparkMinWidth ? std::min(width - fixed, kSparkMaxWidth) : 0;
  out << paint.fg(Token::Dim, paint.bold(pad_right("signal", name_w))) << ' '
      << paint.fg(Token::Dim, pad_left("min", kNumberWidth)) << ' '
      << paint.fg(Token::Dim, pad_left("max", kNumberWidth)) << ' '
      << paint.fg(Token::Dim, pad_left("final", kNumberWidth)) << '\n';
  for (const SignalSummary& s : scan.signals) {
    const std::string name = s.name.size() > name_w ? s.name.substr(0, name_w - 1) + "~" : s.name;
    out << paint.fg(Token::Text, pad_right(name, name_w)) << ' '
        << paint.fg(Token::Text, pad_left(short_number(s.min), kNumberWidth)) << ' '
        << paint.fg(Token::Text, pad_left(short_number(s.max), kNumberWidth)) << ' '
        << paint.fg(Token::Accent, pad_left(short_number(s.final_value), kNumberWidth));
    if (spark_w > 0) {
      out << ' ' << paint.fg(Token::AccentDeep, sparkline(s.buckets, s.min, s.max, spark_w));
    }
    out << '\n';
  }
}

void print_chart(std::ostream& out, const Painter& paint, const BrailleGrid& grid,
                 std::span<const SignalSummary* const> signals, const ScanResult& scan) {
  const std::string top = short_number(grid.hi);
  const std::string bottom = short_number(grid.lo);
  const std::size_t label_w = std::max(top.size(), bottom.size());
  for (std::size_t r = 0; r < grid.rows; ++r) {
    std::string label;
    if (r == 0) {
      label = top;
    } else if (r + 1 == grid.rows) {
      label = bottom;
    }
    out << paint.fg(Token::Dim, pad_left(label, label_w)) << ' ' << paint.fg(Token::Rule, "│");
    for (std::size_t c = 0; c < grid.cols; ++c) {
      const std::size_t cell = r * grid.cols + c;
      out << (grid.bits[cell] == 0
                  ? std::string(" ")
                  : paint.fg(series_token(grid.series[cell]), braille_glyph(grid.bits[cell])));
    }
    out << '\n';
  }
  out << std::string(label_w + 1, ' ') << paint.fg(Token::Rule, "└") << paint.fg(Token::Rule, [&] {
    std::string rule;
    for (std::size_t c = 0; c < grid.cols; ++c) {
      rule += "─";
    }
    return rule;
  }()) << '\n';
  out << std::string(label_w + 2, ' ')
      << paint.fg(Token::Dim, std::format("t = {} .. {} s", short_number(scan.t_first_s),
                                          short_number(scan.t_last_s)))
      << "  ";
  for (std::size_t k = 0; k < signals.size(); ++k) {
    out << paint.fg(series_token(k), "■ " + signals[k]->name) << "  ";
  }
  out << '\n';
}

/// The signals named by --plot, in the order given; an error line on `err`
/// names the first that the file does not hold.
std::optional<std::vector<const SignalSummary*>> plotted(const ShowArgs& a, const ScanResult& scan,
                                                         std::ostream& err) {
  std::vector<const SignalSummary*> picked;
  for (const std::string& name : a.plot) {
    const auto it = std::ranges::find(scan.signals, name, &SignalSummary::name);
    if (it == scan.signals.end()) {
      err << "dommel: error: --plot signal '" << name << "' is not in " << a.path
          << " (or the filter removed it)\n";
      return std::nullopt;
    }
    picked.push_back(&*it);
  }
  if (picked.size() > kMaxPlotSignals) {
    err << "dommel: error: --plot draws at most " << kMaxPlotSignals << " signals, got "
        << picked.size() << '\n';
    return std::nullopt;
  }
  return picked;
}

}  // namespace

int show_command(std::span<const std::string_view> args, std::ostream& out, std::ostream& err,
                 const Painter& paint) {
  const std::optional<ShowArgs> parsed = parse_args(args, err);
  if (!parsed) {
    return 2;
  }
  if (!parsed->plot.empty() && !paint.colour()) {
    err << "dommel: error: --plot draws a chart and needs the pretty UI (a terminal, NO_COLOR "
           "unset); plain mode prints the table only\n";
    return 2;
  }
  std::ifstream file{std::string(parsed->path)};
  if (!file) {
    err << "dommel: error: cannot read '" << parsed->path << "'\n";
    return 2;
  }
  ScanResult scan;
  try {
    scan = scan_csv(file, parsed->path, [&](std::string_view n) { return wanted(*parsed, n); });
  } catch (const std::runtime_error& e) {
    err << "dommel: error: " << e.what() << '\n';
    return 2;
  }
  const std::size_t width =
      parsed->width.value_or(static_cast<std::size_t>(std::max(terminal_width(), 1)));
  if (!paint.colour()) {
    print_plain(out, scan);
    return 0;
  }
  out << paint.fg(Token::Rose, paint.bold(std::string(parsed->path))) << paint.fg(Token::Dim, "  ")
      << paint.fg(Token::Dim, std::format("{} rows, t = {} .. {} s, {} of {} signals", scan.rows,
                                          short_number(scan.t_first_s), short_number(scan.t_last_s),
                                          scan.signals.size(), scan.columns_in_file))
      << "\n\n";
  print_pretty(out, paint, scan, width);
  if (!parsed->plot.empty()) {
    const auto picked = plotted(*parsed, scan, err);
    if (!picked) {
      return 2;
    }
    out << '\n';
    const std::size_t cols = width > 16 ? std::min<std::size_t>(width - 12, 120) : 40;
    print_chart(out, paint, braille_chart(*picked, cols, kChartRows), *picked, scan);
  }
  return 0;
}

}  // namespace dommel::ui
