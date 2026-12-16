#include "ui/help.hpp"

#include <algorithm>
#include <limits>
#include <ostream>

namespace dommel::ui {

namespace {

constexpr std::size_t kNameColumn = 18;  // width of the command-name column

constexpr std::size_t kMaxSuggestDistance = 2;
constexpr std::string_view kIndent = "  ";

bool starts_command_line(std::string_view line) {
  return line.size() > 2 && line[0] == ' ' && line[1] == ' ' && line[2] != ' ';
}

std::string_view first_word(std::string_view line) {
  const std::string_view trimmed = line.substr(2);
  return trimmed.substr(0, trimmed.find(' '));
}

std::size_t edit_distance(std::string_view a, std::string_view b) {
  std::vector<std::size_t> row(b.size() + 1);
  for (std::size_t j = 0; j <= b.size(); ++j) {
    row[j] = j;
  }
  for (std::size_t i = 1; i <= a.size(); ++i) {
    std::size_t diagonal = row[0];
    row[0] = i;
    for (std::size_t j = 1; j <= b.size(); ++j) {
      const std::size_t above = row[j];
      const std::size_t cost = a[i - 1] == b[j - 1] ? 0 : 1;
      row[j] = std::min({row[j] + 1, row[j - 1] + 1, diagonal + cost});
      diagonal = above;
    }
  }
  return row[b.size()];
}

// A token that begins with "--" is an option, one in square brackets is
// optional; both stand out from the command name and the placeholders.
std::string mark_line(const Painter& paint, std::string_view line) {
  std::string out;
  std::size_t pos = 0;
  while (pos < line.size()) {
    const std::size_t end = std::min(line.find_first_of(" []|", pos), line.size());
    const std::string_view token = line.substr(pos, end - pos);
    if (token.starts_with("--")) {
      out += paint.fg(Token::Accent, token);
    } else {
      out += token;
    }
    if (end < line.size()) {
      out += line[end];
    }
    pos = end + 1;
  }
  return out;
}

void print_marked(std::ostream& out, const Painter& paint, std::string_view block) {
  while (!block.empty()) {
    const std::size_t eol = block.find('\n');
    out << mark_line(paint, block.substr(0, eol)) << '\n';
    block = block.substr(eol + 1);
  }
}

// The usage of the commands the UI layer adds; the engine's kUsage does not
// know them, and its plain text must not change.
std::string_view builtin_usage(std::string_view command) {
  if (command == "show") {
    return "  show <out.csv> [--filter <glob>] [--plot <signal>[,<signal>...]] [--width <cols>]\n"
           "      [--ui plain|pretty]\n"
           "                    List the signals of a result CSV with their minimum, maximum,\n"
           "                    final value and a sparkline. --filter keeps the names that\n"
           "                    match the glob (* and ?). --plot draws up to 4 signals as a\n"
           "                    braille chart. Plain mode prints a tab-separated table.\n";
  }
  if (command == "tui") {
    return "  tui [case.toml] [--out <dir>] [--attacks <file.toml>]\n"
           "                    Full-screen view: the verdict of each requirement first, the\n"
           "                    signal it scores with its bands, live while the case runs.\n"
           "                    i inverter fleet, a scripted attacks, b batch. w writes the\n"
           "                    run to <out>/<case>/ (default dommel-out). Press ? inside.\n";
  }
  if (command == "batch") {
    return "  batch [dir | case.toml...] [--filter <glob>] [--jobs N] [--keep-csv] [--out <dir>]\n"
           "      [--fidelity emt|rms] [--backend auto|eigen|klu] [--no-cda] [--t-end <s>]\n"
           "      [--ui plain|pretty]\n"
           "                    Run every runnable case under cases/ (or the directory or\n"
           "                    files given), each as one `dommel run`, --jobs at a time\n"
           "                    (default 1; refused above what free memory holds at the\n"
           "                    largest case's measured peak). Writes <out>/batch-<UTC>/\n"
           "                    summary.tsv and manifest.json. Ctrl-C stops after the\n"
           "                    running cases. Timings on a shared machine are indicative;\n"
           "                    this is not a controlled benchmark.\n";
  }
  return {};
}

// One or two worked examples per command, shown by `dommel help <command>`.
std::string_view examples_of(std::string_view command) {
  if (command == "run") {
    return "dommel run cases/ieee9/fault_b7_tr_scored.toml --out ieee9.csv\n"
           "dommel run cases/ieee39/fault_b16_tr_scored.toml --backend klu --out ieee39.csv\n";
  }
  if (command == "show") {
    return "dommel show ieee9.csv\n"
           "dommel show ieee39.csv --filter 'vt(*' --plot 'vt(16)'\n";
  }
  if (command == "pf") {
    return "dommel pf cases/ieee39/39bus.raw --tap-adjustment lock --out bus.csv\n";
  }
  if (command == "tui") {
    return "dommel tui cases/ieee9/fault_b7_tr_scored.toml\n";
  }
  if (command == "batch") {
    return "dommel batch cases/ieee9\n"
           "dommel batch --filter 'ieee39/*_scored*'\n";
  }
  return {};
}

}  // namespace

const std::vector<CommandInfo>& command_table() {
  // Display order. The first group set is for planners and engineers; the
  // `more` rows are the controller-in-the-loop and research commands, which
  // keep working under their names but stay off the default index.
  static const std::vector<CommandInfo> table = {
      {"run", "Simulate", "Run one case at EMT or RMS fidelity and write a CSV", false},
      {"pf", "Simulate", "Solve the power flow of a MATPOWER, RAW or TOML case", false},
      {"show", "Inspect", "Browse a result CSV: signals, statistics, charts", false},
      {"batch", "Simulate", "Run many cases one after another: a results table and a TL;DR", false},
      {"tui", "Inspect", "Full-screen view: pick a case, watch it run, see the result", false},
      {"compare", "Inspect", "Compare two waveforms by NRMSE with a signal map", false},
      {"build-info", "Help", "Print the build facts a run manifest records", false},
      {"version", "Help", "Print the Dommel version", false},
      {"help", "Help", "Show this index, or the options of one command (--all: every command)",
       false},
      {"replay", "Controller in the loop", "Re-run a case against a recorded controller log", true},
      {"rt-report", "Controller in the loop", "Bootstrap statistics of real-time runs", true},
      {"tile", "Research and benchmarking", "Run a case tiled into a grid of copies", true},
  };
  return table;
}

std::string usage_block(std::string_view usage, std::string_view command) {
  const std::size_t commands_at = usage.find("Commands:\n");
  if (commands_at == std::string_view::npos) {
    return {};
  }
  std::string_view rest = usage.substr(commands_at);
  std::string block;
  bool inside = false;
  while (!rest.empty()) {
    const std::size_t eol = rest.find('\n');
    const std::string_view line = rest.substr(0, eol);
    rest = eol == std::string_view::npos ? std::string_view{} : rest.substr(eol + 1);
    if (starts_command_line(line)) {
      inside = first_word(line) == command;
    }
    if (inside) {
      block.append(line).push_back('\n');
    }
  }
  return block;
}

std::optional<std::string_view> suggest_command(std::string_view word) {
  std::optional<std::string_view> best;
  std::size_t best_distance = std::numeric_limits<std::size_t>::max();
  for (const CommandInfo& c : command_table()) {
    const std::size_t d = edit_distance(word, c.name);
    if (d < best_distance) {
      best_distance = d;
      best = c.name;
    }
  }
  return best_distance <= kMaxSuggestDistance ? best : std::nullopt;
}

void print_help_index(std::ostream& out, const Painter& paint, bool all) {
  out << paint.fg(Token::Dim, "usage ") << paint.fg(Token::Text, "dommel <command> [options]")
      << "\n\n";
  std::string_view group;
  bool more_rule_printed = false;
  for (const CommandInfo& c : command_table()) {
    if (c.more && !all) {
      continue;
    }
    if (c.more && !more_rule_printed) {
      more_rule_printed = true;
      out << paint.fg(Token::Dim, "More commands") << '\n';
    }
    if (c.group != group) {
      group = c.group;
      out << paint.fg(Token::Rose, paint.bold(group)) << '\n';
    }
    out << kIndent << paint.fg(Token::Accent, c.name)
        << std::string(c.name.size() < kNameColumn ? kNameColumn - c.name.size() : 1, ' ')
        << paint.fg(Token::Text, c.summary) << '\n';
  }
  out << '\n'
      << paint.fg(Token::Dim, "Options of one command: ") << paint.fg(Token::Text, "dommel help ")
      << paint.fg(Token::Accent, "<command>") << '\n';
  if (!all) {
    out << paint.fg(Token::Dim, "Every command: ") << paint.fg(Token::Text, "dommel help ")
        << paint.fg(Token::Accent, "--all") << '\n';
  }
}

bool print_help_command(std::ostream& out, const Painter& paint, std::string_view usage,
                        std::string_view command) {
  const auto info = std::ranges::find(command_table(), command, &CommandInfo::name);
  if (info == command_table().end()) {
    return false;
  }
  out << paint.fg(Token::Accent, paint.bold(info->name)) << paint.fg(Token::Dim, "  ")
      << paint.fg(Token::Text, info->summary) << "\n\n";
  std::string block = usage_block(usage, command);
  if (block.empty()) {
    block = builtin_usage(command);
  }
  print_marked(out, paint, block);
  const std::string_view examples = examples_of(command);
  if (!examples.empty()) {
    out << '\n' << paint.fg(Token::Rose, paint.bold("Examples")) << '\n';
    std::string_view rest = examples;
    while (!rest.empty()) {
      const std::size_t eol = rest.find('\n');
      out << kIndent << paint.fg(Token::Dim, "$ ") << mark_line(paint, rest.substr(0, eol)) << '\n';
      rest = rest.substr(eol + 1);
    }
  }
  return true;
}

}  // namespace dommel::ui
