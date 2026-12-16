#include "ui/batch.hpp"

#include "ui/csv_scan.hpp"
#include "ui/text.hpp"
#include "ui/tui_model.hpp"
#include "ui/verdict.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <format>
#include <stdexcept>
#include <system_error>

namespace dommel::ui {

namespace {

constexpr std::string_view kSteps = "steps: ";
constexpr std::string_view kSpecification = "specification: ";
constexpr std::string_view kOutcomeSpec = "outcome_specification: ";
constexpr std::string_view kOutcome = "outcome: ";
constexpr std::string_view kError = "dommel: error: ";
constexpr std::string_view kUndecided = ", undecided at the grid";
constexpr std::string_view kBinding = "binding sample t = ";

constexpr std::array<std::string_view, 16> kColumns = {
    "case",         "fidelity",         "steps",     "sim_s",  "wall_s", "steps_per_s", "peak_mib",
    "requirements", "worst_margin",     "undecided", "status", "error",  "specs",       "worst_rho",
    "worst_unit",   "worst_requirement"};

std::optional<double> to_double(std::string_view s) {
  double v = 0.0;
  const auto [p, ec] = std::from_chars(s.data(), s.data() + s.size(), v);
  if (ec != std::errc() || p != s.data() + s.size() || s.empty()) {
    return std::nullopt;
  }
  return v;
}

std::optional<std::uint64_t> to_u64(std::string_view s) {
  std::uint64_t v = 0;
  const auto [p, ec] = std::from_chars(s.data(), s.data() + s.size(), v);
  if (ec != std::errc() || p != s.data() + s.size() || s.empty()) {
    return std::nullopt;
  }
  return v;
}

// "every_bus: rho = 0.0553 pu, undecided at the grid (...)"
void read_outcome_spec(std::string_view rest, BatchRow& row) {
  const std::size_t colon = rest.find(": rho = ");
  if (colon == std::string_view::npos) {
    return;
  }
  BatchSpec s;
  s.name = std::string(rest.substr(0, colon));
  std::string_view tail = rest.substr(colon + std::string_view(": rho = ").size());
  s.undecided = tail.find(kUndecided) != std::string_view::npos;
  tail = tail.substr(0, tail.find(','));
  const std::size_t space = tail.find(' ');
  const std::optional<double> rho = to_double(tail.substr(0, space));
  if (!rho) {
    return;
  }
  s.rho = *rho;
  s.unit = space == std::string_view::npos ? "" : std::string(tail.substr(space + 1));
  for (BatchSpec& known : row.specs) {
    if (known.name == s.name) {
      s.label = known.label;
      known = s;
      return;
    }
  }
  row.specs.push_back(std::move(s));
}

// "every_bus: envelope rho = ... binding sample t = 5.055 s (vt_fund_max(1) > 1.1 pu for 1 s)..."
void read_specification(std::string_view rest, BatchRow& row) {
  const std::size_t colon = rest.find(": ");
  const std::size_t at = rest.find(kBinding);
  if (colon == std::string_view::npos || at == std::string_view::npos) {
    return;
  }
  const std::size_t open = rest.find(" (", at);
  if (open == std::string_view::npos) {
    return;
  }
  int depth = 0;
  std::size_t close = std::string_view::npos;
  for (std::size_t i = open + 1; i < rest.size(); ++i) {
    depth += rest[i] == '(' ? 1 : rest[i] == ')' ? -1 : 0;
    if (depth == 0) {
      close = i;
      break;
    }
  }
  if (close == std::string_view::npos) {
    return;
  }
  const std::string name(rest.substr(0, colon));
  const std::string label(rest.substr(open + 2, close - open - 2));
  for (BatchSpec& known : row.specs) {
    if (known.name == name) {
      known.label = label;
      return;
    }
  }
  row.specs.push_back({.name = name, .label = label});
}

// TSV field escapes; `extra` are delimiters of an inner list.
std::string escape(std::string_view s, std::string_view extra = "") {
  std::string out;
  for (const char c : s) {
    if (c == '\\') {
      out += "\\\\";
    } else if (c == '\t') {
      out += "\\t";
    } else if (c == '\n') {
      out += "\\n";
    } else if (extra.find(c) != std::string_view::npos) {
      out += '\\';
      out += c;
    } else {
      out += c;
    }
  }
  return out;
}

// Splits on `sep` outside escapes, then unescapes each part.
std::vector<std::string> split_unescape(std::string_view s, char sep) {
  std::vector<std::string> out(1);
  for (std::size_t i = 0; i < s.size(); ++i) {
    const char c = s[i];
    if (c == '\\' && i + 1 < s.size()) {
      const char n = s[++i];
      out.back() += n == 't' ? '\t' : n == 'n' ? '\n' : n;
    } else if (c == sep) {
      out.emplace_back();
    } else {
      out.back() += c;
    }
  }
  return out;
}

std::string unescape(std::string_view s) {
  return split_unescape(s, '\0').front();
}

// Splits a TSV line on raw tabs (fields keep their escapes).
std::vector<std::string_view> split_tabs(std::string_view line) {
  std::vector<std::string_view> out;
  std::size_t at = 0;
  while (true) {
    const std::size_t tab = line.find('\t', at);
    out.push_back(
        line.substr(at, tab == std::string_view::npos ? std::string_view::npos : tab - at));
    if (tab == std::string_view::npos) {
      return out;
    }
    at = tab + 1;
  }
}

std::string opt_text(const std::optional<double>& v) {
  return v ? std::format("{}", *v) : "";
}

std::string specs_text(const BatchRow& row) {
  std::string out;
  for (const BatchSpec& s : row.specs) {
    if (!out.empty()) {
      out += '|';
    }
    out += escape(s.name, "|;") + ";" + std::format("{}", s.rho) + ";" + escape(s.unit, "|;") +
           ";" + escape(s.label, "|;") + ";" + (s.undecided ? "1" : "0");
  }
  return out;
}

std::vector<BatchSpec> read_specs(std::string_view field, std::size_t line) {
  std::vector<BatchSpec> out;
  if (field.empty()) {
    return out;
  }
  // The TSV escapes first; the inner list keeps its own until the split.
  const std::string raw = unescape(field);
  std::vector<std::string> entries;
  {
    std::string cur;
    for (std::size_t i = 0; i < raw.size(); ++i) {
      if (raw[i] == '\\' && i + 1 < raw.size()) {
        cur += raw[i];
        cur += raw[++i];
      } else if (raw[i] == '|') {
        entries.push_back(std::move(cur));
        cur.clear();
      } else {
        cur += raw[i];
      }
    }
    entries.push_back(std::move(cur));
  }
  for (const std::string& e : entries) {
    const std::vector<std::string> f = split_unescape(e, ';');
    const std::optional<double> rho = f.size() == 5 ? to_double(f[1]) : std::nullopt;
    if (!rho || (f[4] != "0" && f[4] != "1")) {
      throw std::invalid_argument(std::format("summary.tsv line {}: unreadable specs entry", line));
    }
    out.push_back(
        {.name = f[0], .rho = *rho, .unit = f[2], .label = f[3], .undecided = f[4] == "1"});
  }
  return out;
}

BatchStatus status_named(std::string_view s, std::size_t line) {
  constexpr std::array<std::pair<std::string_view, BatchStatus>, 5> kNames = {{
      {"pending", BatchStatus::Pending},
      {"running", BatchStatus::Running},
      {"ok", BatchStatus::Ok},
      {"failed", BatchStatus::Failed},
      {"cancelled", BatchStatus::Cancelled},
  }};
  for (const auto& [name, st] : kNames) {
    if (s == name) {
      return st;
    }
  }
  throw std::invalid_argument(std::format("summary.tsv line {}: status '{}'", line, s));
}

std::string_view status_name(BatchStatus s) {
  switch (s) {
    case BatchStatus::Pending:
      return "pending";
    case BatchStatus::Running:
      return "running";
    case BatchStatus::Ok:
      return "ok";
    case BatchStatus::Failed:
      return "failed";
    case BatchStatus::Cancelled:
      return "cancelled";
  }
  throw std::logic_error("status_name: status out of range");
}

}  // namespace

bool is_summary_line(std::string_view line) {
  return line.starts_with(kSteps) || line.starts_with(kSpecification) ||
         line.starts_with(kOutcomeSpec) || line.starts_with(kOutcome) || line.starts_with(kError);
}

void read_run_summary(std::string_view text, BatchRow& row) {
  std::size_t at = 0;
  while (at < text.size()) {
    const std::size_t nl = text.find('\n', at);
    const std::string_view line =
        text.substr(at, nl == std::string_view::npos ? std::string_view::npos : nl - at);
    if (line.starts_with(kSteps)) {
      row.steps = to_u64(line.substr(kSteps.size()));
    } else if (line.starts_with(kSpecification)) {
      read_specification(line.substr(kSpecification.size()), row);
    } else if (line.starts_with(kOutcomeSpec)) {
      read_outcome_spec(line.substr(kOutcomeSpec.size()), row);
    } else if (line.starts_with(kError) && row.error.empty()) {
      row.error = std::string(line.substr(kError.size()));
    }
    if (nl == std::string_view::npos) {
      break;
    }
    at = nl + 1;
  }
}

const BatchSpec* worst_spec(const BatchRow& row) {
  const auto it = std::ranges::min_element(row.specs, {}, &BatchSpec::rho);
  return it == row.specs.end() ? nullptr : &*it;
}

std::size_t not_met_count(const BatchRow& row) {
  return static_cast<std::size_t>(std::ranges::count_if(
      row.specs, [](const BatchSpec& s) { return !s.undecided && s.rho < 0.0; }));
}

std::string requirements_cell(const BatchRow& row) {
  if (row.status != BatchStatus::Ok) {
    return "";
  }
  if (row.specs.empty()) {
    return "no spec";
  }
  const std::size_t bad = not_met_count(row);
  if (const auto undecided = std::ranges::count_if(row.specs, &BatchSpec::undecided);
      undecided > 0) {
    return std::format("{} of {} NOT MET, {} undecided", bad, row.specs.size(), undecided);
  }
  return bad > 0 ? std::format("{} of {} NOT MET", bad, row.specs.size())
                 : std::format("{} met", row.specs.size());
}

std::string margin_cell(const BatchRow& row) {
  const BatchSpec* w = worst_spec(row);
  if (w == nullptr) {
    return "";
  }
  std::string out = margin_text(w->rho, w->unit) + " " + w->name;
  if (!w->label.empty()) {
    out += " (" + w->label + ")";
  }
  return out;
}

std::string status_cell(const BatchRow& row) {
  if (row.status == BatchStatus::Failed) {
    return "failed: " + row.error;
  }
  return std::string(status_name(row.status));
}

std::vector<std::string> batch_tldr(std::span<const BatchRow> rows) {
  std::size_t ran = 0;
  std::size_t met = 0;
  std::size_t undecided = 0;
  std::string failed;
  std::size_t n_failed = 0;
  std::size_t cancelled = 0;
  std::string not_met;
  std::size_t n_not_met = 0;
  double total_s = 0.0;
  const BatchRow* slowest = nullptr;
  for (const BatchRow& r : rows) {
    total_s += r.wall_s.value_or(0.0);
    if (r.status == BatchStatus::Failed) {
      ++n_failed;
      failed += std::format("{}{}: {}", failed.empty() ? "" : "; ", r.case_name, r.error);
    }
    cancelled += r.status == BatchStatus::Cancelled ? 1 : 0;
    if (r.status != BatchStatus::Ok) {
      continue;
    }
    ++ran;
    if (slowest == nullptr || r.wall_s.value_or(0.0) > slowest->wall_s.value_or(0.0)) {
      slowest = &r;
    }
    for (const BatchSpec& s : r.specs) {
      if (s.undecided) {
        ++undecided;  // the CLI's classification: neither met nor NOT MET
      } else if (s.rho < 0.0) {
        ++n_not_met;
        not_met += std::format("{}{} {} {}", not_met.empty() ? "" : "; ", r.case_name, s.name,
                               margin_text(s.rho, s.unit));
      } else {
        met += s.rho > 0.0 ? 1 : 0;
      }
    }
  }
  std::vector<std::string> out;
  std::string first = std::format("{} cases, {} ran, {} failed", rows.size(), ran, n_failed);
  if (n_failed > 0) {
    first += " (" + failed + ")";
  }
  if (cancelled > 0) {
    first += std::format(", {} cancelled", cancelled);
  }
  const std::size_t pending = rows.size() - ran - n_failed - cancelled;
  if (pending > 0) {
    first += std::format(", {} not run yet", pending);
  }
  out.push_back(first);
  std::string req = std::format("requirements: {} met, {} NOT MET", met, n_not_met);
  if (n_not_met > 0) {
    req += " (" + not_met + ")";
  }
  if (undecided > 0) {
    req += std::format(", {} undecided at the grid", undecided);
  }
  out.push_back(req);
  out.push_back(slowest != nullptr
                    ? std::format("slowest: {} {:.1f} s wall; total {:.1f} s wall",
                                  slowest->case_name, slowest->wall_s.value_or(0.0), total_s)
                    : std::format("total {:.1f} s wall", total_s));
  return out;
}

std::string summary_tsv_row(const BatchRow& r) {
  const BatchSpec* w = worst_spec(r);
  const std::optional<double> rate =
      r.steps && r.wall_s && *r.wall_s > 0.0
          ? std::optional<double>(static_cast<double>(*r.steps) / *r.wall_s)
          : std::nullopt;
  const std::array<std::string, kColumns.size()> f = {
      escape(r.case_name),
      escape(r.fidelity),
      r.steps ? std::to_string(*r.steps) : "",
      opt_text(r.sim_s),
      opt_text(r.wall_s),
      rate ? std::format("{:.6g}", *rate) : "",
      opt_text(r.peak_mib),
      escape(requirements_cell(r)),
      escape(margin_cell(r)),
      std::to_string(std::ranges::count_if(r.specs, &BatchSpec::undecided)),
      std::string(status_name(r.status)),
      escape(r.error),
      escape(specs_text(r)),
      w != nullptr ? std::format("{}", w->rho) : "",
      w != nullptr ? escape(w->unit) : "",
      w != nullptr ? escape(w->name) : ""};
  std::string line;
  for (std::size_t i = 0; i < f.size(); ++i) {
    line += (i == 0 ? "" : "\t") + f[i];
  }
  return line;
}

std::string summary_tsv(std::span<const BatchRow> rows) {
  std::string out;
  for (std::size_t i = 0; i < kColumns.size(); ++i) {
    out += (i == 0 ? "" : "\t") + std::string(kColumns[i]);
  }
  out += '\n';
  for (const BatchRow& r : rows) {
    out += summary_tsv_row(r) + '\n';
  }
  return out;
}

std::vector<BatchRow> read_summary_tsv(std::string_view text) {
  std::vector<BatchRow> rows;
  std::size_t at = 0;
  std::size_t line_no = 0;
  while (at < text.size()) {
    const std::size_t nl = text.find('\n', at);
    const std::string_view line =
        text.substr(at, nl == std::string_view::npos ? std::string_view::npos : nl - at);
    at = nl == std::string_view::npos ? text.size() : nl + 1;
    ++line_no;
    const std::vector<std::string_view> f = split_tabs(line);
    if (f.size() != kColumns.size()) {
      throw std::invalid_argument(std::format("summary.tsv line {}: {} fields, need {}", line_no,
                                              f.size(), kColumns.size()));
    }
    if (line_no == 1) {
      if (!std::ranges::equal(f, kColumns)) {
        throw std::invalid_argument("summary.tsv line 1: not the summary.tsv header");
      }
      continue;
    }
    BatchRow r;
    r.case_name = unescape(f[0]);
    r.fidelity = unescape(f[1]);
    r.steps = f[2].empty() ? std::nullopt : to_u64(f[2]);
    r.sim_s = f[3].empty() ? std::nullopt : to_double(f[3]);
    r.wall_s = f[4].empty() ? std::nullopt : to_double(f[4]);
    r.peak_mib = f[6].empty() ? std::nullopt : to_double(f[6]);
    r.status = status_named(f[10], line_no);
    r.error = unescape(f[11]);
    r.specs = read_specs(f[12], line_no);
    rows.push_back(std::move(r));
  }
  return rows;
}

std::vector<BatchCase> select_cases(const std::filesystem::path& root,
                                    std::span<const std::filesystem::path> files,
                                    std::optional<std::string_view> filter) {
  std::vector<std::filesystem::path> paths;
  if (files.empty()) {
    bool truncated = false;
    paths = list_cases(root, truncated);
    if (truncated) {
      throw std::invalid_argument(
          std::format("{} holds more than {} runnable cases; name a smaller directory or --filter",
                      root.string(), kMaxCases));
    }
  } else {
    for (const std::filesystem::path& f : files) {
      if (!is_runnable_case(f)) {
        throw std::invalid_argument(f.string() +
                                    ": not a runnable case (a TOML file under 16 MiB with a "
                                    "[simulation] table)");
      }
      paths.push_back(f);
    }
  }
  std::vector<BatchCase> out;
  for (const std::filesystem::path& p : paths) {
    std::string name = p.lexically_relative(root).generic_string();
    if (name.empty() || name.starts_with("..")) {
      name = p.generic_string();
    }
    if (!filter || glob_match(*filter, name)) {
      out.push_back({.path = p, .name = std::move(name)});
    }
  }
  return out;
}

std::size_t max_jobs(double mem_available_mib, double peak_mib) {
  if (!(peak_mib > 0.0) || !(mem_available_mib > 0.0)) {
    return 1;
  }
  return std::max<std::size_t>(1,
                               static_cast<std::size_t>(std::floor(mem_available_mib / peak_mib)));
}

std::optional<double> mem_available_mib(std::string_view meminfo) {
  constexpr std::string_view kKey = "MemAvailable:";
  constexpr double kKibPerMib = 1024.0;
  const std::size_t at = meminfo.find(kKey);
  if (at == std::string_view::npos) {
    return std::nullopt;
  }
  std::string_view rest = meminfo.substr(at + kKey.size());
  rest = rest.substr(rest.find_first_not_of(' '));
  const std::optional<std::uint64_t> kib = to_u64(rest.substr(0, rest.find(' ')));
  if (!kib) {
    return std::nullopt;
  }
  return static_cast<double>(*kib) / kKibPerMib;
}

}  // namespace dommel::ui

namespace dommel::ui {

namespace {

Token status_token(const BatchRow& r) {
  switch (r.status) {
    case BatchStatus::Failed:
      return Token::Error;
    case BatchStatus::Cancelled:
      return Token::Amber;
    case BatchStatus::Running:
      return Token::Accent;
    case BatchStatus::Pending:
      return Token::Dim;
    case BatchStatus::Ok:
      return not_met_count(r) > 0 ? Token::Error : Token::Ok;
  }
  return Token::Text;
}

std::string folder_of_case(std::string_view name) {
  const std::size_t slash = name.rfind('/');
  return slash == std::string_view::npos ? std::string() : std::string(name.substr(0, slash));
}

std::string leaf_of_case(std::string_view name) {
  const std::size_t slash = name.rfind('/');
  std::string leaf(slash == std::string_view::npos ? name : name.substr(slash + 1));
  if (leaf.ends_with(".toml")) {
    leaf.resize(leaf.size() - std::string_view(".toml").size());
  }
  return leaf;
}

std::string row_text(const BatchRow& r) {
  const auto num = [](const std::optional<double>& v, std::string_view fmt) {
    return v ? std::vformat(fmt, std::make_format_args(*v)) : std::string("-");
  };
  const std::optional<double> rate =
      r.steps && r.wall_s && *r.wall_s > 0.0
          ? std::optional<double>(static_cast<double>(*r.steps) / *r.wall_s)
          : std::nullopt;
  return std::format("{:<4} {:>9} {:>8} {:>8} {:>10} {:>7}  {:<16} {:<44} {}", r.fidelity,
                     r.steps ? std::to_string(*r.steps) : "-", num(r.sim_s, "{:.3g}"),
                     num(r.wall_s, "{:.2f}"), num(rate, "{:.0f}"), num(r.peak_mib, "{:.0f}"),
                     requirements_cell(r), margin_cell(r), status_cell(r));
}

}  // namespace

std::vector<StyledLine> batch_screen(std::span<const BatchRow> rows, std::string_view title,
                                     std::size_t width, std::size_t height, std::size_t cursor,
                                     std::string_view keys) {
  constexpr std::size_t kNameWidth = 34;
  std::vector<StyledLine> out;
  out.push_back(fit({{.text = std::string(title), .token = Token::Accent, .bold = true}}, width));
  out.push_back(fit({{.text = " TL;DR", .token = Token::Rule, .bold = true}}, width));
  for (const std::string& l : batch_tldr(rows)) {
    const bool bad =
        l.find("NOT MET (") != std::string::npos || (l.find(" failed (") != std::string::npos);
    out.push_back(fit({{.text = "  " + l, .token = bad ? Token::Error : Token::Text}}, width));
  }
  out.push_back(
      fit({{.text = std::format(" {:<{}} {:<4} {:>9} {:>8} {:>8} {:>10} {:>7}  {:<16} {:<44} {}",
                                "case", kNameWidth, "fid", "steps", "sim s", "wall s", "steps/s",
                                "peak MiB", "requirements", "worst margin", "status"),
            .token = Token::Dim,
            .bold = true}},
          width));
  // Table lines: a folder header before the first case of each folder.
  struct Line {
    StyledLine line;
    std::size_t row;
  };
  std::vector<Line> table;
  std::string folder = "\x01";
  for (std::size_t i = 0; i < rows.size(); ++i) {
    const std::string f = folder_of_case(rows[i].case_name);
    if (f != folder) {
      table.push_back({{{.text = " " + (f.empty() ? std::string(".") : f) + "/",
                         .token = Token::AccentDeep,
                         .bold = true}},
                       i});
      folder = f;
    }
    const std::string name =
        std::format("{}   {:<{}}", i == cursor ? ">" : " ",
                    ellipsize(leaf_of_case(rows[i].case_name), kNameWidth - 2), kNameWidth - 2);
    table.push_back({{{.text = name, .token = Token::Text},
                      {.text = row_text(rows[i]), .token = status_token(rows[i])}},
                     i});
  }
  const std::size_t reserved = out.size() + 1;  // the key line
  const std::size_t body = height > reserved ? height - reserved : 0;
  std::size_t first = 0;
  const auto at = std::ranges::find_if(table, [&](const Line& l) { return l.row == cursor; });
  const std::size_t cursor_line =
      at == table.end() ? 0 : static_cast<std::size_t>(at - table.begin());
  if (cursor_line + 1 > body) {
    first = cursor_line + 1 - body;
  }
  for (std::size_t k = first; k < table.size() && out.size() < reserved - 1 + body; ++k) {
    out.push_back(fit(table[k].line, width));
  }
  while (out.size() + 1 < height) {
    out.push_back(fit({}, width));
  }
  out.push_back(fit({{.text = std::string(keys), .token = Token::Dim}}, width));
  out.resize(std::min(out.size(), height));
  return out;
}

}  // namespace dommel::ui
