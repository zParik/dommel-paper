#include "ui/run_table.hpp"

#include "ui/csv_scan.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <format>
#include <fstream>
#include <stdexcept>
#include <system_error>

namespace dommel::ui {

namespace {

[[noreturn]] void fail(std::string_view source, std::size_t line, std::string_view why) {
  throw std::runtime_error(std::format("{}:{}: {}", source, line, why));
}

double cell_value(std::string_view cell, std::string_view source, std::size_t line) {
  double v = 0.0;
  const auto [end, ec] = std::from_chars(cell.data(), cell.data() + cell.size(), v);
  if (ec != std::errc{} || end != cell.data() + cell.size()) {
    fail(source, line, std::format("cell '{}' is not a number", cell));
  }
  if (!std::isfinite(v)) {
    fail(source, line, std::format("cell '{}' is not finite", cell));
  }
  return v;
}

// The cells of one CSV line into `out` (cleared first); no quoting, as the
// engine writes none.
void split(std::string_view line, std::vector<std::string_view>& out) {
  out.clear();
  std::size_t pos = 0;
  while (true) {
    const std::size_t comma = line.find(',', pos);
    out.push_back(line.substr(pos, comma == std::string_view::npos ? comma : comma - pos));
    if (comma == std::string_view::npos) {
      return;
    }
    pos = comma + 1;
  }
}

void read_header(std::istream& in, std::string_view source, RunTable& t) {
  std::string line;
  if (!std::getline(in, line)) {
    fail(source, 1, "empty file; a result CSV starts with the header 't,<name>,...'");
  }
  if (!line.empty() && line.back() == '\r') {
    line.pop_back();
  }
  std::vector<std::string_view> cells;
  split(line, cells);
  if (cells.front() != "t") {
    fail(source, 1, "header must start with the time column 't'");
  }
  for (std::size_t c = 1; c < cells.size(); ++c) {
    t.names.emplace_back(cells[c]);
  }
  t.values.resize(t.names.size());
}

}  // namespace

RunTable read_run_table(std::istream& in, std::string_view source, std::size_t max_values) {
  RunTable t;
  read_header(in, source, t);
  const std::size_t width = t.names.size() + 1;
  std::string line;
  std::vector<std::string_view> cells;
  for (std::size_t line_no = 2; std::getline(in, line); ++line_no) {
    if (!line.empty() && line.back() == '\r') {
      line.pop_back();
    }
    if (line.empty()) {
      continue;
    }
    split(line, cells);
    if (cells.size() != width) {
      fail(source, line_no, std::format("{} cells, the header has {}", cells.size(), width));
    }
    if ((t.time.size() + 1) * width > max_values) {
      fail(source, line_no,
           std::format("more than {} values; plot a shorter window of a smaller file", max_values));
    }
    const double time_s = cell_value(cells.front(), source, line_no);
    if (!t.time.empty() && time_s < t.time.back()) {
      fail(source, line_no, std::format("time {} s is before the previous row", time_s));
    }
    t.time.push_back(time_s);
    for (std::size_t c = 1; c < width; ++c) {
      t.values[c - 1].push_back(cell_value(cells[c], source, line_no));
    }
  }
  if (t.time.empty()) {
    fail(source, 2, "no data rows");
  }
  return t;
}

RunTable read_run_table(const std::filesystem::path& csv) {
  std::ifstream in(csv);
  if (!in) {
    throw std::runtime_error(std::format("cannot open {}", csv.string()));
  }
  return read_run_table(in, csv.string());
}

LiveLayout table_layout(const RunTable& table) {
  LiveLayout l;
  l.time = table.time.data();
  l.t_end_s = table.time.back();
  l.rows_planned = table.time.size();
  for (std::size_t c = 0; c < table.names.size(); ++c) {
    l.columns.push_back({.name = table.names[c], .data = table.values[c].data()});
  }
  return l;
}

std::vector<Group> folded_groups(const LiveLayout& layout, std::span<const std::string> globs,
                                 double t0_s, double t1_s, std::size_t rows) {
  std::vector<Group> out;
  for (Group& g : column_groups(layout)) {
    if (!globs.empty()) {
      std::erase_if(g.series, [&](const GroupSeries& s) {
        const std::string name = g.kind + "(" + s.element + ")";
        return std::ranges::none_of(globs,
                                    [&](const std::string& p) { return glob_match(p, name); });
      });
    }
    if (g.series.empty()) {
      continue;
    }
    for (GroupSeries& s : g.series) {
      s.fold = BucketFold(s.view, t0_s, t1_s);
      s.fold.fold(rows);
    }
    out.push_back(std::move(g));
  }
  return out;
}

}  // namespace dommel::ui
