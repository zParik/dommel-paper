#include "ui/csv_scan.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <istream>
#include <limits>
#include <stdexcept>

namespace dommel::ui {

namespace {

[[noreturn]] void fail(std::string_view source, std::size_t line, std::string_view why) {
  throw std::runtime_error(std::string(source) + ":" + std::to_string(line) + ": " +
                           std::string(why));
}

std::vector<std::string_view> split_commas(std::string_view line) {
  std::vector<std::string_view> cells;
  std::size_t pos = 0;
  while (true) {
    const std::size_t comma = line.find(',', pos);
    if (comma == std::string_view::npos) {
      cells.push_back(line.substr(pos));
      return cells;
    }
    cells.push_back(line.substr(pos, comma - pos));
    pos = comma + 1;
  }
}

double parse_cell(std::string_view cell, std::string_view source, std::size_t line) {
  double value = 0.0;
  const auto [end, ec] = std::from_chars(cell.data(), cell.data() + cell.size(), value);
  if (ec != std::errc{} || end != cell.data() + cell.size()) {
    fail(source, line, "cell '" + std::string(cell) + "' is not a number");
  }
  return value;
}

/// Per kept column: the bucket being filled and the running statistics.
struct Accumulator {
  SignalSummary summary;
  ScanBucket pending;
  bool pending_has_value = false;
  bool seen_finite = false;
  std::size_t column = 0;  ///< Index in the file, time column excluded.
};

void add_value(Accumulator& acc, double value) {
  if (!std::isfinite(value)) {
    ++acc.summary.non_finite;
    return;
  }
  ScanBucket& b = acc.pending;
  if (!acc.pending_has_value) {
    b.lo = value;
    b.hi = value;
    acc.pending_has_value = true;
  } else {
    b.lo = std::min(b.lo, value);
    b.hi = std::max(b.hi, value);
  }
  b.last = value;
  SignalSummary& s = acc.summary;
  if (!acc.seen_finite) {
    s.min = value;
    s.max = value;
    acc.seen_finite = true;
  } else {
    s.min = std::min(s.min, value);
    s.max = std::max(s.max, value);
  }
  s.final_value = value;
}

void close_bucket(Accumulator& acc) {
  // A bucket whose cells were all non-finite stays in the series as NaN, so
  // every column keeps the same bucket count and the same halving.
  constexpr double kNan = std::numeric_limits<double>::quiet_NaN();
  acc.summary.buckets.push_back(acc.pending_has_value ? acc.pending : ScanBucket{kNan, kNan, kNan});
  acc.pending_has_value = false;
}

ScanBucket merge(const ScanBucket& a, const ScanBucket& b) {
  // fmin and fmax return the other operand when one is NaN.
  return {.lo = std::fmin(a.lo, b.lo),
          .hi = std::fmax(a.hi, b.hi),
          .last = std::isnan(b.last) ? a.last : b.last};
}

void halve(std::vector<ScanBucket>& buckets) {
  std::vector<ScanBucket> merged;
  merged.reserve(buckets.size() / 2 + 1);
  for (std::size_t i = 0; i + 1 < buckets.size(); i += 2) {
    merged.push_back(merge(buckets[i], buckets[i + 1]));
  }
  if (buckets.size() % 2 == 1) {
    merged.push_back(buckets.back());
  }
  buckets = std::move(merged);
}

}  // namespace

bool glob_match(std::string_view pattern, std::string_view text) {
  std::size_t p = 0;
  std::size_t t = 0;
  std::size_t star = std::string_view::npos;
  std::size_t resume = 0;
  while (t < text.size()) {
    if (p < pattern.size() && (pattern[p] == '?' || pattern[p] == text[t])) {
      ++p;
      ++t;
    } else if (p < pattern.size() && pattern[p] == '*') {
      star = p++;
      resume = t;
    } else if (star != std::string_view::npos) {
      p = star + 1;
      t = ++resume;
    } else {
      return false;
    }
  }
  while (p < pattern.size() && pattern[p] == '*') {
    ++p;
  }
  return p == pattern.size();
}

std::string_view kind_of(std::string_view name) {
  if (name.starts_with("v(")) {
    return "v";
  }
  if (name.starts_with("i(")) {
    return "i";
  }
  return "other";
}

ScanResult scan_csv(std::istream& in, std::string_view source,
                    const std::function<bool(std::string_view)>& keep, const ScanLimits& limits) {
  if (limits.max_buckets < 2) {
    throw std::invalid_argument("scan_csv: max_buckets must be at least 2");
  }
  std::string line;
  if (!std::getline(in, line)) {
    fail(source, 1, "empty file, expected a header line");
  }
  const std::vector<std::string_view> header = split_commas(line);
  if (header.empty() || header.front() != "t") {
    fail(source, 1, "header must start with the time column 't'");
  }
  ScanResult result;
  result.columns_in_file = header.size() - 1;
  std::vector<Accumulator> kept;
  for (std::size_t c = 1; c < header.size(); ++c) {
    if (keep && !keep(header[c])) {
      continue;
    }
    if (kept.size() == limits.max_columns) {
      fail(source, 1,
           "more than " + std::to_string(limits.max_columns) +
               " columns kept; narrow the selection with --filter");
    }
    Accumulator acc;
    acc.summary.name = std::string(header[c]);
    acc.column = c - 1;
    kept.push_back(std::move(acc));
  }

  std::size_t stride = 1;
  std::size_t in_bucket = 0;
  std::size_t line_no = 1;
  while (std::getline(in, line)) {
    ++line_no;
    const std::vector<std::string_view> cells = split_commas(line);
    if (cells.size() != header.size()) {
      fail(source, line_no,
           "row has " + std::to_string(cells.size()) + " cells, header has " +
               std::to_string(header.size()));
    }
    const double t = parse_cell(cells.front(), source, line_no);
    if (result.rows == 0) {
      result.t_first_s = t;
    }
    result.t_last_s = t;
    for (Accumulator& acc : kept) {
      add_value(acc, parse_cell(cells[acc.column + 1], source, line_no));
    }
    ++result.rows;
    if (++in_bucket == stride) {
      in_bucket = 0;
      for (Accumulator& acc : kept) {
        close_bucket(acc);
      }
      if (!kept.empty() && kept.front().summary.buckets.size() == limits.max_buckets) {
        for (Accumulator& acc : kept) {
          halve(acc.summary.buckets);
        }
        stride *= 2;
      }
    }
  }
  for (Accumulator& acc : kept) {
    close_bucket(acc);
    result.signals.push_back(std::move(acc.summary));
  }
  return result;
}

}  // namespace dommel::ui
