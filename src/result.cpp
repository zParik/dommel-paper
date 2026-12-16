#include "dommel/result.hpp"

#include "dommel/errors.hpp"

#include <algorithm>
#include <cstddef>
#include <filesystem>
#include <format>
#include <fstream>
#include <ostream>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel {

std::string_view to_string(OutcomeKind k) {
  switch (k) {
    case OutcomeKind::Finished:
      return "finished";
    case OutcomeKind::Trip:
      return "trip";
    case OutcomeKind::SolverFailure:
      return "solver_failure";
  }
  throw Error("to_string: outcome kind out of range");
}

Result::Result(std::vector<std::string> names, std::size_t rows_planned)
    : time_(rows_planned), names_(std::move(names)) {
  std::vector<std::string_view> sorted(names_.begin(), names_.end());
  std::ranges::sort(sorted);
  if (const auto dup = std::ranges::adjacent_find(sorted); dup != sorted.end()) {
    throw NetlistError("result: probe " + std::string(*dup) + " recorded twice");
  }
  // Each column is built in place: assign(n, prototype) would hold one
  // column more than the run keeps while it copies (the memory plan,
  // rt::result_bytes, counts the kept rows and nothing else).
  columns_.reserve(names_.size());
  for (std::size_t c = 0; c < names_.size(); ++c) {
    columns_.emplace_back(rows_planned, 0.0);
  }
}

void Result::record(double t_s, std::span<const double> values) {
  if (rows_ == time_.size()) {
    throw Error("result: every planned row (" + std::to_string(time_.size()) +
                ") is recorded already");
  }
  if (values.size() != names_.size()) {
    throw Error("result: " + std::to_string(values.size()) + " values for " +
                std::to_string(names_.size()) + " probe columns");
  }
  time_[rows_] = t_s;
  for (std::size_t c = 0; c < values.size(); ++c) {
    columns_[c][rows_] = values[c];
  }
  ++rows_;
}

const std::vector<double>& Result::time() const {
  return time_;
}

const std::vector<double>& Result::column(std::string_view probe) const {
  const auto it = std::ranges::find(names_, probe);
  if (it == names_.end()) {
    throw NetlistError("result: no probe named " + std::string(probe));
  }
  return columns_.at(static_cast<std::size_t>(it - names_.begin()));
}

const std::vector<std::string>& Result::names() const {
  return names_;
}

std::size_t Result::rows() const {
  return rows_;
}

void Result::write_csv(const std::filesystem::path& path) const {
  std::ofstream out(path);
  if (!out) {
    throw Error("result: cannot open " + path.string() + " for writing");
  }
  write_csv(out);
  if (!out) {
    throw Error("result: failed writing " + path.string());
  }
}

void Result::write_csv(std::ostream& out) const {
  out << 't';
  for (const auto& name : names_) {
    out << ',' << name;
  }
  out << '\n';
  for (std::size_t k = 0; k < rows_; ++k) {
    out << std::format("{:.17g}", time_.at(k));
    for (const auto& col : columns_) {
      out << ',' << std::format("{:.17g}", col.at(k));
    }
    out << '\n';
  }
  if (!out) {
    throw Error("failed to write CSV output");
  }
}

}  // namespace dommel
