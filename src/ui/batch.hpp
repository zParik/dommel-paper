#pragma once
// Batch mode's pure part: the case set, one row per case read
// from `dommel run`'s documented run summary, the TL;DR, and summary.tsv.
// No process, no terminal, no engine.
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::ui {

enum class BatchStatus : std::uint8_t { Pending, Running, Ok, Failed, Cancelled };

/// One `outcome_specification:` line with its `specification:` line's
/// binding formula.
struct BatchSpec {
  std::string name = {};
  double rho = 0.0;
  std::string unit = {};
  std::string label = {};  ///< the binding formula; empty when not printed
  bool undecided = false;  ///< "undecided at the grid"
};

struct BatchRow {
  std::string case_name = {};  ///< path relative to the set's root
  std::string fidelity = {};   ///< "EMT" or "RMS"
  std::optional<std::uint64_t> steps = {};
  /// The simulated span: the case's [simulation] t_end for a run that
  /// finished (none when the case file does not state it).
  std::optional<double> sim_s = {};
  std::optional<double> wall_s = {};
  std::optional<double> peak_mib = {};
  std::vector<BatchSpec> specs = {};
  BatchStatus status = BatchStatus::Pending;
  std::string error = {};  ///< the first `dommel: error:` line, without the prefix
};

/// Fills steps, specs and error of `row` from a `dommel run` stderr text
/// (the run summary). Lines it does not know are
/// skipped; a known line it cannot read leaves its field empty.
void read_run_summary(std::string_view stderr_text, BatchRow& row);

/// Whether `line` is one read_run_summary reads (the rest need not be kept).
[[nodiscard]] bool is_summary_line(std::string_view line);

/// The lowest rho of `row` (nothing without specifications).
[[nodiscard]] const BatchSpec* worst_spec(const BatchRow& row);

[[nodiscard]] std::size_t not_met_count(const BatchRow& row);

/// The table's cells for one row: requirements ("1 of 3 NOT MET", "3 met",
/// "no spec"), worst margin ("-0.01344 pu every_bus (vt_fund_min(7) < 0.9
/// pu for 6 s)"), status ("ok", "failed: <error>", "cancelled", "running",
/// "pending").
[[nodiscard]] std::string requirements_cell(const BatchRow& row);
[[nodiscard]] std::string margin_cell(const BatchRow& row);
[[nodiscard]] std::string status_cell(const BatchRow& row);

/// The TL;DR: three lines, facts only.
[[nodiscard]] std::vector<std::string> batch_tldr(std::span<const BatchRow> rows);

/// summary.tsv: a header row, then one row per case.
[[nodiscard]] std::string summary_tsv(std::span<const BatchRow> rows);
[[nodiscard]] std::string summary_tsv_row(const BatchRow& row);
/// The rows of a summary.tsv text; std::invalid_argument naming the line on
/// a header or row it does not read.
[[nodiscard]] std::vector<BatchRow> read_summary_tsv(std::string_view text);

/// The batch's cases: the runnable cases under `root` (is_runnable_case),
/// or the given files, kept when their path relative to `root` matches
/// `filter` (when set). Names are relative to `root`.
struct BatchCase {
  std::filesystem::path path;
  std::string name;
};
[[nodiscard]] std::vector<BatchCase> select_cases(const std::filesystem::path& root,
                                                  std::span<const std::filesystem::path> files,
                                                  std::optional<std::string_view> filter);

/// The measured peak of the largest committed case: the WECC 240-bus fault
/// case, 2283 MiB peak under a memory-capped run.
inline constexpr double kLargestCasePeakMiB = 2283.0;

/// The most jobs `mem_available_mib` holds at `peak_mib` each (at least 1).
[[nodiscard]] std::size_t max_jobs(double mem_available_mib, double peak_mib);

/// MemAvailable of a /proc/meminfo text in MiB; nothing when absent.
[[nodiscard]] std::optional<double> mem_available_mib(std::string_view meminfo);

}  // namespace dommel::ui

#include "ui/plot.hpp"

namespace dommel::ui {

/// The Batch screen, `height` lines of exactly `width` glyphs: a title
/// line, the TL;DR box, the table (cases under folder headers, the rows
/// around `cursor`), and a key line.
[[nodiscard]] std::vector<StyledLine> batch_screen(std::span<const BatchRow> rows,
                                                   std::string_view title, std::size_t width,
                                                   std::size_t height, std::size_t cursor,
                                                   std::string_view keys);

}  // namespace dommel::ui
