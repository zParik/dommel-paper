#pragma once
// A run's recorded columns read back from its CSV, for the plot export and
// the run report. The table owns the values; table_layout() points a LiveLayout
// into them, so the export groups and plots the columns with the code the
// terminal view uses (column_groups, BucketFold, build_plot_columns).
#include "dommel/live_feed.hpp"

#include "ui/live_plots.hpp"

#include <cstddef>
#include <filesystem>
#include <istream>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::ui {

/// The values a run table may hold: 2^27 doubles are 1 GiB. A run CSV of
/// 39 buses and 4 machines at 50 us for 20 s holds 4e5 rows x 47 columns =
/// 1.9e7 values, a seventh of the cap.
inline constexpr std::size_t kMaxTableValues = std::size_t{1} << 27U;

struct RunTable {
  std::vector<double> time;                 ///< t [s] of each row
  std::vector<std::string> names;           ///< column names, without "t"
  std::vector<std::vector<double>> values;  ///< values[c][r]
};

/// Reads a result CSV (header "t,<name>,...", one row per sample). Throws
/// std::runtime_error naming `source` and the line for a malformed file, a
/// cell that is not a finite number, a row of the wrong width, time that
/// decreases, or more than `max_values` values in all.
[[nodiscard]] RunTable read_run_table(std::istream& in, std::string_view source,
                                      std::size_t max_values = kMaxTableValues);
/// The same from a file.
[[nodiscard]] RunTable read_run_table(const std::filesystem::path& csv);

/// A layout whose columns and time point into `table` (which must outlive
/// it); the run's end is the last row's time.
[[nodiscard]] LiveLayout table_layout(const RunTable& table);

/// The groups of `layout` restricted to the columns whose full name
/// ("vt(16)") matches one of `globs` (all columns when `globs` is empty),
/// each folded over [t0_s, t1_s] on all `rows` rows.
[[nodiscard]] std::vector<Group> folded_groups(const LiveLayout& layout,
                                               std::span<const std::string> globs, double t0_s,
                                               double t1_s, std::size_t rows);

}  // namespace dommel::ui
