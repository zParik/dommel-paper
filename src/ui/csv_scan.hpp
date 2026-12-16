#pragma once

#include <cstddef>
#include <functional>
#include <iosfwd>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::ui {

/// What a result CSV scan keeps of one column, in bounded memory.
///
/// The CSV is read once, row by row. Rows fall into buckets of `stride` rows;
/// when a column holds `max_buckets` buckets, neighbours merge pairwise and the
/// stride doubles, so the memory per column is at most `max_buckets` buckets
/// however long the file is (an output of 10^7 rows holds the same).
struct ScanBucket {
  double lo = 0.0;    ///< Smallest finite value in the bucket; NaN when it has none.
  double hi = 0.0;    ///< Largest finite value in the bucket.
  double last = 0.0;  ///< Value of the bucket's last row.
};

struct SignalSummary {
  std::string name;
  double min = 0.0;
  double max = 0.0;
  double final_value = 0.0;
  std::size_t non_finite = 0;  ///< Cells that are NaN or infinite, kept out of the statistics.
  std::vector<ScanBucket> buckets;
};

struct ScanLimits {
  std::size_t max_columns = 4096;  ///< Kept columns; more is refused with an error.
  std::size_t max_buckets = 512;   ///< Buckets per column, at least 2.
};

struct ScanResult {
  std::size_t rows = 0;
  std::size_t columns_in_file = 0;  ///< Without the time column.
  double t_first_s = 0.0;
  double t_last_s = 0.0;
  std::vector<SignalSummary> signals;  ///< The kept columns, in file order.
};

/// Reads the CSV of `dommel run` (header `t,<names>`, then one row per record)
/// from `in`. `keep` chooses the columns by name (null keeps all). Memory is
/// at most `kept columns * limits.max_buckets * sizeof(ScanBucket)` plus one line.
///
/// Throws std::runtime_error naming `source` and the line for an empty file,
/// a header without `t` first, a row of the wrong width or a cell that is not
/// a number, and for more kept columns than `limits.max_columns`.
[[nodiscard]] ScanResult scan_csv(std::istream& in, std::string_view source,
                                  const std::function<bool(std::string_view)>& keep,
                                  const ScanLimits& limits = {});

/// `*` matches any run of characters, `?` one character; everything else
/// matches itself.
[[nodiscard]] bool glob_match(std::string_view pattern, std::string_view text);

/// The kind of a probe by its name: `v` for `v(...)`, `i` for `i(...)`,
/// `other` for the rest.
[[nodiscard]] std::string_view kind_of(std::string_view name);

}  // namespace dommel::ui
