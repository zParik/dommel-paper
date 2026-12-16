#pragma once

#include "ui/style.hpp"

#include <cstdint>
#include <iosfwd>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::ui {

/// Peak resident memory of this process in bytes (VmHWM in
/// /proc/self/status); std::nullopt where the file is absent.
[[nodiscard]] std::optional<std::uint64_t> peak_resident_bytes();

/// `bytes` as KiB, MiB or GiB with one decimal.
[[nodiscard]] std::string bytes_text(std::uint64_t bytes);

/// What the box shows, split from the lines a run printed on its error stream.
struct SummaryContent {
  std::vector<std::pair<std::string, std::string>> rows;  ///< `key: value` lines, in order.
  std::vector<std::string> warnings;                      ///< `dommel: warning:` and `note:` lines.
  std::vector<std::string> errors;                        ///< `dommel: error:` lines.
  std::vector<std::string> other;                         ///< Anything else, kept verbatim.
};

/// Sorts the lines of `captured` (what the plain CLI wrote to its error
/// stream) into rows, warnings, errors and other text. Nothing is dropped.
[[nodiscard]] SummaryContent parse_summary(std::string_view captured);

/// Draws the run summary box: a rounded frame, `title`, the rows in two
/// aligned columns, then warnings and errors. `ok` colours the title mark.
void print_summary_box(std::ostream& out, const Painter& paint, std::string_view title, bool ok,
                       const SummaryContent& content, std::size_t width);

}  // namespace dommel::ui
