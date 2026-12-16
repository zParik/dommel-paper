#pragma once

// The line-oriented scanning the text readers share (the MATPOWER and PSS/E
// RAW readers, src/io/matpower.cpp and src/io/psse_raw.cpp, and the CSV
// comparison, src/compare/compare.cpp): a text split into its lines, and
// the refusal that names a source and a line.

#include "dommel/errors.hpp"

#include <cstddef>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::util {

/// The lines of `text`, split at LF, each without a trailing CR (a file
/// with CR LF line ends reads as one with LF); a text that ends in LF gives
/// an empty last line.
[[nodiscard]] inline std::vector<std::string_view> split_lines(std::string_view text) {
  std::vector<std::string_view> lines;
  std::size_t start = 0;
  while (start <= text.size()) {
    const auto nl = text.find('\n', start);
    std::string_view line =
        (nl == std::string_view::npos) ? text.substr(start) : text.substr(start, nl - start);
    if (!line.empty() && line.back() == '\r') {
      line.remove_suffix(1);
    }
    lines.push_back(line);
    if (nl == std::string_view::npos) {
      break;
    }
    start = nl + 1;
  }
  return lines;
}

/// NetlistError "<source_name>:<line>: <reason>".
[[noreturn]] inline void fail_at_line(std::string_view source_name, int line,
                                      const std::string& reason) {
  throw NetlistError(std::string(source_name) + ":" + std::to_string(line) + ": " + reason);
}

}  // namespace dommel::util
