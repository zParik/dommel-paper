#pragma once

// Writing a whole text file, shared by the writers under src/io. Internal.

#include "dommel/errors.hpp"

#include <filesystem>
#include <fstream>
#include <ios>
#include <string>
#include <string_view>

namespace dommel::io::detail {

/// Writes `text` to `path` byte for byte (no newline translation). Throws
/// `Error` "<what>: cannot write <path>" when the file cannot be written.
inline void write_text(const std::filesystem::path& path, const std::string& text,
                       std::string_view what) {
  std::ofstream out(path, std::ios::binary);
  out << text;
  out.close();
  if (out.fail()) {
    throw Error(std::string(what) + ": cannot write " + path.string());
  }
}

}  // namespace dommel::io::detail
