#pragma once
// The files a run directory holds (written by `w` in the terminal view) and
// how the exports find them.
#include <filesystem>
#include <optional>
#include <string>
#include <string_view>

namespace dommel::ui {

/// A run CSV and the directory it lives in.
struct RunPaths {
  std::filesystem::path dir;
  std::filesystem::path csv;
};

/// `arg` as a run: a directory holding run.csv, or a CSV file. Throws
/// std::runtime_error naming `arg` when it is neither.
[[nodiscard]] RunPaths run_paths(const std::filesystem::path& arg);

/// The string value of the top-level `key` of a JSON object written by
/// Dommel (`"key": "value"`, the escapes \" \\ \n \t \/ and \uXXXX below
/// 0x80), or nothing when the key is absent or its value is not a string.
[[nodiscard]] std::optional<std::string> json_string_field(std::string_view json,
                                                           std::string_view key);

/// The text of `path`, refusing files over `cap_bytes`. Throws
/// std::runtime_error naming the file.
[[nodiscard]] std::string read_text(const std::filesystem::path& path, std::size_t cap_bytes);

/// Run directory files are small: manifests, tables. 16 MiB is a guard.
inline constexpr std::size_t kMaxRunFileBytes = std::size_t{16} << 20U;

}  // namespace dommel::ui
