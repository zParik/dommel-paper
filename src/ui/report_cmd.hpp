#pragma once
// `dommel report` and the report `w` writes in the terminal view
//: the run directory's files read into a RunReport and written as
// report.html.
#include <array>
#include <filesystem>
#include <iosfwd>
#include <span>
#include <string>
#include <string_view>

namespace dommel::ui {

/// The files a run directory must hold for a report, in the order they
/// are checked.
inline constexpr std::array<std::string_view, 6> kReportInputs = {
    "run.csv", "manifest.json", "requirements.tsv", "protection.tsv", "fleet.tsv", "events.tsv"};

/// The report of the run in `dir` as HTML text. Layouts are cached under
/// `layout_dir`. Throws std::runtime_error naming the first missing input,
/// and on an unreadable file or case.
[[nodiscard]] std::string build_report(const std::filesystem::path& dir,
                                       const std::filesystem::path& layout_dir);

/// `dommel report <run-dir> [--out <file.html>]`: writes report.html into
/// the run directory unless --out names another file. Returns 0, or 2
/// after a usage error or a missing input (message on `err`).
[[nodiscard]] int report_command(std::span<const std::string_view> args, std::ostream& out,
                                 std::ostream& err);

}  // namespace dommel::ui
