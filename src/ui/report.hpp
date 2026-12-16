#pragma once
// The run report: one self-contained HTML file (inline SVG and CSS, no
// script, no network fetch) from a run directory's files
//. Pure: the RunReport in, the HTML text out.
#include <array>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::ui {

/// A table as the run directory's TSV files hold it: a header row, then rows.
struct ReportTable {
  std::vector<std::string> header;
  std::vector<std::vector<std::string>> rows;
};
/// `text` as a table: the first line is the header, every later non-empty
/// line a row split at tabs. Empty text gives an empty table.
[[nodiscard]] ReportTable read_tsv(std::string_view text);

struct ReportFigure {
  std::string caption;
  std::string svg;  ///< one `<svg>` element
};

/// Everything the report shows, already read and drawn. An empty table or
/// figure list still gets its section, saying there is nothing to show.
struct RunReport {
  std::string title;                                       ///< the case file name
  std::vector<std::pair<std::string, std::string>> facts;  ///< header: name, value
  std::string requirements_summary;                        ///< "1 of 1 requirements NOT MET"
  ReportTable requirements;
  std::string protection_summary;
  ReportTable protection;
  std::string fleet_summary;
  ReportTable fleet;
  std::vector<ReportFigure> plots;
  std::optional<ReportFigure> diagram;
  ReportTable events;
};

/// The section ids, in document order; each is an `<section id="...">`.
inline constexpr std::array<std::string_view, 7> kReportSections = {
    "run", "requirements", "protection", "fleet", "plots", "network", "events"};

[[nodiscard]] std::string render_report_html(const RunReport& r);

}  // namespace dommel::ui
