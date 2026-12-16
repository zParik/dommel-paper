#include "ui/report.hpp"

#include "ui/svg.hpp"

#include <cctype>
#include <format>

namespace dommel::ui {

namespace {

// The report's style sheet: the light print palette of the plots and the
// diagram (spec, "Look"), the same font stacks, no web font. Colours are
// written from paint_hex so the page and its figures share one table.
std::string style_sheet() {
  const auto c = [](Paint p) { return paint_hex(Theme::Light, p); };
  return std::format(
      R"(:root{{--ground:{0};--panel:{1};--text:{2};--dim:{3};--rule:{4};--accent:{5};--event:{6};--error:{7};--mono:{8};--sans:{9}}}
*{{box-sizing:border-box}}
html{{background:var(--ground);color:var(--text);font:15px/1.5 var(--sans);-webkit-text-size-adjust:100%}}
body{{margin:0}}
::selection{{background:var(--accent);color:var(--ground)}}
main{{max-width:1240px;margin:0 auto;padding:40px 24px 72px}}
header{{border-bottom:1px solid var(--rule);padding-bottom:20px;margin-bottom:8px}}
.kicker{{font:600 12px/1 var(--mono);letter-spacing:.08em;text-transform:uppercase;color:var(--dim);margin:0 0 10px}}
h1{{font:650 30px/1.15 var(--sans);letter-spacing:-.01em;margin:0 0 6px;text-wrap:balance}}
.verdict{{font:600 17px/1.4 var(--sans);margin:0 0 18px}}
.verdict .bad{{color:var(--error)}}
dl.facts{{display:grid;grid-template-columns:repeat(auto-fill,minmax(230px,1fr));gap:10px 28px;margin:0;font:13px/1.35 var(--mono);font-variant-numeric:tabular-nums}}
dl.facts div{{min-width:0}}
dt{{color:var(--dim);font-size:11px;letter-spacing:.06em;text-transform:uppercase;margin-bottom:2px}}
dd{{margin:0;overflow-wrap:anywhere}}
nav{{display:flex;flex-wrap:wrap;gap:4px 18px;padding:12px 0 0;font:13px/1.4 var(--mono)}}
a{{color:var(--accent);text-underline-offset:3px;text-decoration-thickness:1px}}
a:focus-visible{{outline:2px solid var(--accent);outline-offset:2px;border-radius:2px}}
section{{padding-top:36px}}
h2{{font:650 19px/1.25 var(--sans);margin:0 0 4px}}
.lede{{color:var(--dim);margin:0 0 14px;max-width:72ch}}
.empty{{color:var(--dim);font-style:italic;margin:6px 0 0}}
.scroll{{overflow-x:auto;border:1px solid var(--rule);border-radius:6px;background:var(--panel)}}
table{{border-collapse:collapse;width:100%;font:13px/1.4 var(--mono);font-variant-numeric:tabular-nums}}
th{{text-align:left;font-weight:600;color:var(--dim);font-size:11px;letter-spacing:.05em;text-transform:uppercase;padding:9px 12px;border-bottom:1px solid var(--rule);white-space:nowrap}}
td{{padding:7px 12px;border-top:1px solid color-mix(in srgb,var(--rule) 45%,transparent);vertical-align:top}}
tbody tr:first-child td{{border-top:0}}
td.num{{text-align:right;white-space:nowrap}}
td.bad{{color:var(--error);font-weight:650}}
figure{{margin:0 0 28px;break-inside:avoid}}
figure svg{{display:block;width:100%;height:auto;border:1px solid var(--rule);border-radius:6px}}
figcaption{{font:13px/1.45 var(--sans);color:var(--dim);margin-top:8px;max-width:90ch}}
footer{{margin-top:48px;padding-top:14px;border-top:1px solid var(--rule);font:12px/1.4 var(--mono);color:var(--dim)}}
@media print{{
  @page{{margin:14mm 12mm}}
  html{{font-size:12px;background:#fff}}
  main{{max-width:none;padding:0}}
  nav{{display:none}}
  section{{break-inside:auto;padding-top:20px}}
  h2{{break-after:avoid}}
  .scroll{{overflow:visible;background:none}}
}}
)",
      c(Paint::Ground), c(Paint::Panel), c(Paint::Text), c(Paint::Dim), c(Paint::Rule),
      c(Paint::Line2), c(Paint::Event), c(Paint::Error), svg::kMono, svg::kSans);
}

std::string esc(std::string_view s) {
  return xml_escape(s);
}

// A cell that holds a number with an optional unit ("+0.12 pu", "-3.4e-05",
// "1.083 s") is right-aligned.
bool numeric(std::string_view v) {
  if (v.empty()) {
    return false;
  }
  const char first = v.front();
  return std::isdigit(static_cast<unsigned char>(first)) != 0 ||
         ((first == '-' || first == '+') && v.size() > 1 &&
          std::isdigit(static_cast<unsigned char>(v[1])) != 0);
}

bool failed_word(std::string_view v) {
  return v == "NOT MET" || v.starts_with("NOT MET") || v == "tripped" || v == "failed";
}

std::string table_html(const ReportTable& t, std::string_view empty_text) {
  if (t.rows.empty()) {
    return std::format("<p class=\"empty\">{}</p>\n", esc(empty_text));
  }
  std::string out = "<div class=\"scroll\"><table><thead><tr>";
  for (const std::string& h : t.header) {
    out += "<th scope=\"col\">" + esc(h) + "</th>";
  }
  out += "</tr></thead><tbody>\n";
  for (const std::vector<std::string>& row : t.rows) {
    out += "<tr>";
    for (const std::string& cell : row) {
      const char* cls = failed_word(cell) ? " class=\"bad\""
                        : numeric(cell)   ? " class=\"num\""
                                          : "";
      out += std::format("<td{}>{}</td>", cls, esc(cell));
    }
    out += "</tr>\n";
  }
  return out + "</tbody></table></div>\n";
}

std::string figure_html(const ReportFigure& f) {
  return std::format("<figure>{}<figcaption>{}</figcaption></figure>\n", f.svg, esc(f.caption));
}

std::string section(std::string_view id, std::string_view heading, std::string_view lede,
                    const std::string& body) {
  std::string out =
      std::format("<section id=\"{}\" aria-labelledby=\"h-{}\">\n<h2 id=\"h-{}\">{}</h2>\n", id, id,
                  id, esc(heading));
  if (!lede.empty()) {
    out += std::format("<p class=\"lede\">{}</p>\n", esc(lede));
  }
  return out + body + "</section>\n";
}

std::string header_html(const RunReport& r) {
  std::string out = "<header>\n<p class=\"kicker\">Dommel run report</p>\n";
  out += std::format("<h1>{}</h1>\n", esc(r.title));
  if (!r.requirements_summary.empty()) {
    const bool bad = r.requirements_summary.find("NOT MET") != std::string::npos;
    out += std::format("<p class=\"verdict\"><span{}>{}</span></p>\n", bad ? " class=\"bad\"" : "",
                       esc(r.requirements_summary));
  }
  out += "<dl class=\"facts\">\n";
  for (const auto& [name, value] : r.facts) {
    out += std::format("<div><dt>{}</dt><dd>{}</dd></div>\n", esc(name), esc(value));
  }
  out += "</dl>\n<nav aria-label=\"Sections\">";
  constexpr std::array<std::string_view, kReportSections.size()> kNames = {
      "Run", "Requirements", "Protection", "Inverters", "Plots", "Network", "Events"};
  for (std::size_t i = 1; i < kReportSections.size(); ++i) {
    out += std::format("<a href=\"#{}\">{}</a>", kReportSections.at(i), kNames.at(i));
  }
  return out + "</nav>\n</header>\n";
}

}  // namespace

ReportTable read_tsv(std::string_view text) {
  ReportTable t;
  bool first = true;
  while (!text.empty()) {
    const std::size_t nl = text.find('\n');
    std::string_view line = text.substr(0, nl);
    text = nl == std::string_view::npos ? std::string_view{} : text.substr(nl + 1);
    if (!line.empty() && line.back() == '\r') {
      line.remove_suffix(1);
    }
    if (line.empty()) {
      continue;
    }
    std::vector<std::string> cells;
    for (std::size_t at = 0;;) {
      const std::size_t tab = line.find('\t', at);
      cells.emplace_back(line.substr(at, tab == std::string_view::npos ? line.npos : tab - at));
      if (tab == std::string_view::npos) {
        break;
      }
      at = tab + 1;
    }
    if (first) {
      t.header = std::move(cells);
      first = false;
    } else {
      t.rows.push_back(std::move(cells));
    }
  }
  return t;
}

std::string render_report_html(const RunReport& r) {
  std::string out =
      "<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n"
      "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n";
  out += std::format("<title>{} - Dommel run report</title>\n<style>\n{}</style>\n</head>\n",
                     esc(r.title), style_sheet());
  out +=
      "<body>\n<main>\n<section id=\"run\" aria-label=\"Run\">\n" + header_html(r) + "</section>\n";
  out += section("requirements", "Requirements", "One row per formula, smallest margin first.",
                 table_html(r.requirements, "The case states no requirement."));
  std::string prot = r.protection_summary.empty()
                         ? std::string()
                         : std::format("<p class=\"lede\">{}</p>\n", esc(r.protection_summary));
  out += section("protection", "Protection", "",
                 prot + table_html(r.protection, "The case has no relay."));
  std::string fleet = r.fleet_summary.empty()
                          ? std::string()
                          : std::format("<p class=\"lede\">{}</p>\n", esc(r.fleet_summary));
  out +=
      section("fleet", "Inverters", "State at the end of the run, from the recorded mode columns.",
              fleet + table_html(r.fleet, "The case has no inverter."));
  std::string plots;
  for (const ReportFigure& f : r.plots) {
    plots += figure_html(f);
  }
  out += section(
      "plots", "Plots", "",
      plots.empty() ? "<p class=\"empty\">The run recorded no column to plot.</p>\n" : plots);
  out += section("network", "Network", "",
                 r.diagram ? figure_html(*r.diagram)
                           : "<p class=\"empty\">The case's network did not read.</p>\n");
  out += section("events", "Events and attacks", "",
                 table_html(r.events, "The case has no event and no attack."));
  out += "<footer>Written by dommel report from the run directory's files.</footer>\n";
  return out + "</main>\n</body>\n</html>\n";
}

}  // namespace dommel::ui
