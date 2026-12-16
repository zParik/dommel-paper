#include "dommel/io/psse_raw.hpp"

#include "dommel/errors.hpp"

#include "io/capped_file.hpp"
#include "util/lines.hpp"
#include "util/text.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <optional>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace dommel::io {

using grid::Branch;
using grid::Bus;
using grid::BusType;
using grid::Case;
using grid::Generator;
using grid::Load;

namespace {

using util::fail_at_line;
using util::split_lines;
using util::trim;

double parse_double(std::string_view tok, std::string_view source_name, int line) {
  const std::optional<double> value = util::parse_whole<double>(tok);
  if (!value) {
    fail_at_line(source_name, line, "expected a number, got '" + std::string(tok) + "'");
  }
  return *value;
}

int parse_int(std::string_view tok, std::string_view source_name, int line) {
  const std::optional<int> value = util::parse_whole<int>(tok);
  if (!value) {
    fail_at_line(source_name, line, "expected an integer, got '" + std::string(tok) + "'");
  }
  return *value;
}

bool looks_like_integer(std::string_view tok) {
  return util::parse_whole<int>(tok).has_value();
}

// A field's outer whitespace is always trimmed; a single-quoted field
// additionally has its quotes stripped and its interior whitespace trimmed
// too (PSS/E RAW pads quoted string fields to a fixed width, e.g. `'1 '` ->
// `1`, `'BUS 1       '` -> `BUS 1`).
std::string_view trim_field(std::string_view f) {
  f = trim(f);
  if (f.size() >= 2 && f.front() == '\'' && f.back() == '\'') {
    return trim(f.substr(1, f.size() - 2));
  }
  return f;
}

// Splits one PSS/E RAW data line into its comma-separated fields, honouring
// single-quoted strings (which may in principle contain a comma, though none
// of the fields this reader reads ever do) and truncating at an unquoted '/'
// -- PSS/E RAW's line-comment marker, e.g. the case identification record's
// trailing "/ PSS(R)E-33.11 ..." or a section terminator's "0 / END OF BUS
// DATA, BEGIN LOAD DATA".
std::vector<std::string_view> split_row(std::string_view line) {
  std::vector<std::string_view> fields;
  bool in_quote = false;
  std::size_t field_start = 0;
  std::size_t i = 0;
  for (; i < line.size(); ++i) {
    const char ch = line.at(i);
    if (ch == '\'') {
      in_quote = !in_quote;
    } else if (!in_quote && ch == '/') {
      fields.push_back(trim_field(line.substr(field_start, i - field_start)));
      return fields;
    } else if (!in_quote && ch == ',') {
      fields.push_back(trim_field(line.substr(field_start, i - field_start)));
      field_start = i + 1;
    }
  }
  fields.push_back(trim_field(line.substr(field_start, i - field_start)));
  return fields;
}

// Skips blank lines and pure `@!` column-header comment lines, leaving the
// cursor at the next real content line (or at `lines.size()` if none
// remain).
void skip_header_and_blank(const std::vector<std::string_view>& lines, std::size_t& idx) {
  while (idx < lines.size()) {
    const std::string_view t = trim(lines.at(idx));
    if (t.empty() || t.starts_with("@!")) {
      ++idx;
      continue;
    }
    break;
  }
}

// One data row: its 1-based physical line number and comma-separated
// fields (quoted strings already unquoted/trimmed by split_row).
struct Row {
  int line;
  std::vector<std::string_view> fields;
};

// Reads the next unconditional line of a multi-line record (transformer
// records 2-4, which are never themselves a section terminator -- only a
// two-winding transformer's record 1 can end TRANSFORMER DATA). `what`
// names the record for the error message, e.g. "transformer impedance".
Row read_line(const std::vector<std::string_view>& lines, std::size_t& idx,
              std::string_view source_name, std::string_view what, std::size_t min_columns) {
  skip_header_and_blank(lines, idx);
  if (idx >= lines.size()) {
    fail_at_line(source_name, static_cast<int>(lines.size()),
                 "unexpected end of file while reading the " + std::string(what) + " record");
  }
  const int line_no = static_cast<int>(idx) + 1;
  auto fields = split_row(lines.at(idx));
  ++idx;
  if (fields.size() < min_columns) {
    fail_at_line(source_name, line_no,
                 "the " + std::string(what) + " record: expected at least " +
                     std::to_string(min_columns) + " columns, got " +
                     std::to_string(fields.size()));
  }
  return Row{.line = line_no, .fields = std::move(fields)};
}

// Reads the next row of `section` (skipping blank/@! lines first). PSS/E
// RAW terminates every section with a line that reduces, once its trailing
// comment is stripped, to a lone "0" (e.g. "0 / END OF BUS DATA, BEGIN LOAD
// DATA" -> "0"): when that is what's found, it is consumed and nullopt is
// returned. Otherwise the row must have at least `min_columns` fields.
std::optional<Row> next_row(const std::vector<std::string_view>& lines, std::size_t& idx,
                            std::string_view source_name, std::string_view section,
                            std::size_t min_columns) {
  skip_header_and_blank(lines, idx);
  if (idx >= lines.size()) {
    fail_at_line(
        source_name, static_cast<int>(lines.size()),
        "unexpected end of file (missing " + std::string(section) + " section terminator)");
  }
  const int line_no = static_cast<int>(idx) + 1;
  auto fields = split_row(lines.at(idx));
  ++idx;
  if (fields.size() == 1 && fields.at(0) == "0") {
    return std::nullopt;
  }
  if (fields.size() < min_columns) {
    fail_at_line(source_name, line_no,
                 std::string(section) + " row: expected at least " + std::to_string(min_columns) +
                     " columns, got " + std::to_string(fields.size()));
  }
  return Row{.line = line_no, .fields = std::move(fields)};
}

// Between the two mandatory case-title records and BUS DATA, RAW v34 may
// insert an optional block of solution-parameter records (GENERAL, GAUSS,
// NEWTON, ADJUST, TYSL, RATING, ...) terminated by a line that reduces to a
// lone "0" ("0 / END OF SYSTEM-WIDE DATA, BEGIN BUS DATA"); RAW v33 (e.g. a
// PowerFactory export) has no such block at all -- BUS DATA's first row
// follows the title records directly. Neither this reader nor the rest of
// Dommel needs any of these records, so they are discarded unread; a plain
// bus row (whose first field is always an integer bus number, never a
// keyword like "GENERAL") is the signal that the optional block is absent
// or has already ended. A lone "0" line is ambiguous by field shape alone
// when BUS DATA is itself empty (its own terminator is also just "0"): the
// comment text breaks the tie the same way skip_empty_sections does --
// only "END OF SYSTEM-WIDE DATA" is this function's own terminator; any
// other lone "0" (e.g. "END OF BUS DATA") is left unconsumed for BUS
// DATA's own next_row to read as its terminator.
void skip_system_wide_extras(const std::vector<std::string_view>& lines, std::size_t& idx,
                             std::string_view source_name) {
  while (true) {
    skip_header_and_blank(lines, idx);
    if (idx >= lines.size()) {
      fail_at_line(source_name, static_cast<int>(lines.size()),
                   "unexpected end of file before BUS DATA");
    }
    const std::string_view raw_line = lines.at(idx);
    const auto fields = split_row(raw_line);
    if (fields.size() == 1 && fields.at(0) == "0") {
      if (raw_line.find("END OF SYSTEM-WIDE DATA") != std::string_view::npos) {
        ++idx;
        return;
      }
      return;  // BUS DATA's own (empty) terminator: leave it for next_row
    }
    if (!fields.empty() && looks_like_integer(fields.at(0))) {
      return;  // this line is BUS DATA's first row; leave it for next_row to read
    }
    ++idx;  // an optional v34 solution-parameter record this reader does not interpret
  }
}

// Between BRANCH DATA and TRANSFORMER DATA, RAW v34 may insert other
// optional sections (observed: "system switching device data"); when empty
// (as in every case this reader has been run on) each reduces to nothing
// but its own lone-"0" terminator -- indistinguishable, by field shape
// alone, from TRANSFORMER DATA's own terminator when TRANSFORMER DATA is
// *itself* empty (both are just "0"). The comment text breaks the tie:
// every section terminator reads "0 / END OF <this section> DATA, BEGIN
// <next section> DATA", so only TRANSFORMER DATA's own terminator contains
// the substring "END OF TRANSFORMER DATA" -- an intervening section's
// terminator instead says "BEGIN TRANSFORMER DATA" (announcing what comes
// next), never "END OF" it. Consumes zero or more intervening empty
// sections, stopping at the first line that either has real fields
// (TRANSFORMER DATA's own first row) or is TRANSFORMER DATA's own (still
// unconsumed) terminator.
void skip_empty_sections(const std::vector<std::string_view>& lines, std::size_t& idx,
                         std::string_view source_name) {
  while (true) {
    skip_header_and_blank(lines, idx);
    if (idx >= lines.size()) {
      fail_at_line(source_name, static_cast<int>(lines.size()),
                   "unexpected end of file before TRANSFORMER DATA");
    }
    const std::string_view raw_line = lines.at(idx);
    const auto fields = split_row(raw_line);
    if (fields.size() == 1 && fields.at(0) == "0") {
      if (raw_line.find("END OF TRANSFORMER DATA") != std::string_view::npos) {
        return;  // TRANSFORMER DATA's own terminator: leave it for next_row
      }
      ++idx;  // some other empty intervening section's terminator
      continue;
    }
    return;
  }
}

// Sections after TRANSFORMER DATA whose content is administrative/topology
// metadata with no electrical parameters grid::Case needs, and so may be
// ignored even when non-empty: area interchange, zone, owner, inter-area
// transfer.
bool is_ignorable_trailing_section(std::string_view name) {
  return name == "area" || name == "zone" || name == "owner" || name == "inter-area transfer";
}

// Extracts a trailing-section terminator's own section name, lowercased,
// with the trailing " DATA" dropped: "0 / END OF SWITCHED SHUNT DATA,
// BEGIN GNE DATA" -> "switched shunt". Every RAW section terminator reads
// "0 / END OF <name> DATA[, BEGIN <next> DATA]"; the comma (when present)
// bounds the "END OF" clause so a following "BEGIN <next> DATA" is never
// mistaken for part of the name just read.
std::string trailing_section_name(std::string_view raw_line) {
  constexpr std::string_view kMarker = "END OF ";
  const auto pos = raw_line.find(kMarker);
  if (pos == std::string_view::npos) {
    return "unrecognized";
  }
  std::string_view rest = raw_line.substr(pos + kMarker.size());
  const auto comma = rest.find(',');
  if (comma != std::string_view::npos) {
    rest = rest.substr(0, comma);
  }
  rest = trim(rest);
  constexpr std::string_view kDataSuffix = " DATA";
  if (rest.size() >= kDataSuffix.size() &&
      rest.substr(rest.size() - kDataSuffix.size()) == kDataSuffix) {
    rest.remove_suffix(kDataSuffix.size());
  }
  std::string name(rest);
  std::ranges::transform(name, name.begin(),
                         [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  return name;
}

// One trailing section's outcome: the 0-based line indices of its rows (none
// if the section was empty) and its own name, read off its terminator.
struct TrailingSection {
  std::vector<std::size_t> rows;
  std::string name;
};

// Collects the rows of one trailing section (area, DC line, zone, switched
// shunt, FACTS, induction machine, ...), stopping at that section's own
// terminator. The rows are interpreted only once the terminator names the
// section: switched shunts are read (read_switched_shunt), the ignorable
// sections are skipped, every other non-empty one is rejected.
TrailingSection read_trailing_section(const std::vector<std::string_view>& lines, std::size_t& idx,
                                      std::string_view source_name) {
  std::vector<std::size_t> rows;
  while (true) {
    skip_header_and_blank(lines, idx);
    if (idx >= lines.size()) {
      fail_at_line(source_name, static_cast<int>(lines.size()),
                   "unexpected end of file (missing section terminator)");
    }
    const std::string_view raw_line = lines.at(idx);
    const auto fields = split_row(raw_line);
    if (fields.size() == 1 && fields.at(0) == "0") {
      ++idx;
      return TrailingSection{.rows = std::move(rows), .name = trailing_section_name(raw_line)};
    }
    rows.push_back(idx);
    ++idx;
  }
}

std::size_t require_bus(const std::unordered_map<int, std::size_t>& bus_index, int number,
                        std::string_view source_name, int line, std::string_view what) {
  const auto it = bus_index.find(number);
  if (it == bus_index.end()) {
    fail_at_line(source_name, line,
                 std::string(what) + " references unknown bus " + std::to_string(number));
  }
  return it->second;
}

// Column layouts this reader relies on (PSS/E RAW v33/v34); trailing columns
// the grid case model does not need (rate limits, owner/area/zone, OPF-style
// limits, ...) are accepted but ignored.
constexpr std::size_t kCaseIdMinColumns = 6;      // through BASFRQ
constexpr std::size_t kBusMinColumns = 9;         // through VA
constexpr std::size_t kLoadMinColumns = 11;       // through YQ
constexpr std::size_t kFixedShuntMinColumns = 5;  // through BL
constexpr std::size_t kGeneratorMinColumns = 15;  // through STAT
// The non-transformer branch record's layout differs between revisions: v33
// has no branch name field and 3 rating slots (I, J, CKT, R, X, B, RATEA,
// RATEB, RATEC, GI, BI, GJ, BJ, ST -- ST at index 13); v34 inserts a quoted
// 'NAME' field after B and expands to 12 rating slots (RATE1..RATE12),
// pushing ST to index 23. Both put I, J, CKT, R, X, B at indices 0-5.
constexpr std::size_t kBranchStIndexRev33 = 13;
constexpr std::size_t kBranchStIndexRev34 = 23;
constexpr std::size_t kXfmrRecord1MinColumns = 12;  // through STAT
constexpr std::size_t kXfmrRecord2MinColumns = 2;   // R1-2, X1-2
constexpr std::size_t kXfmrRecord3MinColumns = 3;   // WINDV1, NOMV1, ANG1
constexpr std::size_t kXfmrRecord4MinColumns = 1;   // WINDV2
// Optional trailing fields that change the model when set: a set DGENF or
// NREG is an error rather than silently ignored, and WMOD is recorded on the
// generator (wind_mode below). RAW lets a record end early,
// and an absent trailing field takes its default (0 for each of these, which
// is inactive). Positions: the PSS/E-34.8 export cases/ieee39/39bus.raw
// labels its own columns (`@!` header lines): load "...,INTRPT, DGENP,
// DGENQ, DGENF" and generator "...,O4, F4,WMOD, WPF,NREG". The PSS/E-30.1
// Program Operation Manual (the only revision read) ends the load record at
// OWNER and the generator record at F4, so these fields postdate it; that
// v33 puts WMOD/WPF at the same position as v34 (right after F4) is assumed,
// not checked against a v33 manual.
constexpr std::size_t kLoadDgenpIndex = 14;  // then DGENQ, DGENF; v34 only
constexpr std::size_t kGenWmodIndex = 26;    // then WPF (not read)
constexpr std::size_t kGenNregIndex = 28;    // v34 only

/// The state of one RAW parse: the document's lines, the read cursor and
/// the case built so far.
struct RawReader {
  std::vector<std::string_view> lines;
  std::size_t idx = 0;
  std::string_view source_name;
  int rev = 0;
  Case out;
  /// Bus number -> index into out.buses (first occurrence; grid::validate
  /// rejects a repeated number separately).
  std::unordered_map<int, std::size_t> bus_index;

  [[nodiscard]] double number(std::string_view tok, int line) const {
    return parse_double(tok, source_name, line);
  }
  [[nodiscard]] int integer(std::string_view tok, int line) const {
    return parse_int(tok, source_name, line);
  }
  /// The bus numbered `number`, or fails at `line` naming `what`.
  Bus& bus(int number, int line, std::string_view what) {
    return out.buses.at(require_bus(bus_index, number, source_name, line, what));
  }
};

// Case identification: record 1 (IC, SBASE, REV, XFRRAT, NXFRAT, BASFRQ),
// then two mandatory free-text title records (records 2, 3) -- arbitrary
// text, not comma-delimited data, and never parsed.
void read_case_identification(RawReader& r) {
  const Row case_id =
      read_line(r.lines, r.idx, r.source_name, "case identification", kCaseIdMinColumns);
  r.out.base_mva = r.number(case_id.fields.at(1), case_id.line);
  r.rev = r.integer(case_id.fields.at(2), case_id.line);
  if (r.rev != 33 && r.rev != 34) {
    fail_at_line(r.source_name, case_id.line,
                 "unsupported PSS/E RAW revision " + std::to_string(r.rev) +
                     " (only 33 and 34 are supported)");
  }
  r.out.f_hz = r.number(case_id.fields.at(5), case_id.line);
  if (r.idx + 2 > r.lines.size()) {
    fail_at_line(r.source_name, static_cast<int>(r.lines.size()),
                 "unexpected end of file (missing case title records)");
  }
  r.idx += 2;
}

void read_buses(RawReader& r) {
  while (const auto row = next_row(r.lines, r.idx, r.source_name, "bus", kBusMinColumns)) {
    const auto& f = row->fields;
    const int number = r.integer(f.at(0), row->line);
    const int ide = r.integer(f.at(3), row->line);
    if (ide < 1 || ide > 4) {
      fail_at_line(r.source_name, row->line,
                   "bus " + std::to_string(number) + ": invalid bus type " + std::to_string(ide));
    }
    r.out.buses.push_back(Bus{.number = number,
                              .name = std::to_string(number),
                              .type = static_cast<BusType>(ide),
                              .base_kv = r.number(f.at(2), row->line),
                              .vm = r.number(f.at(7), row->line),
                              .va_deg = r.number(f.at(8), row->line),
                              .pd = 0.0,
                              .qd = 0.0,
                              .gs = 0.0,
                              .bs = 0.0});
  }
  // Built once (O(n)), not scanned per load/fixed-shunt row.
  r.bus_index.reserve(r.out.buses.size());
  for (std::size_t i = 0; i < r.out.buses.size(); ++i) {
    r.bus_index.try_emplace(r.out.buses.at(i).number, i);
  }
}

// A load's distributed generation (v34 DGENP/DGENQ in MW/Mvar, switched on
// by DGENF) would net generation off the load; it is not modelled, so an
// active one is an error.
void check_no_distributed_generation(const RawReader& r, const Row& row) {
  const auto& f = row.fields;
  if (f.size() <= kLoadDgenpIndex + 2) {
    return;
  }
  const double dgenp = r.number(f.at(kLoadDgenpIndex), row.line);
  const double dgenq = r.number(f.at(kLoadDgenpIndex + 1), row.line);
  if (r.integer(f.at(kLoadDgenpIndex + 2), row.line) != 0 && (dgenp != 0.0 || dgenq != 0.0)) {
    fail_at_line(
        r.source_name, row.line,
        "load at bus " + std::string(f.at(0)) + " id '" + std::string(f.at(1)) +
            "': distributed generation (DGENF = 1 with DGENP/DGENQ nonzero) is not supported");
  }
}

// Load data: PL, QL, IP, IQ, YP, YQ are MW/Mvar "at 1 pu voltage" --
// dividing by base_mva gives grid::Load's own per-unit convention
// directly, except for YQ's sign. The PSS/E-30.1 Program Operation Manual
// (Siemens PTI, vol. I, load data record) defines YQ as the reactive power
// of the constant-admittance load at 1 pu, "a negative quantity for an
// inductive load": the reactive power the admittance generates. Revision 30
// is the only manual revision read; that v33 and v34 keep this convention is
// assumed. grid::Load::yq is
// reactive power consumed (the sign convention of QL and IQ), so YQ is
// negated. Bus::pd/qd are the informational sum of every load at that
// bus (in and out of service alike -- RAW carries no separate bus-level
// load field the way MATPOWER does).
void read_loads(RawReader& r) {
  while (const auto row = next_row(r.lines, r.idx, r.source_name, "load", kLoadMinColumns)) {
    const auto& f = row->fields;
    const int bus_number = r.integer(f.at(0), row->line);
    const double base = r.out.base_mva;
    Load load{.bus = bus_number,
              .id = std::string(f.at(1)),
              .p = r.number(f.at(5), row->line) / base,
              .q = r.number(f.at(6), row->line) / base,
              .ip = r.number(f.at(7), row->line) / base,
              .iq = r.number(f.at(8), row->line) / base,
              .yp = r.number(f.at(9), row->line) / base,
              .yq = -r.number(f.at(10), row->line) / base,
              .in_service = r.integer(f.at(2), row->line) != 0};
    check_no_distributed_generation(r, *row);
    Bus& bus = r.bus(bus_number, row->line, "load");
    bus.pd += load.p;
    bus.qd += load.q;
    r.out.loads.push_back(std::move(load));
  }
}

// Fixed shunt data: GL/BL fold straight into the bus's own gs/bs (no
// separate Case entry -- see grid::Bus's doc comment), in-service only.
void read_fixed_shunts(RawReader& r) {
  while (const auto row =
             next_row(r.lines, r.idx, r.source_name, "fixed shunt", kFixedShuntMinColumns)) {
    const auto& f = row->fields;
    const int bus_number = r.integer(f.at(0), row->line);
    if (r.integer(f.at(2), row->line) == 0) {
      continue;
    }
    Bus& bus = r.bus(bus_number, row->line, "fixed shunt");
    bus.gs += r.number(f.at(3), row->line) / r.out.base_mva;
    bus.bs += r.number(f.at(4), row->line) / r.out.base_mva;
  }
}

// v34's remote regulation node (NREG != 0) changes which node the generator
// regulates; it is not modelled, so a set NREG is an error.
void check_no_remote_node_control(const RawReader& r, const Row& row) {
  const auto& f = row.fields;
  const std::string what =
      "generator at bus " + std::string(f.at(0)) + " id '" + std::string(f.at(1)) + "': ";
  if (r.rev == 34 && f.size() > kGenNregIndex && r.integer(f.at(kGenNregIndex), row.line) != 0) {
    fail_at_line(r.source_name, row.line,
                 what + "remote regulation node (NREG != 0) is not supported");
  }
}

// A generator's wind control mode WMOD (0 when the record ends before it),
// recorded on grid::Generator::wind_mode and not interpreted: its meaning
// (with WPF, which is not read) is defined in the PSS/E Program Operation
// Manual, which is not public. A case that takes its stored operating point
// does not need it; pf::solve refuses a nonzero
// mode at a voltage-controlled bus.
int wind_mode(const RawReader& r, const Row& row) {
  const auto& f = row.fields;
  return f.size() > kGenWmodIndex ? r.integer(f.at(kGenWmodIndex), row.line) : 0;
}

// Generator data: mbase is left at the machine's own MVA base (not
// divided by base_mva), matching grid::Generator's documented convention.
// IREG (the bus whose voltage the generator regulates) is recorded as
// grid::Generator::reg_bus, 0 for the generator's own bus: pf::solve refuses
// a remote one at a voltage-controlled bus, and a case that starts from its
// stored state does not re-solve it.
void read_generators(RawReader& r) {
  while (const auto row =
             next_row(r.lines, r.idx, r.source_name, "generator", kGeneratorMinColumns)) {
    const auto& f = row->fields;
    const int gen_bus = r.integer(f.at(0), row->line);
    const int ireg = r.integer(f.at(7), row->line);
    check_no_remote_node_control(r, *row);
    r.out.generators.push_back(Generator{.bus = gen_bus,
                                         .id = std::string(f.at(1)),
                                         .pg = r.number(f.at(2), row->line) / r.out.base_mva,
                                         .qg = r.number(f.at(3), row->line) / r.out.base_mva,
                                         .qmax = r.number(f.at(4), row->line) / r.out.base_mva,
                                         .qmin = r.number(f.at(5), row->line) / r.out.base_mva,
                                         .vg = r.number(f.at(6), row->line),
                                         .mbase = r.number(f.at(8), row->line),
                                         .in_service = r.integer(f.at(14), row->line) != 0,
                                         .reg_bus = ireg == gen_bus ? 0 : ireg,
                                         .wind_mode = wind_mode(r, *row)});
  }
}

// Non-transformer branch data (ST's column index depends on revision -- see
// kBranchStIndexRev33/34's doc comment above). GI, BI, GJ, BJ, the line's
// end shunts in pu on the system base (the four columns just before ST in
// both revisions), of an active line (grid::branch_active: in service,
// neither end bus isolated) fold exactly into its from bus's (GI, BI) and
// to bus's (GJ, BJ) gs/bs: a shunt admittance at a bus is the same element
// whichever record carries it. A line to an isolated bus is out of service
// in effect, so its shunts must not stay behind on its live end.
void read_branches(RawReader& r) {
  const std::size_t st_index = (r.rev == 34) ? kBranchStIndexRev34 : kBranchStIndexRev33;
  const std::size_t gi_index = st_index - 4;
  while (const auto row = next_row(r.lines, r.idx, r.source_name, "branch", st_index + 1)) {
    const auto& f = row->fields;
    Branch br{.from = r.integer(f.at(0), row->line),
              .to = r.integer(f.at(1), row->line),
              .id = std::string(f.at(2)),
              .r = r.number(f.at(3), row->line),
              .x = r.number(f.at(4), row->line),
              .b = r.number(f.at(5), row->line),
              .tap = 1.0,
              .in_service = r.integer(f.at(st_index), row->line) != 0,
              .is_transformer = false};
    if (br.in_service) {
      Bus& from_bus = r.bus(br.from, row->line, "branch");
      Bus& to_bus = r.bus(br.to, row->line, "branch");
      if (grid::branch_active(r.out, br)) {
        from_bus.gs += r.number(f.at(gi_index), row->line);
        from_bus.bs += r.number(f.at(gi_index + 1), row->line);
        to_bus.gs += r.number(f.at(gi_index + 2), row->line);
        to_bus.bs += r.number(f.at(gi_index + 3), row->line);
      }
    }
    r.out.branches.push_back(std::move(br));
  }
}

// Record 3's COD1 position: after WINDV1, NOMV1, ANG1 and the winding-1
// ratings, three in v33 (RATA1..RATC1, POM 30.1 section 4.1.1.6 and
// cases/ieee9/ieee9.raw) and twelve in v34 (RATE1-1..RATE1-12, the @! header
// of cases/ieee39/39bus.raw). CONT1, RMA1, RMI1, VMA1, VMI1, NTP1, TAB1, CR1,
// CX1 follow in that order in both.
constexpr std::size_t kXfmrCod1IndexRev33 = 6;
constexpr std::size_t kXfmrCod1IndexRev34 = 15;
/// Record 3's winding-1 control fields. A short record leaves trailing
/// fields at the defaults of POM 30.1 section 4.1.1.6 (COD1 0, CONT1 0, RMA1
/// 1.1, RMI1 0.9, VMA1 1.1, VMI1 0.9, NTP1 33, TAB1 0, CR1 = CX1 = 0).
struct WindingControl {
  int cod;
  int cont;
  double rma;
  double rmi;
  double vma;
  double vmi;
  int ntp;
  int tab;
  double cr;
  double cx;
};

WindingControl read_winding_control(const RawReader& r, const Row& row3) {
  const std::size_t at = (r.rev == 34) ? kXfmrCod1IndexRev34 : kXfmrCod1IndexRev33;
  const auto& f = row3.fields;
  const auto present = [&](std::size_t k) { return f.size() > at + k && !f.at(at + k).empty(); };
  const auto num = [&](std::size_t k, double absent) {
    return present(k) ? r.number(f.at(at + k), row3.line) : absent;
  };
  const auto integer = [&](std::size_t k, int absent) {
    return present(k) ? r.integer(f.at(at + k), row3.line) : absent;
  };
  return WindingControl{.cod = integer(0, 0),
                        .cont = integer(1, 0),
                        .rma = num(2, 1.1),
                        .rmi = num(3, 0.9),
                        .vma = num(4, 1.1),
                        .vmi = num(5, 0.9),
                        .ntp = integer(6, 33),
                        .tab = integer(7, 0),
                        .cr = num(8, 0.0),
                        .cx = num(9, 0.0)};
}

std::string control_mode_name(int cod) {
  switch (cod) {
    case 2:
      return "reactive power flow control";
    case 3:
      return "active power flow control";
    case 4:
      return "dc line control";
    case 5:
      return "asymmetric active power flow control";
    default:
      return "unknown control mode";
  }
}

// The fields of an enabled voltage control that this reader cannot honour
// or that contradict each other.
void check_voltage_control(const RawReader& r, int line, const WindingControl& w,
                           const std::string& what) {
  if (w.cont == 0) {
    fail_at_line(r.source_name, line, what + "voltage control (COD1 = 1) with CONT1 = 0");
  }
  if (!(w.rma > w.rmi) || !(w.vma > w.vmi)) {
    fail_at_line(r.source_name, line, what + "voltage control needs RMA1 > RMI1 and VMA1 > VMI1");
  }
  if (w.ntp < 2 || w.ntp > 9999) {
    fail_at_line(r.source_name, line,
                 what + "NTP1 = " + std::to_string(w.ntp) + " is outside 2..9999 (POM 30.1)");
  }
  if (w.tab != 0) {
    fail_at_line(r.source_name, line, what + "impedance correction (TAB1 != 0) is not supported");
  }
  if (w.cr != 0.0 || w.cx != 0.0) {
    fail_at_line(r.source_name, line,
                 what + "load drop compensation (CR1/CX1 != 0) is not supported");
  }
}

// WINDV1's 0-based position on the grid RMI1 + i (RMA1 - RMI1)/(NTP1 - 1);
// a ratio off that grid gives a group's position shift no meaning, so it
// is an error naming the nearest position. The distance is compared in
// Branch::tap units (divided by WINDV2), with grid::kTapGridTol, the
// tolerance grid::validate and the power flow use.
int tap_position(const RawReader& r, int line, const WindingControl& w, double windv1,
                 double windv2, const std::string& what) {
  const double step = (w.rma - w.rmi) / static_cast<double>(w.ntp - 1);
  const long nearest = std::lround((windv1 - w.rmi) / step);
  const long clamped = std::clamp(nearest, 0L, static_cast<long>(w.ntp - 1));
  const double ratio = w.rmi + (static_cast<double>(clamped) * step);
  if (clamped != nearest || std::abs(windv1 - ratio) / windv2 > grid::kTapGridTol) {
    fail_at_line(r.source_name, line,
                 what + "WINDV1 = " + std::to_string(windv1) + " is not a tap position of [" +
                     std::to_string(w.rmi) + ", " + std::to_string(w.rma) +
                     "] with NTP1 = " + std::to_string(w.ntp) + " (nearest: position " +
                     std::to_string(clamped) + ", " + std::to_string(ratio) + ")");
  }
  return static_cast<int>(clamped);
}

/// The transformer's enabled winding-1 voltage control, if any. COD1 = 0 is
/// fixed and a negative COD1 is a control the case itself suppresses (POM
/// 30.1 section 4.1.1.6), so both read as fixed; every other mode but
/// voltage control is rejected.
std::optional<grid::TapControl> read_tap_control(RawReader& r, const Row& row3, const Branch& br,
                                                 double windv1, double windv2,
                                                 std::size_t branch_index) {
  const WindingControl w = read_winding_control(r, row3);
  if (w.cod <= 0) {
    return std::nullopt;
  }
  const std::string what =
      "transformer " + std::to_string(br.from) + "-" + std::to_string(br.to) + ": ";
  if (w.cod != 1) {
    fail_at_line(r.source_name, row3.line,
                 what + "COD1 = " + std::to_string(w.cod) + " (" + control_mode_name(w.cod) +
                     ") is not supported");
  }
  check_voltage_control(r, row3.line, w, what);
  const int position0 = tap_position(r, row3.line, w, windv1, windv2, what);
  const int controlled = std::abs(w.cont);
  (void)r.bus(controlled, row3.line, "transformer controlled bus (CONT1)");
  const bool winding1 = controlled == br.from || (controlled != br.to && w.cont < 0);
  return grid::TapControl{.branch = branch_index,
                          .controlled_bus = controlled,
                          .on_winding1_side = winding1,
                          .vm_lo = w.vmi,
                          .vm_hi = w.vma,
                          .tap_lo = w.rmi / windv2,
                          .tap_hi = w.rma / windv2,
                          .positions = w.ntp,
                          .position0 = position0,
                          .source = std::string(r.source_name) + ":" + std::to_string(row3.line)};
}

// Two-winding transformer data. Each record spans 4 physical lines: (1) I,
// J, K, CKT, CW, CZ, CM, MAG1, MAG2, NMETR, NAME, STAT, ...; (2) R1-2,
// X1-2, SBASE1-2; (3) WINDV1, NOMV1, ANG1, ...; (4) WINDV2, NOMV2. Only
// CW = CZ = CM = 1 is supported (impedance already per unit on system MVA
// base; tap ratios already per unit of each winding's own bus base kV, so
// NOMV1/NOMV2 -- always 0 in that case -- are not needed and the tap is
// simply WINDV1 / WINDV2). With CM = 1, MAG1/MAG2 are the magnetizing
// conductance/susceptance in pu on the system base, connected at the
// winding-1 bus (I): an active transformer's (grid::branch_active) fold
// exactly into that bus's gs/bs, and Branch::b stays 0 for a transformer. K != 0 marks a
// three-winding transformer, whose records 2-5 have a different layout
// entirely -- rejected before any attempt to read them.
void read_transformer(RawReader& r, const Row& row1) {
  const auto& f1 = row1.fields;
  const int from_bus = r.integer(f1.at(0), row1.line);
  const int to_bus = r.integer(f1.at(1), row1.line);
  if (r.integer(f1.at(2), row1.line) != 0) {
    fail_at_line(r.source_name, row1.line, "three-winding transformers are not supported");
  }
  const int cw = r.integer(f1.at(4), row1.line);
  const int cz = r.integer(f1.at(5), row1.line);
  const int cm = r.integer(f1.at(6), row1.line);
  if (cw != 1 || cz != 1 || cm != 1) {
    fail_at_line(r.source_name, row1.line,
                 "two-winding transformer " + std::to_string(from_bus) + "-" +
                     std::to_string(to_bus) + ": CW=" + std::to_string(cw) +
                     " CZ=" + std::to_string(cz) + " CM=" + std::to_string(cm) +
                     " (only CW = CZ = CM = 1 is supported)");
  }
  const bool in_service = r.integer(f1.at(11), row1.line) != 0;
  const double mag1_pu = r.number(f1.at(7), row1.line);
  const double mag2_pu = r.number(f1.at(8), row1.line);
  if (in_service) {
    (void)r.bus(from_bus, row1.line, "transformer");
    (void)r.bus(to_bus, row1.line, "transformer");
  }
  const Row row2 =
      read_line(r.lines, r.idx, r.source_name, "transformer impedance", kXfmrRecord2MinColumns);
  const double r_pu = r.number(row2.fields.at(0), row2.line);
  const double x_pu = r.number(row2.fields.at(1), row2.line);
  const Row row3 =
      read_line(r.lines, r.idx, r.source_name, "transformer winding 1", kXfmrRecord3MinColumns);
  const double windv1 = r.number(row3.fields.at(0), row3.line);
  if (r.number(row3.fields.at(2), row3.line) != 0.0) {
    fail_at_line(r.source_name, row3.line, "phase-shifting transformers are not supported");
  }
  const Row row4 =
      read_line(r.lines, r.idx, r.source_name, "transformer winding 2", kXfmrRecord4MinColumns);
  const double windv2 = r.number(row4.fields.at(0), row4.line);
  Branch br{.from = from_bus,
            .to = to_bus,
            .id = std::string(f1.at(3)),
            .r = r_pu,
            .x = x_pu,
            .b = 0.0,
            .tap = windv1 / windv2,
            .in_service = in_service,
            .is_transformer = true};
  if (grid::branch_active(r.out, br)) {
    Bus& winding1 = r.bus(from_bus, row1.line, "transformer");
    winding1.gs += mag1_pu;
    winding1.bs += mag2_pu;
  }
  if (auto control = read_tap_control(r, row3, br, windv1, windv2, r.out.branches.size())) {
    r.out.tap_controls.push_back(std::move(*control));
  }
  r.out.branches.push_back(std::move(br));
}

void read_transformers(RawReader& r) {
  while (const auto row1 =
             next_row(r.lines, r.idx, r.source_name, "transformer", kXfmrRecord1MinColumns)) {
    read_transformer(r, *row1);
  }
}

// Switched shunt record (v33 and v34 agree through BINIT): I, MODSW, ADJM,
// STAT, VSWHI, VSWLO, SWREG, RMPCT, 'RMIDNT', BINIT, then up to eight block
// pairs Ni, Bi (v34 adds NREG last). An in-service record is held at BINIT
// [Mvar at 1 pu] and folded into its bus's bs like a fixed shunt: no block
// ever switches (BINIT is the setting of the
// stored solution). Modes 0 to 2 (locked, discrete, continuous local
// control) are read; any other mode, or a BINIT outside what the blocks can
// reach, is refused.
constexpr std::size_t kSwitchedShuntMinColumns = 10;  // through BINIT
constexpr std::size_t kSwitchedShuntBinitIndex = 9;
constexpr std::size_t kSwitchedShuntMaxBlocks = 8;
constexpr int kSwitchedShuntMaxMode = 2;

void read_switched_shunt(RawReader& r, std::size_t idx) {
  const Row row{.line = static_cast<int>(idx) + 1, .fields = split_row(r.lines.at(idx))};
  const auto& f = row.fields;
  if (f.size() < kSwitchedShuntMinColumns) {
    fail_at_line(r.source_name, row.line, "switched shunt record has fewer than 10 fields");
  }
  const int bus_number = r.integer(f.at(0), row.line);
  const std::string what = "switched shunt at bus " + std::to_string(bus_number) + ": ";
  const int mode = r.integer(f.at(1), row.line);
  if (mode < 0 || mode > kSwitchedShuntMaxMode) {
    fail_at_line(r.source_name, row.line,
                 what + "MODSW " + std::to_string(mode) +
                     " is not supported (only 0 to 2, held at BINIT, are read)");
  }
  if (r.integer(f.at(3), row.line) == 0) {
    return;
  }
  const double binit = r.number(f.at(kSwitchedShuntBinitIndex), row.line);
  double lo = 0.0;
  double hi = 0.0;
  // The pairs after BINIT; a v34 record that ends with NREG has one field
  // more, which the integer division leaves out.
  const std::size_t pairs =
      std::min((f.size() - kSwitchedShuntMinColumns) / 2, kSwitchedShuntMaxBlocks);
  for (std::size_t k = 0; k < pairs; ++k) {
    const std::size_t n_at = kSwitchedShuntMinColumns + (2 * k);
    const int steps = r.integer(f.at(n_at), row.line);
    if (steps < 0) {
      fail_at_line(r.source_name, row.line,
                   what + "block " + std::to_string(k + 1) + " has a negative step count");
    }
    const double block = static_cast<double>(steps) * r.number(f.at(n_at + 1), row.line);
    (block < 0.0 ? lo : hi) += block;
  }
  if (binit < lo || binit > hi) {
    fail_at_line(r.source_name, row.line,
                 what + "BINIT " + std::to_string(binit) + " Mvar is outside its blocks' range [" +
                     std::to_string(lo) + ", " + std::to_string(hi) + "] Mvar");
  }
  r.bus(bus_number, row.line, "switched shunt").bs += binit / r.out.base_mva;
}

// After TRANSFORMER DATA, every remaining section (area, DC line, zone,
// switched shunt, FACTS, induction machine, GNE, ...) is read generically,
// identified only by its own terminator's name -- never by an assumed
// position, since RAW v33/v34 do not reliably order these the same way
// (e.g. "SUBSTATION DATA" is v34-only) and this reader makes no assumption
// beyond "zero or more self-terminated sections, then Q". Switched shunts
// are read (read_switched_shunt); area/zone/owner/inter-area transfer are
// ignored regardless of content; any other section's content (FACTS,
// two-terminal/multi-terminal/VSC DC, impedance correction, induction
// machine, GNE, or one not named here such as "multi-section line" or v34's
// "substation") is a NetlistError, since silently skipping data would solve
// a different case.
void read_trailing_sections(RawReader& r) {
  while (true) {
    skip_header_and_blank(r.lines, r.idx);
    if (r.idx >= r.lines.size()) {
      fail_at_line(r.source_name, static_cast<int>(r.lines.size()),
                   "expected a terminating 'Q' record");
    }
    if (trim(r.lines.at(r.idx)) == "Q") {
      return;
    }
    const TrailingSection section = read_trailing_section(r.lines, r.idx, r.source_name);
    if (section.name == "switched shunt") {
      for (const std::size_t row : section.rows) {
        read_switched_shunt(r, row);
      }
    } else if (!section.rows.empty() && !is_ignorable_trailing_section(section.name)) {
      fail_at_line(r.source_name, static_cast<int>(section.rows.front()) + 1,
                   section.name + " data is not supported");
    }
  }
}

Case build_case(std::string_view text, std::string_view source_name) {
  RawReader r{.lines = split_lines(text),
              .idx = 0,
              .source_name = source_name,
              .rev = 0,
              .out = {},
              .bus_index = {}};
  read_case_identification(r);
  skip_system_wide_extras(r.lines, r.idx, source_name);
  read_buses(r);
  read_loads(r);
  read_fixed_shunts(r);
  read_generators(r);
  read_branches(r);
  // RAW v34 may place another optional, normally-empty section (observed:
  // "system switching device data") between BRANCH DATA and TRANSFORMER
  // DATA; RAW v33 has none. See skip_empty_sections's doc comment.
  skip_empty_sections(r.lines, r.idx, source_name);
  read_transformers(r);
  // Switched shunts are read, area/zone/owner/inter-area transfer ignored,
  // and every other trailing section rejected if it has any record (see
  // read_trailing_sections).
  read_trailing_sections(r);
  return std::move(r.out);
}

}  // namespace

Case parse_psse_raw(std::string_view text, std::string_view source_name) {
  return build_case(text, source_name);
}

Case read_psse_raw(const std::filesystem::path& path) {
  return parse_psse_raw(detail::read_capped(path, detail::kNetworkFile), path.string());
}

}  // namespace dommel::io
