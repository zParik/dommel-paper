#include "dommel/io/matpower.hpp"

#include "dommel/errors.hpp"

#include "io/capped_file.hpp"
#include "util/lines.hpp"
#include "util/text.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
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

// MATLAB comments run from an unquoted '%' to end of line. None of the
// numeric-array lines this reader parses ever carry a '%' inside a quoted
// string, so a plain first-occurrence split is exact for the fields this
// reader reads.
std::string_view strip_comment(std::string_view line) {
  const auto pos = line.find('%');
  return pos == std::string_view::npos ? line : line.substr(0, pos);
}

double parse_double(std::string_view tok, std::string_view source_name, int line) {
  const std::optional<double> value = util::parse_whole<double>(tok);
  if (!value) {
    fail_at_line(source_name, line, "expected a number, got '" + std::string(tok) + "'");
  }
  return *value;
}

int round_to_int(double v) {
  return static_cast<int>(std::llround(v));
}

std::vector<std::string_view> tokenize(std::string_view row) {
  std::vector<std::string_view> tokens;
  std::size_t i = 0;
  while (i < row.size()) {
    while (i < row.size() && (row.at(i) == ' ' || row.at(i) == '\t')) {
      ++i;
    }
    if (i >= row.size()) {
      break;
    }
    std::size_t j = i;
    while (j < row.size() && row.at(j) != ' ' && row.at(j) != '\t') {
      ++j;
    }
    tokens.push_back(row.substr(i, j - i));
    i = j;
  }
  return tokens;
}

std::vector<double> parse_row(std::string_view row_text, std::string_view source_name, int line) {
  std::vector<double> values;
  for (const auto tok : tokenize(row_text)) {
    values.push_back(parse_double(tok, source_name, line));
  }
  return values;
}

/// One data row of an `mpc.bus`/`mpc.gen`/`mpc.branch` block, with its
/// physical line number (for error messages) and its numeric fields.
struct Row {
  int line;
  std::vector<double> values;
};

/// The handful of top-level `mpc.*` fields this reader needs. Every other
/// field (`mpc.version`, `mpc.gencost`, `mpc.bus_name`, `mpc.areas`, ...) is
/// skipped without being interpreted.
struct ParsedFile {
  double base_mva = 0.0;
  bool has_base_mva = false;
  std::vector<Row> bus;
  std::vector<Row> gen;
  std::vector<Row> branch;
};

ParsedFile scan(std::string_view text, std::string_view source_name) {
  ParsedFile out;
  const auto lines = split_lines(text);

  enum class Block : std::uint8_t { None, Bus, Gen, Branch, SkipBracket, SkipBrace };
  Block block = Block::None;
  std::string current_field;

  for (std::size_t idx = 0; idx < lines.size(); ++idx) {
    const int line_no = static_cast<int>(idx) + 1;
    const std::string_view code = trim(strip_comment(lines.at(idx)));

    if (block == Block::SkipBracket) {
      if (code == "];") {
        block = Block::None;
      }
      continue;
    }
    if (block == Block::SkipBrace) {
      if (code == "};") {
        block = Block::None;
      }
      continue;
    }
    if (block == Block::Bus || block == Block::Gen || block == Block::Branch) {
      if (code == "];") {
        block = Block::None;
        continue;
      }
      if (code.empty()) {
        continue;
      }
      if (code.back() != ';') {
        fail_at_line(source_name, line_no, "expected row to end with ';'");
      }
      const std::string_view row_text = code.substr(0, code.size() - 1);
      Row row{.line = line_no, .values = parse_row(row_text, source_name, line_no)};
      if (block == Block::Bus) {
        out.bus.push_back(std::move(row));
      } else if (block == Block::Gen) {
        out.gen.push_back(std::move(row));
      } else {
        out.branch.push_back(std::move(row));
      }
      continue;
    }

    // block == None: look for an `mpc.<field> = ...` assignment.
    if (code.empty() || !code.starts_with("mpc.")) {
      continue;
    }
    const auto eq = code.find('=');
    if (eq == std::string_view::npos) {
      continue;
    }
    const std::string_view field = trim(code.substr(4, eq - 4));
    const std::string_view rhs = trim(code.substr(eq + 1));

    if (field == "baseMVA") {
      if (rhs.empty() || rhs.back() != ';') {
        fail_at_line(source_name, line_no, "mpc.baseMVA: expected a value terminated with ';'");
      }
      const std::string_view tok = trim(rhs.substr(0, rhs.size() - 1));
      out.base_mva = parse_double(tok, source_name, line_no);
      out.has_base_mva = true;
      continue;
    }
    if (!rhs.empty() && rhs.front() == '[') {
      if (rhs != "[") {
        fail_at_line(source_name, line_no,
                     "'mpc." + std::string(field) + "' data must start on its own line after '['");
      }
      current_field = std::string(field);
      if (field == "bus") {
        block = Block::Bus;
      } else if (field == "gen") {
        block = Block::Gen;
      } else if (field == "branch") {
        block = Block::Branch;
      } else {
        block = Block::SkipBracket;
      }
      continue;
    }
    if (!rhs.empty() && rhs.front() == '{') {
      current_field = std::string(field);
      block = Block::SkipBrace;
      continue;
    }
    // A scalar/string assignment this reader does not need (e.g.
    // `mpc.version = '2';`): ignore it.
  }

  if (block != Block::None) {
    fail_at_line(source_name, static_cast<int>(lines.size()),
                 "unterminated 'mpc." + current_field + "' block (missing closing ']' or '}')");
  }

  return out;
}

// Column layouts this reader relies on (MATPOWER case format v2); trailing
// columns the grid case model does not need (rate limits, OPF cost
// linkage, angle limits, ...) are accepted but ignored.
constexpr std::size_t kBusMinColumns = 10;     // through baseKV (col 10)
constexpr std::size_t kGenMinColumns = 8;      // through status (col 8)
constexpr std::size_t kBranchMinColumns = 11;  // through status (col 11)

Case build_case(const ParsedFile& parsed, std::string_view source_name) {
  Case case_out;
  case_out.base_mva = parsed.base_mva;
  case_out.f_hz = 60.0;  // MATPOWER case files carry no frequency.

  case_out.buses.reserve(parsed.bus.size());
  case_out.loads.reserve(parsed.bus.size());
  for (const auto& row : parsed.bus) {
    const auto& v = row.values;
    if (v.size() < kBusMinColumns) {
      fail_at_line(source_name, row.line,
                   "bus row: expected at least " + std::to_string(kBusMinColumns) +
                       " columns, got " + std::to_string(v.size()));
    }
    const int number = round_to_int(v.at(0));
    const int type_raw = round_to_int(v.at(1));
    if (type_raw < 1 || type_raw > 4) {
      fail_at_line(
          source_name, row.line,
          "bus " + std::to_string(number) + ": invalid bus type " + std::to_string(type_raw));
    }

    Bus bus{.number = number,
            .name = std::to_string(number),
            .type = static_cast<BusType>(type_raw),
            .base_kv = v.at(9),
            .vm = v.at(7),
            .va_deg = v.at(8),
            .pd = v.at(2) / case_out.base_mva,
            .qd = v.at(3) / case_out.base_mva,
            .gs = v.at(4) / case_out.base_mva,
            .bs = v.at(5) / case_out.base_mva};

    if (bus.pd != 0.0 || bus.qd != 0.0) {
      case_out.loads.push_back(Load{.bus = bus.number,
                                    .id = "1",
                                    .p = bus.pd,
                                    .q = bus.qd,
                                    .ip = 0.0,
                                    .iq = 0.0,
                                    .yp = 0.0,
                                    .yq = 0.0,
                                    .in_service = bus.type != BusType::Isolated});
    }
    case_out.buses.push_back(std::move(bus));
  }

  std::unordered_map<int, int> gen_seq;  // per-bus generator id counter
  case_out.generators.reserve(parsed.gen.size());
  for (const auto& row : parsed.gen) {
    const auto& v = row.values;
    if (v.size() < kGenMinColumns) {
      fail_at_line(source_name, row.line,
                   "generator row: expected at least " + std::to_string(kGenMinColumns) +
                       " columns, got " + std::to_string(v.size()));
    }
    const int bus = round_to_int(v.at(0));
    case_out.generators.push_back(Generator{.bus = bus,
                                            .id = std::to_string(++gen_seq[bus]),
                                            .pg = v.at(1) / case_out.base_mva,
                                            .qg = v.at(2) / case_out.base_mva,
                                            .qmax = v.at(3) / case_out.base_mva,
                                            .qmin = v.at(4) / case_out.base_mva,
                                            .vg = v.at(5),
                                            .mbase = v.at(6),
                                            .in_service = v.at(7) != 0.0});
  }

  std::map<std::pair<int, int>, int> branch_seq;  // per bus-pair circuit id counter
  case_out.branches.reserve(parsed.branch.size());
  for (const auto& row : parsed.branch) {
    const auto& v = row.values;
    if (v.size() < kBranchMinColumns) {
      fail_at_line(source_name, row.line,
                   "branch row: expected at least " + std::to_string(kBranchMinColumns) +
                       " columns, got " + std::to_string(v.size()));
    }
    const int from = round_to_int(v.at(0));
    const int to = round_to_int(v.at(1));
    const double angle_deg = v.at(9);
    if (angle_deg != 0.0) {
      fail_at_line(source_name, row.line, "phase-shifting transformers are not supported");
    }
    const double tap_raw = v.at(8);
    const auto key = std::minmax(from, to);
    case_out.branches.push_back(Branch{.from = from,
                                       .to = to,
                                       .id = std::to_string(++branch_seq[key]),
                                       .r = v.at(2),
                                       .x = v.at(3),
                                       .b = v.at(4),
                                       .tap = tap_raw == 0.0 ? 1.0 : tap_raw,
                                       .in_service = v.at(10) != 0.0,
                                       .is_transformer = tap_raw != 0.0});
  }

  return case_out;
}

}  // namespace

Case parse_matpower(std::string_view text, std::string_view source_name) {
  const ParsedFile parsed = scan(text, source_name);
  if (!parsed.has_base_mva) {
    fail_at_line(source_name, 1, "missing 'mpc.baseMVA'");
  }
  return build_case(parsed, source_name);
}

Case read_matpower(const std::filesystem::path& path) {
  return parse_matpower(detail::read_capped(path, detail::kNetworkFile), path.string());
}

}  // namespace dommel::io
