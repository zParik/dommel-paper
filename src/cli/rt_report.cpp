#include "cli/rt_report.hpp"

#include "dommel/errors.hpp"

#include "cli/realtime.hpp"
#include "io/memory_limit.hpp"
#include "io/rt_results.hpp"
#include "util/text.hpp"

#include <algorithm>
#include <cstdint>
#include <format>
#include <optional>
#include <span>
#include <string>
#include <utility>

namespace dommel::cli::detail {

namespace {

namespace fs = std::filesystem;

/// A usage-error message, or nothing when the value was taken.
using Problem = std::optional<std::string>;

Problem set_seed(std::string_view value, RtReportArgs& out, bool& seen) {
  const auto v = util::parse_whole<std::uint64_t>(value);
  if (!v) {
    return std::format("--seed must be a non-negative integer, got '{}'", value);
  }
  out.seed = *v;
  seen = true;
  return std::nullopt;
}

Problem set_resamples(std::string_view value, RtReportArgs& out) {
  const auto v = util::parse_whole<std::size_t>(value);
  if (!v || *v == 0) {
    return std::format("--resamples must be a positive integer, got '{}'", value);
  }
  if (*v > kMaxResamples) {
    return std::format(
        "--resamples must be at most {} (100 times the usual 10000; each resample is kept in "
        "memory), got '{}'",
        kMaxResamples, value);
  }
  out.resamples = *v;
  return std::nullopt;
}

// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
/// `<label>=<n>` of `--unfinished`, n >= 1, each label once.
Problem set_unfinished(std::string_view value, RtReportArgs& out) {
  const auto eq = value.rfind('=');
  const auto n = eq == std::string_view::npos
                     ? std::nullopt
                     : util::parse_whole<std::uint64_t>(value.substr(eq + 1));
  if (!n || *n == 0 || eq == 0) {
    return std::format("--unfinished must be <label>=<n> with n >= 1, got '{}'", value);
  }
  if (!out.unfinished.emplace(std::string(value.substr(0, eq)), *n).second) {
    return std::format("--unfinished given twice for label '{}'", value.substr(0, eq));
  }
  return std::nullopt;
}

/// Takes `value` for option `a` (one of the three).
Problem set_option(std::string_view a, std::string_view value, RtReportArgs& out, bool& have_seed) {
  if ((a == "--seed" && have_seed) || (a == "--resamples" && out.resamples != 0)) {
    return std::format("{} given twice", a);
  }
  if (a == "--unfinished") {
    return set_unfinished(value, out);
  }
  return a == "--seed" ? set_seed(value, out, have_seed) : set_resamples(value, out);
}

/// Applies the option at `args[i]` and its value (advancing `i`).
Problem parse_option(std::span<const std::string_view> args, std::size_t& i, RtReportArgs& out,
                     bool& have_seed) {
  const std::string_view a = args[i];
  if (a != "--seed" && a != "--resamples" && a != "--unfinished") {
    return std::format("unknown option '{}'", a);
  }
  if (i + 1 >= args.size()) {
    return std::format("{} requires an argument", a);
  }
  return set_option(a, args[++i], out, have_seed);
}

Problem parse_all(std::span<const std::string_view> args, RtReportArgs& out) {
  bool have_seed = false;
  for (std::size_t i = 0; i < args.size(); ++i) {
    if (args[i].starts_with("--")) {
      if (Problem p = parse_option(args, i, out, have_seed)) {
        return p;
      }
    } else {
      out.prefixes.emplace_back(std::string(args[i]));
    }
  }
  if (!have_seed) {
    return "rt-report requires --seed <u64>";
  }
  if (out.resamples == 0) {
    return "rt-report requires --resamples <n>";
  }
  if (out.prefixes.empty() && out.unfinished.empty()) {
    return "rt-report requires a run prefix or --unfinished";
  }
  return std::nullopt;
}
// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

fs::path with_suffix(const fs::path& prefix, std::string_view suffix) {
  return {prefix.string() + std::string(suffix)};
}

fs::path directory_of(const fs::path& prefix) {
  return prefix.has_parent_path() ? prefix.parent_path() : fs::path(".");
}

/// The external whose delay file `entry` is, `<prefix>.io.<external>.hist.csv`,
/// or nothing.
std::optional<std::string> delay_external(const fs::directory_entry& entry,
                                          const fs::path& prefix) {
  const std::string head = prefix.filename().string() + ".io.";
  constexpr std::string_view kTail = ".hist.csv";
  const std::string name = entry.path().filename().string();
  if (name.size() > head.size() + kTail.size() && name.starts_with(head) && name.ends_with(kTail)) {
    return name.substr(head.size(), name.size() - head.size() - kTail.size());
  }
  return std::nullopt;
}

/// `<prefix>.io.<external>.hist.csv` files beside `prefix`, by external,
/// in name order.
std::vector<std::pair<std::string, fs::path>> delay_files(const fs::path& prefix) {
  std::vector<std::pair<std::string, fs::path>> out;
  for (const fs::directory_entry& e : fs::directory_iterator(directory_of(prefix))) {
    if (std::optional<std::string> external = delay_external(e, prefix)) {
      out.emplace_back(std::move(*external), e.path());
    }
  }
  std::ranges::sort(out);
  return out;
}

}  // namespace

void check_report_memory(std::size_t runs, std::uint64_t need_bytes, std::uint64_t limit_bytes,
                         std::string_view limit_source) {
  constexpr std::uint64_t kMiB = std::uint64_t{1} << 20U;
  if (need_bytes <= limit_bytes) {
    return;
  }
  throw Error(std::format(
      "rt-report: the {} runs need about {} MiB ({} MiB per run and {} MiB per controller delay "
      "file, with the process); the memory limit is {} MiB ({}): report fewer runs at once",
      runs, need_bytes / kMiB, report_run_bytes(0) / kMiB,
      (report_run_bytes(1) - report_run_bytes(0)) / kMiB, limit_bytes / kMiB, limit_source));
}

std::size_t count_delay_files(const fs::path& prefix) {
  std::error_code ec;
  std::size_t n = 0;
  for (fs::directory_iterator it(directory_of(prefix), ec), end; !ec && it != end;
       it.increment(ec)) {
    if (delay_external(*it, prefix)) {
      ++n;
    }
  }
  return n;
}

void check_report_plan(std::span<const std::filesystem::path> prefixes) {
  const std::optional<io::MemoryLimit> limit = io::memory_limit();
  if (!limit) {
    return;
  }
  std::uint64_t need = io::resident_bytes();
  for (const fs::path& prefix : prefixes) {
    need += report_run_bytes(count_delay_files(prefix));
  }
  check_report_memory(prefixes.size(), need, limit->bytes, limit->source);
}

std::optional<RtReportArgs> parse_rt_report_args(std::span<const std::string_view> args,
                                                 std::ostream& err) {
  RtReportArgs out;
  if (const Problem p = parse_all(args, out)) {
    report_usage_error(err, *p);
    return std::nullopt;
  }
  return out;
}

rt::RunFiles read_run_files(const fs::path& prefix) {
  rt::RunFiles r;
  const fs::path manifest = with_suffix(prefix, ".manifest.toml");
  r.manifest = io::read_manifest(manifest);
  if (r.manifest.summary.mode != rt::Mode::Paced) {
    throw Error(manifest.string() + ": not a paced run, so it has no latency histograms");
  }
  r.histograms = io::read_latency_histograms(with_suffix(prefix, ".hist.csv"));
  for (const auto& [name, path] : delay_files(prefix)) {
    if (!r.manifest.externals.contains(name)) {
      throw Error(std::format("{}: external '{}' is not in the manifest {}", path.string(), name,
                              manifest.string()));
    }
    r.delays.emplace_back(name, io::read_delays(path));
  }
  return r;
}

}  // namespace dommel::cli::detail
