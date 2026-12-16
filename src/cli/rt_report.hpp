#pragma once

// `dommel rt-report`: the
// arguments and the reading of a paced run's result files, for
// rt::format_report. Internal to the CLI; tested through dommel::cli::run.

#include "rt/histogram.hpp"
#include "rt/report.hpp"

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <map>
#include <optional>
#include <ostream>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::cli::detail {

/// The most bootstrap resamples rt-report takes: 100 times the usual
/// 10,000. Each table holds one rt::Quantile (16 B) per
/// resample, so the bound keeps that at 16 MB, and a resample costs a
/// binary search over the histogram's 2^20 bins per run (rt::RunSet), so it
/// also bounds the time. Without it, --resamples 1e12 ended in
/// std::bad_alloc.
inline constexpr std::size_t kMaxResamples = 1'000'000;

/// One latency or delay histogram in memory: rt::Histogram::kRangeNs
/// counters of 8 B, 8 MiB.
inline constexpr std::uint64_t kHistogramBytes =
    static_cast<std::uint64_t>(rt::Histogram::kRangeNs) * sizeof(std::uint64_t);

/// What rt-report holds for one run [B], derived: its three latency
/// histograms, the cumulative copy of one of them a bootstrap makes
/// (rt::RunSet; one table row at a time), and two delay histograms per
/// `delay_files` (one per controller over shm or udp). 32 MiB for a run
/// without controllers, measured as 32.0 MiB per run (VmHWM 170436 kB at
/// five runs, 334476 kB at ten).
[[nodiscard]] constexpr std::uint64_t report_run_bytes(std::size_t delay_files) noexcept {
  constexpr std::uint64_t kPerRun = 3 + 1;
  constexpr std::uint64_t kPerDelayFile = 2;
  return (kPerRun + (kPerDelayFile * delay_files)) * kHistogramBytes;
}

/// Throws Error "rt-report: the <runs> runs need about X MiB (...); the
/// memory limit is Y MiB (<limit_source>): report fewer runs at once" when
/// `need_bytes` (the runs' report_run_bytes and the process's resident set)
/// exceeds `limit_bytes`.
void check_report_memory(std::size_t runs, std::uint64_t need_bytes, std::uint64_t limit_bytes,
                         std::string_view limit_source);

/// The delay files `read_run_files(prefix)` would read: their count, 0 when
/// the prefix's directory cannot be listed (read_run_files then names the
/// missing file).
[[nodiscard]] std::size_t count_delay_files(const std::filesystem::path& prefix);

/// check_report_memory for the runs at `prefixes` against io::memory_limit(),
/// before any histogram is read; nothing is checked where no limit is read.
void check_report_plan(std::span<const std::filesystem::path> prefixes);

struct RtReportArgs {
  std::uint64_t seed = 0;
  std::size_t resamples = 0;
  std::vector<std::filesystem::path> prefixes;
  /// `--unfinished <label>=<n>`: runs of a label that wrote no result files.
  std::map<std::string, std::uint64_t> unfinished;
};

/// Parses the arguments after `rt-report`: `--seed <u64>` and `--resamples
/// <n>` (1 <= n <= kMaxResamples), each required once (a table is a function of both, so
/// neither has a default), `--unfinished <label>=<n>` (n >= 1, once per
/// label), and result prefixes; at least one prefix or one `--unfinished`.
/// std::nullopt after a usage error on `err`.
[[nodiscard]] std::optional<RtReportArgs> parse_rt_report_args(
    std::span<const std::string_view> args, std::ostream& err);

/// The result files of the run `dommel run --latency-out <prefix>` wrote:
/// `<prefix>.manifest.toml`, `<prefix>.hist.csv` and every
/// `<prefix>.io.<external>.hist.csv` in its directory, in name order. Throws
/// what the readers throw, and Error for a manifest of a run that is not
/// paced and for a delay file of an external the manifest does not list.
[[nodiscard]] rt::RunFiles read_run_files(const std::filesystem::path& prefix);

}  // namespace dommel::cli::detail
