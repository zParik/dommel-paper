#pragma once

// The tables of `dommel rt-report`: latency
// quantiles of paced runs with 95% bootstrap intervals over runs,
// the zero-miss bounds and the controller
// delays, as markdown.

#include "io/rt_results.hpp"
#include "rt/latency.hpp"

#include <cstddef>
#include <cstdint>
#include <map>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace dommel::rt {

/// The result files of one paced run (`dommel run --latency-out <prefix>`).
struct RunFiles {
  io::RunManifest manifest;
  LatencyHistograms histograms;
  std::vector<std::pair<std::string, io::DelayHistograms>> delays;  // per external, may be empty
};

struct ReportOptions {
  std::uint64_t seed;
  std::size_t resamples;
  /// Per label, the runs that were attempted and wrote no result files (a
  /// run that never came back, or an error other than an abort): they count
  /// in the label's attempted runs and void its zero-miss bounds.
  std::map<std::string, std::uint64_t> unfinished = {};
};

/// Markdown tables, one row per label (first-appearance order, then the
/// labels that only have unfinished runs): compute and response quantiles
/// with 95% bootstrap intervals over runs, the per-run zero-miss bound and,
/// in its own column, the pooled one; then the controller
/// delays of runs that have them. The runs column is
/// finished/attempted: an aborted run (io::RunManifest::abort) is attempted
/// and not finished, its solves up to the abort are in the counts and the
/// quantiles, and it voids the label's zero-miss bounds; an aborted run that
/// recorded no solve, or whose link took no delay sample, adds no histogram.
/// A quantile level q is printed only from at least
/// 100 / (1 - q) pooled samples, and an interval only from at least 5 runs;
/// the zero-miss bounds only for a label
/// with no miss, no unfinished run and no unanswered controller request.
/// Each table draws from its own std::mt19937_64 seeded with
/// `options.seed`, so a table is a function of the runs, their order and the
/// options. The first line is the HTML comment
/// `<!-- dommel rt-report --seed <seed> --resamples <n>[ --unfinished l=n]... -->`.
/// Throws Error for no runs and no unfinished run, a run that is not paced,
/// a histogram whose sample count (negative samples included) is not the
/// manifest's solve count, runs of one label that differ in what the run
/// measured (commit, dirty flag, config, load, solver, scheduling, CPU,
/// machine; check_label), a delay histogram with no samples, and
/// resamples == 0.
[[nodiscard]] std::string format_report(std::span<const RunFiles> runs,
                                        const ReportOptions& options);

}  // namespace dommel::rt
