#include "rt/report.hpp"

#include "dommel/errors.hpp"

#include "io/format_text.hpp"
#include "io/rt_choices.hpp"
#include "rt/histogram.hpp"
#include "rt/stats.hpp"

#include <algorithm>
#include <array>
#include <format>
#include <iterator>
#include <random>
#include <string_view>
#include <utility>

namespace dommel::rt {

namespace {

constexpr std::array<Level, 4> kLevels = {kP50, kP99, kP999, kP9999};
constexpr double kNsPerUs = 1e3;
// The spec's statistics rule: a quantile needs at least 100 samples
// above it, and an interval at least 5 runs.
constexpr std::uint64_t kExceedances = 100;
constexpr std::size_t kMinRuns = 5;

struct Group {
  std::string label;
  std::vector<const RunFiles*> runs;
  std::uint64_t unfinished = 0;
};

/// `runs` by label, labels in first-appearance order, then the labels that
/// only have unfinished runs (in name order).
std::vector<Group> by_label(std::span<const RunFiles> runs,
                            const std::map<std::string, std::uint64_t>& unfinished) {
  std::vector<Group> groups;
  for (const RunFiles& r : runs) {
    auto it = std::ranges::find(groups, r.manifest.label, &Group::label);
    if (it == groups.end()) {
      groups.push_back({.label = r.manifest.label, .runs = {}, .unfinished = 0});
      it = std::prev(groups.end());
    }
    it->runs.push_back(&r);
  }
  for (const auto& [label, n] : unfinished) {
    auto it = std::ranges::find(groups, label, &Group::label);
    if (it == groups.end()) {
      groups.push_back({.label = label, .runs = {}, .unfinished = 0});
      it = std::prev(groups.end());
    }
    it->unfinished = n;
  }
  return groups;
}

std::string us(std::int64_t ns) {
  return std::format("{:.3f}", static_cast<double>(ns) / kNsPerUs);
}

/// A quantile in the overflow is above the histogram's range; its exact
/// value is unknown, so the cell says so.
std::string quantile_text(const Quantile& q) {
  return q.overflow ? "> " + us(Histogram::kRangeNs) : us(q.ns);
}

/// The fewest pooled samples with kExceedances above the level's quantile:
/// kExceedances / (1 - num/den).
std::uint64_t min_samples(Level level) {
  return kExceedances * level.den / (level.den - level.num);
}

/// "point [lo, hi]"; "point [-]" from fewer than kMinRuns runs (no draw from
/// `rng`); "-" from fewer than min_samples(level) samples.
std::string level_cell(const RunSet& set, std::uint64_t samples, Level level, std::size_t resamples,
                       std::mt19937_64& rng) {
  if (samples < min_samples(level)) {
    return "-";
  }
  if (set.size() < kMinRuns) {
    const std::vector<std::uint32_t> all(set.size(), 1);
    return quantile_text(set.pooled(all, level)) + " [-]";
  }
  const Interval i = bootstrap_quantile(set, level, resamples, rng);
  return std::format("{} [{}, {}]", quantile_text(i.point), quantile_text(i.lo),
                     quantile_text(i.hi));
}

/// "max (min-max over runs)" of the runs' exact maxima.
std::string max_text(std::span<const Histogram* const> hists) {
  std::int64_t lo = hists.front()->max_ns();
  std::int64_t hi = lo;
  for (const Histogram* h : hists) {
    lo = std::min(lo, h->max_ns());
    hi = std::max(hi, h->max_ns());
  }
  return std::format("{} ({}-{})", us(hi), us(lo), us(hi));
}

/// The cells "p50 | p99 | p99.9 | p99.99 | max" of `hists`, one run each,
/// the intervals drawn from `rng` in that order; all "-" without a run.
std::string quantile_cells(std::span<const Histogram* const> hists, std::size_t resamples,
                           std::mt19937_64& rng) {
  if (hists.empty()) {
    return "- | - | - | - | -";
  }
  const RunSet set(hists);
  std::uint64_t samples = 0;
  for (const Histogram* h : hists) {
    samples += h->count();
  }
  std::string out;
  for (const Level level : kLevels) {
    out += level_cell(set, samples, level, resamples, rng) + " | ";
  }
  return out + max_text(hists);
}

bool aborted(const RunFiles& r) {
  return r.manifest.abort.has_value();
}

/// The `member` histograms of `g`'s runs; an aborted run that recorded no
/// solve has none to give.
std::vector<const Histogram*> pick(const Group& g, Histogram LatencyHistograms::*member) {
  std::vector<const Histogram*> out;
  out.reserve(g.runs.size());
  for (const RunFiles* r : g.runs) {
    const Histogram& h = r->histograms.*member;
    if (!aborted(*r) || h.count() > 0) {
      out.push_back(&h);
    }
  }
  return out;
}

struct Counts {
  std::uint64_t finished = 0;  // runs that completed (not aborted)
  std::uint64_t solves = 0;
  std::uint64_t shortest = 0;  // the solves of the label's shortest run
  std::uint64_t compute_misses = 0;
  std::uint64_t interface_misses = 0;
  std::uint64_t unanswered = 0;  // controller requests without a reply
};

Counts counts(const Group& g) {
  Counts c;
  c.shortest = g.runs.empty() ? 0 : g.runs.front()->manifest.summary.solves;
  for (const RunFiles* r : g.runs) {
    const RunSummary& s = r->manifest.summary;
    c.finished += aborted(*r) ? 0U : 1U;
    c.solves += s.solves;
    c.shortest = std::min(c.shortest, s.solves);
    c.compute_misses += s.compute_misses;
    c.interface_misses += s.interface_misses;
    for (const auto& [name, e] : r->manifest.externals) {
      c.unanswered += e.unanswered;
    }
  }
  return c;
}

/// The zero-miss bounds: per run of the
/// shortest run's length first, pooled over every solve second;
/// "-" in both unless every attempted run finished with no miss and no
/// unanswered request, where no zero-miss bound applies.
std::string bound_cells(const Group& g, const Counts& c) {
  if (g.runs.empty() || c.finished < g.runs.size() || g.unfinished > 0 ||
      c.compute_misses + c.interface_misses > 0 || c.unanswered > 0) {
    return "- | -";
  }
  return std::format("{:.3e} | {:.3e}", zero_miss_upper_bound(c.shortest),
                     zero_miss_upper_bound(c.solves));
}

/// finished/attempted: aborted runs and those without files
/// (ReportOptions::unfinished) are attempted, not finished.
std::string runs_cell(const Group& g) {
  return std::format("{}/{}", counts(g).finished, g.runs.size() + g.unfinished);
}

std::string latency_row(const Group& g, std::size_t resamples, std::mt19937_64& rng) {
  const Counts c = counts(g);
  return std::format("| {} | {} | {} | {} | {} | {} | {} |\n", g.label, runs_cell(g), c.solves,
                     c.compute_misses, c.interface_misses,
                     quantile_cells(pick(g, &LatencyHistograms::compute), resamples, rng),
                     bound_cells(g, c));
}

constexpr std::string_view kFootnote =
    "Runs: finished/attempted. An aborted run (status aborted in its manifest: a miss under "
    "abort or past max_misses, or a controller that fell behind) is attempted, not "
    "finished; its solves up to the abort are in the columns. Any other attempted run that "
    "did not finish wrote no result files. "
    "A quantile cell is - with fewer than 100 pooled samples above it (p50 200, p99 1e4, "
    "p99.9 1e5, p99.99 1e6 solves), an interval [-] with fewer than 5 runs (spec "
    "\"Statistics\"). The zero-miss bounds are - after a miss, an unfinished run or an "
    "unanswered controller request.\n\n";

std::string latency_table(std::span<const Group> groups, const ReportOptions& o) {
  std::mt19937_64 rng(o.seed);
  std::string out =
      "Compute time f - s per solve, µs: point [95% bootstrap interval over runs], max "
      "(min-max over runs). Zero-miss bound: one-sided 95% upper bound on the per-solve miss "
      "probability, per run of the label's shortest run (primary) and pooled over all its "
      "solves. " +
      std::string(kFootnote) +
      "| label | runs | solves | compute misses | interface misses | p50 µs | p99 µs | p99.9 µs "
      "| p99.99 µs | max µs | zero-miss bound per run | zero-miss bound pooled |\n"
      "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |\n";
  for (const Group& g : groups) {
    out += latency_row(g, o.resamples, rng);
  }
  return out;
}

/// "wake / compute / response" negative samples: a clock read that went
/// backwards, which counts as a bug.
std::string negative_cell(const Group& g) {
  std::uint64_t wake = 0;
  std::uint64_t compute = 0;
  std::uint64_t response = 0;
  for (const RunFiles* r : g.runs) {
    wake += r->histograms.wake.negative();
    compute += r->histograms.compute.negative();
    response += r->histograms.response.negative();
  }
  return std::format("{} / {} / {}", wake, compute, response);
}

std::string response_table(std::span<const Group> groups, const ReportOptions& o) {
  std::mt19937_64 rng(o.seed);
  std::string out =
      "Response time f - D per solve (deadline to finish), µs, as above. Negative samples "
      "(s - D / f - s / f - D) must be 0.\n\n"
      "| label | runs | p50 µs | p99 µs | p99.9 µs | p99.99 µs | max µs | negative samples |\n"
      "| --- | --- | --- | --- | --- | --- | --- | --- |\n";
  for (const Group& g : groups) {
    out += std::format("| {} | {} | {} | {} |\n", g.label, runs_cell(g),
                       quantile_cells(pick(g, &LatencyHistograms::response), o.resamples, rng),
                       negative_cell(g));
  }
  return out;
}

/// One external's delays within a label: the runs that have it.
struct DelayGroup {
  std::string label;
  std::string external;
  std::vector<const io::DelayHistograms*> runs;
};

/// Whether an aborted run's link took no delay sample: it ended before
/// a reply came, so it has no delays to give.
bool no_delays(const RunFiles& r, const io::DelayHistograms& d) {
  return aborted(r) && d.round_trip.count() == 0 && d.outbound.count() == 0;
}

std::vector<DelayGroup> delay_groups(std::span<const Group> groups) {
  std::vector<DelayGroup> out;
  for (const Group& g : groups) {
    const auto first = static_cast<std::ptrdiff_t>(out.size());
    for (const RunFiles* r : g.runs) {
      for (const auto& [name, d] : r->delays) {
        if (no_delays(*r, d)) {
          continue;
        }
        auto it = std::find_if(out.begin() + first, out.end(),
                               [&](const DelayGroup& e) { return e.external == name; });
        if (it == out.end()) {
          out.push_back({.label = g.label, .external = name, .runs = {}});
          it = std::prev(out.end());
        }
        it->runs.push_back(&d);
      }
    }
  }
  return out;
}

std::string delay_row(const DelayGroup& g, std::string_view kind,
                      rt::Histogram io::DelayHistograms::*member, std::size_t resamples,
                      std::mt19937_64& rng) {
  std::vector<const Histogram*> hists;
  std::uint64_t unmatched = 0;
  for (const io::DelayHistograms* d : g.runs) {
    if ((d->*member).count() == 0) {
      throw Error(std::format("rt-report: label '{}', external '{}': a run has no {} samples",
                              g.label, g.external, kind));
    }
    hists.push_back(&(d->*member));
    unmatched += d->unmatched;
  }
  return std::format("| {} | {} | {} | {} | {} | {} |\n", g.label, g.external, kind,
                     quantile_cells(hists, resamples, rng), g.runs.size(), unmatched);
}

/// The controllers' round-trip and outbound one-way delays.
/// Empty when no run has a delay file.
std::string delay_table(std::span<const Group> groups, const ReportOptions& o) {
  const std::vector<DelayGroup> delays = delay_groups(groups);
  if (delays.empty()) {
    return {};
  }
  std::mt19937_64 rng(o.seed);
  std::string out =
      "\nController delays per reply, µs, as above: round trip (request sent to reply "
      "received) and outbound one way (request sent to the controller's receive stamp). "
      "Unmatched: replies counted in neither histogram.\n\n"
      "| label | external | delay | p50 µs | p99 µs | p99.9 µs | p99.99 µs | max µs | runs | "
      "unmatched |\n"
      "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |\n";
  for (const DelayGroup& g : delays) {
    out += delay_row(g, "round trip", &io::DelayHistograms::round_trip, o.resamples, rng);
    out += delay_row(g, "outbound", &io::DelayHistograms::outbound, o.resamples, rng);
  }
  return out;
}

void check_histogram(std::string_view who, std::string_view name, const Histogram& h,
                     std::uint64_t solves) {
  const std::uint64_t samples = h.count() + h.negative();
  if (samples != solves) {
    throw Error(std::format("{}: the {} histogram holds {} samples, the manifest {} solves", who,
                            name, samples, solves));
  }
}

/// A run the tables can hold: paced, one sample per solve in each latency
/// histogram, and a label a markdown cell can carry.
void check_run(const RunFiles& r, std::size_t index) {
  const std::string who =
      std::format("rt-report: run {} (label '{}')", index + 1, r.manifest.label);
  if (r.manifest.label.find_first_of("|\r\n") != std::string::npos) {
    throw Error(who + ": a label with '|' or a line break does not fit a markdown table");
  }
  if (r.manifest.summary.mode != Mode::Paced) {
    throw Error(who + " is not a paced run: only paced runs have latency histograms");
  }
  const std::uint64_t solves = r.manifest.summary.solves;
  check_histogram(who, "compute", r.histograms.compute, solves);
  check_histogram(who, "wake", r.histograms.wake, solves);
  check_histogram(who, "response", r.histograms.response, solves);
}

std::string entry(const std::map<std::string, std::string>& table, const std::string& key) {
  const auto it = table.find(key);
  return it == table.end() ? "(absent)" : it->second;
}

/// What a run measured, field by field: runs of one label must agree on all
/// of it, or the label pools different experiments.
std::vector<std::pair<std::string_view, std::string>> provenance(const io::RunManifest& m) {
  std::vector<std::pair<std::string_view, std::string>> out = {
      {"git_sha", entry(m.build, "git_sha")},
      {"git_dirty", entry(m.build, "git_dirty")},
      {"config_hash", io::detail::hex64(m.config_hash)},
      {"load", m.load},
      {"backend", m.backend},
      {"dt_s", std::format("{}", m.dt_s)},
      {"settle_s", std::format("{}", m.settle_s)},
      {"cda", m.cda ? "true" : "false"},
      {"tiling", m.tiling ? std::format("{}x{}", m.tiling->rows, m.tiling->cols) : "none"},
      {"host", entry(m.system, "host")},
      {"kernel", entry(m.system, "kernel")},
      {"kernel_version", entry(m.system, "kernel_version")},
      {"governor", entry(m.system, "governor")},
      {"cpu_model", entry(m.system, "cpu_model")},
      {"core_id", entry(m.system, "core_id")},
      {"cpu_max_khz", entry(m.system, "cpu_max_khz")},
      {"clocksource", entry(m.system, "clocksource")},
      {"smt", entry(m.system, "smt")},
      {"isolated", entry(m.system, "isolated")},
      {"nohz_full", entry(m.system, "nohz_full")},
      {"cmdline", entry(m.system, "cmdline")}};
  if (m.paced) {
    const PacedConfig& p = *m.paced;
    out.emplace_back("scheduling",
                     std::string(io::detail::choice_name(io::detail::kSchedulings, p.scheduling)));
    out.emplace_back("priority", std::to_string(p.priority));
    out.emplace_back("cpu", std::to_string(p.cpu));
    out.emplace_back("io_cpu", p.io_cpu ? std::to_string(*p.io_cpu) : "absent");
    out.emplace_back("wait", std::string(io::detail::choice_name(io::detail::kWaits, p.wait)));
    out.emplace_back("lock_memory", p.lock_memory ? "true" : "false");
    out.emplace_back("allow_unthrottled_cpu", p.allow_unthrottled_cpu
                                                  ? (*p.allow_unthrottled_cpu ? "true" : "false")
                                                  : "absent");
    out.emplace_back("miss_policy",
                     std::string(io::detail::choice_name(io::detail::kPolicies, p.miss_policy)));
  }
  return out;
}

/// Throws Error naming the first field in which a run of `g` differs from
/// the label's first run. `base` is the first run of the whole report, for
/// run numbers.
void check_label(const Group& g, const RunFiles* base) {
  if (g.runs.empty()) {
    return;
  }
  const auto first = provenance(g.runs.front()->manifest);
  for (const RunFiles* r : g.runs) {
    const auto these = provenance(r->manifest);
    for (std::size_t i = 0; i < std::min(first.size(), these.size()); ++i) {
      if (these[i] != first[i]) {
        throw Error(std::format("rt-report: label '{}' mixes runs: run {} has {} '{}', run {} '{}'",
                                g.label, (r - base) + 1, these[i].first, these[i].second,
                                (g.runs.front() - base) + 1, first[i].second));
      }
    }
  }
}

/// "Settle: <label> <s> s, ..." for the labels whose records start after a
/// settle window (the same for every run of a label, check_label), else
/// nothing.
std::string settle_line(std::span<const Group> groups) {
  std::string out;
  for (const Group& g : groups) {
    if (!g.runs.empty() && g.runs.front()->manifest.settle_s > 0.0) {
      out += std::format("{}{} {} s", out.empty() ? "" : ", ", g.label,
                         g.runs.front()->manifest.settle_s);
    }
  }
  return out.empty() ? out : "Settle window before each run's first recorded solve: " + out + ".\n";
}

std::string header(const ReportOptions& o) {
  std::string out =
      std::format("<!-- dommel rt-report --seed {} --resamples {}", o.seed, o.resamples);
  for (const auto& [label, n] : o.unfinished) {
    out += std::format(" --unfinished {}={}", label, n);
  }
  return out + " -->\n";
}

}  // namespace

std::string format_report(std::span<const RunFiles> runs, const ReportOptions& options) {
  if (runs.empty() && options.unfinished.empty()) {
    throw Error("rt-report: no runs");
  }
  if (options.resamples == 0) {
    throw Error("rt-report: resamples must be >= 1, got 0");
  }
  for (std::size_t i = 0; i < runs.size(); ++i) {
    check_run(runs[i], i);
  }
  for (const auto& [label, n] : options.unfinished) {
    if (label.empty() || label.find_first_of("|\r\n") != std::string::npos || n == 0) {
      throw Error(
          std::format("rt-report: unfinished runs need a markdown-safe label and a "
                      "count >= 1, got '{}'={}",
                      label, n));
    }
  }
  const std::vector<Group> groups = by_label(runs, options.unfinished);
  for (const Group& g : groups) {
    check_label(g, runs.data());
  }
  return header(options) + settle_line(groups) + latency_table(groups, options) + "\n" +
         response_table(groups, options) + delay_table(groups, options);
}

}  // namespace dommel::rt
