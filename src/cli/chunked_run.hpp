#pragma once

#include "dommel/emt/simulator.hpp"
#include "dommel/errors.hpp"
#include "dommel/live_feed.hpp"

#include "cli/live_layout.hpp"
#include "io/memory_limit.hpp"
#include "ui/live.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstddef>
#include <format>
#include <span>
#include <type_traits>

namespace dommel::cli {

/// Wall time [s] of one chunk the display aims at: short enough for a smooth
/// bar and a prompt cancel, long enough that the two clock reads and the
/// atomic stores per chunk stay below the time of the steps.
inline constexpr double kChunkTargetS = 0.1;

/// Steps of the first chunk, before any rate is known.
inline constexpr std::size_t kFirstChunkSteps = 256;

/// io::run_offline driven in chunks of advance(): the same plan check, the
/// same prepare() and the same steps in the same order, so the rows are the
/// ones one advance(total_steps()) writes.
/// After each chunk it publishes the step count to `progress`;
/// when `progress.cancel` is set it stops at the chunk's end, leaving the rows
/// it has. The loop takes at most total_steps() iterations because every
/// chunk is at least one step.
/// The fixed part of `feed` for the prepared `sim`, with the bands, sources
/// and marks of `gc` when the run has a case (allocates; once, before the
/// first chunk).
template <class Sim>
void publish_live_layout(const Sim& sim, LiveFeed& feed, const io::GridCase* gc, double t_end_s) {
  LiveLayout layout;
  constexpr bool kEmt = std::is_same_v<Sim, emt::Simulator>;
  layout.fidelity = kEmt ? "EMT" : "RMS";
  layout.t_end_s = t_end_s;
  add_columns(layout, sim.result());
  // The run's step h: the recorded time column is not written yet here.
  layout.dt_s = sim.total_steps() > 0 ? t_end_s / static_cast<double>(sim.total_steps()) : 0.0;
  add_specifications(layout, sim.scores(), gc);
  if constexpr (kEmt) {
    layout.traces = sim.live_traces();
    layout.trace_note = sim.live_trace_note();
    const std::vector<LiveFormula> read = sim.live_formulas();
    if (read.size() != layout.formulas.size()) {
      throw Error(std::format("live layout: {} formulas scored but {} with their signals",
                              layout.formulas.size(), read.size()));
    }
    for (std::size_t f = 0; f < read.size(); ++f) {
      layout.formulas[f].trace = read[f].trace;
      layout.formulas[f].signals = read[f].signals;
    }
  } else {
    layout.trace_note = "no live trace at RMS: its monitor keeps no trace";
  }
  if (gc != nullptr) {
    layout.marks = marks_of(*gc);
  }
  feed.publish_layout(std::move(layout));
}

/// After a chunk: the rows and trace rows recorded, then the scores so far.
/// Allocates nothing.
/// The run's relay margins and trips in the feed's engine-free form.
inline LiveProtection live_protection(const OutcomeRecord& o) {
  LiveProtection p;
  for (const TripMargin& m : o.margins) {
    p.margins.push_back({.device = m.device,
                         .element = m.element,
                         .unit = m.unit,
                         .scored = m.scored,
                         .margin = m.margin,
                         .tripped = m.tripped,
                         .tie = m.tie,
                         .t_s = m.t_s});
  }
  for (const TripRecord& t : o.trips) {
    p.trips.push_back({.device = t.device,
                       .elements = t.elements,
                       .t_s = t.t_s,
                       .after_the_run = t.after_the_run});
  }
  return p;
}

template <class Sim>
void publish_live_chunk(const Sim& sim, LiveFeed& feed) {
  std::array<std::size_t, LiveFeed::kMaxTraces> trace_rows{};
  std::size_t traces = 0;
  if constexpr (std::is_same_v<Sim, emt::Simulator>) {
    traces = feed.layout()->traces.size();
    sim.live_trace_rows(std::span(trace_rows).first(traces));
  }
  feed.publish_counts(sim.result().rows(), std::span(trace_rows).first(traces));
  LiveScores& scores = feed.scores().back();
  sim.scores_into(scores);
  feed.scores().publish();
}

template <class Sim, class Clock = std::chrono::steady_clock>
io::OfflineTimes run_chunked(Sim& sim, ui::Progress& progress, LiveFeed* feed = nullptr,
                             const io::GridCase* gc = nullptr) {
  const rt::RunMemoryPlan plan = io::check_run_memory(io::offline_plan(sim));
  progress.phase.store(ui::Phase::Preparing);
  const auto t_start = Clock::now();
  if constexpr (std::is_same_v<Sim, emt::Simulator>) {
    if (feed != nullptr) {
      sim.set_live_trace(true);
    }
  }
  io::allocate_planned(plan, [&] { sim.prepare(); });
  const auto t_prepared = Clock::now();
  if (feed != nullptr) {
    publish_live_layout(sim, *feed, gc, progress.t_end_s.load());
    publish_live_chunk(sim, *feed);
  }

  const std::size_t total = sim.total_steps();
  progress.steps_total.store(total);
  progress.phase.store(ui::Phase::Running);
  std::size_t done = 0;
  std::size_t chunk = kFirstChunkSteps;
  while (done < total && !progress.cancel.load()) {
    const std::size_t n = std::min(chunk, total - done);
    const auto t0 = Clock::now();
    (void)sim.advance(n);
    const double took_s = std::chrono::duration<double>(Clock::now() - t0).count();
    done += n;
    if (feed != nullptr) {
      publish_live_chunk(sim, *feed);
    }
    progress.steps_done.store(done);
    chunk = ui::next_chunk(n, took_s, kChunkTargetS, total - done);
  }
  const auto t_done = Clock::now();
  if (feed != nullptr) {
    std::vector<double> bounds;
    for (const SpecificationScore& score : sim.scores()) {
      bounds.push_back(score.bound_estimate);
    }
    feed->publish_bounds(std::move(bounds));
    // outcome() is the ended run's record; a cancelled run has none.
    if (done == total) {
      feed->publish_protection(live_protection(sim.outcome()));
    }
  }
  progress.phase.store(ui::Phase::Done);
  return {.prepare_wall_s = std::chrono::duration<double>(t_prepared - t_start).count(),
          .loop_wall_s = std::chrono::duration<double>(t_done - t_prepared).count()};
}

}  // namespace dommel::cli
