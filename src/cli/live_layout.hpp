#pragma once
// The live feed's fixed part for one run (include/dommel/live_feed.hpp): the
// recorded columns, the monitors' traces, each specification with its bands
// and the source of its constants, each formula's label, and the case's
// events as time-axis marks. Built once after prepare(), off the time loop.
#include "dommel/io/grid_case.hpp"
#include "dommel/live_feed.hpp"
#include "dommel/result.hpp"

#include <span>
#include <string>
#include <vector>

namespace dommel::cli {

/// The bands a plot draws for `p`: an envelope's under and over levels with their durations, a
/// frequency band's two limits; none for the other templates.
[[nodiscard]] std::vector<LiveBand> bands_of(const stl::Params& p);
/// Where `p`'s constants come from: "case file" when the case sets any,
/// else the citation of its template's defaults with "template defaults".
[[nodiscard]] std::string constants_source(const stl::Params& p);
/// The case's events and perturbation windows as time-axis marks.
[[nodiscard]] std::vector<LiveMark> marks_of(const io::GridCase& gc);

/// What the full-screen view shows of `gc` before it runs: its
/// specifications (no formulas, no scores), bands, constants' sources,
/// events and end time, no columns (allocates; once per selected case).
[[nodiscard]] LiveLayout preview_layout(const io::GridCase& gc);
/// The specifications and formulas of `scores` (a prepared run's), with the
/// bands and sources of `gc`'s records in the same order (none without a
/// case).
void add_specifications(LiveLayout& layout, std::span<const SpecificationScore> scores,
                        const io::GridCase* gc);
/// `result`'s columns: the time column and each probe, by pointer into the
/// storage sized at prepare().
void add_columns(LiveLayout& layout, const Result& result);

}  // namespace dommel::cli
