#pragma once

// The onset rule, in a header of its own so that
// its two callers, the injector (src/cyber/injector.cpp) and a search's
// adapter, include it without the injector's wide header. The definition is in
// injector.cpp, beside the Injector that applies it.

#include <optional>
#include <string>

namespace dommel::cyber {

struct Params;
struct Grid;

/// The onset rule, in one statement: the onset t0 snaps to step k_on =
/// round(t0 / G) of the snapping grid (the engines' snap_step) and acts on
/// no solve when M k_on >= n_steps. The rule's text (refuse()'s `rule`,
/// without the record's prefix) when it does, nothing otherwise. The
/// Injector applies it at construction; the search's adapter applies it on
/// the common grid before any run, so a point
/// the injector would refuse is never proposed. `p.t0_s` finite, at least 0
/// and within the exactness bound of the grid index,
/// which the Injector checks first.
[[nodiscard]] std::optional<std::string> onset_refusal(const Params& p, const Grid& g);

}  // namespace dommel::cyber
