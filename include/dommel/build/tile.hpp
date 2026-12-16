#pragma once

#include "dommel/grid/case.hpp"
#include "dommel/grid/dynamics.hpp"
#include "dommel/pf/power_flow.hpp"

#include <array>
#include <optional>

namespace dommel::build {

// ParaEMT's tie rule (read as data from
// Lib_BW_CreateLargeCases.py at ParaEMT d79d735). Line numbers
// are that file's.

/// Cap on a tie's design flow, MW (`LinePmax`, :309).
inline constexpr double kTieFlowCapMw = 100.0;
/// A tie's design flow is at most this share of either end's generation
/// (`PG_From / 3`, `PG_To / 3`, :328).
inline constexpr double kTieGenerationShare = 1.0 / 3.0;
/// A tie's reactance over its resistance (`tempr = tempX / 10.0`, :338).
inline constexpr double kTieXOverR = 10.0;
/// A tie's total charging susceptance, pu (`chg = 1e-5`, :335).
inline constexpr double kTieChargingPu = 1e-5;
/// A tie reactance below this magnitude, pu, is replaced by
/// kTieFallbackXPu (:332-333).
inline constexpr double kTieMinXPu = 1e-5;
inline constexpr double kTieFallbackXPu = 0.05;

/// Which interface bus of a copy each `TileSpec::interface_buses` entry
/// is, in ParaEMT's order (`ItfcBus`, :209-212).
enum class Side : unsigned char { Up = 0, Right = 1, Down = 2, Left = 3 };

/// An r x c tiling of a base case: `rows` x `cols` copies, and the base
/// bus numbers of a copy's interface buses, indexed by `Side` (up, right,
/// down, left; the 39-bus case uses 37, 36, 32, 39).
struct TileSpec {
  int rows = 1;
  int cols = 1;
  std::array<int, 4> interface_buses{};

  friend bool operator==(const TileSpec&, const TileSpec&) = default;
};

/// A tiled case: the network and, when the base has them, the dynamics.
struct Tiled {
  grid::Case network;
  std::optional<grid::Dynamics> dynamics;
};

/// The checks of `spec` against `base` that need no solution: rows and cols
/// >= 1, and every interface bus in `base`, a PV or slack bus, with an
/// in-service generator. Throws `NetlistError` ("tiling: ...") as `tile`
/// does; `tile` runs them first.
void check_spec(const grid::Case& base, const TileSpec& spec);

/// Tiles `base` by `spec`, following the tiling rules.
///
/// A 1 x 1 tiling returns `base` and `*dynamics` unchanged. Otherwise copy n
/// = i cols + j (row i, column j) is `base` at its solved state
/// (`pf::with_solution(base, base_solution)`), every bus renumbered by n s,
/// s the smallest power of ten above the largest base bus number, every bus
/// name of a copy n > 0 suffixed "#n", and copy n > 0's slack bus made a PV
/// bus (its generators keep their solved output), so copy 0's slack is the
/// only one. Every dynamics record follows its bus. Copy (i, j)'s right
/// interface bus is tied to copy (i, j+1)'s left one, and its down bus to
/// copy (i+1, j)'s up bus, by a line (tap 1, id "tie") with x = V_f V_t
/// sin|theta_f - theta_t| / P*, P* = min(PG_f, PG_t) kTieGenerationShare
/// capped at kTieFlowCapMw, r = x / kTieXOverR and b = kTieChargingPu, all
/// from `base_solution` at the two base buses (PG: the solved generation
/// at the bus). The flow S_e = P_e + j Q_e that such a line carries out of
/// each end e at the base solution, without its charging, is compensated
/// at e: P_e > 0 adds to the bus's first in-service generator, P_e < 0
/// and Q_e < 0 add -P_e and -Q_e to a constant-power load with id "tie",
/// Q_e > 0 adds to the bus's fixed shunt susceptance. Every copy then
/// starts at the base solved state, which solves the tiled power flow.
///
/// `base_solution` must be `pf::solve(base, ...)`. Throws `NetlistError`
/// ("tiling: ...") when rows or cols < 1; when `base_solution` does not
/// match `base`'s buses and generators; when an interface bus is not in
/// `base`, is not a PV or slack bus, or has no in-service generator; when
/// a tie's P* is not positive or its two buses differ in base kV (ParaEMT's
/// transformer tie is not implemented); or when a renumbered bus would
/// exceed INT_MAX.
[[nodiscard]] Tiled tile(const grid::Case& base, const grid::Dynamics* dynamics,
                         const TileSpec& spec, const pf::Solution& base_solution);

}  // namespace dommel::build
