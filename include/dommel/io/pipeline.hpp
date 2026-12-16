#pragma once

#include "dommel/build/three_phase.hpp"
#include "dommel/emt/simulator.hpp"
#include "dommel/grid/case.hpp"
#include "dommel/io/grid_case.hpp"
#include "dommel/pf/power_flow.hpp"
#include "dommel/rms/simulator.hpp"

#include <cstdint>

namespace dommel::io {

/// A grid case after its power flow: `pf::solve` with the case's
/// `[power_flow]` options, then `pf::with_solution`.
struct SolvedCase {
  grid::Case solved;
  pf::Solution solution;
};

/// A grid case solved and built: `dommel run`'s pipeline (solve_grid_case,
/// then build_grid_case).
struct PreparedCase {
  grid::Case solved;
  pf::Solution solution;
  build::Built built;
};

/// `gc` with its `[tiling]` applied: the base network solved
/// (`pf::solve` with the case's options), `build::tile` on it, and the
/// tiled network and dynamics in place of the base ones, with no `[tiling]`
/// left. Events and probes are unchanged: they name
/// copy 0, whose numbers are the base's. Without `[tiling]`, `gc` itself.
/// Throws what pf::solve and build::tile throw.
[[nodiscard]] GridCase apply_tiling(GridCase gc);

/// Solves `gc`'s power flow. Throws what pf::solve throws, and `Error` for
/// a case with a `[tiling]` table (apply_tiling first). Split from the
/// build so a caller can report the solution before the build can fail.
[[nodiscard]] SolvedCase solve_grid_case(const GridCase& gc);

/// Builds `gc` from its solved state, with the case's dynamics when it names
/// them. Throws what build::three_phase throws, and `Error` for a case with
/// a `[tiling]` table (apply_tiling first).
[[nodiscard]] PreparedCase build_grid_case(const GridCase& gc, SolvedCase solved);

/// Solves and builds `gc` with its tiling applied:
/// build_grid_case(g, solve_grid_case(g)) for g = apply_tiling(gc).
[[nodiscard]] PreparedCase prepare_grid_case(const GridCase& gc);

/// How a run snaps the case's perturbations:
/// on its own step (`Single`, every run but a paired one), or as one half of
/// a paired EMT/RMS run on the common step of paired_step (`Paired`, set by
/// a harness that compares the two fidelities and by `dommel run --paired`).
enum class Pairing : std::uint8_t { Single, Paired };

/// The common step H of a paired EMT/RMS run of `gc` to `t_end_s`: the
/// case's [rms] dt. With perturbations the two halves must snap on one
/// grid, so H is an integer multiple M of the [simulation] dt
/// (cyber::make_grid's rule, naming both steps) and the EMT half's step
/// count is M times the RMS half's (t_end on the H grid, so both halves
/// refuse the same onsets), naming both counts:
/// `NetlistError` beginning with the first [[perturbation]]'s origin
/// otherwise. `NetlistError` for a case without an [rms] table, beginning
/// with its [simulation] table's origin (GridCase::simulation_origin).
[[nodiscard]] double paired_step(const GridCase& gc, double t_end_s);

/// A Simulator for `p` under `options`, with the bus bases of the build,
/// the case's perturbations (add_perturbation, in file order, then
/// set_paired_run(paired_step(gc, options.t_end)) for a `Paired` run), its
/// specifications (add_specification, each with the case's bus_fault
/// events as its faults, and for a `Single` run set_monitor_step with the
/// [rms] dt: a specification never pairs a run), its
/// [output] probes and the exact steady state at the case frequency: ready
/// for run() or a real-time session. prepare() refuses a perturbation with
/// a `NetlistError` that begins with the record's origin.
[[nodiscard]] emt::Simulator make_simulator(const PreparedCase& p, const GridCase& gc,
                                            const emt::Options& options,
                                            Pairing pairing = Pairing::Single);

/// An RMS Simulator for `s` under `options`: the
/// solved case with `gc`'s dynamics (when it names them) and builder
/// options (loads, events), its perturbations (as make_simulator adds them,
/// paired on paired_step(gc, options.t_end_s) for a `Paired` run) and the
/// case's [output] probes; ready for run(). A phasor run needs no
/// three-phase build, so it takes the solved case, not a PreparedCase.
/// Throws what rms::Simulator's constructor, add_perturbation and probe()
/// throw, and `Error` for a case with a `[tiling]` table (apply_tiling
/// first).
[[nodiscard]] rms::Simulator make_rms_simulator(const SolvedCase& s, const GridCase& gc,
                                                const rms::Options& options,
                                                Pairing pairing = Pairing::Single);

}  // namespace dommel::io
