#include "dommel/io/pipeline.hpp"

#include "dommel/build/tile.hpp"
#include "dommel/cyber/params.hpp"
#include "dommel/errors.hpp"
#include "dommel/protection/params.hpp"
#include "dommel/stl/params.hpp"

#include "cyber/injector.hpp"
#include "emt/grid_time.hpp"

#include <cstddef>
#include <cstdint>
#include <format>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

namespace dommel::io {

namespace {

/// solve_grid_case and build_grid_case would ignore a [tiling] table.
void require_untiled(const GridCase& gc, std::string_view step) {
  if (gc.tiling) {
    throw Error("io::" + std::string(step) +
                ": the case has a [tiling] table; apply io::apply_tiling first");
  }
}

/// The run's faults as the specifications need them: each bus_fault event's
/// onset and clearing time.
std::vector<stl::Fault> faults_of(const GridCase& gc) {
  std::vector<stl::Fault> out;
  for (const build::Event& e : gc.build.events) {
    if (const auto* f = std::get_if<build::BusFault>(&e)) {
      out.push_back({.t_on_s = f->t, .t_off_s = f->t + f->duration});
    }
  }
  return out;
}

/// `gc`'s perturbations, specifications and relays on `sim` in file order,
/// then the paired flag of a `Paired` run of length `t_end_s`; before the
/// probes, which may name the perturbations. A specification or a relay
/// never pairs a run: make_simulator gives the EMT run the common grid
/// apart.
template <class Sim>
void add_records(Sim& sim, const GridCase& gc, Pairing pairing, double t_end_s) {
  for (const cyber::Params& p : gc.perturbations) {
    sim.add_perturbation(p);
  }
  const std::vector<stl::Fault> faults = faults_of(gc);
  for (stl::Params p : gc.specifications) {
    p.faults = faults;
    sim.add_specification(std::move(p));
  }
  for (protection::RelayParams r : gc.relays) {
    r.faults = faults;
    sim.add_relay(std::move(r));
  }
  if (pairing == Pairing::Paired) {
    sim.set_paired_run(paired_step(gc, t_end_s));
  }
}

}  // namespace

double paired_step(const GridCase& gc, double t_end_s) {
  if (!gc.rms) {
    throw NetlistError(
        (gc.simulation_origin.empty() ? std::string() : gc.simulation_origin + ": ") +
        "a paired run needs an [rms] table beside this [simulation] table: its dt is the "
        "common step H of both halves");
  }
  const double h_s = gc.rms->dt_s;
  if (gc.perturbations.empty()) {
    return h_s;
  }
  const std::string at = cyber::origin_prefix(gc.perturbations.front());
  const double dt_s = gc.options.dt;
  const std::size_t n_emt = emt::detail::step_count(t_end_s, dt_s);
  const std::size_t n_rms = emt::detail::step_count(t_end_s, h_s);
  std::int64_t m = 0;
  try {
    m = cyber::make_grid(dt_s, n_emt, h_s).m;
  } catch (const NetlistError& e) {
    throw NetlistError(at + e.what());
  }
  if (!emt::detail::steps_on_grid(n_emt, static_cast<std::size_t>(m), t_end_s, h_s)) {
    throw NetlistError(std::format(
        "{}perturbations: the two halves of a paired run end on different common steps: t_end "
        "= {} s is {} steps of the EMT step {} s and {} of H = {} s, and {} is not M = {} times "
        "{}; put t_end on the H grid",
        at, t_end_s, n_emt, dt_s, n_rms, h_s, n_emt, m, n_rms));
  }
  return h_s;
}

GridCase apply_tiling(GridCase gc) {
  if (!gc.tiling) {
    return gc;
  }
  if (gc.case_state_max_mismatch_pu) {
    throw Error(
        "apply_tiling: a case whose operating point is its stored state (operating_point = "
        "\"case\") cannot be tiled: the tiles need a solved power flow");
  }
  const pf::Solution base = pf::solve(gc.network, gc.power_flow);
  build::Tiled tiled =
      build::tile(gc.network, gc.dynamics ? &*gc.dynamics : nullptr, *gc.tiling, base);
  gc.network = std::move(tiled.network);
  gc.dynamics = std::move(tiled.dynamics);
  gc.applied_tiling = gc.tiling;
  gc.tiling.reset();
  return gc;
}

SolvedCase solve_grid_case(const GridCase& gc) {
  require_untiled(gc, "solve_grid_case");
  if (gc.case_state_max_mismatch_pu) {
    pf::Solution sol = pf::case_state(gc.network);
    if (sol.max_mismatch > *gc.case_state_max_mismatch_pu) {
      throw SolverError(std::format(
          "case state: the stored operating point leaves a mismatch of {:.6e} pu, above the case's "
          "max_mismatch_pu {:.6e}",
          sol.max_mismatch, *gc.case_state_max_mismatch_pu));
    }
    if (gc.case_state_print) {
      sol.residual_bound_pu = pf::case_state_bounds(gc.network, *gc.case_state_print);
    }
    return {.solved = gc.network, .solution = std::move(sol)};
  }
  pf::Solution sol = pf::solve(gc.network, gc.power_flow);
  grid::Case solved = pf::with_solution(gc.network, sol);
  return {.solved = std::move(solved), .solution = std::move(sol)};
}

PreparedCase build_grid_case(const GridCase& gc, SolvedCase solved) {
  require_untiled(gc, "build_grid_case");
  build::Built built =
      gc.dynamics ? build::three_phase(solved.solved, solved.solution, *gc.dynamics, gc.build)
                  : build::three_phase(solved.solved, solved.solution, gc.build);
  return {.solved = std::move(solved.solved),
          .solution = std::move(solved.solution),
          .built = std::move(built)};
}

PreparedCase prepare_grid_case(const GridCase& gc) {
  if (gc.tiling) {
    const GridCase tiled = apply_tiling(gc);
    return build_grid_case(tiled, solve_grid_case(tiled));
  }
  return build_grid_case(gc, solve_grid_case(gc));
}

emt::Simulator make_simulator(const PreparedCase& p, const GridCase& gc,
                              const emt::Options& options, Pairing pairing) {
  emt::Simulator sim(p.built.netlist, options);
  sim.set_bus_bases(p.built.bus_base_peak_v);
  add_records(sim, gc, pairing, options.t_end);
  if ((!gc.specifications.empty() || !gc.relays.empty()) && pairing == Pairing::Single) {
    // The common grid of the monitors and the relays only: the
    // perturbations keep snapping on dt, so a specification changes no
    // waveform. The reader
    // requires [rms] beside a specification or a relay.
    if (!gc.rms) {
      throw NetlistError(gc.simulation_origin +
                         ": the specifications and relays need an [rms] table: its dt is their "
                         "common grid");
    }
    sim.set_monitor_step(gc.rms->dt_s);
  }
  for (const auto& probe : gc.probes) {
    sim.probe(probe);
  }
  sim.set_steady_state(gc.network.f_hz);
  return sim;
}

rms::Simulator make_rms_simulator(const SolvedCase& s, const GridCase& gc,
                                  const rms::Options& options, Pairing pairing) {
  require_untiled(gc, "make_rms_simulator");
  rms::Simulator sim(s.solved, s.solution, gc.dynamics ? &*gc.dynamics : nullptr, gc.build,
                     options);
  add_records(sim, gc, pairing, options.t_end_s);
  for (const auto& probe : gc.probes) {
    sim.probe(probe);
  }
  return sim;
}

}  // namespace dommel::io
