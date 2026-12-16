#pragma once

// The [simulation] table of a case file (emt::Options), shared by the plain
// case reader (toml_netlist.cpp) and the grid case reader
// (grid_case_toml.cpp). Internal.

#include "dommel/emt/backend.hpp"
#include "dommel/emt/simulator.hpp"

#include "io/toml_fields.hpp"
#include "util/finite_checks.hpp"
#include "util/worker_pool.hpp"
#include <toml++/toml.hpp>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <string_view>

namespace dommel::io::detail {

/// `backend`: "auto" (the default), "eigen" or "klu".
inline emt::Backend read_backend(Fields& f, const toml::table& sim, std::string_view source_name) {
  const std::string s = f.string("backend", "auto");
  if (s == "auto") {
    return emt::Backend::Auto;
  }
  if (s == "eigen") {
    return emt::Backend::Eigen;
  }
  if (s == "klu") {
    return emt::Backend::Klu;
  }
  // Only reachable when "backend" was present with an unrecognised value, so
  // the key is guaranteed to exist.
  fail(*sim.get("backend"), source_name,
       R"(simulation: 'backend' must be one of "auto", "eigen", "klu", got ")" + s + "\"");
}

/// `refine`: "off" (the default), "auto" or
/// "fixed".
inline emt::Refine read_refine(Fields& f, const toml::table& sim, std::string_view source_name) {
  const std::string s = f.string("refine", "off");
  if (s == "off") {
    return emt::Refine::Off;
  }
  if (s == "auto") {
    return emt::Refine::Auto;
  }
  if (s == "fixed") {
    return emt::Refine::Fixed;
  }
  fail(*sim.get("refine"), source_name,
       R"(simulation: 'refine' must be one of "off", "auto", "fixed", got ")" + s + "\"");
}

/// `refine_ratio` and `refine_window_s`:
/// both required with refine = "fixed" and refused without it. Their values
/// are prepare()'s to check, where the API's caller meets the same rule.
inline void read_fixed_refine(Fields& f, const toml::table& sim, std::string_view source_name,
                              emt::Options& options) {
  const bool fixed = options.refine == emt::Refine::Fixed;
  for (const char* key : {"refine_ratio", "refine_window_s"}) {
    if (sim.contains(key) && !fixed) {
      fail(*sim.get(key), source_name,
           std::string("simulation: '") + key + R"(' is refine = "fixed"'s; set refine = "fixed")");
    }
    if (!sim.contains(key) && fixed) {
      fail(*sim.get("refine"), source_name,
           std::string(R"(simulation: refine = "fixed" needs ')") + key + "'");
    }
  }
  if (!fixed) {
    return;
  }
  const std::uint64_t ratio = f.count("refine_ratio");
  if (ratio > emt::kMaxRefineRatio) {
    fail(*sim.get("refine_ratio"), source_name,
         "simulation: 'refine_ratio' must be a power of two from 1 to " +
             std::to_string(emt::kMaxRefineRatio) + ", got " + std::to_string(ratio));
  }
  options.refine_ratio = static_cast<unsigned>(ratio);
  options.refine_window_s = f.number("refine_window_s");
}

/// `event_step`: "four_stage" (the default) or "cda_pair".
inline emt::EventStep read_event_step(Fields& f, const toml::table& sim,
                                      std::string_view source_name) {
  const std::string s = f.string("event_step", "four_stage");
  if (s == "four_stage") {
    return emt::EventStep::FourStage;
  }
  if (s == "cda_pair") {
    return emt::EventStep::CdaPair;
  }
  fail(*sim.get("event_step"), source_name,
       R"(simulation: 'event_step' must be one of "four_stage", "cda_pair", got ")" + s + "\"");
}

/// `prewarp`: "off" or "exact"; the
/// default is "off", and "exact" when refine is "auto" or "fixed", which need it: a
/// window's change of step jumps each unprewarped companion's reactance at
/// w0 by (w0 h)^2 (1 - 1/r^2) / 12 and leaves that jump in every lossless
/// mode. An explicit "off" beside a refined run is refused.
inline emt::Prewarp read_prewarp(Fields& f, const toml::table& sim, std::string_view source_name,
                                 emt::Refine refine) {
  const bool refined = refine != emt::Refine::Off;
  const std::string s = f.string("prewarp", refined ? "exact" : "off");
  if (s == "off" && refined) {
    fail(
        *sim.get("prewarp"), source_name,
        "simulation: refine = \"" + std::string(emt::refine_name(refine)) +
            R"(" needs prewarp = "exact": a window's change of step would jump every companion's  )"
            R"(reactance at w0; drop the key or set "exact")");
  }
  if (s == "off") {
    return emt::Prewarp::Off;
  }
  if (s == "exact") {
    return emt::Prewarp::Exact;
  }
  fail(*sim.get("prewarp"), source_name,
       R"(simulation: 'prewarp' must be one of "off", "exact", got ")" + s + "\"");
}

// Every record_every a case can hold (a TOML integer, at most 2^63 - 1)
// fits Options::record_every on the supported (64-bit) platforms; a
// narrower size_t fails to compile here rather than needing a run-time
// range check that no supported build can reach.
static_assert(sizeof(std::size_t) >= sizeof(std::uint64_t));

/// A [simulation] table: the run options, whether it set record_every (a
/// paced run must: it has no default), and its steady_state_hz if given.
struct SimulationTable {
  emt::Options options;
  bool record_every_given = false;
  std::optional<double> steady_state_hz;
};

/// `steady_state_hz` (absent: none): the frequency of the exact
/// steady-state start, Simulator::set_steady_state(). Checked here against
/// that function's own bound (finite and in (0, 1/(2 dt)): tan(w dt / 2)
/// must be finite) so the error names the file and line.
inline std::optional<double> read_steady_state_hz(Fields& f, const toml::table& sim,
                                                  std::string_view source_name, double dt_s) {
  const std::optional<double> f_hz = f.number_opt("steady_state_hz");
  if (f_hz && (!util::is_positive_finite(*f_hz) || *f_hz * dt_s >= 0.5)) {
    fail(*sim.get("steady_state_hz"), source_name,
         "simulation: 'steady_state_hz' must be finite and in (0, 1/(2 dt)), got " +
             std::to_string(*f_hz));
  }
  return f_hz;
}

/// The keys of a [simulation] table `sim`: dt and t_end (required), backend
/// (default "auto"), cda (default true), event_step (default "four_stage"),
/// prewarp (default "off", "exact" under a refine other than "off"),
/// record_every (a count, default 1:
/// every step), refine (default "off"; refine_ratio and refine_window_s
/// with "fixed"), threads (1 to
/// util::WorkerPool::kMaxThreads, default 1) and steady_state_hz (optional;
/// the grid reader refuses it); any other key is an error.
inline SimulationTable read_simulation_table(const toml::table& sim, std::string_view source_name) {
  Fields f(sim, source_name, "simulation");
  SimulationTable out;
  out.options.dt = f.number("dt");
  out.options.t_end = f.number("t_end");
  out.options.backend = read_backend(f, sim, source_name);
  out.options.cda = f.boolean("cda", true);
  out.options.event_step = read_event_step(f, sim, source_name);
  out.options.refine = read_refine(f, sim, source_name);
  read_fixed_refine(f, sim, source_name, out.options);
  out.options.prewarp = read_prewarp(f, sim, source_name, out.options.refine);
  out.record_every_given = sim.contains("record_every");
  if (out.record_every_given) {
    out.options.record_every = static_cast<std::size_t>(f.count("record_every"));
  }
  out.steady_state_hz = read_steady_state_hz(f, sim, source_name, out.options.dt);
  if (sim.contains("threads")) {
    const std::uint64_t threads = f.count("threads");
    if (threads < 1 || threads > util::WorkerPool::kMaxThreads) {
      fail(*sim.get("threads"), source_name,
           "simulation: 'threads' must be in [1, " + std::to_string(util::WorkerPool::kMaxThreads) +
               "], got " + std::to_string(threads));
    }
    out.options.threads = static_cast<std::size_t>(threads);
  }
  f.finish();
  return out;
}

}  // namespace dommel::io::detail
