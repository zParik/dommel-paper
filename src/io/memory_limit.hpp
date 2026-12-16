#pragma once

// How much memory this process may use, read from the operating system so
// that a run can refuse a memory plan it cannot hold instead of ending in
// std::bad_alloc or the OOM killer. The parsers are pure and tested on synthetic
// text; the readers are Linux only. The plan itself is pure
// (rt::RunMemoryPlan, src/rt/memory.hpp). Internal.

#include "rt/memory.hpp"

#include <chrono>
#include <cstdint>
#include <filesystem>
#include <new>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::io {

/// A limit on this process's memory [B] and where it was read.
struct MemoryLimit {
  std::uint64_t bytes = 0;
  /// "MemTotal (/proc/meminfo)" or "memory.max of cgroup <path> (<file>)".
  std::string source;
};

/// The "MemTotal:" value of a /proc/meminfo text [B] (proc(5): "MemTotal:
/// 32550588 kB"). Error naming the key when it is missing or not a size in
/// kB.
[[nodiscard]] std::uint64_t meminfo_total_bytes(std::string_view meminfo_text);

/// The cgroup v2 path of a /proc/self/cgroup text: the text after "0::" on
/// the line that starts with it (cgroups(7)). std::nullopt when there is no
/// such line (a cgroup v1 hierarchy only, whose memory.limit_in_bytes is
/// not read).
[[nodiscard]] std::optional<std::string> cgroup_v2_path(std::string_view proc_cgroup_text);

/// The directories of the cgroup at `path` (a cgroup_v2_path) under the
/// cgroup v2 mount `root`, from the cgroup's own up to `root` itself: where
/// a walk up the hierarchy reads its files. std::nullopt for a path with a
/// ".." component, which a process outside its cgroup namespace's root sees
/// (cgroup_namespaces(7)). Pure.
[[nodiscard]] std::optional<std::vector<std::filesystem::path>> cgroup_dirs(
    const std::filesystem::path& root, std::string_view path);

/// The value of a cgroup v2 memory.max file `text` [B]; std::nullopt for
/// "max" (no limit). Error naming `file` for anything else.
[[nodiscard]] std::optional<std::uint64_t> parse_memory_max(std::string_view text,
                                                            const std::filesystem::path& file);

#if defined(__linux__)
/// The smallest memory.max from the cgroup directory `root` / `path` up to
/// `root` itself, each one read where the file exists (the root of the
/// hierarchy has none; a container's namespace root has one). A parent's
/// limit bounds every cgroup below it (Documentation/admin-guide/
/// cgroup-v2.rst, "memory.max": the limit applies to the cgroup's usage,
/// which includes its descendants'), so the walk includes the ancestors
/// (cgroup_dirs). A path cgroup_dirs refuses (a cgroup outside this
/// namespace) reads `root` only.
/// std::nullopt when no directory on the way sets a limit. Error when a
/// file exists and cannot be read or parsed.
[[nodiscard]] std::optional<MemoryLimit> cgroup_memory_limit(const std::filesystem::path& root,
                                                             std::string_view path);
#endif

/// Linux: the smaller of MemTotal and this process's cgroup v2 limit
/// (cgroup_memory_limit("/sys/fs/cgroup", its path)). Elsewhere
/// std::nullopt: nothing is read, and an allocation that fails is reported
/// by the caller instead. Error when a file cannot be read.
[[nodiscard]] std::optional<MemoryLimit> memory_limit();

/// This process's resident set [B] (VmRSS of /proc/self/status) on Linux;
/// 0 elsewhere. Error when it cannot be read.
[[nodiscard]] std::uint64_t resident_bytes();

/// `plan` with resident_bytes() as its resident part, checked against
/// memory_limit() (rt::check_run_memory: Error naming the need, the parts,
/// the limit and the keys to change); where no limit is read, nothing is
/// checked. Returns the plan as checked. Every run calls it before it
/// allocates what the plan counts.
[[nodiscard]] rt::RunMemoryPlan check_run_memory(rt::RunMemoryPlan plan);

/// Runs `allocate`, the allocations `plan` covers; a std::bad_alloc from it
/// becomes rt::run_memory_error(plan) without a limit, so a platform where
/// memory_limit() reads nothing (or an allocation the kernel refuses
/// although the plan fit) still ends in the error that names the plan.
template <class F>
void allocate_planned(const rt::RunMemoryPlan& plan, F&& allocate) {
  try {
    std::forward<F>(allocate)();
  } catch (const std::bad_alloc&) {
    throw rt::run_memory_error(plan, std::nullopt, {});
  }
}

/// What an offline run of `sim` (an emt::Simulator or an rms::Simulator)
/// holds once prepared, before anything is allocated: its rows
/// (rt::result_bytes of sim.total_steps(), sim.record_every() and
/// sim.probe_count()) and, for an RMS run, the stator DC model's buffers
/// (rms::Simulator::stator_dc_bytes). Pure.
template <class Sim>
[[nodiscard]] rt::RunMemoryPlan offline_plan(const Sim& sim) {
  rt::RunMemoryPlan plan{
      .result_bytes = rt::result_bytes(sim.total_steps(), sim.record_every(), sim.probe_count())};
  if constexpr (requires { sim.stator_dc_bytes(); }) {
    plan.model_bytes = sim.stator_dc_bytes();
  }
  return plan;
}

/// The wall times [s] of an offline run's two phases.
struct OfflineTimes {
  double prepare_wall_s = 0.0;  ///< sim.prepare() alone.
  double loop_wall_s = 0.0;     ///< sim.advance(total_steps()) alone.
};

/// prepare() and every step of `sim`, leaving the rows in sim.result(): no
/// copy of them, unlike Simulator::run(). The plan (offline_plan) is
/// checked first and a plan above the memory limit is refused before
/// anything it counts is allocated, the one plan both engines' offline runs go through.
///
/// Returns the wall time of prepare() and of the time loop apart: the loop
/// timer starts when prepare() has returned and stops when advance() has,
/// so it holds the steps (and the row recording that advance() does) and
/// neither the plan check nor prepare() nor any writing of the CSV, which
/// the caller does after. Two clock reads, no allocation (the time loop
/// allocates nothing after prepare()). `Clock` is steady_clock; a test
/// substitutes a counting clock to pin which phase each interval holds.
template <class Sim, class Clock = std::chrono::steady_clock>
OfflineTimes run_offline(Sim& sim) {
  const rt::RunMemoryPlan plan = check_run_memory(offline_plan(sim));
  const auto t_start = Clock::now();
  allocate_planned(plan, [&] { sim.prepare(); });
  const auto t_prepared = Clock::now();
  (void)sim.advance(sim.total_steps());
  const auto t_done = Clock::now();
  return {.prepare_wall_s = std::chrono::duration<double>(t_prepared - t_start).count(),
          .loop_wall_s = std::chrono::duration<double>(t_done - t_prepared).count()};
}

}  // namespace dommel::io
