#pragma once

// Result files of real-time runs:
// the run manifest, the latency histograms, the trace and worst-solve
// lists, and the controller delay histograms. Every writer is deterministic:
// fixed number formatting, no locale, LF line endings, no timestamps.
// Errors: a malformed file is NetlistError "<file>:<line>: <reason>"; a file
// that cannot be written is Error.

#include "dommel/build/tile.hpp"
#include "dommel/rt/config.hpp"

#include "rt/histogram.hpp"
#include "rt/latency.hpp"
#include "rt/memory.hpp"
#include "rt/run_summary.hpp"

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <istream>
#include <map>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::io {

/// What one external's link did in a run.
struct ExternalOutcome {
  /// The config hash its controller reported
  /// (rt::Session::controller_config_hashes), 0 when it reported none.
  std::uint64_t controller_config_hash = 0;
  /// Replies with no delay sample and requests with no reply
  /// (rt::IoThread::unmatched, unanswered); 0 for a loopback link, whose
  /// rings lose nothing.
  std::uint64_t unmatched = 0;
  std::uint64_t unanswered = 0;
  /// UDP: the receive buffer Dommel asked for and the system granted
  /// (rt::Session::receive_buffers); both 0 for shm and loopback links.
  std::uint64_t receive_buffer_requested_bytes = 0;
  std::uint64_t receive_buffer_granted_bytes = 0;
};

/// What a run records about itself (research integrity 3). `system` and
/// `build` hold strings; "unavailable" marks a fact the machine does not
/// expose, never a guessed value.
struct RunManifest {
  std::string label;
  std::string load;
  std::string case_path;
  std::uint64_t config_hash = 0;
  /// The files config_hash covers, in order, as paths relative to the case
  /// file's directory (config_file_names); at least the case file.
  std::vector<std::string> config_files;
  /// Per external, by name; empty for a run without controllers.
  std::map<std::string, ExternalOutcome> externals;
  double dt_s = 0.0;
  /// Seconds of the run before its first recorded solve: 0 for Dommel's runs,
  /// which record from solve 1; a DPsim rerun records the solves of its
  /// settling window under a label of their own.
  double settle_s = 0.0;
  /// The solver that ran (Simulator::backend_name: "eigen" or "klu") and
  /// whether CDA was on: both decide the run's bytes.
  std::string backend;
  bool cda = true;
  /// The event step under cda (emt::event_step_name). A manifest written
  /// before the event step was an option has none; every such run took the
  /// CDA pair, and the reader gives "cda_pair".
  std::string event_step = "four_stage";
  /// The waveform stride (Simulator::record_every): 0 = the initial row
  /// only, N >= 1 every Nth step.
  std::uint64_t record_every = 1;
  std::uint64_t steps = 0;
  /// Present iff summary.mode is Paced.
  std::optional<rt::PacedConfig> paced;
  /// The locked-memory plan, next to the measured
  /// summary.locked_kib. Present iff summary.mode is Paced.
  std::optional<rt::LockedMemoryPlan> memory;
  /// The tiling the run's case was built with (GridCase::applied_tiling),
  /// written as a [tiling] table; absent for an untiled case.
  std::optional<build::TileSpec> tiling;
  rt::RunSummary summary;
  /// How the run stopped when a SolverError ended it (rt::Session::aborted);
  /// absent for a run that completed.
  std::optional<rt::RunAbort> abort;
  std::map<std::string, std::string> system;
  std::map<std::string, std::string> build;
};

inline constexpr std::uint64_t kFnvOffset = 0xcbf29ce484222325ULL;

/// FNV-1a, 64 bit, continuing from `state` (Fowler, Noll and Vo; offset
/// basis and prime as published at isthe.com/chongo/tech/comp/fnv). A change
/// detector for a config, not a cryptographic hash.
[[nodiscard]] std::uint64_t fnv1a64(std::span<const std::byte> bytes,
                                    std::uint64_t state = kFnvOffset) noexcept;

/// FNV-1a (64 bit) over, for each file in order, its length as 8 bytes
/// little-endian and then its bytes. The length frames the files: without it
/// the pair ("ab", "c") and ("a", "bc") would hash alike. Paths are not
/// hashed: the same text under another name is the same config. Error when a
/// file cannot be read.
[[nodiscard]] std::uint64_t config_hash(std::span<const std::filesystem::path> files);

/// `files` as generic-format paths relative to `base_dir`, the form a
/// manifest's config_files holds, so the hash can be recomputed from it.
/// Both sides are made absolute first (relative paths against the working
/// directory; an empty `base_dir` is the working directory), so a file
/// outside the case directory, absolute or not, gets a relative name that
/// climbs out of it ("../../data/39bus.raw"). Error when a path has no
/// relative form to `base_dir` (different roots: Windows drives).
[[nodiscard]] std::vector<std::string> config_file_names(
    std::span<const std::filesystem::path> files, const std::filesystem::path& base_dir);

/// The [system] table: the floor manifest's keys host
/// (uname's node name), kernel,
/// kernel_version, cmdline, cpu_model, core_id, cpu_max_khz, governor,
/// clocksource, smt, isolated, nohz_full, rt_runtime_us, rt_period_us,
/// rlimit_rtprio, rlimit_memlock_kib, for solve CPU `cpu`. Values are the
/// file's text with trailing whitespace removed; "unavailable" for a file
/// the machine does not have. With no solve CPU (std::nullopt: a lockstep
/// run) governor, cpu_max_khz and core_id are "unpinned". Linux only;
/// elsewhere every other value is "unavailable". Error when a file that
/// exists cannot be read, or the RT-throttle files (read_rt_throttle_facts)
/// cannot.
[[nodiscard]] std::map<std::string, std::string> collect_system_facts(std::optional<int> cpu);

/// The first "model name" value of a /proc/cpuinfo stream; "unavailable"
/// when there is none (ARM kernels do not print one). Error when the stream
/// fails before the end. Read as a stream, not through read_text_file:
/// cpuinfo grows with the CPU count and passes kMaxTextFileBytes on a large
/// machine.
[[nodiscard]] std::string parse_cpu_model(std::istream& cpuinfo);

/// parse_cpu_model of the file `path`; "unavailable" when the file does not
/// exist, Error when it exists and cannot be opened or read.
[[nodiscard]] std::string read_cpu_model(const std::filesystem::path& path);

/// The [build] table, exactly these keys: git_sha, git_dirty ("true", "false"
/// or "unknown"), compiler, build_type, eigen, suitesparse ("unavailable"
/// without KLU), tomlplusplus, klu, sanitize, tsan ("true" or "false") and
/// cxx_flags (CMAKE_CXX_FLAGS and the build type's flags as configured).
[[nodiscard]] std::map<std::string, std::string> build_facts();

/// `<prefix>.manifest.toml`: tables [run] (label, load, case, config_hash as
/// "0x" and 16 hex digits, config_files, dt_s, settle_s, backend, cda,
/// event_step, record_every, steps, mode),
/// [external.<name>] (controller_config_hash as "0x" and 16 hex digits,
/// unmatched, unanswered, receive_buffer_requested_bytes,
/// receive_buffer_granted_bytes; [external] present and empty without
/// controllers), [paced] (the rt::PacedConfig
/// keys; paced runs only; allow_unthrottled_cpu only when set), [memory]
/// (the rt::LockedMemoryPlan parts as vmsize_bytes, recorder_bytes,
/// result_bytes, ring_bytes and their total_bytes; paced runs only), [outcome]
/// (status "completed" or "aborted"; the rt::RunSummary counters;
/// compute_misses, max_backlog_ns and locked_kib for a paced run only, and
/// end_offset_ns for a paced run that completed; for an aborted run its
/// error and, when a miss ended it, miss ("compute" or "interface"),
/// miss_solve and miss_t_s), [system] and [build]. [system] and [build]
/// must hold exactly the keys of collect_system_facts and build_facts. Error
/// when they do not, when [paced] or [memory] and the mode disagree, dt_s is not finite
/// and positive, settle_s is not finite and >= 0, config_files is empty, a counter exceeds the TOML
/// integer range, or the file cannot be written.
void write_manifest(const std::filesystem::path& path, const RunManifest& m);

/// Reads a manifest; every key is required and an unknown key is an error.
/// NetlistError for the same faults, for a config_hash that is not 0x and
/// 16 lowercase hex digits, and for a [memory] total_bytes that is not the
/// sum of its parts.
[[nodiscard]] RunManifest read_manifest(const std::filesystem::path& path);

struct NamedHistogram {
  std::string_view quantity;
  const rt::Histogram* histogram;
};

/// Header `quantity,ns,count`; per histogram one row per nonempty 1 ns bin
/// in ascending order, then `<q>,overflow,<n>`, `<q>,negative,<n>` and
/// `<q>,max,<ns>`.
void write_histograms(const std::filesystem::path& path,
                      std::span<const NamedHistogram> histograms);

/// Reads that format back, one histogram per name in `quantities`. Errors
/// name the line: another header, a row of other than three fields, an
/// unlisted quantity, a field that is not an integer, a bin outside
/// [0, Histogram::kRangeNs) or not above the previous one, a repeated
/// overflow, negative or max row, a quantity without its max row, and a max
/// that is not the largest bin (no overflow) or below Histogram::kRangeNs
/// (overflow samples).
[[nodiscard]] std::vector<rt::Histogram> read_histograms(
    const std::filesystem::path& path, std::span<const std::string_view> quantities);

/// `<prefix>.hist.csv` (compute, wake, response), `<prefix>.trace.csv` and
/// `<prefix>.worst.csv`; the last two have the header
/// `solve,row,t_s,rule,flags,deadline_ns,start_ns,finish_ns` and t_s with 17
/// significant digits.
void write_latency(const std::filesystem::path& prefix, const rt::LatencyRecorder& rec);
[[nodiscard]] rt::LatencyHistograms read_latency_histograms(const std::filesystem::path& hist_csv);

struct DelayHistograms {
  rt::Histogram round_trip;
  rt::Histogram outbound;
  /// Replies that got no delay sample (rt::IoThread::unmatched).
  std::uint64_t unmatched = 0;
};

/// `<prefix>.io.<external>.hist.csv`: a controller's round trip and outbound
/// delays in the histogram format, then the row `replies,unmatched,<n>`:
/// the replies counted in neither histogram (a sequence never sent, a
/// duplicate, or one older than the I/O thread's send window).
void write_delays(const std::filesystem::path& path, const rt::Histogram& round_trip,
                  const rt::Histogram& outbound, std::uint64_t unmatched);
/// Reads that file; NetlistError naming the line for a histogram error (as
/// read_histograms) or a last row that is not `replies,unmatched,<n>`.
[[nodiscard]] DelayHistograms read_delays(const std::filesystem::path& path);

}  // namespace dommel::io
