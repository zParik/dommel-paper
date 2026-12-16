#pragma once

// The real-time part of `dommel run`:
// the options that override a grid case's [realtime] table, how
// they combine with it, and the session run with its result files.
// Internal to the CLI; tested directly.

#include "dommel/emt/simulator.hpp"
#include "dommel/io/grid_case.hpp"
#include "dommel/rt/config.hpp"

#include "io/replay_log.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <optional>
#include <ostream>
#include <span>
#include <string>
#include <string_view>

namespace dommel::cli::detail {

/// `--mode`: offline ignores a case's [realtime] table; lockstep and paced
/// select the run the table describes.
enum class RunMode : std::uint8_t { Offline, Lockstep, Paced };

/// The real-time options of `dommel run`; each is absent unless given.
struct RealtimeArgs {
  std::optional<RunMode> mode{};
  std::optional<rt::WaitStrategy> wait{};
  std::optional<rt::Scheduling> scheduling{};
  std::optional<int> priority{};
  std::optional<int> cpu{};
  std::optional<int> io_cpu{};
  std::optional<rt::MissPolicy> miss_policy{};
  std::optional<std::uint64_t> max_misses{};
  bool allow_unthrottled_cpu = false;
  /// Prefix of the result files (`<prefix>.manifest.toml`, and for a paced
  /// run `<prefix>.hist.csv`, `.trace.csv`, `.worst.csv`).
  std::optional<std::filesystem::path> latency_out{};
  /// Where the run writes its replay log (src/io/replay_log.hpp); a run
  /// without [[external]] controllers refuses it.
  std::optional<std::filesystem::path> replay_log{};
  std::optional<std::string> label{};
  std::optional<std::string> load{};
};

/// Every real-time option of `dommel run` by name: the valued ones in the
/// order of parse_realtime_option's table (a static_assert in
/// run_realtime.cpp keeps the two equal), then its one flag. What a caller
/// that refuses all of them (`--fidelity rms`) is tested against.
inline constexpr std::array<std::string_view, 13> kRealtimeOptionNames = {
    "--mode",  "--wait",   "--scheduling",           "--miss-policy", "--priority",
    "--cpu",   "--io-cpu", "--max-misses",           "--latency-out", "--replay-log",
    "--label", "--load",   "--allow-unthrottled-cpu"};

/// The first real-time option `args` holds (`--mode` first), or nothing:
/// what a usage error names when the case cannot take one.
[[nodiscard]] std::optional<std::string_view> first_realtime_option(const RealtimeArgs& args);

/// Exit status of a `dommel run` or `dommel replay` that completed, with
/// every output written, while a controller left requests unanswered: under
/// the hold policy a controller that stops answering does not fail a run
/// shorter than reply_timeout_s, so a script must still see the loss. Next
/// to 0 (clean), 1 (error) and 2 (usage error).
inline constexpr int kExitUnanswered = 3;

/// Writes `dommel: error: <message>` and the pointer to `dommel help`: the
/// CLI's usage-error report (exit code 2), shared by every subcommand.
void report_usage_error(std::ostream& err, std::string_view message);

enum class OptionResult : std::uint8_t { NotMine, Parsed, Invalid };

/// Parses the option at `args[i]` (and its value, advancing `i`) when it is a
/// real-time option: `--mode offline|lockstep|paced`, `--wait busy|sleep`,
/// `--scheduling normal|fifo`, `--priority N`, `--cpu N`, `--io-cpu N`,
/// `--miss-policy abort|catch_up|hold`, `--max-misses N`, `--allow-unthrottled-cpu`,
/// `--latency-out PREFIX`, `--replay-log FILE`, `--label TEXT`, `--load
/// TEXT`. NotMine for any other argument (`i` unchanged); Invalid after a
/// usage error on `err` for a missing or malformed value ("--wait must be
/// 'busy' or 'sleep', got 'x'").
OptionResult parse_realtime_option(std::span<const std::string_view> args, std::size_t& i,
                                   RealtimeArgs& out, std::ostream& err);

/// The [realtime] config a run of `gc` uses under `args`: std::nullopt for an
/// offline run (`--mode offline`, or no table and no `--mode`), else the
/// case's table with `--mode` and the paced overrides applied, validated by
/// rt::validate(cfg, gc.externals). `--scheduling normal` also sets priority 0 and clears
/// allow_unthrottled_cpu; `--scheduling fifo` takes `--priority`, else the
/// case's priority when the case is fifo. NetlistError for `--mode
/// lockstep|paced` without a table, `--mode paced` on a lockstep table, a
/// paced override or `--allow-unthrottled-cpu` on a run that is not paced,
/// `--scheduling fifo` with no priority to take, `--latency-out` on an
/// offline run, `--label`/`--load` without `--latency-out`, and an offline
/// run (`--mode offline`) of a case with [[external]] controllers.
[[nodiscard]] std::optional<rt::RealtimeConfig> effective_realtime(const io::GridCase& gc,
                                                                   const RealtimeArgs& args);

/// Runs `sim` (built with gc.options, not prepared) in an
/// rt::Session connected to `gc.externals`, recording `--replay-log` when
/// given (with the case's config hash); with `--latency-out` writes the
/// latency files (paced), one `<prefix>.io.<external>.hist.csv` per
/// controller over shm or udp, and the run manifest (every mode; label
/// "unlabelled" and load "unrecorded" unless given, so the manifest never
/// guesses; its config_files include the controllers' files). Unless `quiet`, prints the
/// run summary and, for a paced run, the compute and response quantiles to
/// `err`; then each controller's unanswered and unmatched counts, as a
/// `dommel: warning:` line when nonzero (also with `quiet`). Returns 0, or
/// kExitUnanswered when a controller left a request unanswered. Throws what
/// the session and the writers throw. While the session lives, SIGINT and
/// SIGTERM stop the run (StopSignals): a run that an Error ends, a stop
/// included, writes its result files before the error leaves; a signal
/// that came after the last solve leaves as StopRequested once every
/// output is written.
[[nodiscard]] int run_session(emt::Simulator& sim, const io::GridCase& gc,
                              const rt::RealtimeConfig& cfg, const RealtimeArgs& args,
                              std::ostream& err, bool quiet);

/// The run that replays a recorded run of `gc`: the
/// case's [realtime] table as lockstep (a replay has no clock) with no paced
/// settings. NetlistError "replay: the case has no [[external]] controllers
/// to replay" and for a case without a [realtime] table.
[[nodiscard]] rt::RealtimeConfig replay_config(const io::GridCase& gc);

/// The recorded run's options from its replay log's header: backend, CDA,
/// t_end and waveform stride replace those of `options` (a replay with
/// others gives other bytes). NetlistError for a backend
/// other than eigen and klu.
void apply_replay_options(const io::ReplayHeader& h, emt::Options& options);

/// Runs `sim` (built with the log's run options, apply_replay_options)
/// in a lockstep session
/// served by the replay log `log`; unless `quiet`, prints the run summary
/// to `err`; with `results.latency_out`, writes the manifest (the logged
/// controller hashes among it) and the delay files as dommel run does.
/// Prints the controllers' counts and returns 0 or kExitUnanswered as
/// run_session does, and handles SIGINT and SIGTERM as it does. Throws what
/// the session throws (a log that does not belong to the case among it).
[[nodiscard]] int replay_session(emt::Simulator& sim, const io::GridCase& gc,
                                 const std::filesystem::path& log, const RealtimeArgs& results,
                                 std::ostream& err, bool quiet);

/// `--expect-controller-hash <external>=0x<16 hex>`: a controller config
/// hash the user expects the log to record for an external.
struct ExpectedHash {
  std::string external;
  std::uint64_t hash = 0;
};

/// `<external>=0x` and 16 lowercase hex digits, or nothing.
[[nodiscard]] std::optional<ExpectedHash> parse_expected_hash(std::string_view text);

/// The log's controller hashes are provenance (a replay runs no controller):
/// a replay refuses only against a hash the user expects. NetlistError for
/// an external the log does not have and for a hash that differs.
void check_expected_hashes(const io::ReplayHeader& h, std::span<const ExpectedHash> expected);

}  // namespace dommel::cli::detail
