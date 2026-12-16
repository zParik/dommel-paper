#include "dommel/cli.hpp"

#include "dommel/compare.hpp"
#include "dommel/cyber/params.hpp"
#include "dommel/emt/simulator.hpp"
#include "dommel/emt/snapped_event.hpp"
#include "dommel/errors.hpp"
#include "dommel/io/grid_case.hpp"
#include "dommel/io/matpower.hpp"
#include "dommel/io/pipeline.hpp"
#include "dommel/io/psse_raw.hpp"
#include "dommel/io/toml.hpp"
#include "dommel/netlist.hpp"
#include "dommel/pf/power_flow.hpp"
#include "dommel/result.hpp"
#include "dommel/rms/simulator.hpp"
#include "dommel/stl/params.hpp"
#include "dommel/version.hpp"

#include "cli/chunked_run.hpp"
#include "cli/interface_report.hpp"
#include "cli/realtime.hpp"
#include "cli/rt_report.hpp"
#include "cli/ui_session.hpp"
#include "cyber/injector.hpp"
#include "emt/grid_time.hpp"
#include "io/capped_file.hpp"
#include "io/case_inventory.hpp"
#include "io/memory_limit.hpp"
#include "io/perturbation_toml.hpp"
#include "io/rt_results.hpp"
#include "rt/memory.hpp"
#include "ui/banner.hpp"
#include "ui/batch_run.hpp"
#include "ui/help.hpp"
#include "ui/show.hpp"
#include "ui/style.hpp"
#include "util/sha256.hpp"
#include "util/text.hpp"
#include "util/worker_pool.hpp"
#include <toml++/toml.hpp>

#include <algorithm>
#include <array>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <format>
#include <fstream>
#include <iostream>
#include <memory>
#include <numbers>
#include <optional>
#include <ranges>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::cli {

namespace {

constexpr std::string_view kUsage =
    "Usage: dommel <command> [options]\n"
    "\n"
    "Commands:\n"
    "  run <case.toml> [--out <file.csv>] [--backend auto|eigen|klu] [--no-cda]\n"
    "      [--event-step four_stage|cda_pair] [--prewarp off|exact]\n"
    "      [--t-end <seconds>] [--quiet]\n"
    "      [--mode offline|lockstep|paced] [--wait busy|sleep]\n"
    "      [--scheduling normal|fifo] [--priority N] [--cpu N] [--io-cpu N]\n"
    "      [--miss-policy abort|catch_up|hold] [--max-misses N]\n"
    "      [--allow-unthrottled-cpu] [--latency-out <prefix>]\n"
    "      [--label <text>] [--load <text>] [--replay-log <file.replay>]\n"
    "      [--tiling <rows>x<cols>] [--fidelity emt|rms] [--paired]\n"
    "      [--cover-pin <file>] [--no-klu-replay] [--time-damper] [--threads N]\n"
    "                    Run a simulation case and write its result as CSV. A\n"
    "                    case with a [case] table is a grid case: power flow,\n"
    "                    three-phase build (with dynamics and events) and\n"
    "                    simulation, probed from its [output] section; any\n"
    "                    other case is a plain element-list case.\n"
    "                    --t-end overrides the case's own simulation.t_end\n"
    "                    (for a quick run in tests). --event-step overrides\n"
    "                    the case's simulation.event_step, the damped step\n"
    "                    at an event, and\n"
    "                    --prewarp its simulation.prewarp;\n"
    "                    --fidelity rms refuses both. A grid case with a\n"
    "                    [realtime] table runs as that table says (lockstep or\n"
    "                    paced), exchanging signals with its [[external]]\n"
    "                    controllers; --mode offline ignores the table and is\n"
    "                    refused for a case with controllers, and the other\n"
    "                    real-time options override its paced settings.\n"
    "                    --latency-out writes <prefix>.manifest.toml, for a\n"
    "                    paced run <prefix>.hist.csv, .trace.csv and .worst.csv,\n"
    "                    and per shm or udp controller\n"
    "                    <prefix>.io.<external>.hist.csv; --label and --load\n"
    "                    are recorded in the manifest. --replay-log records\n"
    "                    every value the run took from its controllers, so\n"
    "                    the run can be replayed. --tiling sets the size of a\n"
    "                    case's [tiling] table; a case\n"
    "                    without one is refused, and so is --replay-log with\n"
    "                    it. --attacks <file> adds the [[perturbation]]\n"
    "                    records of a TOML file to a grid case's own (the\n"
    "                    names must be unique). --fidelity rms runs\n"
    "                    a grid case at RMS (phasor)\n"
    "                    fidelity with its [rms] table's step and the\n"
    "                    [simulation] table's t_end, backend, cda and\n"
    "                    record_every: the same\n"
    "                    probes, events and CSV; --no-cda, --backend, --t-end,\n"
    "                    --out and --quiet apply, and --mode offline sets a\n"
    "                    [realtime] table aside; the other real-time options\n"
    "                    and --tiling are refused, and so is a case without\n"
    "                    an [rms] table, with a [tiling] one, or with a\n"
    "                    [realtime] one and no --mode offline. --paired runs\n"
    "                    the case as one half of a paired EMT/RMS run: its\n"
    "                    [[perturbation]] windows snap on the [rms] table's\n"
    "                    step at either fidelity, which must then be an\n"
    "                    integer multiple of [simulation] dt with t_end on its\n"
    "                    grid; without it a run\n"
    "                    snaps them on its own step. Each perturbation gets a\n"
    "                    summary line with its window as snapped. A case's\n"
    "                    [[specification]] tables are scored on the [rms]\n"
    "                    step at either fidelity (an EMT run samples every\n"
    "                    M-th step and is not paired by it); the summary\n"
    "                    gives each constant in\n"
    "                    force with its tag and each robustness\n"
    ".\n"
    "                    --cover-pin names, one per line (empty lines\n"
    "                    skipped), the WECC inverters that run on the passive\n"
    "                    cover; every other WECC inverter keeps its explicit\n"
    "                    damper even where the certificate fails it\n"
    ". It keeps one damper\n"
    "                    set across runs at different steps; the interface\n"
    "                    line reads (pinned). An unknown or repeated name, an\n"
    "                    unreadable file and more names than the case has\n"
    "                    inverters are refused; --fidelity rms refuses it.\n"
    "                    --no-klu-replay solves each step with klu_solve\n"
    "                    instead of its fixed-schedule replay (the same bits),\n"
    "                    to measure the\n"
    "                    replay; the summary adds the line klu_replay: off.\n"
    "                    The Eigen backend and --fidelity rms refuse it.\n"
    "                    --time-damper times the inverters' damper work in\n"
    "                    every solve and the certificate at run-time events,\n"
    "                    reported as damper_step_wall_s and\n"
    "                    certificate_event_wall_s beside certificate_wall_s\n"
    "                    (two clock reads per inverter store and solve\n"
    "                    phase); --fidelity rms refuses it.\n"
    "                    --threads N runs the damper certificate's terminal\n"
    "                    solves on N threads (1 to 64; the same bits at any\n"
    "                    N); the summary adds the line threads: N.\n"
    "  replay <case.toml> --log <file.replay> [--out <file.csv>] [--quiet]\n"
    "      [--latency-out <prefix>] [--expect-controller-hash <external>=0x<hash>]\n"
    "                    Run a grid case in lockstep with its controllers\n"
    "                    replaced by the values a --replay-log run recorded,\n"
    "                    and write the CSV, which is the recorded run's (same\n"
    "                    rows). A log from another case, dt, length or set of\n"
    "                    controllers, or of a run that failed, is refused.\n"
    "                    --latency-out writes the replay's manifest, which\n"
    "                    carries the logged controller config hashes;\n"
    "                    --expect-controller-hash refuses a log whose hash for\n"
    "                    that external differs.\n"
    "  pf <case.m|case.raw|case.toml> [--out <bus.csv>]\n"
    "      [--tap-adjustment lock|adjust] [--[no-]enforce-q-limits]\n"
    "                    Solve power flow on a MATPOWER .m file, a PSS/E RAW\n"
    "                    .raw file, or a grid case.toml's own [case].network\n"
    "                    (with its [power_flow] options, which the flags\n"
    "                    override either way); print iteration count, max\n"
    "                    mismatch, every generator outside or held at its\n"
    "                    reactive limits and every tap control's outcome, and\n"
    "                    write the bus table (number, vm, va_deg, p_gen,\n"
    "                    q_gen) as CSV. A case with enabled tap controls needs\n"
    "                    --tap-adjustment. A grid case's [tiling] is applied.\n"
    "  tile <case.toml> --out-dir <dir> [--tiling <rows>x<cols>]\n"
    "                    Solve a grid case with its [tiling] applied (--tiling\n"
    "                    sets the size) and write it as CSV inventories in\n"
    "                    <dir>: case, buses, shunts, generators, branches,\n"
    "                    loads, and its dynamics records, for other tools to\n"
    "                    run the same case.\n"
    "  rt-report --seed <u64> --resamples <n> [--unfinished <label>=<n>]...\n"
    "      <prefix>...\n"
    "                    Print markdown tables of the paced runs whose result\n"
    "                    files `run --latency-out <prefix>` wrote, one row per\n"
    "                    label: compute and response quantiles with 95%\n"
    "                    bootstrap intervals over runs (seeded, <n> resamples,\n"
    "                    1 to 1000000),\n"
    "                    the zero-miss bounds per run and pooled, and the\n"
    "                    controller delays.\n"
    "                    An aborted run (status \"aborted\" in its manifest)\n"
    "                    is attempted, not finished; --unfinished counts a\n"
    "                    label's runs that wrote no result files. It holds\n"
    "                    about 32 MiB per run and 16 MiB per controller delay\n"
    "                    file, and refuses runs whose total is above the memory\n"
    "                    limit (MemTotal or the cgroup's memory.max).\n"
    "  compare <ours.csv> <ref.csv> --map <map.toml> [--window a:b]\n"
    "                    Compare two CSV recordings via a signal map; print a\n"
    "                    per-signal NRMSE/max-abs-error table, exit nonzero if\n"
    "  build-info        Print the build facts a run manifest records (commit,\n"
    "                    dirty flag, compiler, build type, dependencies), one\n"
    "                    key=value line each.\n"
    "  version           Print the Dommel version.\n"
    "  help              Print this message.\n";

using detail::report_usage_error;

void report_model_error(std::ostream& err, std::string_view message) {
  err << "dommel: error: " << message << '\n';
}

/// A shell reports a process that signal n ended as 128 + n (POSIX, "Exit
/// Status for Commands"); a run stopped by signal n exits the same way, its
/// outputs written.
constexpr int kExitSignalBase = 128;

/// Invokes `fn` (a subcommand's body, returning its exit code) inside the
/// try/catch every subcommand needs: `Error` (and any other `std::
/// exception`, since `Error` derives from it -- the two branches exist so an
/// unrelated third-party `std::exception` still reports cleanly if `Error`'s
/// hierarchy ever changes) reports `e.what()`, anything else reports
/// "unknown error"; both as a "dommel: error: ..." line on `err` and exit
/// code 1. A run stopped on request (StopRequested) is no error: "dommel:
/// run stopped by SIGINT" and kExitSignalBase + the signal's number.
/// Shared by run/pf/compare in place of repeating this catch at each call
/// site.
template <class Fn>
int run_reporting_errors(std::ostream& err, Fn&& fn) {
  try {
    return std::forward<Fn>(fn)();
  } catch (const StopRequested& e) {
    err << "dommel: " << e.what() << '\n';
    return kExitSignalBase + e.signal();
  } catch (const Error& e) {
    report_model_error(err, e.what());
    return 1;
  } catch (const std::exception& e) {
    report_model_error(err, e.what());
    return 1;
  } catch (...) {
    report_model_error(err, "unknown error");
    return 1;
  }
}

/// Whether `path` parses as TOML with a top-level `case` key: the marker
/// `read_grid_case`'s schema uses for a grid case (as opposed to a plain
/// element-list case). A parse error, or a file above its cap,
/// reports false, so the
/// element-list reader's own diagnostic is what surfaces (or, for a case
/// that turns out to need `[case]`, `read_grid_case`'s -- both give a more
/// specific error than this detector would).
bool is_grid_case(const std::filesystem::path& path) {
  try {
    return toml::parse(io::detail::read_capped(path, io::detail::kTomlFile), path.string())
        .contains("case");
  } catch (const toml::parse_error&) {
    return false;
  } catch (const NetlistError&) {
    return false;  // read_toml reports the same refusal (a file above its cap)
  }
}

std::optional<emt::Backend> parse_backend(std::string_view s) {
  if (s == "auto") {
    return emt::Backend::Auto;
  }
  if (s == "eigen") {
    return emt::Backend::Eigen;
  }
  if (s == "klu") {
    return emt::Backend::Klu;
  }
  return std::nullopt;
}

/// The size `--tiling <rows>x<cols>` sets.
struct TilingSize {
  int rows = 1;
  int cols = 1;
};

/// A positive int spelled with decimal digits only, the whole of `text`.
std::optional<int> positive_int(std::string_view text) {
  const std::optional<int> v = util::parse_whole<int>(text);
  if (!v || *v < 1 || text.starts_with('+')) {
    return std::nullopt;
  }
  return v;
}

/// The value of `--tiling`. Returns std::nullopt after reporting a usage
/// error.
std::optional<TilingSize> parse_tiling(std::string_view value, std::ostream& err) {
  const auto x = value.find('x');
  const std::optional<int> rows =
      x == std::string_view::npos ? std::nullopt : positive_int(value.substr(0, x));
  const std::optional<int> cols =
      x == std::string_view::npos ? std::nullopt : positive_int(value.substr(x + 1));
  if (!rows || !cols) {
    report_usage_error(
        err, "--tiling must be <rows>x<cols>, each at least 1, got '" + std::string(value) + "'");
    return std::nullopt;
  }
  return TilingSize{.rows = *rows, .cols = *cols};
}

/// `gc`'s [tiling] at the size `size` sets, when set. NetlistError when the
/// case has no [tiling] table.
void resize_tiling(const std::optional<TilingSize>& size, io::GridCase& gc) {
  if (!size) {
    return;
  }
  if (!gc.tiling) {
    throw NetlistError(
        "--tiling needs a [tiling] table in the case (the interface buses have no default)");
  }
  gc.tiling->rows = size->rows;
  gc.tiling->cols = size->cols;
}

/// `--fidelity`: the engine a grid case runs on.
enum class Fidelity : std::uint8_t { Emt, Rms };

/// The value of `--fidelity`. Returns std::nullopt after reporting a usage
/// error.
std::optional<Fidelity> parse_fidelity(std::string_view value, std::ostream& err) {
  if (value == "emt") {
    return Fidelity::Emt;
  }
  if (value == "rms") {
    return Fidelity::Rms;
  }
  report_usage_error(err, "unknown fidelity '" + std::string(value) + "' (emt or rms)");
  return std::nullopt;
}

/// Options parsed from the arguments that follow the `run` command.
struct RunArgs {
  std::string_view case_path;
  /// The pretty view of this run (null on plain output): the loop runs in
  /// chunks and publishes its progress, and `run` ends with a summary box.
  UiSession* session = nullptr;
  /// Where the loop publishes its progress and reads a cancel (the pretty
  /// view's, or the full-screen view's); null runs the loop in one call.
  ui::Progress* progress = nullptr;
  /// The full-screen view's live feed (null otherwise): the run publishes
  /// its rows, traces and scores after each chunk.
  LiveFeed* feed = nullptr;
  /// The `run` arguments as given, for the full-screen view's manifest.
  std::vector<std::string> raw_args;
  std::optional<std::filesystem::path> out_path;
  /// --attacks: a TOML file of [[perturbation]] records added to the case's.
  std::optional<std::filesystem::path> attacks_path;
  /// The full-screen view's attack records and fleet probes (null otherwise).
  const ObservedExtras* extras = nullptr;
  std::optional<emt::Backend> backend;
  bool no_cda = false;
  bool quiet = false;
  /// `--event-step`: overrides the case's Options::event_step (EMT only).
  std::optional<emt::EventStep> event_step;
  /// `--prewarp`: overrides the case's Options::prewarp (EMT only).
  std::optional<emt::Prewarp> prewarp;
  /// Overrides the case's own `[simulation].t_end` (a grid case) or
  /// `Options::t_end` (a plain case) when set (`--t-end`, for a quick run
  /// in tests).
  std::optional<double> t_end;
  /// The real-time options (grid cases only).
  detail::RealtimeArgs realtime;
  /// `--tiling`: the size of the case's [tiling] (grid cases only).
  std::optional<TilingSize> tiling;
  /// `--fidelity`: EMT unless given; RMS runs the case's [rms] options
  /// (grid cases only).
  Fidelity fidelity = Fidelity::Emt;
  /// `--paired`: the run is one half of a paired EMT/RMS run, whose
  /// perturbations snap on the case's [rms] dt (io::Pairing; grid cases
  /// only).
  bool paired = false;
  /// `--cover-pin`: a file naming, one per line, the WECC inverters that run
  /// on the passive cover; every other inverter keeps its explicit damper
  /// (Netlist::pin_wecc_ibr_cover; EMT only).
  std::optional<std::filesystem::path> cover_pin;
  /// `--no-klu-replay`: Options::klu_replay false (EMT only).
  bool no_klu_replay = false;
  /// `--time-damper`: Options::time_damper (EMT only).
  bool time_damper = false;
  /// `--threads`: overrides the case's Options::threads (EMT only).
  std::optional<std::size_t> threads;
};

/// The value of `--threads`: a count in [1, util::WorkerPool::kMaxThreads].
/// Returns std::nullopt after reporting a usage error.
std::optional<std::size_t> parse_threads(std::string_view value, std::ostream& err) {
  const std::optional<std::size_t> v = util::parse_whole<std::size_t>(value);
  if (!v || *v < 1 || *v > util::WorkerPool::kMaxThreads) {
    report_usage_error(err, std::format("--threads must be a count in [1, {}], got '{}'",
                                        util::WorkerPool::kMaxThreads, value));
    return std::nullopt;
  }
  return v;
}

/// The value of `--t-end`: a positive number. Returns std::nullopt after
/// reporting a usage error.
std::optional<double> parse_t_end(std::string_view value, std::ostream& err) {
  const std::optional<double> v = util::parse_whole<double>(value);
  if (!v || !(*v > 0.0)) {
    report_usage_error(err, "--t-end must be a positive number, got '" + std::string(value) + "'");
    return std::nullopt;
  }
  return v;
}

// std::span has no bounds-checked .at(); every index below is guarded by a
// preceding `i` (or `i + 1`) < args.size() check, mirroring circuit.hpp's
// add_value/inject and switch.cpp's restore_slot, NOLINT-exempted for the
// same reason.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
/// Stores `value` of the valued run option `option` (`--out`, `--backend`,
/// `--tiling`, `--fidelity`, `--cover-pin`, `--event-step`, `--prewarp` or
/// `--t-end`). Returns false after
/// reporting a usage error.
bool set_run_value(std::string_view option, std::string_view value, RunArgs& parsed,
                   std::ostream& err) {
  if (option == "--out") {
    parsed.out_path = std::filesystem::path(std::string(value));
    return true;
  }
  if (option == "--attacks") {
    parsed.attacks_path = std::filesystem::path(std::string(value));
    return true;
  }
  if (option == "--backend") {
    parsed.backend = parse_backend(value);
    if (!parsed.backend) {
      report_usage_error(err, "unknown backend '" + std::string(value) + "'");
    }
    return parsed.backend.has_value();
  }
  if (option == "--tiling") {
    parsed.tiling = parse_tiling(value, err);
    return parsed.tiling.has_value();
  }
  if (option == "--cover-pin") {
    parsed.cover_pin = std::filesystem::path(std::string(value));
    return true;
  }
  if (option == "--prewarp") {
    if (value == emt::prewarp_name(emt::Prewarp::Off)) {
      parsed.prewarp = emt::Prewarp::Off;
    } else if (value == emt::prewarp_name(emt::Prewarp::Exact)) {
      parsed.prewarp = emt::Prewarp::Exact;
    } else {
      report_usage_error(err, "--prewarp takes off or exact, got '" + std::string(value) + "'");
    }
    return parsed.prewarp.has_value();
  }
  if (option == "--event-step") {
    if (value == emt::event_step_name(emt::EventStep::FourStage)) {
      parsed.event_step = emt::EventStep::FourStage;
    } else if (value == emt::event_step_name(emt::EventStep::CdaPair)) {
      parsed.event_step = emt::EventStep::CdaPair;
    } else {
      report_usage_error(
          err, "--event-step takes four_stage or cda_pair, got '" + std::string(value) + "'");
    }
    return parsed.event_step.has_value();
  }
  if (option == "--fidelity") {
    const std::optional<Fidelity> fidelity = parse_fidelity(value, err);
    if (fidelity) {
      parsed.fidelity = *fidelity;
    }
    return fidelity.has_value();
  }
  if (option == "--threads") {
    parsed.threads = parse_threads(value, err);
    return parsed.threads.has_value();
  }
  parsed.t_end = parse_t_end(value, err);
  return parsed.t_end.has_value();
}

/// Applies the option at `args[i]` (and its value, advancing `i`) to
/// `parsed`. Returns false after reporting a usage error.
bool parse_run_option(std::span<const std::string_view> args, std::size_t& i, RunArgs& parsed,
                      std::ostream& err) {
  const std::string_view a = args[i];
  if (a == "--no-cda" || a == "--quiet") {
    (a == "--no-cda" ? parsed.no_cda : parsed.quiet) = true;
    return true;
  }
  if (a == "--paired") {
    parsed.paired = true;
    return true;
  }
  if (a == "--no-klu-replay" || a == "--time-damper") {
    (a == "--no-klu-replay" ? parsed.no_klu_replay : parsed.time_damper) = true;
    return true;
  }
  constexpr std::array<std::string_view, 10> kValued = {
      "--out",       "--backend",    "--t-end",   "--tiling",  "--fidelity",
      "--cover-pin", "--event-step", "--prewarp", "--attacks", "--threads"};
  if (std::ranges::find(kValued, a) == kValued.end()) {
    report_usage_error(err, "unknown option '" + std::string(a) + "'");
    return false;
  }
  if (i + 1 >= args.size()) {
    report_usage_error(err, std::string(a) + " requires an argument");
    return false;
  }
  return set_run_value(a, args[++i], parsed, err);
}

/// Parses the arguments after `run`. Returns std::nullopt and has already
/// reported a usage error on `err` if the arguments are invalid.
std::optional<RunArgs> parse_run_args(std::span<const std::string_view> args, std::ostream& err) {
  RunArgs parsed;
  bool have_case_path = false;

  for (std::size_t i = 0; i < args.size(); ++i) {
    const std::string_view a = args[i];
    if (a.starts_with("--")) {
      const detail::OptionResult rt_option =
          detail::parse_realtime_option(args, i, parsed.realtime, err);
      if (rt_option == detail::OptionResult::Invalid ||
          (rt_option == detail::OptionResult::NotMine && !parse_run_option(args, i, parsed, err))) {
        return std::nullopt;
      }
    } else if (have_case_path) {
      report_usage_error(err, "unexpected argument '" + std::string(a) + "'");
      return std::nullopt;
    } else {
      parsed.case_path = a;
      have_case_path = true;
    }
  }

  if (!have_case_path) {
    report_usage_error(err, "run requires a case file argument");
    return std::nullopt;
  }
  return parsed;
}
// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

/// Writes one note per event whose requested time was off the step grid.
void report_snapped_events(std::ostream& err, std::span<const emt::SnappedEvent> events) {
  for (const auto& e : events) {
    err << std::format("dommel: note: event {} at {:.15g}s snapped to {:.15g}s\n", e.element,
                       e.requested, e.grid);
  }
}

/// The warning of a run whose case names no probes, unless `--quiet`.
void warn_if_no_probes(std::span<const std::string> probes, const RunArgs& parsed,
                       std::ostream& err) {
  if (probes.empty() && !parsed.quiet) {
    err << "dommel: warning: case has no probes; output has only the time column\n";
  }
}

/// The wall time [s] that `run()` takes.
template <class Run>
double timed_s(Run&& run) {
  const auto t0 = std::chrono::steady_clock::now();
  std::forward<Run>(run)();
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

/// The command line's overrides of a run's backend, CDA and length (the
/// fields of either engine's options).
void apply_run_overrides(const RunArgs& parsed, emt::Backend& backend, bool& cda, double& t_end_s) {
  if (parsed.backend) {
    backend = *parsed.backend;
  }
  if (parsed.no_cda) {
    cda = false;
  }
  if (parsed.t_end) {
    t_end_s = *parsed.t_end;
  }
}

/// The command line's `--event-step`, `--prewarp` and `--no-klu-replay`
/// over an EMT run's options. `--prewarp off` over a case that refines is a
/// NetlistError: the refinement needs the exact prewarp,
/// which the case reader sets.
void apply_emt_overrides(const RunArgs& parsed, emt::Options& options) {
  if (parsed.event_step) {
    options.event_step = *parsed.event_step;
  }
  if (parsed.prewarp) {
    if (*parsed.prewarp == emt::Prewarp::Off && options.refine != emt::Refine::Off) {
      throw NetlistError("--prewarp off: the case's refine = \"" +
                         std::string(emt::refine_name(options.refine)) +
                         "\" needs prewarp = \"exact\""
                         ": a window's change of step would jump every "
                         "companion's reactance at w0");
    }
    options.prewarp = *parsed.prewarp;
  }
  if (parsed.no_klu_replay) {
    options.klu_replay = false;
  }
  if (parsed.time_damper) {
    options.time_damper = true;
  }
  if (parsed.threads) {
    options.threads = *parsed.threads;
  }
}

/// `seconds` per step in microseconds; 0 for a run of no steps.
double us_per_step_of(double seconds, std::size_t steps) {
  return steps > 0 ? seconds * 1e6 / static_cast<double>(steps) : 0.0;
}

/// The summary's closing lines: the run's wall time and its time per step,
/// then, for an offline run, the time of prepare() and of the time loop
/// alone (io::run_offline) and the loop's time per step.
void report_wall_time(std::ostream& err, double wall_time_s, std::size_t steps,
                      const std::optional<io::OfflineTimes>& phases) {
  err << std::format("wall_time_s: {:.6f}\n", wall_time_s);
  err << std::format("us_per_step: {:.6f}\n", us_per_step_of(wall_time_s, steps));
  if (phases) {
    err << std::format("prepare_wall_s: {:.6f}\n", phases->prepare_wall_s);
    err << std::format("loop_wall_s: {:.6f}\n", phases->loop_wall_s);
    err << std::format("loop_us_per_step: {:.6f}\n", us_per_step_of(phases->loop_wall_s, steps));
  }
}

/// Writes the `key: value` run summary lines to `err`.
void report_summary(std::ostream& err, const RunArgs& parsed, const emt::Simulator& sim,
                    double wall_time_s, const std::optional<io::OfflineTimes>& phases) {
  const auto steps = sim.total_steps();
  err << "case: " << parsed.case_path << '\n';
  err << "backend: " << sim.backend_name() << '\n';
  if (parsed.no_klu_replay) {
    err << "klu_replay: off\n";
  }
  if (parsed.threads) {
    err << "threads: " << *parsed.threads << '\n';
  }
  err << "steps: " << steps << '\n';
  err << "factorisations: " << sim.factorisations() << '\n';
  err << "events_snapped: " << sim.snapped_events().size() << '\n';
  report_wall_time(err, wall_time_s, steps, phases);
  if (const std::optional<emt::DamperWall> damper = sim.damper_wall()) {
    err << std::format("certificate_wall_s: {:.6f}\n", damper->certificate_prepare_s);
    if (damper->step_s && damper->certificate_events_s) {
      err << std::format("damper_step_wall_s: {:.6f}\n", *damper->step_s);
      err << std::format("certificate_event_wall_s: {:.6f}\n", *damper->certificate_events_s);
    }
  }
  detail::report_refine(err, sim.refine_policy());
}

/// The run's CSV: to `--out` when given, else to `out`.
void write_result(const emt::Result& result, const RunArgs& parsed, std::ostream& out) {
  if (parsed.feed != nullptr) {
    return;  // the full-screen view keeps the result and writes it on `w`
  }
  if (parsed.out_path) {
    result.write_csv(*parsed.out_path);
  } else {
    result.write_csv(out);
  }
}

/// `--cover-pin`: pins the named inverters on the passive cover and every
/// other inverter on its explicit damper (Netlist::pin_wecc_ibr_cover), so
/// runs at different steps share one damper set. An unknown or repeated
/// name throws NetlistError; an unreadable file throws Error.
void apply_cover_pin(const RunArgs& parsed, Netlist& net) {
  if (!parsed.cover_pin) {
    return;
  }
  std::ifstream f(*parsed.cover_pin);
  if (!f) {
    throw Error(std::format("--cover-pin: cannot read '{}'", parsed.cover_pin->string()));
  }
  std::vector<std::string> on_cover;
  for (std::string line; std::getline(f, line);) {  // bounded: refused past the inverter count
    if (line.empty()) {
      continue;
    }
    if (on_cover.size() == net.wecc_ibrs().size()) {
      throw Error(std::format("--cover-pin: '{}' names more inverters than the case's {}",
                              parsed.cover_pin->string(), net.wecc_ibrs().size()));
    }
    on_cover.push_back(line);
  }
  for (const std::string& name : on_cover) {
    net.pin_wecc_ibr_cover(name, true);
  }
  std::vector<std::string> rest;
  for (const WeccIbr& w : net.wecc_ibrs()) {
    if (!w.cover_pin) {
      rest.push_back(w.name);
    }
  }
  for (const std::string& name : rest) {
    net.pin_wecc_ibr_cover(name, false);
  }
}

/// A plain (element-list) case read, overridden and built into its
/// simulator, started from set_steady_state() when the case's [simulation]
/// table names steady_state_hz and from the zero state otherwise.
struct PlainSetup {
  io::Case case_data;
  std::unique_ptr<emt::Simulator> sim;
};

PlainSetup setup_plain_case(const RunArgs& parsed, const std::filesystem::path& path,
                            std::ostream& err) {
  PlainSetup setup{.case_data = io::read_toml(path), .sim = nullptr};
  io::Case& case_data = setup.case_data;
  emt::Options& options = case_data.options;
  apply_run_overrides(parsed, options.backend, options.cda, options.t_end);
  apply_emt_overrides(parsed, options);
  apply_cover_pin(parsed, case_data.netlist);

  setup.sim = std::make_unique<emt::Simulator>(case_data.netlist, case_data.options);
  if (case_data.steady_state_hz) {
    setup.sim->set_steady_state(*case_data.steady_state_hz);
  }
  for (const auto& probe_spec : case_data.probes) {
    setup.sim->probe(probe_spec);
  }
  warn_if_no_probes(case_data.probes, parsed, err);
  return setup;
}

/// The offline run of `sim` (prepare, then all steps): one advance() call, or
/// chunks of it that publish progress to the terminal display when `parsed`
/// carries one. Both take the same steps, so the rows are the same.
template <class Sim>
io::OfflineTimes offline_run(const RunArgs& parsed, Sim& sim, double t_end_s,
                             const io::GridCase* gc = nullptr) {
  if (parsed.session != nullptr) {
    parsed.session->engage(t_end_s);
  }
  if (parsed.progress == nullptr) {
    return io::run_offline(sim);
  }
  parsed.progress->t_end_s.store(t_end_s);
  return run_chunked(sim, *parsed.progress, parsed.feed, gc);
}

/// `run` on a plain (element-list) case: the element-list pipeline.
/// `dir`/manifest.json of a run the full-screen view writes on `w`: the
/// case, its config hash over `sources`, the run's arguments, the build
/// facts (git SHA, dirty flag, compiler, flags, dependency versions) and the
/// host's CPU model, so the CSV beside it is regenerable.
void write_tui_manifest(const std::filesystem::path& dir, std::string_view case_path,
                        std::span<const std::string> args,
                        std::span<const std::filesystem::path> sources, std::size_t rows) {
  std::ofstream f(dir / "manifest.json");
  const auto quoted = [](std::string_view v) {
    std::string out = "\"";
    for (const char c : v) {
      if (c == '"' || c == '\\') {
        out += '\\';
      }
      out += c;
    }
    return out + "\"";
  };
  f << "{\n  \"case\": " << quoted(case_path) << ",\n";
  f << std::format("  \"config_hash\": \"0x{:016x}\",\n", io::config_hash(sources));
  f << "  \"args\": [";
  for (std::size_t i = 0; i < args.size(); ++i) {
    f << (i == 0 ? "" : ", ") << quoted(args[i]);
  }
  f << "],\n  \"rows\": " << rows << ",\n";
  f << "  \"cpu_model\": " << quoted(io::read_cpu_model("/proc/cpuinfo")) << ",\n";
  f << "  \"binary_sha256\": "
    << quoted(
           util::sha256_hex(io::detail::read_capped(ui::self_program(), io::detail::kDommelBinary)))
    << ",\n";
  f << std::format("  \"written_utc\": \"{:%Y-%m-%dT%H:%M:%SZ}\",\n",
                   std::chrono::floor<std::chrono::seconds>(std::chrono::system_clock::now()));
  f << "  \"build\": {";
  bool first = true;
  for (const auto& [key, value] : io::build_facts()) {
    f << (first ? "\n    " : ",\n    ") << quoted(key) << ": " << quoted(value);
    first = false;
  }
  f << "\n  }\n}\n";
  if (!f) {
    throw Error("dommel tui: failed writing " + (dir / "manifest.json").string());
  }
}

/// Hands the simulator to the full-screen view's feed before the run, so
/// the rows its layout points into outlive this function (the view plots
/// them after the run and writes run.csv and manifest.json on `w`).
/// Nothing without a feed.
template <class Sim>
void hand_to_feed(const RunArgs& parsed, std::shared_ptr<Sim> owner,
                  std::vector<std::filesystem::path> sources) {
  if (parsed.feed == nullptr) {
    return;
  }
  const Sim* sim = owner.get();
  parsed.feed->keep(std::move(owner),
                    [sim, case_path = std::string(parsed.case_path), args = parsed.raw_args,
                     sources = std::move(sources)](const std::filesystem::path& dir) {
                      std::filesystem::create_directories(dir);
                      sim->result().write_csv(dir / "run.csv");
                      write_tui_manifest(dir, case_path, args, sources, sim->result().rows());
                    });
}

int run_plain_case(const RunArgs& parsed, const std::filesystem::path& path, std::ostream& out,
                   std::ostream& err) {
  PlainSetup setup = setup_plain_case(parsed, path, err);
  const std::shared_ptr<emt::Simulator> owner(std::move(setup.sim));
  emt::Simulator& sim = *owner;
  hand_to_feed(parsed, owner, {path});

  io::OfflineTimes phases;
  const double wall_time_s =
      timed_s([&] { phases = offline_run(parsed, sim, setup.case_data.options.t_end); });
  if (!parsed.quiet) {
    report_snapped_events(err, sim.snapped_events());
  }
  write_result(sim.result(), parsed, out);
  if (!parsed.quiet) {
    report_summary(err, parsed, sim, wall_time_s, phases);
  }
  return 0;
}

std::string_view tap_status_name(pf::TapStatus s) {
  switch (s) {
    case pf::TapStatus::InBand:
      return "in_band";
    case pf::TapStatus::Moved:
      return "moved";
    case pf::TapStatus::AtLimit:
      return "at_limit";
    case pf::TapStatus::OutOfBand:
      return "out_of_band";
    case pf::TapStatus::Inactive:
      return "inactive";
  }
  return "unknown";
}

/// One line per generator outside its reactive limits (a warning) or held
/// at one by enforcement, in Mvar.
void report_q_limits(std::ostream& err, const grid::Case& c, const pf::Solution& sol) {
  for (std::size_t g = 0; g < c.generators.size(); ++g) {
    const grid::Generator& gen = c.generators.at(g);
    const double q = sol.q_gen.at(g) * c.base_mva;
    const std::string who = std::format("generator '{}' at bus {}", gen.id, gen.bus);
    switch (sol.q_limit.at(g)) {
      case pf::QLimit::AboveMax:
        err << std::format("dommel: warning: {}: Q {:.4f} Mvar is above its maximum {:.4f} Mvar\n",
                           who, q, gen.qmax * c.base_mva);
        break;
      case pf::QLimit::BelowMin:
        err << std::format("dommel: warning: {}: Q {:.4f} Mvar is below its minimum {:.4f} Mvar\n",
                           who, q, gen.qmin * c.base_mva);
        break;
      case pf::QLimit::AtMax:
        err << std::format("q_limit: {} held at its maximum {:.4f} Mvar\n", who, q);
        break;
      case pf::QLimit::AtMin:
        err << std::format("q_limit: {} held at its minimum {:.4f} Mvar\n", who, q);
        break;
      case pf::QLimit::Within:
        break;
    }
  }
}

/// One line per tap control: its outcome, position, ratio and controlled
/// voltage against its band.
void report_tap_controls(std::ostream& err, const grid::Case& c, const pf::Solution& sol) {
  for (std::size_t k = 0; k < c.tap_controls.size(); ++k) {
    const grid::TapControl& t = c.tap_controls.at(k);
    const grid::Branch& br = c.branches.at(t.branch);
    const pf::TapControlResult& r = sol.tap_controls.at(k);
    err << std::format(
        "tap_control: transformer {}-{} '{}' ({}): {}, position {} of 0..{}, ratio {:.6f}, bus {} "
        "at {:.5f} pu (band {:.4f}..{:.4f})\n",
        br.from, br.to, br.id, t.source, tap_status_name(r.status), r.position, t.positions - 1,
        sol.tap.at(t.branch), t.controlled_bus, sol.vm.at(c.bus_index(t.controlled_bus)), t.vm_lo,
        t.vm_hi);
  }
}

/// The grid case's tap and reactive-limit report on its already-solved `sol`
/// (`io::solve_grid_case`), unless `--quiet`.
void report_grid_power_flow(const RunArgs& parsed, const io::GridCase& gc, const pf::Solution& sol,
                            std::ostream& err) {
  if (!parsed.quiet) {
    report_q_limits(err, gc.network, sol);
    report_tap_controls(err, gc.network, sol);
  }
}

/// The summary lines a grid run adds to its engine's: the case's buses,
/// the machines and inverters the run represents, the power flow's
/// iterations.
void report_grid_counts(std::ostream& err, const io::GridCase& gc, std::size_t machines,
                        std::size_t inverters, const pf::Solution& sol) {
  err << "buses: " << gc.network.buses.size() << '\n';
  err << "machines: " << machines << '\n';
  err << "inverters: " << inverters << '\n';
  err << "pf_iterations: " << sol.iterations << '\n';
}

/// What the summary line of window `w` adds to its steps and times: the
/// facts prepare() reports and does not refuse.
std::string window_notes(const cyber::Params& p, const cyber::SnappedWindow& w) {
  std::string notes;
  if (w.onset_off_grid) {
    notes += std::format(", onset t0 = {:.15g} s off the grid", p.t0_s);
  }
  if (w.end_off_grid) {
    notes += std::format(", end t0 + duration = {:.15g} s off the grid", p.t0_s + p.duration_s);
  }
  if (w.cut_at_end) {
    notes += ", cut at t_end";
  }
  if (w.no_op) {
    notes += ", no-op (installs nothing)";
  }
  return notes;
}

/// The signal or the parameter a perturbation record taps (cyber::validate
/// requires exactly one of them).
std::string_view tapped_name(const cyber::Params& p) {
  if (p.signal) {
    return cyber::to_string(*p.signal);
  }
  if (p.parameter) {
    return *p.parameter;
  }
  throw Error("perturbation '" + p.name +
              "': neither a signal nor a parameter (validate refuses it)");
}

/// The summary lines of the case's perturbations, unless it has none: the
/// count, then one line per injector in file order with its class, its
/// signal or parameter, its device and its window as prepare() snapped it,
/// in steps of the snapping grid and in seconds (the solves whose targets
/// lie in (k_on, k_off] act). `records` and `windows` are in the same order
/// (the pipeline adds the records in file order; snapped_perturbations()
/// keeps the order of add_perturbation).
void report_perturbations(std::ostream& err, std::span<const cyber::Params> records,
                          std::span<const cyber::SnappedWindow> windows) {
  if (records.size() != windows.size()) {
    throw Error(std::format("dommel run: {} perturbation records against {} snapped windows",
                            records.size(), windows.size()));
  }
  if (records.empty()) {
    return;
  }
  err << "perturbations: " << records.size() << '\n';
  for (const auto& [p, w] : std::views::zip(records, windows)) {
    const auto k_on = static_cast<std::size_t>(w.k_on);
    const auto k_off = static_cast<std::size_t>(w.k_off);
    err << std::format(
        "perturbation: {}: {} on {} of {}, steps {} to {} of {:.15g} s ({:.15g} s to "
        "{:.15g} s){}\n",
        w.name, cyber::to_string(p.cls), tapped_name(p), p.device, k_on, k_off, w.snap_s,
        emt::detail::grid_time(k_on, w.snap_s), emt::detail::grid_time(k_off, w.snap_s),
        window_notes(p, w));
  }
}

/// One specification's constants in force, each with its unit and its tag
/// or "(set by the case)".
void report_constants(std::ostream& err, const stl::Params& p, const SpecificationScore& s) {
  for (const stl::Constant& c : stl::constants(p)) {
    const std::string tag = c.set_by_case ? "set by the case"
                            : c.settable  ? c.tag + "; default"
                                          : c.tag;
    err << std::format("constant: {}: {} {} = {} ({})\n", s.name, s.kind, c.field, c.value, tag);
  }
}

/// One specification's robustness (or "not scored"), each formula's, and
/// its notes.
void report_score(std::ostream& err, const SpecificationScore& s) {
  if (s.scored) {
    err << std::format(
        "specification: {}: {} rho = {:.9g} {} at t = {:.15g} s (window start), binding sample "
        "t = {:.15g} s ({}){}; L_hat = {:.6g} {}/s ({}, {} differences within one transducer "
        "window after an event left out), sampling bound estimate {:.6g} {} (with L_hat: "
        "an estimate)\n",
        s.name, s.kind, s.rho, s.unit, s.t_s, s.sample_t_s, s.formula, s.tie ? ", tie" : "",
        s.lipschitz_hat, s.unit, s.lipschitz_signal, s.lipschitz_excluded, s.bound_estimate,
        s.unit);
  } else {
    err << std::format("specification: {}: {} not scored (every sample masked)\n", s.name, s.kind);
  }
  for (const FormulaScore& f : s.formulas) {
    if (f.scored) {
      err << std::format(
          "formula: {}: {}: rho = {:.9g} {} at t = {:.15g} s (window start), binding sample t = "
          "{:.15g} s\n",
          s.name, f.label, f.rho, s.unit, f.t_s, f.sample_t_s);
    } else {
      err << std::format("formula: {}: {}: not scored\n", s.name, f.label);
    }
  }
  for (const std::string& n : s.notes) {
    err << std::format("note: {}: {}\n", s.name, n);
  }
}

/// The summary lines of the case's specifications, unless it has none:
/// the
/// count; per specification each constant in force with its unit and its tag,
/// or "(set by the case)"; its robustness with the formula, the window's start
/// and the binding sample that attain it (they differ for an envelope band of n
/// samples; or "not scored" when every sample was masked), "tie" at rho = 0,
/// the Lipschitz estimate and the sampling bound evaluated with it (an
/// estimate); each formula's robustness; the
/// notes.
void report_specifications(std::ostream& err, std::span<const stl::Params> records,
                           std::span<const SpecificationScore> scores) {
  if (records.size() != scores.size()) {
    throw Error(std::format("dommel run: {} specification records against {} scores",
                            records.size(), scores.size()));
  }
  if (records.empty()) {
    return;
  }
  err << "specifications: " << records.size() << '\n';
  for (const auto& [p, s] : std::views::zip(records, scores)) {
    report_constants(err, p, s);
    report_score(err, s);
  }
}

/// The summary lines of the run's relays, unless it has none:
/// the count; per relay its
/// kind, bus and breaker time with where each comes from; each element
/// built with its signal, its count N_e and its setting's source (the cited
/// cell and "default", or "set by the case"), and whether it was past pickup
/// at row 0; each element that cannot complete inside the run; the notes.
void report_relays(std::ostream& err, std::span<const RelayReport> relays) {
  if (relays.empty()) {
    return;
  }
  err << "relays: " << relays.size() << '\n';
  for (const RelayReport& r : relays) {
    err << std::format(
        "relay: {}: {} at bus {}, breaker_time_s = {} ({}), n_b = {} samples, {} elements\n",
        r.device, r.kind, r.bus, r.breaker_time_s, r.breaker_setting, r.breaker_samples,
        r.elements.size());
    for (const RelayElementReport& e : r.elements) {
      err << std::format("relay_element: {}: {} on {}, N_e = {} ({}){}\n", r.device, e.name,
                         e.signal, e.samples, e.setting,
                         e.past_at_row0 ? "; past pickup at row 0" : "");
    }
    for (const std::string& n : r.not_built) {
      err << std::format("relay_not_built: {}: {}\n", r.device, n);
    }
    for (const std::string& n : r.notes) {
      err << std::format("note: {}: {}\n", r.device, n);
    }
  }
}

/// A specification's margin against its sampling bound estimate:
/// "undecided at the grid" when |rho| does not exceed it (an estimate, not
/// a guarantee, so the sign is not resolved by the common grid there).
std::string_view decided_at_the_grid(const SpecificationScore& s) {
  return undecided_at_the_grid(s.rho, s.bound_estimate)
             ? ", undecided at the grid (|rho| within the "
               "sampling bound estimate)"
             : "";
}

/// One trip of the outcome: its elements with their signals, its decision
/// time and sample, and its event step or "after the run".
void report_trip(std::ostream& err, const TripRecord& t) {
  std::string elements;
  for (std::size_t i = 0; i < t.elements.size(); ++i) {
    elements +=
        std::format("{}{} (signal {:.9g})", i == 0 ? "" : ", ", t.elements.at(i), t.values.at(i));
  }
  err << std::format("trip: {}: {} at t = {:.15g} s (sample {}), {}\n", t.device, elements, t.t_s,
                     t.sample,
                     t.after_the_run ? std::string("after the run (nothing applied)")
                                     : std::format("event step {}", t.event_step));
}

/// One element's trip margin -rho(psi_e), a tie at 0 said so, or "not
/// scored".
void report_trip_margin(std::ostream& err, const TripMargin& m) {
  if (!m.scored) {
    err << std::format("trip_margin: {}: {}: not scored (no whole window before the trip)\n",
                       m.device, m.element);
    return;
  }
  err << std::format(
      "trip_margin: {}: {}: -rho = {:.9g} {} (window from t = {:.15g} s){}{} (no sampling bound "
      "estimate)\n",
      m.device, m.element, m.margin, m.unit, m.t_s, m.tie ? ", tie" : "",
      m.tripped ? ", tripped" : "");
}

/// The summary lines of the run's outcome:
/// its kind (a solver failure with its time and message), each trip with
/// its elements, decision time and sample, and event step or "after the
/// run", each element's trip margin -rho(psi_e) (a tie at 0 said so), and
/// beside the kind each specification's robustness, said undecided where
/// it is within its sampling bound estimate.
void report_outcome(std::ostream& err, const OutcomeRecord& o) {
  err << "outcome: " << to_string(o.kind);
  if (o.kind == OutcomeKind::SolverFailure) {
    err << std::format(" at t = {:.15g} s: {}", o.failure_t_s, o.failure_message);
  }
  err << '\n';
  for (const TripRecord& t : o.trips) {
    report_trip(err, t);
  }
  for (const TripMargin& m : o.margins) {
    report_trip_margin(err, m);
  }
  for (const SpecificationScore& s : o.specifications) {
    if (s.scored) {
      err << std::format("outcome_specification: {}: rho = {:.9g} {}{}\n", s.name, s.rho, s.unit,
                         decided_at_the_grid(s));
    } else {
      err << std::format("outcome_specification: {}: not scored\n", s.name);
    }
  }
}

/// The outcome lines of a run that scores (relays or specifications), before
/// a SolverError leaves (`run` rethrows it): the failure is an outcome, with
/// its time and the trips before it.
template <class Sim, class Run>
auto reporting_failure(const Sim& sim, const io::GridCase& gc, const RunArgs& parsed,
                       std::ostream& err, Run&& run) {
  try {
    return std::forward<Run>(run)();
  } catch (const SolverError&) {
    if (!parsed.quiet && (!gc.relays.empty() || !gc.specifications.empty())) {
      report_outcome(err, sim.outcome());
    }
    throw;
  }
}

/// The relay and outcome lines of a scoring run's summary. A run cancelled
/// through its progress (the full-screen view's `c`, Ctrl+C) has no outcome
/// (Simulator::outcome() is the ended run's record): one line says so.
template <class Sim>
void report_scored(std::ostream& err, const io::GridCase& gc, const Sim& sim,
                   const RunArgs& parsed) {
  report_relays(err, sim.relays());
  if (gc.relays.empty() && gc.specifications.empty()) {
    return;
  }
  const ui::Progress* p = parsed.progress;
  if (p != nullptr && p->steps_done.load() < p->steps_total.load()) {
    err << std::format("outcome: not decided (the run was cancelled at step {} of {})\n",
                       p->steps_done.load(), p->steps_total.load());
    return;
  }
  report_outcome(err, sim.outcome());
}

/// The pairing `--paired` asks for.
io::Pairing pairing_of(const RunArgs& parsed) {
  return parsed.paired ? io::Pairing::Paired : io::Pairing::Single;
}

/// A completed grid run: its wall time [s], prepare() included, the
/// phases' times of an offline run (none for a real-time session), and the
/// exit status it ends with once its outputs are written (0, or
/// detail::kExitUnanswered from a real-time session).
struct GridRun {
  double wall_time_s = 0.0;
  std::optional<io::OfflineTimes> phases;
  int status = 0;
};

/// Runs `sim` offline, or as the real-time session `cfg` describes.
GridRun run_grid_simulation(emt::Simulator& sim, const io::GridCase& gc,
                            const std::optional<rt::RealtimeConfig>& cfg, const RunArgs& parsed,
                            std::ostream& err) {
  int status = 0;
  std::optional<io::OfflineTimes> phases;
  const double wall_time_s = timed_s([&] {
    if (cfg) {
      if (parsed.session != nullptr) {
        parsed.session->release();
      }
      status = detail::run_session(sim, gc, *cfg, parsed.realtime, err, parsed.quiet);
    } else {
      phases = offline_run(parsed, sim, gc.options.t_end, &gc);
    }
  });
  return {.wall_time_s = wall_time_s, .phases = phases, .status = status};
}

/// `run()`, the run of `sim`; a run that an error ends (a stop on request,
/// which is a StopRequested, a miss under abort, a reply timeout, a failed
/// solve) first writes the rows `sim` recorded (Result::rows: byte for
/// byte the start of the CSV the whole run would have written), as a
/// real-time session writes its latency files and manifest, then the
/// error leaves. A run refused before its first row (a refusal of
/// prepare(), such as a perturbation's) creates no file at --out, where a
/// header-only file would read as a run of no rows; on stdout the header
/// is still written.
template <class Sim, class Run>
auto writing_rows_on_error(const Sim& sim, const RunArgs& parsed, std::ostream& out, Run&& run) {
  try {
    return std::forward<Run>(run)();
  } catch (const Error&) {
    if (!parsed.out_path || sim.result().rows() > 0) {
      write_result(sim.result(), parsed, out);
    }
    throw;
  }
}

/// A grid case read, overridden, solved, built and turned into its
/// simulator. `cfg` is the real-time session the case or the options ask for.
struct GridSetup {
  io::GridCase gc;
  std::optional<rt::RealtimeConfig> cfg;
  io::PreparedCase p;
  std::unique_ptr<emt::Simulator> sim;
};

/// std::nullopt after a usage error (reported on `err`).
/// The grid case at `path` with the records of --attacks, then the view's
/// records, added after its own [[perturbation]] records (a name used twice
/// is refused as in one case file), and the view's fleet probes. Attacks
/// act only inside the simulation.
io::GridCase read_case_with_attacks(const RunArgs& parsed, const std::filesystem::path& path) {
  io::GridCase gc = io::read_grid_case(path);
  const auto add = [&gc](cyber::Params p) {
    cyber::check_name_unused(gc.perturbations, p);
    gc.perturbations.push_back(std::move(p));
  };
  if (parsed.attacks_path) {
    for (cyber::Params& p : io::read_attack_file(*parsed.attacks_path)) {
      add(std::move(p));
    }
  }
  if (parsed.extras != nullptr) {
    for (const std::string& name : parsed.extras->attacks_off) {
      if (std::erase_if(gc.perturbations, [&](const cyber::Params& p) { return p.name == name; }) ==
          0) {
        throw NetlistError(path.string() + ": the view turned off perturbation '" + name +
                           "', which the case does not have");
      }
      // The record's own probes go with it, unless the view runs an edit of
      // the record under the same name.
      if (std::ranges::find(parsed.extras->attacks, name, &cyber::Params::name) ==
          parsed.extras->attacks.end()) {
        std::erase_if(gc.probes, [&](const std::string& probe) {
          return probe == "inj(" + name + ")" || probe == "inj_x(" + name + ")";
        });
      }
    }
    for (const cyber::Params& p : parsed.extras->attacks) {
      cyber::validate(p);
      add(p);
    }
    for (const std::string& probe : parsed.extras->probes) {
      if (std::ranges::find(gc.probes, probe) == gc.probes.end()) {
        gc.probes.push_back(probe);
      }
    }
  }
  return gc;
}

std::optional<GridSetup> setup_grid_case(const RunArgs& parsed, const std::filesystem::path& path,
                                         std::ostream& err) {
  io::GridCase gc = read_case_with_attacks(parsed, path);
  if (parsed.realtime.replay_log && gc.externals.empty()) {
    report_usage_error(err, "--replay-log needs [[external]] controllers");
    return std::nullopt;
  }
  apply_run_overrides(parsed, gc.options.backend, gc.options.cda, gc.options.t_end);
  apply_emt_overrides(parsed, gc.options);
  resize_tiling(parsed.tiling, gc);
  std::optional<rt::RealtimeConfig> cfg = detail::effective_realtime(gc, parsed.realtime);
  gc = io::apply_tiling(std::move(gc));

  io::SolvedCase solved = io::solve_grid_case(gc);
  report_grid_power_flow(parsed, gc, solved.solution, err);
  io::PreparedCase p = io::build_grid_case(gc, std::move(solved));
  apply_cover_pin(parsed, p.built.netlist);

  auto sim =
      std::make_unique<emt::Simulator>(io::make_simulator(p, gc, gc.options, pairing_of(parsed)));
  warn_if_no_probes(gc.probes, parsed, err);
  return GridSetup{
      .gc = std::move(gc), .cfg = std::move(cfg), .p = std::move(p), .sim = std::move(sim)};
}

/// `run` on a grid case (`[case]` table): the effective [realtime] config
/// (detail::effective_realtime, before any solving, so a bad combination of
/// options fails first), `io::apply_tiling` (with the size --tiling sets),
/// `io::solve_grid_case`, the power-flow report,
/// `io::build_grid_case` (three_phase, with dynamics and events, if the case
/// names dynamics; the report comes first so it survives a failing build) ->
/// `io::make_simulator` (bus bases, the case's perturbations, paired with
/// --paired, `[output]` probes, set_steady_state, the `[simulation]`
/// options) -> an offline run or a real-time session. The summary gains
/// `buses`, `machines`, `pf_iterations` and the perturbation lines on top
/// of the usual lines (`report_summary`'s `events_snapped` already covers
/// this pipeline's events). Returns the run's status (GridRun) after the
/// CSV is written.
int run_grid_case(const RunArgs& parsed, const std::filesystem::path& path, std::ostream& out,
                  std::ostream& err) {
  std::optional<GridSetup> setup = setup_grid_case(parsed, path, err);
  if (!setup) {
    return 2;
  }
  const io::GridCase& gc = setup->gc;
  const std::optional<rt::RealtimeConfig>& cfg = setup->cfg;
  const io::PreparedCase& p = setup->p;
  const std::shared_ptr<emt::Simulator> owner(std::move(setup->sim));
  emt::Simulator& sim = *owner;
  hand_to_feed(parsed, owner, gc.source_files);
  const GridRun run = writing_rows_on_error(sim, parsed, out, [&] {
    return reporting_failure(sim, gc, parsed, err,
                             [&] { return run_grid_simulation(sim, gc, cfg, parsed, err); });
  });
  if (!parsed.quiet) {
    report_snapped_events(err, sim.snapped_events());
  }
  write_result(sim.result(), parsed, out);
  if (!parsed.quiet) {
    report_summary(err, parsed, sim, run.wall_time_s, run.phases);
    report_grid_counts(err, gc, p.built.generator_names.size(), p.built.ibr_names.size(),
                       p.solution);
    detail::report_interfaces(err, sim.interfaces());
    report_perturbations(err, gc.perturbations, sim.snapped_perturbations());
    report_specifications(err, gc.specifications, sim.scores());
    report_scored(err, gc, sim, parsed);
  }
  return run.status;
}

/// The `key: value` summary of an RMS run in report_summary's style: the
/// step and the Newton diagnostics in
/// place of the factorisation count.
void report_rms_summary(std::ostream& err, std::string_view case_path, const rms::Simulator& sim,
                        double dt_s, double wall_time_s, const io::OfflineTimes& phases) {
  err << "fidelity: rms\n";
  err << "case: " << case_path << '\n';
  err << "backend: " << sim.backend_name() << '\n';
  err << std::format("dt_s: {}\n", dt_s);
  err << "steps: " << sim.total_steps() << '\n';
  err << "newton_iterations: " << sim.newton_iterations() << '\n';
  err << "max_newton_iterations: " << sim.max_newton_iterations_in_one_solve() << '\n';
  err << std::format("max_kcl_residual_pu: {:.3e}\n", sim.max_kcl_residual_pu());
  err << "events_snapped: " << sim.snapped_events().size() << '\n';
  report_wall_time(err, wall_time_s, sim.total_steps(), phases);
}

/// Whether the command line sets a case's [realtime] table aside
/// (`--mode offline`, as for an EMT run).
bool mode_offline(const RunArgs& parsed) {
  return parsed.realtime.mode == detail::RunMode::Offline;
}

/// Why `--fidelity rms` cannot run `gc`, or nothing: a case without an
/// [rms] table (its dt has no default), or one whose [realtime] table
/// (unless --mode offline sets it aside) or [tiling] table asks for what
/// an RMS run does not do (neither is ignored).
std::optional<std::string> rms_case_refusal(const io::GridCase& gc, const RunArgs& parsed) {
  if (!gc.rms) {
    return "--fidelity rms needs an [rms] table in the case (its 'dt' has no default)";
  }
  if (gc.realtime && !mode_offline(parsed)) {
    return "--fidelity rms runs offline; the case's [realtime] table is for an EMT run (--mode "
           "offline sets it aside)";
  }
  if (gc.tiling) {
    return "--fidelity rms does not run a case with a [tiling] table (tiling is an EMT-fidelity "
           "feature)";
  }
  if (gc.options.refine != emt::Refine::Off) {
    return "--fidelity rms does not refine; the case's [simulation] refine = \"" +
           std::string(emt::refine_name(gc.options.refine)) + "\" is for an EMT run";
  }
  if (parsed.event_step || parsed.prewarp) {
    return "--fidelity rms takes no --event-step or --prewarp; both are an EMT run's";
  }
  return std::nullopt;
}

/// `run --fidelity rms` on a grid case: the case's [rms] options with the
/// command line's overrides, `io::solve_grid_case`, the power-flow report,
/// `io::make_rms_simulator` (no three-phase build; the [output] probes) ->
/// an offline run through io::run_offline (the memory plan both engines
/// share) -> the snapped-event notes, the CSV and the RMS summary with the
/// grid counts. A case rms_case_refusal refuses is a usage error (2).
int run_grid_case_rms(const RunArgs& parsed, const std::filesystem::path& path, std::ostream& out,
                      std::ostream& err) {
  io::GridCase gc = read_case_with_attacks(parsed, path);
  if (const std::optional<std::string> refusal = rms_case_refusal(gc, parsed)) {
    report_usage_error(err, *refusal);
    return 2;
  }
  if (!gc.rms) {
    throw Error(
        "dommel run --fidelity rms: no [rms] options (rms_case_refusal refuses this first)");
  }
  rms::Options& options = *gc.rms;
  apply_run_overrides(parsed, options.backend, options.cda, options.t_end_s);

  const io::SolvedCase solved = io::solve_grid_case(gc);
  report_grid_power_flow(parsed, gc, solved.solution, err);
  const auto owner = std::make_shared<rms::Simulator>(
      io::make_rms_simulator(solved, gc, options, pairing_of(parsed)));
  rms::Simulator& sim = *owner;
  hand_to_feed(parsed, owner, gc.source_files);
  warn_if_no_probes(gc.probes, parsed, err);
  io::OfflineTimes phases;
  const double wall_time_s = writing_rows_on_error(sim, parsed, out, [&] {
    return reporting_failure(sim, gc, parsed, err, [&] {
      return timed_s([&] { phases = offline_run(parsed, sim, options.t_end_s, &gc); });
    });
  });
  if (!parsed.quiet) {
    report_snapped_events(err, sim.snapped_events());
  }
  write_result(sim.result(), parsed, out);
  if (!parsed.quiet) {
    report_rms_summary(err, parsed.case_path, sim, options.dt_s, wall_time_s, phases);
    report_grid_counts(err, gc, sim.machine_count(), sim.inverter_count(), solved.solution);
    report_perturbations(err, gc.perturbations, sim.snapped_perturbations());
    report_specifications(err, gc.specifications, sim.scores());
    report_scored(err, gc, sim, parsed);
  }
  return 0;
}

/// `--fidelity rms` runs a grid case offline: on a plain case, with a
/// real-time option other than `--mode offline` (which sets a [realtime]
/// table aside) or with --tiling it is a usage error, never an option
/// ignored. Returns false after reporting it.
bool check_rms_options(const RunArgs& parsed, bool grid, std::ostream& err) {
  if (!grid) {
    report_usage_error(err, "--fidelity rms applies to grid cases only");
    return false;
  }
  detail::RealtimeArgs others = parsed.realtime;
  if (mode_offline(parsed)) {
    others.mode.reset();
  }
  if (const auto option = detail::first_realtime_option(others)) {
    report_usage_error(err, "--fidelity rms does not take " + std::string(*option) +
                                " (an RMS run is offline, without a real-time session)");
    return false;
  }
  if (parsed.tiling) {
    report_usage_error(err,
                       "--fidelity rms does not take --tiling (tiling is an EMT-fidelity feature)");
    return false;
  }
  if (parsed.cover_pin) {
    report_usage_error(err,
                       "--fidelity rms does not take --cover-pin (the passive cover is an "
                       "EMT-fidelity damper)");
    return false;
  }
  if (parsed.no_klu_replay || parsed.time_damper) {
    report_usage_error(err, std::string("--fidelity rms does not take ") +
                                (parsed.no_klu_replay ? "--no-klu-replay (the switch is the EMT "
                                                        "solve's)"
                                                      : "--time-damper (the damper is an "
                                                        "EMT-fidelity device)"));
    return false;
  }
  return true;
}

/// The combinations of run options and case kind that are usage errors
/// (check_rms_options' among them). Returns false after reporting one.
bool check_run_options(const RunArgs& parsed, bool grid, std::ostream& err) {
  if (const auto option = detail::first_realtime_option(parsed.realtime); option && !grid) {
    report_usage_error(err, std::string(*option) + " applies to grid cases only");
    return false;
  }
  if (parsed.tiling && !grid) {
    report_usage_error(err, "--tiling applies to grid cases only");
    return false;
  }
  if (parsed.paired && !grid) {
    report_usage_error(err, "--paired applies to grid cases only");
    return false;
  }
  if ((parsed.attacks_path || (parsed.extras != nullptr && !parsed.extras->attacks.empty())) &&
      !grid) {
    report_usage_error(err, "--attacks applies to grid cases only");
    return false;
  }
  if (parsed.tiling && parsed.realtime.replay_log) {
    // A replay rebuilds its case from the file; it could not replay a size
    // the command line chose.
    report_usage_error(err, "--tiling cannot be combined with --replay-log");
    return false;
  }
  return parsed.fidelity == Fidelity::Emt || check_rms_options(parsed, grid, err);
}

int run_case(std::span<const std::string_view> args, std::ostream& out, std::ostream& err,
             UiSession* session, ui::Progress* progress, LiveFeed* feed = nullptr,
             const ObservedExtras* extras = nullptr) {
  const std::optional<RunArgs> parsed_args = parse_run_args(args, err);
  if (!parsed_args) {
    return 2;
  }
  RunArgs parsed = *parsed_args;
  parsed.session = session;
  parsed.progress = session != nullptr ? &session->progress() : progress;
  parsed.feed = feed;
  parsed.extras = extras;
  if (feed != nullptr) {
    parsed.raw_args.assign(args.begin(), args.end());
  }
  if (session != nullptr) {
    session->set_case(parsed.case_path);
  }

  const std::filesystem::path path(std::string(parsed.case_path));
  {
    std::ifstream probe(path);
    if (!probe) {
      report_usage_error(err, "cannot read '" + path.string() + "'");
      return 2;
    }
  }
  const bool grid = is_grid_case(path);
  if (!check_run_options(parsed, grid, err)) {
    return 2;
  }

  return run_reporting_errors(err, [&]() -> int {
    if (parsed.fidelity == Fidelity::Rms) {
      return run_grid_case_rms(parsed, path, out, err);
    }
    if (grid) {
      return run_grid_case(parsed, path, out, err);
    }
    return run_plain_case(parsed, path, out, err);
  });
}

int run_case_plain(std::span<const std::string_view> args, std::ostream& out, std::ostream& err) {
  return run_case(args, out, err, nullptr, nullptr);
}

/// `run` on a terminal: the same command, its diagnostics held for the box.
/// A usage error (nothing ran) leaves as the plain text it is.
int run_case_pretty(std::span<const std::string_view> args, std::ostream& out,
                    std::ostream& real_err, ui::Depth depth) {
  UiSession session(real_err, depth);
  const int status = run_case(args, out, session.err(), &session, nullptr);
  session.finish(status);
  return status;
}

/// Options parsed from the arguments that follow the `replay` command.
struct ReplayArgs {
  std::string_view case_path;
  std::filesystem::path log;  // empty until --log
  std::optional<std::filesystem::path> out_path;
  bool quiet = false;
  /// --latency-out: the replay's manifest and delay files.
  detail::RealtimeArgs results;
  std::vector<detail::ExpectedHash> expected;
};

/// Stores `value` of the valued replay option `option`. Returns false after
/// reporting a usage error.
bool set_replay_value(std::string_view option, std::string_view value, ReplayArgs& parsed,
                      std::ostream& err) {
  if (option == "--expect-controller-hash") {
    const std::optional<detail::ExpectedHash> e = detail::parse_expected_hash(value);
    if (!e) {
      report_usage_error(err,
                         "--expect-controller-hash must be <external>=0x and 16 lowercase "
                         "hex digits, got '" +
                             std::string(value) + "'");
      return false;
    }
    parsed.expected.push_back(*e);
    return true;
  }
  const std::filesystem::path path{std::string(value)};
  if (option == "--log") {
    parsed.log = path;
  } else if (option == "--out") {
    parsed.out_path = path;
  } else {
    parsed.results.latency_out = path;
  }
  return true;
}

// std::span has no bounds-checked .at(); `i` and `i + 1` are checked against
// args.size() before each index, as in parse_run_args.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
/// Applies the option at `args[i]` (and its value, advancing `i`) to
/// `parsed`. Returns false after reporting a usage error.
bool parse_replay_option(std::span<const std::string_view> args, std::size_t& i, ReplayArgs& parsed,
                         std::ostream& err) {
  const std::string_view a = args[i];
  if (a == "--quiet") {
    parsed.quiet = true;
    return true;
  }
  constexpr std::array<std::string_view, 4> kValued = {"--log", "--out", "--latency-out",
                                                       "--expect-controller-hash"};
  if (std::ranges::find(kValued, a) == kValued.end()) {
    report_usage_error(err, "unknown option '" + std::string(a) + "'");
    return false;
  }
  if (i + 1 >= args.size()) {
    report_usage_error(err, std::string(a) + " requires an argument");
    return false;
  }
  return set_replay_value(a, args[++i], parsed, err);
}

/// Parses the arguments after `replay`. Returns std::nullopt and has already
/// reported a usage error on `err` if the arguments are invalid.
std::optional<ReplayArgs> parse_replay_args(std::span<const std::string_view> args,
                                            std::ostream& err) {
  ReplayArgs parsed;
  bool have_case_path = false;
  for (std::size_t i = 0; i < args.size(); ++i) {
    const std::string_view a = args[i];
    if (a.starts_with("--")) {
      if (!parse_replay_option(args, i, parsed, err)) {
        return std::nullopt;
      }
    } else if (have_case_path) {
      report_usage_error(err, "unexpected argument '" + std::string(a) + "'");
      return std::nullopt;
    } else {
      parsed.case_path = a;
      have_case_path = true;
    }
  }
  if (!have_case_path) {
    report_usage_error(err, "replay requires a case file argument");
    return std::nullopt;
  }
  if (parsed.log.empty()) {
    report_usage_error(err, "replay requires --log <file.replay>");
    return std::nullopt;
  }
  return parsed;
}
// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

/// `replay`: the case's pipeline as `run` builds it, with the recorded run's
/// backend, CDA, t_end and stride from the log (detail::apply_replay_options),
/// run in lockstep from the log (detail::replay_session), and its CSV; then
/// the session's status (detail::kExitUnanswered for a request unanswered).
int replay_cmd(std::span<const std::string_view> args, std::ostream& out, std::ostream& err) {
  const std::optional<ReplayArgs> parsed = parse_replay_args(args, err);
  if (!parsed) {
    return 2;
  }
  const std::filesystem::path path(std::string(parsed->case_path));
  for (const std::filesystem::path& p : {path, parsed->log}) {
    if (!std::ifstream(p)) {
      report_usage_error(err, "cannot read '" + p.string() + "'");
      return 2;
    }
  }
  return run_reporting_errors(err, [&]() -> int {
    // Tiled as `run` tiles it, so the manifest records the applied tiling.
    const io::GridCase gc = io::apply_tiling(io::read_grid_case(path));
    emt::Options options = gc.options;
    const io::ReplayHeader header = io::read_replay_log(parsed->log).header;
    detail::check_expected_hashes(header, parsed->expected);
    detail::apply_replay_options(header, options);
    emt::Simulator sim = io::make_simulator(io::prepare_grid_case(gc), gc, options);
    const auto write_csv = [&] {
      if (parsed->out_path) {
        sim.result().write_csv(*parsed->out_path);
      } else {
        sim.result().write_csv(out);
      }
    };
    int status = 0;
    try {
      status = detail::replay_session(sim, gc, parsed->log, parsed->results, err, parsed->quiet);
    } catch (const Error&) {
      write_csv();  // the rows recorded before the error
      throw;
    }
    write_csv();
    return status;
  });
}

// ---------------------------------------------------------------------------
// pf
// ---------------------------------------------------------------------------

/// Options parsed from the arguments that follow the `pf` command.
struct PfArgs {
  std::string_view case_path;
  std::optional<std::filesystem::path> out_path;
  std::optional<pf::TapAdjustment> tap_adjustment;
  /// Set by --enforce-q-limits (true) or --no-enforce-q-limits (false);
  /// absent, the case file's `[power_flow]` value (or its default) holds.
  std::optional<bool> enforce_q_limits;
};

std::optional<pf::TapAdjustment> parse_tap_adjustment(std::string_view value, std::ostream& err) {
  if (value == "lock") {
    return pf::TapAdjustment::Lock;
  }
  if (value == "adjust") {
    return pf::TapAdjustment::Adjust;
  }
  report_usage_error(
      err, "--tap-adjustment must be 'lock' or 'adjust', got '" + std::string(value) + "'");
  return std::nullopt;
}

// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
/// Applies the option at `args[i]` (and its value, advancing `i`) to
/// `parsed`. Returns false after reporting a usage error.
bool parse_pf_option(std::span<const std::string_view> args, std::size_t& i, PfArgs& parsed,
                     std::ostream& err) {
  const std::string_view a = args[i];
  if (a == "--enforce-q-limits" || a == "--no-enforce-q-limits") {
    parsed.enforce_q_limits = a == "--enforce-q-limits";
    return true;
  }
  if (a != "--out" && a != "--tap-adjustment") {
    report_usage_error(err, "unknown option '" + std::string(a) + "'");
    return false;
  }
  if (i + 1 >= args.size()) {
    report_usage_error(err, std::string(a) + " requires an argument");
    return false;
  }
  const std::string_view value = args[++i];
  if (a == "--out") {
    parsed.out_path = std::filesystem::path(std::string(value));
    return true;
  }
  parsed.tap_adjustment = parse_tap_adjustment(value, err);
  return parsed.tap_adjustment.has_value();
}

std::optional<PfArgs> parse_pf_args(std::span<const std::string_view> args, std::ostream& err) {
  PfArgs parsed;
  bool have_case_path = false;

  for (std::size_t i = 0; i < args.size(); ++i) {
    const std::string_view a = args[i];
    if (a.starts_with("--")) {
      if (!parse_pf_option(args, i, parsed, err)) {
        return std::nullopt;
      }
    } else if (have_case_path) {
      report_usage_error(err, "unexpected argument '" + std::string(a) + "'");
      return std::nullopt;
    } else {
      parsed.case_path = a;
      have_case_path = true;
    }
  }

  if (!have_case_path) {
    report_usage_error(err, "pf requires a case file argument");
    return std::nullopt;
  }
  return parsed;
}
// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

enum class CaseFormat : std::uint8_t { Matpower, PsseRaw, GridCase };

/// Chooses a reader from `path`'s extension (case-insensitive): `.m` ->
/// MATPOWER, `.raw` -> PSS/E RAW, `.toml` -> a grid case (`io::
/// read_grid_case`; `pf` then solves its `[case].network`, ignoring
/// dynamics, run options and probes). Any other extension reports a usage
/// error and returns `std::nullopt`.
std::optional<CaseFormat> detect_case_format(const std::filesystem::path& path, std::ostream& err) {
  std::string ext = path.extension().string();
  for (char& c : ext) {
    c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  }
  if (ext == ".m") {
    return CaseFormat::Matpower;
  }
  if (ext == ".raw") {
    return CaseFormat::PsseRaw;
  }
  if (ext == ".toml") {
    return CaseFormat::GridCase;
  }
  report_usage_error(err, "unsupported case file extension '" + path.extension().string() +
                              "' ('dommel pf' reads .m, .raw or .toml)");
  return std::nullopt;
}

/// Writes the bus table (`number,vm,va_deg,p_gen,q_gen`, %.17g) for a
/// solved case: `p_gen`/`q_gen` are that bus's in-service generators'
/// solved P/Q summed (0 for a bus with none), matching `Solution::p_gen`/
/// `q_gen`'s own per-generator credit-to-the-first-in-service-generator
/// rule (see `pf::solve`'s doc comment).
void write_bus_table(std::ostream& out, const grid::Case& case_in, const pf::Solution& sol) {
  out << "number,vm,va_deg,p_gen,q_gen\n";
  for (std::size_t i = 0; i < case_in.buses.size(); ++i) {
    const grid::Bus& bus = case_in.buses.at(i);
    double p_gen = 0.0;
    double q_gen = 0.0;
    for (std::size_t g = 0; g < case_in.generators.size(); ++g) {
      if (case_in.generators.at(g).bus == bus.number) {
        p_gen += sol.p_gen.at(g);
        q_gen += sol.q_gen.at(g);
      }
    }
    const double va_deg = sol.va_rad.at(i) * 180.0 / std::numbers::pi;
    out << bus.number << ',' << std::format("{:.17g}", sol.vm.at(i)) << ','
        << std::format("{:.17g}", va_deg) << ',' << std::format("{:.17g}", p_gen) << ','
        << std::format("{:.17g}", q_gen) << '\n';
  }
  if (!out) {
    throw Error("pf: failed writing the bus table");
  }
}

/// The command-line flags' overrides of `options`.
void apply_pf_flags(const PfArgs& parsed, pf::Options& options) {
  if (parsed.tap_adjustment) {
    options.tap_adjustment = parsed.tap_adjustment;
  }
  if (parsed.enforce_q_limits) {
    options.enforce_q_limits = *parsed.enforce_q_limits;
  }
}

/// The network `pf` solves and the options it solves it with: a grid case's
/// own `[power_flow]` options (defaults for a bare .m/.raw), overridden by
/// the command-line flags; a grid case's [tiling] applied (its base solved
/// with those options).
std::pair<grid::Case, pf::Options> pf_problem(const std::filesystem::path& path, CaseFormat format,
                                              const PfArgs& parsed) {
  grid::Case case_in;
  pf::Options options;
  switch (format) {
    case CaseFormat::Matpower:
      case_in = io::read_matpower(path);
      break;
    case CaseFormat::PsseRaw:
      case_in = io::read_psse_raw(path);
      break;
    case CaseFormat::GridCase: {
      io::GridCase gc = io::read_grid_case(path);
      apply_pf_flags(parsed, gc.power_flow);
      gc = io::apply_tiling(std::move(gc));
      return {std::move(gc.network), gc.power_flow};
    }
  }
  apply_pf_flags(parsed, options);
  return {std::move(case_in), options};
}

int pf_case(std::span<const std::string_view> args, std::ostream& out, std::ostream& err) {
  const std::optional<PfArgs> parsed = parse_pf_args(args, err);
  if (!parsed) {
    return 2;
  }

  const std::filesystem::path path(std::string(parsed->case_path));
  {
    std::ifstream probe(path);
    if (!probe) {
      report_usage_error(err, "cannot read '" + path.string() + "'");
      return 2;
    }
  }
  const std::optional<CaseFormat> format = detect_case_format(path, err);
  if (!format) {
    return 2;
  }

  return run_reporting_errors(err, [&]() -> int {
    const auto [case_in, options] = pf_problem(path, *format, *parsed);
    const pf::Solution sol = pf::solve(case_in, options);

    err << "iterations: " << sol.iterations << '\n';
    err << std::format("max_mismatch: {:.6e}\n", sol.max_mismatch);
    report_q_limits(err, case_in, sol);
    report_tap_controls(err, case_in, sol);

    if (parsed->out_path) {
      std::ofstream f(*parsed->out_path);
      if (!f) {
        throw Error("pf: cannot open '" + parsed->out_path->string() + "' for writing");
      }
      write_bus_table(f, case_in, sol);
    } else {
      write_bus_table(out, case_in, sol);
    }
    return 0;
  });
}

// ---------------------------------------------------------------------------
// compare
// ---------------------------------------------------------------------------

/// Options parsed from the arguments that follow the `compare` command.
/// `map_path` is only meaningful once `parse_compare_args` has returned
/// successfully (it always sets it then; a plain, non-optional member
/// avoids an unchecked-optional-access finding at every later use).
struct CompareArgs {
  std::string_view ours_path;
  std::string_view ref_path;
  std::filesystem::path map_path;
  compare::Window window;
};

/// Parses `spec` as `"a:b"`: either side may be empty, meaning unbounded on
/// that side. Returns `std::nullopt` and has already reported a usage
/// error on `err` if `spec` has no ':' or a non-empty side does not parse
/// as a number.
std::optional<compare::Window> parse_window_arg(std::string_view spec, std::ostream& err) {
  const auto colon = spec.find(':');
  if (colon == std::string_view::npos) {
    report_usage_error(err, "--window must be of the form 'a:b' (either side may be empty)");
    return std::nullopt;
  }
  const std::string_view begin_s = spec.substr(0, colon);
  const std::string_view end_s = spec.substr(colon + 1);

  compare::Window window;
  if (!begin_s.empty()) {
    const std::optional<double> v = util::parse_whole<double>(begin_s);
    if (!v) {
      report_usage_error(err, "--window: invalid start time '" + std::string(begin_s) + "'");
      return std::nullopt;
    }
    window.begin = *v;
  }
  if (!end_s.empty()) {
    const std::optional<double> v = util::parse_whole<double>(end_s);
    if (!v) {
      report_usage_error(err, "--window: invalid end time '" + std::string(end_s) + "'");
      return std::nullopt;
    }
    window.end = *v;
  }
  return window;
}

// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
std::optional<CompareArgs> parse_compare_args(std::span<const std::string_view> args,
                                              std::ostream& err) {
  CompareArgs parsed;
  std::vector<std::string_view> positionals;
  bool have_map = false;

  for (std::size_t i = 0; i < args.size(); ++i) {
    const std::string_view a = args[i];
    if (a == "--map") {
      if (i + 1 >= args.size()) {
        report_usage_error(err, "--map requires an argument");
        return std::nullopt;
      }
      parsed.map_path = std::filesystem::path(std::string(args[++i]));
      have_map = true;
    } else if (a == "--window") {
      if (i + 1 >= args.size()) {
        report_usage_error(err, "--window requires an argument");
        return std::nullopt;
      }
      const std::optional<compare::Window> window = parse_window_arg(args[++i], err);
      if (!window) {
        return std::nullopt;
      }
      parsed.window = *window;
    } else if (a.starts_with("--")) {
      report_usage_error(err, "unknown option '" + std::string(a) + "'");
      return std::nullopt;
    } else {
      positionals.push_back(a);
    }
  }

  if (positionals.size() < 2) {
    report_usage_error(err, "compare requires <ours.csv> and <ref.csv> arguments");
    return std::nullopt;
  }
  if (positionals.size() > 2) {
    report_usage_error(err, "unexpected argument '" + std::string(positionals.at(2)) + "'");
    return std::nullopt;
  }
  parsed.ours_path = positionals.at(0);
  parsed.ref_path = positionals.at(1);

  if (!have_map) {
    report_usage_error(err, "compare requires --map <file>");
    return std::nullopt;
  }
  return parsed;
}
// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

int compare_cmd(std::span<const std::string_view> args, std::ostream& out, std::ostream& err) {
  const std::optional<CompareArgs> parsed = parse_compare_args(args, err);
  if (!parsed) {
    return 2;
  }

  const std::filesystem::path ours_path(std::string(parsed->ours_path));
  const std::filesystem::path ref_path(std::string(parsed->ref_path));
  for (const std::filesystem::path& p : {ours_path, ref_path, parsed->map_path}) {
    std::ifstream probe(p);
    if (!probe) {
      report_usage_error(err, "cannot read '" + p.string() + "'");
      return 2;
    }
  }

  return run_reporting_errors(err, [&]() -> int {
    const compare::Csv ours = compare::read_csv(ours_path);
    const compare::Csv ref = compare::read_csv(ref_path);
    const std::vector<compare::Signal> map = compare::read_map(parsed->map_path);
    const std::vector<compare::SignalResult> table =
        compare::nrmse_table(ours, ref, map, parsed->window);

    out << "ours,ref,metric,value,threshold,result\n";
    for (const compare::SignalResult& r : table) {
      out << r.ours << ',' << r.ref << ',' << compare::to_string(r.metric) << ','
          << std::format("{:.6e}", r.value) << ',' << std::format("{:.6g}", r.threshold) << ','
          << (r.pass ? "pass" : "fail") << '\n';
    }
    if (!out) {
      throw Error("compare: failed writing the comparison table");
    }
    return compare::all_pass(table) ? 0 : 1;
  });
}

// ---------------------------------------------------------------------------
// tile
// ---------------------------------------------------------------------------

/// Options parsed from the arguments that follow the `tile` command.
struct TileArgs {
  std::string_view case_path;
  std::optional<std::filesystem::path> out_dir;
  std::optional<TilingSize> tiling;
};

// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
/// Applies the option at `args[i]` and its value (advancing `i`) to
/// `parsed`. Returns false after reporting a usage error.
bool parse_tile_option(std::span<const std::string_view> args, std::size_t& i, TileArgs& parsed,
                       std::ostream& err) {
  const std::string_view a = args[i];
  if (a != "--out-dir" && a != "--tiling") {
    report_usage_error(err, "unknown option '" + std::string(a) + "'");
    return false;
  }
  if (i + 1 >= args.size()) {
    report_usage_error(err, std::string(a) + " requires an argument");
    return false;
  }
  const std::string_view value = args[++i];
  if (a == "--out-dir") {
    parsed.out_dir = std::filesystem::path(std::string(value));
    return true;
  }
  parsed.tiling = parse_tiling(value, err);
  return parsed.tiling.has_value();
}

/// Parses the arguments after `tile`. Returns std::nullopt and has already
/// reported a usage error on `err` if the arguments are invalid.
std::optional<TileArgs> parse_tile_args(std::span<const std::string_view> args, std::ostream& err) {
  TileArgs parsed;
  bool have_case_path = false;
  for (std::size_t i = 0; i < args.size(); ++i) {
    const std::string_view a = args[i];
    if (a.starts_with("--")) {
      if (!parse_tile_option(args, i, parsed, err)) {
        return std::nullopt;
      }
    } else if (have_case_path) {
      report_usage_error(err, "unexpected argument '" + std::string(a) + "'");
      return std::nullopt;
    } else {
      parsed.case_path = a;
      have_case_path = true;
    }
  }
  if (!have_case_path) {
    report_usage_error(err, "tile requires a case file argument");
    return std::nullopt;
  }
  if (!parsed.out_dir) {
    report_usage_error(err, "tile requires --out-dir <dir>");
    return std::nullopt;
  }
  return parsed;
}
// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

/// `tile`: the grid case with its [tiling] applied (at the --tiling size),
/// solved and built as `run` would, written as CSV inventories
/// (io::write_case_inventory), with a short summary on `err`.
int tile_cmd(std::span<const std::string_view> args, std::ostream& /*out*/, std::ostream& err) {
  const std::optional<TileArgs> parsed = parse_tile_args(args, err);
  if (!parsed) {
    return 2;
  }
  const std::filesystem::path path(std::string(parsed->case_path));
  if (!std::ifstream(path)) {
    report_usage_error(err, "cannot read '" + path.string() + "'");
    return 2;
  }
  if (!is_grid_case(path)) {
    report_usage_error(err, "tile needs a grid case (a [case] table)");
    return 2;
  }
  return run_reporting_errors(err, [&]() -> int {
    io::GridCase gc = io::read_grid_case(path);
    resize_tiling(parsed->tiling, gc);
    gc = io::apply_tiling(std::move(gc));
    const io::PreparedCase p = io::prepare_grid_case(gc);
    io::write_case_inventory(*parsed->out_dir, p, gc);
    err << "out_dir: " << parsed->out_dir->string() << '\n';
    err << "buses: " << p.solved.buses.size() << '\n';
    err << "generators: " << p.solved.generators.size() << '\n';
    err << "branches: " << p.solved.branches.size() << '\n';
    err << "pf_iterations: " << p.solution.iterations << '\n';
    return 0;
  });
}

/// `rt-report`: rt::format_report over the result files of each prefix.
int rt_report_cmd(std::span<const std::string_view> args, std::ostream& out, std::ostream& err) {
  const std::optional<detail::RtReportArgs> parsed = detail::parse_rt_report_args(args, err);
  if (!parsed) {
    return 2;
  }
  return run_reporting_errors(err, [&]() -> int {
    detail::check_report_plan(parsed->prefixes);
    std::vector<rt::RunFiles> runs;
    runs.reserve(parsed->prefixes.size());
    for (const std::filesystem::path& prefix : parsed->prefixes) {
      runs.push_back(detail::read_run_files(prefix));
    }
    out << rt::format_report(
        runs,
        {.seed = parsed->seed, .resamples = parsed->resamples, .unfinished = parsed->unfinished});
    return 0;
  });
}

/// `build-info`: io::build_facts, the [build] table of a run manifest, one
/// `key=value` line per key in key order, so a script can compare the
/// binary's commit with the checkout before it measures anything.
int build_info_cmd(std::span<const std::string_view> args, std::ostream& out, std::ostream& err) {
  if (!args.empty()) {
    report_usage_error(err, "build-info takes no arguments");
    return 2;
  }
  for (const auto& [key, value] : io::build_facts()) {
    out << key << '=' << value << '\n';
  }
  return 0;
}

/// A command that parses its arguments (usage error: exit 2 after the
/// message) and then runs, exit 0 unless it throws.
template <class Args, class Parse, class Run>
int parsed_command(std::span<const std::string_view> args, std::ostream& out, std::ostream& err,
                   Parse&& parse, Run&& run) {
  const std::optional<Args> parsed = parse(args, err);
  if (!parsed) {
    return 2;
  }
  return run_reporting_errors(err, [&]() -> int {
    run(*parsed, out);
    return 0;
  });
}

/// A command after `dommel`: its name and the function that runs it on the
/// arguments that follow it.
struct CommandEntry {
  std::string_view name;
  int (*fn)(std::span<const std::string_view>, std::ostream&, std::ostream&);
};

constexpr std::array<CommandEntry, 7> kCommands = {
    {{.name = "run", .fn = run_case_plain},
     {.name = "pf", .fn = pf_case},
     {.name = "compare", .fn = compare_cmd},
     {.name = "replay", .fn = replay_cmd},
     {.name = "tile", .fn = tile_cmd},
     {.name = "rt-report", .fn = rt_report_cmd},
     {.name = "build-info", .fn = build_info_cmd}}};

/// The command line without `--ui <value>`, and what it asked for.
struct UiOption {
  ui::UiChoice choice = ui::UiChoice::Auto;
  std::vector<std::string_view> args;
};

/// Removes `--ui plain|pretty|auto` from `args` wherever it stands. std::nullopt
/// after a usage error (reported on `err`).
std::optional<UiOption> strip_ui_option(std::span<const std::string_view> args, std::ostream& err) {
  UiOption result;
  for (std::size_t i = 0; i < args.size(); ++i) {
    // i < args.size(); std::span has no bounds-checked .at().
    // NOLINTNEXTLINE(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
    const std::string_view word = args[i];
    if (word != "--ui") {
      result.args.push_back(word);
      continue;
    }
    // NOLINTNEXTLINE(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
    const std::string_view value = i + 1 < args.size() ? args[i + 1] : std::string_view{};
    if (value == "plain") {
      result.choice = ui::UiChoice::Plain;
    } else if (value == "pretty") {
      result.choice = ui::UiChoice::Pretty;
    } else if (value == "static") {
      result.choice = ui::UiChoice::Static;
    } else if (value == "auto") {
      result.choice = ui::UiChoice::Auto;
    } else {
      report_usage_error(err, "--ui needs plain, pretty, static or auto");
      return std::nullopt;
    }
    ++i;
  }
  return result;
}

std::string_view env_text(const char* name) {
  const char* value =
      std::getenv(name);  // NOLINT(concurrency-mt-unsafe): read once, single thread.
  return value != nullptr ? std::string_view(value) : std::string_view{};
}

/// The colour depth of this invocation. Only the process's own stdout and
/// stderr can be terminals: a test's string streams never are.
ui::Depth depth_for(ui::UiChoice choice, const std::ostream& out, const std::ostream& err) {
  const ui::Environment env{
      .stdout_is_terminal = &out == &std::cout && ui::is_terminal(ui::Stream::Out),
      .stderr_is_terminal = &err == &std::cerr && ui::is_terminal(ui::Stream::Err),
      .no_color = env_text("NO_COLOR"),
      .term = env_text("TERM"),
      .colorterm = env_text("COLORTERM")};
  return ui::choose_depth(choice, env);
}

/// Whether the launch banner may move: an interactive terminal on all three
/// streams, colour on, and neither `--ui static` nor DOMMEL_NO_ANIMATION set.
bool banner_may_animate(ui::UiChoice choice, const std::ostream& out) {
  return choice != ui::UiChoice::Static && choice != ui::UiChoice::Pretty &&
         env_text("DOMMEL_NO_ANIMATION").empty() && &out == &std::cout &&
         ui::is_terminal(ui::Stream::Out) && ui::is_terminal(ui::Stream::In);
}

/// The launch banner, animated when it may be and static otherwise.
void show_banner(bool animate, std::ostream& out, const ui::Painter& paint) {
  if (animate && ui::play_banner(out, paint, version())) {
    return;
  }
  ui::print_banner(out, paint, version());
}

/// `dommel` with no command, `help` and `help <command>` on a terminal.
int pretty_help(std::span<const std::string_view> topic, std::ostream& out, std::ostream& err,
                const ui::Painter& paint, bool animate) {
  const bool all = !topic.empty() && topic.front() == "--all";
  if (topic.empty() || all) {
    show_banner(animate, out, paint);
    ui::print_help_index(out, paint, all);
    return 0;
  }
  // topic.size() >= 1 checked above.
  // NOLINTNEXTLINE(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
  const std::string_view word = topic[0];
  if (ui::print_help_command(out, paint, kUsage, word)) {
    return 0;
  }
  std::string message = "unknown command '" + std::string(word) + "'";
  if (const auto near = ui::suggest_command(word)) {
    message += "; did you mean '" + std::string(*near) + "'?";
  }
  report_usage_error(err, message);
  return 2;
}

/// The commands the UI layer answers in either mode, or std::nullopt.
std::optional<int> run_ui_command(std::string_view command, std::span<const std::string_view> rest,
                                  std::ostream& out, std::ostream& err, const ui::Painter& paint) {
  if (command == "show") {
    return ui::show_command(rest, out, err, paint);
  }
  return std::nullopt;
}

}  // namespace

int run(std::span<const std::string_view> raw_args, std::ostream& out, std::ostream& err) {
  const std::optional<UiOption> ui_option = strip_ui_option(raw_args, err);
  if (!ui_option) {
    return 2;
  }
  const std::span<const std::string_view> args = ui_option->args;
  const ui::Depth depth = depth_for(ui_option->choice, out, err);
  const ui::Painter paint(depth);
  const bool pretty = paint.colour();
  const bool animate = pretty && banner_may_animate(ui_option->choice, out);

  if (args.size() < 2) {
    if (pretty) {
      return pretty_help({}, out, err, paint, animate);
    }
    err << kUsage;
    return 2;
  }

  // args.size() >= 2 checked above; std::span has no bounds-checked .at().
  // NOLINTNEXTLINE(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
  const std::string_view command = args[1];
  if (command == "version" || command == "--version") {
    out << "dommel " << version() << '\n';
    return 0;
  }
  if (command == "help" || command == "--help") {
    if (pretty) {
      return pretty_help(args.subspan(2), out, err, paint, animate);
    }
    out << kUsage;
    return 0;
  }
  if (const std::optional<int> ui_status =
          run_ui_command(command, args.subspan(2), out, err, paint)) {
    return *ui_status;
  }
  if (command == "run" && pretty) {
    return run_case_pretty(args.subspan(2), out, err, depth);
  }
  const auto it = std::ranges::find(kCommands, command, &CommandEntry::name);
  if (it != kCommands.end()) {
    return it->fn(args.subspan(2), out, err);
  }

  report_usage_error(err, "unknown command '" + std::string(command) + "'");
  return 2;
}

int run_observed(std::span<const std::string_view> run_args, std::ostream& out, std::ostream& err,
                 ui::Progress& progress, LiveFeed* feed, const ObservedExtras* extras) {
  return run_case(run_args, out, err, nullptr, &progress, feed, extras);
}

}  // namespace dommel::cli
