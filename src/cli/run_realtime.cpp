#include "dommel/errors.hpp"

#include "cli/realtime.hpp"
#include "cli/stop_signals.hpp"
#include "io/rt_choices.hpp"
#include "io/rt_results.hpp"
#include "io/rt_transport.hpp"
#include "io/toml_fields.hpp"
#include "rt/histogram.hpp"
#include "rt/run_summary.hpp"
#include "rt/session.hpp"
#include "rt/stop.hpp"
#include "util/text.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <format>
#include <map>
#include <optional>
#include <type_traits>
#include <utility>

namespace dommel::cli::detail {

namespace {

constexpr io::detail::Choices<RunMode, 3> kRunModes = {
    {{"offline", RunMode::Offline}, {"lockstep", RunMode::Lockstep}, {"paced", RunMode::Paced}}};

/// "'a' or 'b'", "'a', 'b' or 'c'": the spellings a usage error lists.
template <class E, std::size_t N>
std::string alternatives(const io::detail::Choices<E, N>& choices) {
  std::string out;
  for (std::size_t k = 0; k < N; ++k) {
    out += k == 0 ? "'" : (k + 1 == N ? " or '" : ", '");
    out += std::string(choices.at(k).first) + "'";
  }
  return out;
}

/// A usage-error message, or nothing when the value was taken.
using Problem = std::optional<std::string>;

template <class E, std::size_t N>
Problem set_choice(std::string_view option, std::string_view value,
                   const io::detail::Choices<E, N>& choices, std::optional<E>& field) {
  field = io::detail::find_choice(choices, value);
  if (field) {
    return std::nullopt;
  }
  return std::format("{} must be {}, got '{}'", option, alternatives(choices), value);
}

template <class T>
Problem set_integer(std::string_view option, std::string_view value, std::optional<T>& field) {
  const std::optional<T> v = util::parse_whole<T>(value);
  if (!v) {
    return std::format("{} must be {}, got '{}'", option,
                       std::is_signed_v<T> ? "an integer" : "a non-negative integer", value);
  }
  field = v;
  return std::nullopt;
}

/// An option that takes a value, and how the value is stored.
struct ValuedOption {
  std::string_view name;
  Problem (*set)(std::string_view option, std::string_view value, RealtimeArgs& a);
};

constexpr std::array<ValuedOption, 12> kValuedOptions = {{
    {.name = "--mode",
     .set = [](std::string_view o, std::string_view v,
               RealtimeArgs& a) { return set_choice(o, v, kRunModes, a.mode); }},
    {.name = "--wait",
     .set = [](std::string_view o, std::string_view v,
               RealtimeArgs& a) { return set_choice(o, v, io::detail::kWaits, a.wait); }},
    {.name = "--scheduling",
     .set =
         [](std::string_view o, std::string_view v, RealtimeArgs& a) {
           return set_choice(o, v, io::detail::kSchedulings, a.scheduling);
         }},
    {.name = "--miss-policy",
     .set = [](std::string_view o, std::string_view v,
               RealtimeArgs& a) { return set_choice(o, v, io::detail::kPolicies, a.miss_policy); }},
    {.name = "--priority",
     .set = [](std::string_view o, std::string_view v,
               RealtimeArgs& a) { return set_integer(o, v, a.priority); }},
    {.name = "--cpu",
     .set = [](std::string_view o, std::string_view v,
               RealtimeArgs& a) { return set_integer(o, v, a.cpu); }},
    {.name = "--io-cpu",
     .set = [](std::string_view o, std::string_view v,
               RealtimeArgs& a) { return set_integer(o, v, a.io_cpu); }},
    {.name = "--max-misses",
     .set = [](std::string_view o, std::string_view v,
               RealtimeArgs& a) { return set_integer(o, v, a.max_misses); }},
    {.name = "--latency-out",
     .set = [](std::string_view, std::string_view v, RealtimeArgs& a) -> Problem {
       a.latency_out = std::filesystem::path(std::string(v));
       return std::nullopt;
     }},
    {.name = "--replay-log",
     .set = [](std::string_view, std::string_view v, RealtimeArgs& a) -> Problem {
       a.replay_log = std::filesystem::path(std::string(v));
       return std::nullopt;
     }},
    {.name = "--label",
     .set = [](std::string_view, std::string_view v, RealtimeArgs& a) -> Problem {
       a.label = std::string(v);
       return std::nullopt;
     }},
    {.name = "--load",
     .set = [](std::string_view, std::string_view v, RealtimeArgs& a) -> Problem {
       a.load = std::string(v);
       return std::nullopt;
     }},
}};

// kRealtimeOptionNames (realtime.hpp) is this table's names, in order, then
// the flag parse_realtime_option tests by name.
static_assert(
    [] {
      for (std::size_t i = 0; i < kValuedOptions.size(); ++i) {
        if (kValuedOptions.at(i).name != kRealtimeOptionNames.at(i)) {
          return false;
        }
      }
      return kValuedOptions.size() + 1 == kRealtimeOptionNames.size() &&
             kRealtimeOptionNames.back() == "--allow-unthrottled-cpu";
    }(),
    "kRealtimeOptionNames must list kValuedOptions' names in order, then the flag");

/// Whether each option was given, with its name.
template <std::size_t N>
using GivenOptions = std::array<std::pair<bool, std::string_view>, N>;

/// The name of the first option given, in the array's order.
template <std::size_t N>
std::optional<std::string_view> first_given(const GivenOptions<N>& options) {
  for (const auto& [given, name] : options) {
    if (given) {
      return name;
    }
  }
  return std::nullopt;
}

/// The paced overrides, in the order an error names the first one given.
GivenOptions<8> paced_overrides(const RealtimeArgs& a) {
  return {{{a.wait.has_value(), "--wait"},
           {a.scheduling.has_value(), "--scheduling"},
           {a.priority.has_value(), "--priority"},
           {a.cpu.has_value(), "--cpu"},
           {a.io_cpu.has_value(), "--io-cpu"},
           {a.miss_policy.has_value(), "--miss-policy"},
           {a.max_misses.has_value(), "--max-misses"},
           {a.allow_unthrottled_cpu, "--allow-unthrottled-cpu"}}};
}

/// The case's table under `--mode`.
std::optional<rt::RealtimeConfig> selected_config(const io::GridCase& gc,
                                                  std::optional<RunMode> mode) {
  if (!mode) {
    return gc.realtime;
  }
  if (*mode == RunMode::Offline) {
    return std::nullopt;
  }
  const bool paced = *mode == RunMode::Paced;
  if (!gc.realtime) {
    throw NetlistError(
        std::format("--mode {} needs a [realtime] table in the case (its settings have no "
                    "defaults)",
                    paced ? "paced" : "lockstep"));
  }
  rt::RealtimeConfig cfg = *gc.realtime;
  if (paced && !cfg.paced) {
    throw NetlistError(
        "--mode paced: the case's [realtime] table is lockstep; paced mode needs its paced keys "
        "in the case file");
  }
  if (!paced) {
    cfg.mode = rt::Mode::Lockstep;
    cfg.paced.reset();
  }
  return cfg;
}

/// The result-file options need a run that writes result files.
void check_result_options(const RealtimeArgs& a, bool real_time) {
  if (a.latency_out && !real_time) {
    throw NetlistError(
        "--latency-out applies only to real-time runs (a [realtime] table or --mode "
        "lockstep|paced)");
  }
  if (a.label && !a.latency_out) {
    throw NetlistError("--label applies only with --latency-out");
  }
  if (a.load && !a.latency_out) {
    throw NetlistError("--load applies only with --latency-out");
  }
}

/// Preflight B8: `--scheduling normal` must validate on a fifo case, so it
/// clears what only fifo allows.
void apply_scheduling(rt::PacedConfig& p, const RealtimeArgs& a) {
  if (a.scheduling == rt::Scheduling::Normal) {
    p.scheduling = rt::Scheduling::Normal;
    p.priority = 0;
    p.allow_unthrottled_cpu.reset();
  } else if (a.scheduling == rt::Scheduling::Fifo) {
    if (!a.priority && p.scheduling != rt::Scheduling::Fifo) {
      throw NetlistError("--scheduling fifo needs --priority (the case's scheduling is normal)");
    }
    p.scheduling = rt::Scheduling::Fifo;
  }
  if (a.priority) {
    p.priority = *a.priority;
  }
  if (a.allow_unthrottled_cpu) {
    p.allow_unthrottled_cpu = true;
  }
}

void apply_paced_overrides(rt::PacedConfig& p, const RealtimeArgs& a) {
  apply_scheduling(p, a);
  p.wait = a.wait.value_or(p.wait);
  p.cpu = a.cpu.value_or(p.cpu);
  if (a.io_cpu) {
    p.io_cpu = a.io_cpu;
  }
  p.miss_policy = a.miss_policy.value_or(p.miss_policy);
  p.max_misses = a.max_misses.value_or(p.max_misses);
}

std::string quantile_text(const rt::Histogram& h, rt::Level level) {
  const rt::Quantile q = h.quantile(level);
  return (q.overflow ? ">" : "") + std::to_string(q.ns);
}

void print_quantiles(std::ostream& err, std::string_view name, const rt::Histogram& h) {
  err << std::format("{}: p50 {} p99 {} p99.9 {} p99.99 {} max {}\n", name,
                     quantile_text(h, rt::kP50), quantile_text(h, rt::kP99),
                     quantile_text(h, rt::kP999), quantile_text(h, rt::kP9999), h.max_ns());
}

void print_summary(std::ostream& err, const rt::RunSummary& s, const rt::LatencyRecorder* rec) {
  err << "mode: " << io::detail::choice_name(io::detail::kModes, s.mode) << '\n';
  err << "solves: " << s.solves << '\n';
  err << "compute_misses: " << s.compute_misses << '\n';
  err << "interface_misses: " << s.interface_misses << '\n';
  err << "held_values: " << s.held_values << '\n';
  err << "max_backlog_ns: " << s.max_backlog_ns << '\n';
  err << "end_offset_ns: " << s.end_offset_ns << '\n';
  err << "locked_kib: " << s.locked_kib << '\n';
  if (rec != nullptr) {
    print_quantiles(err, "compute_ns", rec->histograms().compute);
    print_quantiles(err, "response_ns", rec->histograms().response);
  }
}

/// Per external: its controller's config hash and, for a transported link,
/// the replies without a delay sample and the requests without a reply.
std::map<std::string, io::ExternalOutcome> external_outcomes(const rt::Session& session) {
  std::map<std::string, io::ExternalOutcome> out;
  for (const rt::ControllerConfigHash& h : session.controller_config_hashes()) {
    out[std::string(h.name)].controller_config_hash = h.hash;
  }
  for (const rt::ExternalReceiveBuffer& b : session.receive_buffers()) {
    io::ExternalOutcome& e = out[std::string(b.name)];
    e.receive_buffer_requested_bytes = b.buffer.requested_bytes;
    e.receive_buffer_granted_bytes = b.buffer.granted_bytes;
  }
  for (const rt::ExternalDelays& d : session.delays()) {
    io::ExternalOutcome& e = out[std::string(d.name)];
    e.unmatched = d.unmatched;
    e.unanswered = d.unanswered;
  }
  return out;
}

/// The run manifest of `gc` run as `cfg` (research integrity 3).
io::RunManifest manifest_of(const io::GridCase& gc, const rt::RealtimeConfig& cfg,
                            const rt::Session& session, const rt::RunSummary& s,
                            const emt::Simulator& sim, const RealtimeArgs& a) {
  if (gc.source_files.empty()) {
    throw Error("run manifest: the case was not read from a file");
  }
  const std::filesystem::path& case_file = gc.source_files.front();
  io::RunManifest m;
  m.label = a.label.value_or("unlabelled");
  m.load = a.load.value_or("unrecorded");
  m.case_path = case_file.generic_string();
  m.config_hash = io::config_hash(gc.source_files);
  m.config_files = io::config_file_names(gc.source_files, case_file.parent_path());
  m.externals = external_outcomes(session);
  m.dt_s = sim.dt();
  m.backend = std::string(sim.backend_name());
  m.cda = sim.cda();
  m.event_step = std::string(emt::event_step_name(sim.event_step()));
  m.record_every = sim.record_every();
  m.steps = sim.total_steps();
  m.paced = cfg.paced;
  m.memory = cfg.paced ? std::optional(session.memory_plan()) : std::nullopt;
  m.tiling = gc.applied_tiling;
  m.summary = s;
  if (const std::optional<rt::AbortedRun>& aborted = session.aborted()) {
    m.abort = aborted->abort;
  }
  m.system = io::collect_system_facts(cfg.paced ? std::optional(cfg.paced->cpu) : std::nullopt);
  m.build = io::build_facts();
  return m;
}

/// `<prefix>.io.<external>.hist.csv` for each transported controller: its
/// delays and unmatched replies.
void write_delay_files(const std::filesystem::path& prefix, const rt::Session& session) {
  for (const rt::ExternalDelays& d : session.delays()) {
    io::write_delays(prefix.string() + ".io." + std::string(d.name) + ".hist.csv", *d.round_trip,
                     *d.outbound, d.unmatched);
  }
}

/// Per transported controller, the requests that got no reply and the
/// replies without a delay sample: datagram loss shows here without
/// --latency-out. A nonzero count is a warning, printed also
/// when quiet: under hold a dead controller does not fail a short run.
/// Whether any controller left a request unanswered (kExitUnanswered).
bool print_externals(std::ostream& err, const rt::Session& session, bool quiet) {
  bool unanswered = false;
  for (const rt::ExternalDelays& d : session.delays()) {
    const bool unanswered_or_unmatched = d.unanswered != 0 || d.unmatched != 0;
    if (!quiet || unanswered_or_unmatched) {
      err << std::format("{}external {}: unanswered {} unmatched {}\n",
                         unanswered_or_unmatched ? "dommel: warning: " : "", d.name, d.unanswered,
                         d.unmatched);
    }
    unanswered = unanswered || d.unanswered != 0;
  }
  return unanswered;
}

/// A UDP receive buffer granted short of its request, printed whether or
/// not the run is quiet: a lagging controller would lose datagrams.
void report_receive_buffers(std::ostream& err, const rt::Session& session) {
  for (const rt::ExternalReceiveBuffer& b : session.receive_buffers()) {
    if (const auto w =
            io::receive_buffer_shortfall("external '" + std::string(b.name) + "'", b.buffer)) {
      err << "dommel: warning: " << *w << '\n';
    }
  }
}

/// --latency-out: the latency files of a paced run, each transported
/// controller's delays and the manifest.
void write_result_files(const io::GridCase& gc, const rt::RealtimeConfig& cfg,
                        const rt::Session& session, const rt::RunSummary& s,
                        const emt::Simulator& sim, const RealtimeArgs& args) {
  if (!args.latency_out) {
    return;
  }
  if (cfg.paced) {
    io::write_latency(*args.latency_out, session.latency());
  }
  write_delay_files(*args.latency_out, session);
  io::write_manifest(args.latency_out->string() + ".manifest.toml",
                     manifest_of(gc, cfg, session, s, sim, args));
}

/// session.run(); a run that an Error ends (a miss, a reply timeout, a
/// transport failure, a stop request), lockstep or paced, writes its result
/// files as far as it got (its manifest's [outcome] says aborted) before
/// the error leaves. A failure to write them is reported on `err`, and the
/// run's own error is the one that leaves.
rt::RunSummary run_keeping_an_abort(rt::Session& session, const io::GridCase& gc,
                                    const rt::RealtimeConfig& cfg, const emt::Simulator& sim,
                                    const RealtimeArgs& args, std::ostream& err) {
  try {
    return session.run();
  } catch (const Error&) {
    if (const std::optional<rt::AbortedRun>& a = session.aborted()) {
      try {
        write_result_files(gc, cfg, session, a->summary, sim, args);
      } catch (const Error& e) {
        err << "dommel: error: writing the aborted run's result files: " << e.what() << '\n';
      }
    }
    throw;
  }
}

/// The exit status of a session whose run returned, every output written:
/// kExitUnanswered or 0, after each controller's counts (print_externals);
/// StopRequested when a signal came after the last solve.
int session_status(std::ostream& err, const rt::Session& session, bool quiet,
                   const StopSignals& signals) {
  const bool unanswered = print_externals(err, session, quiet);
  rt::check_stop(&signals.flag());
  return unanswered ? kExitUnanswered : 0;
}

}  // namespace

void report_usage_error(std::ostream& err, std::string_view message) {
  err << "dommel: error: " << message << '\n';
  err << "Run 'dommel help' for usage.\n";
}

std::optional<std::string_view> first_realtime_option(const RealtimeArgs& a) {
  if (a.mode) {
    return "--mode";
  }
  if (const auto name = first_given(paced_overrides(a))) {
    return name;
  }
  return first_given(GivenOptions<4>{{{a.latency_out.has_value(), "--latency-out"},
                                      {a.replay_log.has_value(), "--replay-log"},
                                      {a.label.has_value(), "--label"},
                                      {a.load.has_value(), "--load"}}});
}

// std::span has no bounds-checked .at(); `i` and `i + 1` are checked against
// args.size() before each index.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
OptionResult parse_realtime_option(std::span<const std::string_view> args, std::size_t& i,
                                   RealtimeArgs& out, std::ostream& err) {
  const std::string_view a = args[i];
  if (a == "--allow-unthrottled-cpu") {
    out.allow_unthrottled_cpu = true;
    return OptionResult::Parsed;
  }
  const auto* option = std::ranges::find(kValuedOptions, a, &ValuedOption::name);
  if (option == kValuedOptions.end()) {
    return OptionResult::NotMine;
  }
  if (i + 1 >= args.size()) {
    report_usage_error(err, std::string(a) + " requires an argument");
    return OptionResult::Invalid;
  }
  if (const Problem problem = option->set(a, args[++i], out)) {
    report_usage_error(err, *problem);
    return OptionResult::Invalid;
  }
  return OptionResult::Parsed;
}
// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

std::optional<rt::RealtimeConfig> effective_realtime(const io::GridCase& gc,
                                                     const RealtimeArgs& args) {
  std::optional<rt::RealtimeConfig> cfg = selected_config(gc, args.mode);
  check_result_options(args, cfg.has_value());
  if (cfg && cfg->paced) {
    apply_paced_overrides(*cfg->paced, args);
  } else if (const auto name = first_given(paced_overrides(args))) {
    throw NetlistError(std::string(*name) + " applies only to paced runs");
  }
  if (!cfg && !gc.externals.empty()) {
    throw NetlistError("external '" + gc.externals.front().name +
                       "': the case exchanges signals with an external controller; run it with "
                       "--mode lockstep or --mode paced");
  }
  if (cfg) {
    rt::validate(*cfg, gc.externals);
  }
  return cfg;
}

int run_session(emt::Simulator& sim, const io::GridCase& gc, const rt::RealtimeConfig& cfg,
                const RealtimeArgs& args, std::ostream& err, bool quiet) {
  const StopSignals signals;  // before the session: its hello wait reads the flag
  rt::Session session(sim, cfg,
                      {.externals = gc.externals,
                       .record_to = args.replay_log,
                       .replay_from = std::nullopt,
                       .config_hash = io::config_hash(gc.source_files),
                       .stop = &signals.flag()});
  report_receive_buffers(err, session);
  const rt::RunSummary s = run_keeping_an_abort(session, gc, cfg, sim, args, err);
  const rt::LatencyRecorder* rec = cfg.paced ? &session.latency() : nullptr;
  write_result_files(gc, cfg, session, s, sim, args);
  if (!quiet) {
    print_summary(err, s, rec);
  }
  return session_status(err, session, quiet, signals);
}

void apply_replay_options(const io::ReplayHeader& h, emt::Options& options) {
  if (h.backend == "eigen") {
    options.backend = emt::Backend::Eigen;
  } else if (h.backend == "klu") {
    options.backend = emt::Backend::Klu;
  } else {
    throw NetlistError("replay: the log names backend '" + h.backend + "' (eigen or klu)");
  }
  options.cda = h.cda;
  options.event_step = h.event_step;
  options.t_end = h.t_end_s;
  options.record_every = static_cast<std::size_t>(h.record_every);
}

rt::RealtimeConfig replay_config(const io::GridCase& gc) {
  if (gc.externals.empty()) {
    throw NetlistError("replay: the case has no [[external]] controllers to replay");
  }
  if (!gc.realtime) {
    throw NetlistError("replay: the case has no [realtime] table");
  }
  rt::RealtimeConfig cfg = *gc.realtime;
  cfg.mode = rt::Mode::Lockstep;
  cfg.paced.reset();
  rt::validate(cfg, gc.externals);
  return cfg;
}

int replay_session(emt::Simulator& sim, const io::GridCase& gc, const std::filesystem::path& log,
                   const RealtimeArgs& results, std::ostream& err, bool quiet) {
  const rt::RealtimeConfig cfg = replay_config(gc);
  const StopSignals signals;
  rt::Session session(sim, cfg,
                      {.externals = gc.externals,
                       .record_to = std::nullopt,
                       .replay_from = log,
                       .config_hash = io::config_hash(gc.source_files),
                       .stop = &signals.flag()});
  const rt::RunSummary s = run_keeping_an_abort(session, gc, cfg, sim, results, err);
  write_result_files(gc, cfg, session, s, sim, results);
  if (!quiet) {
    print_summary(err, s, nullptr);
  }
  return session_status(err, session, quiet, signals);
}

std::optional<ExpectedHash> parse_expected_hash(std::string_view text) {
  constexpr std::size_t kDigits = 16;
  const auto eq = text.find('=');
  if (eq == std::string_view::npos || eq == 0) {
    return std::nullopt;
  }
  const std::string_view hex = text.substr(eq + 1);
  const bool shaped = hex.size() == kDigits + 2 && hex.starts_with("0x") &&
                      std::ranges::all_of(hex.substr(2), [](char c) {
                        return (c >= '0' && c <= '9') || (c >= 'a' && c <= 'f');
                      });
  std::uint64_t hash = 0;
  if (!shaped ||
      std::from_chars(hex.data() + 2, hex.data() + hex.size(), hash, 16).ec != std::errc{}) {
    return std::nullopt;
  }
  return ExpectedHash{.external = std::string(text.substr(0, eq)), .hash = hash};
}

void check_expected_hashes(const io::ReplayHeader& h, std::span<const ExpectedHash> expected) {
  for (const ExpectedHash& e : expected) {
    const auto it = std::ranges::find(h.names, e.external);
    if (it == h.names.end()) {
      throw NetlistError("replay: --expect-controller-hash names external '" + e.external +
                         "', which the log does not have");
    }
    const std::uint64_t logged =
        h.controller_hashes.at(static_cast<std::size_t>(it - h.names.begin()));
    if (logged != e.hash) {
      throw NetlistError(
          std::format("replay: external '{}' reported controller config hash 0x{:016x} in the log; "
                      "--expect-controller-hash expects 0x{:016x}",
                      e.external, logged, e.hash));
    }
  }
}

}  // namespace dommel::cli::detail
