#include "io/rt_results.hpp"

#include "dommel/errors.hpp"

#include "build_facts_config.hpp"
#include "git_info.hpp"
#include "io/capped_file.hpp"
#include "io/format_text.hpp"
#include "io/manifest_toml.hpp"
#include "io/rt_choices.hpp"
#include "io/rt_system.hpp"
#include "io/text_file.hpp"
#include "io/tiling_toml.hpp"
#include "io/toml_fields.hpp"
#include "util/finite_checks.hpp"
#include "util/text.hpp"
#include <toml++/toml.hpp>

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstring>
#include <format>
#include <fstream>
#include <iterator>
#include <limits>
#include <optional>
#include <sstream>
#include <vector>

#if defined(__linux__)
#include <sys/resource.h>
#include <sys/utsname.h>
#endif

namespace dommel::io {

using detail::parse_hash;
using detail::parse_manifest_file;
using detail::string_table;
using detail::toml_int;

namespace {

constexpr std::uint64_t kFnvPrime = 0x100000001b3ULL;
constexpr std::string_view kUnavailable = "unavailable";
/// The per-CPU facts of a run with no solve CPU (lockstep).
constexpr std::string_view kUnpinned = "unpinned";
constexpr std::string_view kHistogramHeader = "quantity,ns,count";
constexpr std::string_view kTraceHeader = "solve,row,t_s,rule,flags,deadline_ns,start_ns,finish_ns";
constexpr std::string_view kCpuModelKey = "model name";
constexpr std::uint64_t kBytesPerKib = 1024;
// The manifest's [system] keys.
constexpr std::array<std::string_view, 16> kSystemKeys = {
    "host",          "kernel",       "kernel_version", "cmdline",
    "cpu_model",     "core_id",      "cpu_max_khz",    "governor",
    "clocksource",   "smt",          "isolated",       "nohz_full",
    "rt_runtime_us", "rt_period_us", "rlimit_rtprio",  "rlimit_memlock_kib"};
// The [system] keys that describe the solve CPU.
constexpr std::array<std::string_view, 3> kCpuKeys = {"governor", "cpu_max_khz", "core_id"};
// The manifest's [build] keys, in the order build_facts documents them.
constexpr std::array<std::string_view, 11> kBuildKeys = {
    "git_sha",      "git_dirty", "compiler", "build_type", "eigen",    "suitesparse",
    "tomlplusplus", "klu",       "sanitize", "tsan",       "cxx_flags"};

std::string with_suffix(const std::filesystem::path& prefix, std::string_view suffix) {
  return prefix.string() + std::string(suffix);
}

/// `size` as 8 bytes, least significant first (the framing of config_hash).
std::array<std::byte, 8> length_prefix(std::uint64_t size) {
  std::array<std::byte, 8> bytes{};
  for (std::byte& b : bytes) {
    b = static_cast<std::byte>(size & 0xffU);
    size >>= 8U;
  }
  return bytes;
}

/// The first way `facts` differs from the exact key set `keys`, or nothing.
std::optional<std::string> key_set_problem(const std::map<std::string, std::string>& facts,
                                           std::span<const std::string_view> keys) {
  for (const std::string_view key : keys) {
    if (!facts.contains(std::string(key))) {
      return "missing key '" + std::string(key) + "'";
    }
  }
  for (const auto& entry : facts) {
    if (std::ranges::find(keys, entry.first) == keys.end()) {
      return "unknown key '" + entry.first + "'";
    }
  }
  return std::nullopt;
}

// ---------------------------------------------------------------------------
// System and build facts
// ---------------------------------------------------------------------------

std::string compiler_name() {
#if defined(_MSC_VER)
  return "MSVC " + std::to_string(_MSC_FULL_VER);
#elif defined(__clang__)
  return __VERSION__;  // already starts with "Clang"
#else
  return std::string("GCC ") + __VERSION__;
#endif
}

/// Whether `path` exists. A path that cannot be examined (permission denied)
/// is an Error: an unreadable fact is not the same as an absent one.
bool file_present(const std::filesystem::path& path) {
  std::error_code ec;
  const bool present = std::filesystem::exists(path, ec);
  if (ec) {
    throw Error("run facts: cannot examine " + path.string() + ": " + ec.message());
  }
  return present;
}

#if defined(__linux__)
/// `path` trimmed, or "unavailable" when the machine has no such file (a VM
/// without cpufreq, a kernel without nohz_full). A file that exists and
/// cannot be read is an Error (read_text_file).
std::string sys_fact(const std::filesystem::path& path) {
  if (!file_present(path)) {
    return std::string(kUnavailable);
  }
  return std::string(util::trim_end(read_text_file(path)));
}

/// A resource limit as `ulimit` prints it: KiB for memory, "unlimited" for none.
template <class Resource>
std::string limit_text(Resource resource, std::uint64_t unit) {
  rlimit lim{};
  if (getrlimit(resource, &lim) != 0) {
    throw Error(std::string("run facts: getrlimit failed: ") +
                std::system_category().message(errno));
  }
  if (lim.rlim_cur == RLIM_INFINITY) {
    return "unlimited";
  }
  return std::to_string(static_cast<std::uint64_t>(lim.rlim_cur) / unit);
}

void add_uname_and_limits(std::map<std::string, std::string>& s) {
  utsname names{};
  if (uname(&names) != 0) {
    throw Error(std::string("run facts: uname failed: ") + std::system_category().message(errno));
  }
  s.insert_or_assign("host", std::string(std::data(names.nodename)));
  s.insert_or_assign("kernel", std::string(std::data(names.release)));
  s.insert_or_assign("kernel_version", std::string(std::data(names.version)));
  s.insert_or_assign("rlimit_rtprio", limit_text(RLIMIT_RTPRIO, 1));
  s.insert_or_assign("rlimit_memlock_kib", limit_text(RLIMIT_MEMLOCK, kBytesPerKib));
}

/// The RT-throttle values the paced-run check reads, through the same
/// function (io::read_rt_throttle_facts).
void add_throttle_facts(std::map<std::string, std::string>& s) {
  const rt::RtThrottleFacts facts = read_rt_throttle_facts();
  s.insert_or_assign("rt_runtime_us", std::string(util::trim_end(facts.runtime_us)));
  s.insert_or_assign("rt_period_us", std::string(util::trim_end(facts.period_us)));
  s.insert_or_assign("isolated", std::string(util::trim_end(facts.isolated)));
}
#endif

// ---------------------------------------------------------------------------
// Manifest
// ---------------------------------------------------------------------------

toml::table run_table(const RunManifest& m) {
  toml::table t;
  t.insert("label", m.label);
  t.insert("load", m.load);
  t.insert("case", m.case_path);
  t.insert("config_hash", detail::hex64(m.config_hash));
  t.insert("config_files", detail::string_array(m.config_files));
  t.insert("dt_s", m.dt_s);
  t.insert("settle_s", m.settle_s);
  t.insert("backend", m.backend);
  t.insert("cda", m.cda);
  t.insert("event_step", m.event_step);
  t.insert("record_every", toml_int(m.record_every, "record_every"));
  t.insert("steps", toml_int(m.steps, "steps"));
  t.insert("mode", std::string(detail::choice_name(detail::kModes, m.summary.mode)));
  return t;
}

toml::table paced_table(const rt::PacedConfig& p) {
  toml::table t;
  t.insert("scheduling", std::string(detail::choice_name(detail::kSchedulings, p.scheduling)));
  t.insert("priority", p.priority);
  t.insert("cpu", p.cpu);
  if (p.io_cpu) {
    t.insert("io_cpu", *p.io_cpu);
  }
  t.insert("wait", std::string(detail::choice_name(detail::kWaits, p.wait)));
  t.insert("miss_policy", std::string(detail::choice_name(detail::kPolicies, p.miss_policy)));
  t.insert("max_misses", toml_int(p.max_misses, "max_misses"));
  t.insert("lock_memory", p.lock_memory);
  t.insert("trace_solves", toml_int(p.trace_solves, "trace_solves"));
  if (p.allow_unthrottled_cpu) {
    t.insert("allow_unthrottled_cpu", *p.allow_unthrottled_cpu);
  }
  return t;
}

toml::table memory_table(const rt::LockedMemoryPlan& plan) {
  toml::table t;
  t.insert("vmsize_bytes", toml_int(plan.vmsize_bytes, "vmsize_bytes"));
  t.insert("recorder_bytes", toml_int(plan.recorder_bytes, "recorder_bytes"));
  t.insert("result_bytes", toml_int(plan.result_bytes, "result_bytes"));
  t.insert("ring_bytes", toml_int(plan.ring_bytes, "ring_bytes"));
  t.insert("total_bytes", toml_int(rt::locked_total(plan), "total_bytes"));
  return t;
}

/// The solvers a run can have run (Simulator::backend_name), never "auto".
bool is_solver(std::string_view backend) {
  return backend == "eigen" || backend == "klu";
}

/// How a run ended, as [outcome] status says it.
enum class Status : std::uint8_t { Completed, Aborted };
constexpr detail::Choices<Status, 2> kStatuses = {
    {{"completed", Status::Completed}, {"aborted", Status::Aborted}}};
constexpr detail::Choices<rt::MissKind, 2> kMissKinds = {
    {{"compute", rt::MissKind::Compute}, {"interface", rt::MissKind::Interface}}};

/// The wall-clock counters (compute misses, backlog, end offset, locked
/// memory) exist for a paced run only: a lockstep run has no deadlines, and
/// zeros would read as measured. The end offset is the last solve's, which
/// an aborted run does not have. An aborted run names its error and, when a
/// miss ended it, the miss.
toml::table outcome_table(const rt::RunSummary& s, const std::optional<rt::RunAbort>& abort) {
  toml::table t;
  t.insert("status", std::string(detail::choice_name(kStatuses,
                                                     abort ? Status::Aborted : Status::Completed)));
  t.insert("solves", toml_int(s.solves, "solves"));
  t.insert("interface_misses", toml_int(s.interface_misses, "interface_misses"));
  t.insert("held_values", toml_int(s.held_values, "held_values"));
  if (s.mode == rt::Mode::Paced) {
    t.insert("compute_misses", toml_int(s.compute_misses, "compute_misses"));
    t.insert("max_backlog_ns", s.max_backlog_ns);
    t.insert("locked_kib", toml_int(s.locked_kib, "locked_kib"));
    if (!abort) {
      t.insert("end_offset_ns", s.end_offset_ns);
    }
  }
  if (abort) {
    t.insert("error", abort->error);
  }
  if (abort && abort->miss) {
    t.insert("miss", std::string(detail::choice_name(kMissKinds, abort->miss->kind)));
    t.insert("miss_solve", toml_int(abort->miss->solve, "miss_solve"));
    t.insert("miss_t_s", abort->miss->t_s);
  }
  return t;
}

/// The [run] times write_manifest refuses: a step that is not finite and
/// positive, a settle window that is not finite and >= 0.
void check_run_times(const RunManifest& m) {
  if (!util::is_positive_finite(m.dt_s)) {
    throw Error("manifest: dt_s must be finite and positive");
  }
  if (!util::is_nonnegative_finite(m.settle_s)) {
    throw Error("manifest: settle_s must be finite and >= 0");
  }
}

/// What write_manifest refuses to write: the faults read_manifest refuses to
/// read.
void check_manifest_fields(const RunManifest& m) {
  if (m.paced.has_value() != (m.summary.mode == rt::Mode::Paced)) {
    throw Error("manifest: paced settings only with mode = paced (and required then)");
  }
  if (m.memory.has_value() != (m.summary.mode == rt::Mode::Paced)) {
    throw Error("manifest: a memory plan with mode = paced only (and required then)");
  }
  check_run_times(m);
  if (m.config_files.empty()) {
    throw Error("manifest: config_files must list at least the case file");
  }
  if (!is_solver(m.backend)) {
    throw Error("manifest: backend must be eigen or klu, got '" + m.backend + "'");
  }
  if (const auto problem = key_set_problem(m.system, kSystemKeys)) {
    throw Error("manifest: [system] " + *problem);
  }
  if (const auto problem = key_set_problem(m.build, kBuildKeys)) {
    throw Error("manifest: [build] " + *problem);
  }
}

std::uint64_t read_config_hash(detail::Fields& f, const toml::table& run, const std::string& file) {
  const std::string text = f.string("config_hash");
  const std::optional<std::uint64_t> value = parse_hash(text);
  if (!value) {
    detail::fail(*run.get("config_hash"), file,
                 "run: 'config_hash' must be 0x and 16 lowercase hex digits, got '" + text + "'");
  }
  return *value;
}

/// One [external.<name>] table: exactly its three keys.
ExternalOutcome read_external(const toml::table& t, const std::string& file,
                              const std::string& name) {
  detail::Fields f(t, file, "external." + name);
  ExternalOutcome out;
  const std::string text = f.string("controller_config_hash");
  const std::optional<std::uint64_t> hash = parse_hash(text);
  if (!hash) {
    detail::fail(*t.get("controller_config_hash"), file,
                 "external." + name +
                     ": 'controller_config_hash' must be 0x and 16 lowercase hex digits, got '" +
                     text + "'");
  }
  out.controller_config_hash = *hash;
  out.unmatched = f.count("unmatched");
  out.unanswered = f.count("unanswered");
  out.receive_buffer_requested_bytes = f.count("receive_buffer_requested_bytes");
  out.receive_buffer_granted_bytes = f.count("receive_buffer_granted_bytes");
  f.finish();
  return out;
}

/// [external]: one table per external, keyed by its name.
std::map<std::string, ExternalOutcome> read_externals(const toml::table& t,
                                                      const std::string& file) {
  std::map<std::string, ExternalOutcome> out;
  for (const auto& [key, node] : t) {
    const std::string name(key.str());
    const toml::table* entry = node.as_table();
    if (entry == nullptr) {
      detail::fail(node, file, "external: '" + name + "' must be a table");
    }
    out.emplace(name, read_external(*entry, file, name));
  }
  return out;
}

toml::table externals_table(const std::map<std::string, ExternalOutcome>& externals) {
  toml::table t;
  for (const auto& [name, e] : externals) {
    toml::table entry;
    entry.insert("controller_config_hash", detail::hex64(e.controller_config_hash));
    entry.insert("unmatched", toml_int(e.unmatched, "unmatched"));
    entry.insert("unanswered", toml_int(e.unanswered, "unanswered"));
    entry.insert("receive_buffer_requested_bytes",
                 toml_int(e.receive_buffer_requested_bytes, "receive_buffer_requested_bytes"));
    entry.insert("receive_buffer_granted_bytes",
                 toml_int(e.receive_buffer_granted_bytes, "receive_buffer_granted_bytes"));
    t.insert(name, std::move(entry));
  }
  return t;
}

void read_run(const toml::table& t, const std::string& file, RunManifest& m) {
  detail::Fields f(t, file, "run");
  m.label = f.string("label");
  m.load = f.string("load");
  m.case_path = f.string("case");
  m.config_hash = read_config_hash(f, t, file);
  m.config_files = f.string_array("config_files");
  if (m.config_files.empty()) {
    detail::fail(*t.get("config_files"), file,
                 "run: 'config_files' must list at least the case file");
  }
  m.dt_s = f.number("dt_s");
  if (!util::is_positive_finite(m.dt_s)) {
    detail::fail(*t.get("dt_s"), file, "run: 'dt_s' must be finite and positive");
  }
  m.settle_s = f.number("settle_s");
  if (!util::is_nonnegative_finite(m.settle_s)) {
    detail::fail(*t.get("settle_s"), file, "run: 'settle_s' must be finite and >= 0");
  }
  m.backend = f.string("backend");
  if (!is_solver(m.backend)) {
    detail::fail(*t.get("backend"), file,
                 R"(run: 'backend' must be one of "eigen", "klu", got ")" + m.backend + "\"");
  }
  m.cda = f.boolean("cda");
  m.event_step = f.string("event_step", "cda_pair");
  if (m.event_step != "four_stage" && m.event_step != "cda_pair") {
    detail::fail(*t.get("event_step"), file,
                 R"(run: 'event_step' must be one of "four_stage", "cda_pair", got ")" +
                     m.event_step + "\"");
  }
  m.record_every = f.count("record_every");
  m.steps = f.count("steps");
  m.summary.mode = f.choice("mode", detail::kModes);
  f.finish();
}

rt::PacedConfig read_paced_table(const toml::table& t, const std::string& file) {
  detail::Fields f(t, file, "paced");
  rt::PacedConfig p;
  p.scheduling = f.choice("scheduling", detail::kSchedulings);
  p.priority = f.int32("priority");
  p.cpu = f.int32("cpu");
  if (t.contains("io_cpu")) {
    p.io_cpu = f.int32("io_cpu");
  }
  p.wait = f.choice("wait", detail::kWaits);
  p.miss_policy = f.choice("miss_policy", detail::kPolicies);
  p.max_misses = f.count("max_misses");
  p.lock_memory = f.boolean("lock_memory");
  p.trace_solves = f.count("trace_solves");
  if (t.contains("allow_unthrottled_cpu")) {
    p.allow_unthrottled_cpu = f.boolean("allow_unthrottled_cpu");
  }
  f.finish();
  return p;
}

/// [system] and [build] hold exactly their keys: a table with a missing key
/// would give a result row no provenance.
void check_key_set(const toml::table& t, const std::map<std::string, std::string>& facts,
                   std::span<const std::string_view> keys, const std::string& file,
                   std::string_view name) {
  if (const auto problem = key_set_problem(facts, keys)) {
    detail::fail(t, file, std::string(name) + ": " + *problem);
  }
}

/// An aborted run's error and, when [outcome] names one, its miss.
rt::RunAbort read_abort(const toml::table& t, detail::Fields& f) {
  rt::RunAbort abort{.error = f.string("error"), .miss = std::nullopt};
  if (t.contains("miss")) {
    abort.miss = rt::FatalMiss{.kind = f.choice("miss", kMissKinds),
                               .solve = f.count("miss_solve"),
                               .t_s = f.number("miss_t_s")};
  }
  return abort;
}

/// The [outcome] keys of `m.summary.mode` and its status (outcome_table),
/// each required, no other.
void read_outcome(const toml::table& t, const std::string& file, RunManifest& m) {
  detail::Fields f(t, file, "outcome");
  rt::RunSummary& s = m.summary;
  const bool aborted = f.choice("status", kStatuses) == Status::Aborted;
  s.solves = f.count("solves");
  s.interface_misses = f.count("interface_misses");
  s.held_values = f.count("held_values");
  if (s.mode == rt::Mode::Paced) {
    s.compute_misses = f.count("compute_misses");
    s.max_backlog_ns = f.integer64("max_backlog_ns");
    s.locked_kib = f.count("locked_kib");
    s.end_offset_ns = aborted ? 0 : f.integer64("end_offset_ns");
  }
  m.abort = aborted ? std::optional(read_abort(t, f)) : std::nullopt;
  f.finish();
}

std::map<std::string, std::string> read_string_table(const toml::table& t, const std::string& file,
                                                     std::string_view name) {
  std::map<std::string, std::string> facts;
  for (const auto& [key, node] : t) {
    const auto value = node.value_exact<std::string>();
    if (!value) {
      detail::fail(node, file,
                   std::string(name) + ": '" + std::string(key.str()) + "' must be a string");
    }
    facts.emplace(std::string(key.str()), *value);
  }
  return facts;
}

rt::LockedMemoryPlan read_memory_table(const toml::table& t, const std::string& file) {
  detail::Fields f(t, file, "memory");
  const rt::LockedMemoryPlan plan{.vmsize_bytes = f.count("vmsize_bytes"),
                                  .recorder_bytes = f.count("recorder_bytes"),
                                  .result_bytes = f.count("result_bytes"),
                                  .ring_bytes = f.count("ring_bytes")};
  const std::uint64_t total = f.count("total_bytes");
  if (total != rt::locked_total(plan)) {
    detail::fail(*t.get("total_bytes"), file,
                 std::format("memory: 'total_bytes' = {} is not the sum of the parts, {}", total,
                             rt::locked_total(plan)));
  }
  f.finish();
  return plan;
}

/// [paced] exists exactly for a paced run.
void read_paced_section(detail::Fields& top, const toml::table& run, const std::string& file,
                        RunManifest& m) {
  const toml::table* paced = top.table_opt("paced");
  const bool paced_mode = m.summary.mode == rt::Mode::Paced;
  if (paced == nullptr && paced_mode) {
    detail::fail(run, file, "run: mode = \"paced\" needs a [paced] table");
  }
  if (paced != nullptr && !paced_mode) {
    detail::fail(*paced, file, "paced: [paced] table only with mode = \"paced\"");
  }
  if (paced != nullptr) {
    m.paced = read_paced_table(*paced, file);
  }
}

/// [memory] exists exactly for a paced run.
void read_memory_section(detail::Fields& top, const toml::table& run, const std::string& file,
                         RunManifest& m) {
  const toml::table* memory = top.table_opt("memory");
  const bool paced_mode = m.summary.mode == rt::Mode::Paced;
  if (memory == nullptr && paced_mode) {
    detail::fail(run, file, "run: mode = \"paced\" needs a [memory] table");
  }
  if (memory != nullptr && !paced_mode) {
    detail::fail(*memory, file, "memory: [memory] table only with mode = \"paced\"");
  }
  if (memory != nullptr) {
    m.memory = read_memory_table(*memory, file);
  }
}

// ---------------------------------------------------------------------------
// Histogram files
// ---------------------------------------------------------------------------

void write_histogram_rows(std::ostream& out, std::string_view name, const rt::Histogram& h) {
  std::size_t ns = 0;
  for (const std::uint64_t n : h.bins()) {
    if (n != 0) {
      out << name << ',' << ns << ',' << n << '\n';
    }
    ++ns;
  }
  out << name << ",overflow," << h.overflow() << '\n';
  out << name << ",negative," << h.negative() << '\n';
  out << name << ",max," << h.max_ns() << '\n';
}

std::string histogram_text(std::span<const NamedHistogram> histograms) {
  std::ostringstream out;
  out << kHistogramHeader << '\n';
  for (const NamedHistogram& h : histograms) {
    write_histogram_rows(out, h.quantity, *h.histogram);
  }
  return out.str();
}

/// A decimal integer in canonical form: digits with an optional leading minus,
/// no plus sign and no leading zero (the writers print no other form).
template <class T>
std::optional<T> parse_integer(std::string_view text) {
  const std::string_view digits = text.starts_with('-') ? text.substr(1) : text;
  if (digits.empty() || (digits.size() > 1 && digits.front() == '0') ||
      (text.starts_with('-') && digits == "0")) {
    return std::nullopt;
  }
  return util::parse_whole<T>(text);
}

/// The three fields of a histogram row.
struct Row {
  std::string_view quantity;
  std::string_view ns;
  std::string_view count;
};

/// The closing rows of a quantity.
struct Totals {
  std::uint64_t overflow;
  std::uint64_t negative;
  std::int64_t max_ns;
};

/// One quantity while its rows are read.
struct Pending {
  explicit Pending(std::string_view name) : quantity(name) {}
  std::string_view quantity;
  rt::Histogram histogram;
  std::int64_t last_bin = -1;
  std::optional<std::uint64_t> overflow;
  std::optional<std::uint64_t> negative;
  std::optional<std::int64_t> max_ns;
  std::size_t max_line = 0;
};

class HistogramReader {
 public:
  HistogramReader(std::string file, std::span<const std::string_view> quantities)
      : file_(std::move(file)) {
    pending_.reserve(quantities.size());
    for (const std::string_view quantity : quantities) {
      pending_.emplace_back(quantity);
    }
  }

  void read_row(std::string_view line, std::size_t number) {
    const Row row = split(line, number);
    Pending& p = pending_for(row.quantity, number);
    if (row.ns == "overflow" || row.ns == "negative") {
      auto& slot = row.ns == "overflow" ? p.overflow : p.negative;
      set_once(slot, integer<std::uint64_t>(row.count, number), row.ns, row.quantity, number);
    } else if (row.ns == "max") {
      set_once(p.max_ns, integer<std::int64_t>(row.count, number), row.ns, row.quantity, number);
      p.max_line = number;
    } else {
      read_bin(p, row, number);
    }
  }

  std::vector<rt::Histogram> finish(std::size_t last_line) {
    std::vector<rt::Histogram> result;
    result.reserve(pending_.size());
    for (Pending& p : pending_) {
      result.push_back(close(p, last_line));
    }
    return result;
  }

  [[noreturn]] void fail(std::size_t line, std::string_view reason) const {
    throw NetlistError(file_ + ":" + std::to_string(line) + ": " + std::string(reason));
  }

 private:
  [[nodiscard]] Row split(std::string_view line, std::size_t number) const {
    const auto first = line.find(',');
    const auto second = first == std::string_view::npos ? first : line.find(',', first + 1);
    if (second == std::string_view::npos || line.find(',', second + 1) != std::string_view::npos) {
      fail(number, "expected 3 fields (quantity,ns,count)");
    }
    return {.quantity = line.substr(0, first),
            .ns = line.substr(first + 1, second - first - 1),
            .count = line.substr(second + 1)};
  }

  Pending& pending_for(std::string_view quantity, std::size_t number) {
    const auto it = std::ranges::find(pending_, quantity, &Pending::quantity);
    if (it == pending_.end()) {
      fail(number, "unknown quantity '" + std::string(quantity) + "'");
    }
    return *it;
  }

  template <class T>
  [[nodiscard]] T integer(std::string_view text, std::size_t number) const {
    const auto value = parse_integer<T>(text);
    if (!value) {
      fail(number, "'" + std::string(text) + "' is not an integer (digits only, no leading zero)");
    }
    return *value;
  }

  template <class T>
  void set_once(std::optional<T>& slot, T value, std::string_view row, std::string_view quantity,
                std::size_t number) const {
    if (slot) {
      fail(number, "duplicate '" + std::string(row) + "' row for '" + std::string(quantity) + "'");
    }
    slot = value;
  }

  void read_bin(Pending& p, const Row& row, std::size_t number) {
    const auto ns = integer<std::int64_t>(row.ns, number);
    const auto count = integer<std::uint64_t>(row.count, number);
    if (ns < 0 || ns >= rt::Histogram::kRangeNs) {
      fail(number, "bin " + std::to_string(ns) + " is outside [0, " +
                       std::to_string(rt::Histogram::kRangeNs) + ")");
    }
    if (ns <= p.last_bin) {
      fail(number, "bin " + std::to_string(ns) + " does not follow bin " +
                       std::to_string(p.last_bin) + " (bins ascend)");
    }
    if (count == 0) {
      fail(number, "bin " + std::to_string(ns) + " has count 0 (empty bins are not written)");
    }
    p.histogram.add_count(ns, count);
    p.last_bin = ns;
  }

  /// The three closing rows of `p`; the missing one is an error at `last_line`.
  [[nodiscard]] Totals totals(const Pending& p, std::size_t last_line) const {
    if (!p.max_ns || !p.overflow || !p.negative) {
      fail(last_line, "quantity '" + std::string(p.quantity) + "' has no " +
                          (!p.max_ns ? "max" : (!p.overflow ? "overflow" : "negative")) + " row");
    }
    return {.overflow = *p.overflow, .negative = *p.negative, .max_ns = *p.max_ns};
  }

  /// `max` must be the largest sample: the largest bin without overflow
  /// samples, a value past the bins with them.
  void check_max(const Pending& p, const Totals& t) const {
    const std::string quantity(p.quantity);
    const std::int64_t largest = std::max<std::int64_t>(p.last_bin, 0);
    if (t.overflow > 0 && t.max_ns < rt::Histogram::kRangeNs) {
      fail(p.max_line,
           "max of '" + quantity + "' is " + std::to_string(t.max_ns) +
               " but it has overflow samples (>= " + std::to_string(rt::Histogram::kRangeNs) + ")");
    }
    if (t.overflow == 0 && t.max_ns != largest) {
      fail(p.max_line, "max of '" + quantity + "' is " + std::to_string(t.max_ns) +
                           " but its largest sample is " + std::to_string(largest));
    }
  }

  /// Checks `max` and folds the overflow and negative counts in. Overflow
  /// samples were only counted, so they enter at `max`, the one value the
  /// file keeps.
  rt::Histogram close(Pending& p, std::size_t last_line) {
    const Totals t = totals(p, last_line);
    check_max(p, t);
    if (t.overflow > 0) {
      p.histogram.add_count(t.max_ns, t.overflow);
    }
    p.histogram.add_count(-1, t.negative);
    return std::move(p.histogram);
  }

  std::string file_;
  std::vector<Pending> pending_;
};

// ---------------------------------------------------------------------------
// Trace files
// ---------------------------------------------------------------------------

std::string trace_text(std::span<const rt::TraceRecord> records) {
  std::string text(kTraceHeader);
  text += '\n';
  for (const rt::TraceRecord& r : records) {
    text += std::format("{},{},{:.17g},{},{},{},{},{}\n", r.solve, r.row, r.t_s, r.rule, r.flags,
                        r.times.deadline_ns, r.times.start_ns, r.times.finish_ns);
  }
  return text;
}

/// The worst solves, the largest response f - D first, solve number breaking ties.
std::vector<rt::TraceRecord> worst_sorted(const rt::LatencyRecorder& rec) {
  std::vector<rt::TraceRecord> worst(rec.worst().begin(), rec.worst().end());
  std::ranges::sort(worst, [](const rt::TraceRecord& a, const rt::TraceRecord& b) {
    const std::int64_t ra = a.times.finish_ns - a.times.deadline_ns;
    const std::int64_t rb = b.times.finish_ns - b.times.deadline_ns;
    return ra != rb ? ra > rb : a.solve < b.solve;
  });
  return worst;
}

}  // namespace

namespace detail {

/// A counter as a TOML integer; Error above the int64 range TOML holds.
std::int64_t toml_int(std::uint64_t value, std::string_view key) {
  if (value > static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max())) {
    throw Error("manifest: '" + std::string(key) + "' = " + std::to_string(value) +
                " does not fit a TOML integer");
  }
  return static_cast<std::int64_t>(value);
}

toml::table string_table(const std::map<std::string, std::string>& facts) {
  toml::table t;
  for (const auto& [key, value] : facts) {
    t.insert(key, value);
  }
  return t;
}

toml::table parse_manifest_file(const std::filesystem::path& path) {
  try {
    return toml::parse(detail::read_capped(path, detail::kTomlFile), path.string());
  } catch (const toml::parse_error& e) {
    throw NetlistError(detail::format_error(e.source(), path.string(), e.description()));
  }
}

/// A hash as the manifest writes it: "0x" and 16 lowercase hex digits.
std::optional<std::uint64_t> parse_hash(std::string_view text) {
  constexpr std::size_t kDigits = 16;
  const bool shaped = text.size() == kDigits + 2 && text.starts_with("0x") &&
                      std::ranges::none_of(text.substr(2), [](char c) {
                        return !((c >= '0' && c <= '9') || (c >= 'a' && c <= 'f'));
                      });
  std::uint64_t value = 0;
  const char* const last = text.data() + text.size();
  if (!shaped || std::from_chars(text.data() + 2, last, value, 16).ptr != last) {
    return std::nullopt;
  }
  return value;
}

std::map<std::string, std::string> read_system_table(const toml::table& t,
                                                     const std::string& file) {
  std::map<std::string, std::string> facts = read_string_table(t, file, "system");
  check_key_set(t, facts, kSystemKeys, file, "system");
  return facts;
}

std::map<std::string, std::string> read_build_table(const toml::table& t, const std::string& file) {
  std::map<std::string, std::string> facts = read_string_table(t, file, "build");
  check_key_set(t, facts, kBuildKeys, file, "build");
  return facts;
}

}  // namespace detail

std::uint64_t fnv1a64(std::span<const std::byte> bytes, std::uint64_t state) noexcept {
  for (const std::byte b : bytes) {
    state ^= std::to_integer<std::uint64_t>(b);
    state *= kFnvPrime;
  }
  return state;
}

std::uint64_t config_hash(std::span<const std::filesystem::path> files) {
  std::uint64_t state = kFnvOffset;
  for (const auto& f : files) {
    const std::string text = detail::read_capped(f, detail::kConfigFile);
    state = fnv1a64(length_prefix(text.size()), state);
    state = fnv1a64(std::as_bytes(std::span(text.data(), text.size())), state);
  }
  return state;
}

std::vector<std::string> config_file_names(std::span<const std::filesystem::path> files,
                                           const std::filesystem::path& base_dir) {
  // Both sides absolute (relative ones against the working directory, an
  // empty base being the working directory itself), so a case named by a
  // relative path may name absolute files and the other way round: the name
  // is then a relative path that climbs out of the case directory.
  const std::filesystem::path base =
      std::filesystem::absolute(base_dir.empty() ? std::filesystem::path(".") : base_dir)
          .lexically_normal();
  std::vector<std::string> names;
  names.reserve(files.size());
  for (const auto& f : files) {
    const std::filesystem::path relative =
        std::filesystem::absolute(f).lexically_normal().lexically_relative(base);
    // Empty: different roots (Windows drives). A root left in the result: a
    // drive-relative path on Windows, which is no name under the base.
    if (relative.empty() || relative.has_root_path()) {
      throw Error("config files: '" + f.string() + "' has no path relative to '" + base.string() +
                  "' (different roots)");
    }
    names.push_back(relative.generic_string());
  }
  return names;
}

std::map<std::string, std::string> build_facts() {
  return {{"git_sha", DOMMEL_GIT_SHA},
          {"git_dirty", DOMMEL_GIT_DIRTY},
          {"compiler", compiler_name()},
          {"build_type", DOMMEL_BUILD_TYPE},
          {"eigen", std::string(build_config::kEigenVersion)},
          {"suitesparse", std::string(build_config::kSuiteSparseVersion)},
          {"tomlplusplus", std::string(build_config::kTomlplusplusVersion)},
          {"klu", std::string(build_config::kWithKlu)},
          {"sanitize", std::string(build_config::kSanitize)},
          {"tsan", std::string(build_config::kTsan)},
          {"cxx_flags", std::string(build_config::kCxxFlags)}};
}

std::string parse_cpu_model(std::istream& cpuinfo) {
  std::string line;
  while (std::getline(cpuinfo, line)) {
    if (!line.starts_with(kCpuModelKey)) {
      continue;
    }
    const auto colon = line.find(':');
    if (colon == std::string::npos) {
      continue;
    }
    const auto first = line.find_first_not_of(" \t", colon + 1);
    return first == std::string::npos ? std::string(kUnavailable)
                                      : std::string(util::trim_end(line.substr(first)));
  }
  if (cpuinfo.bad()) {
    throw Error("run facts: reading cpuinfo failed");
  }
  return std::string(kUnavailable);
}

std::string read_cpu_model(const std::filesystem::path& path) {
  if (!file_present(path)) {
    return std::string(kUnavailable);
  }
  std::ifstream in(path);
  if (!in) {
    throw Error("run facts: cannot open " + path.string());
  }
  return parse_cpu_model(in);
}

namespace {

/// The facts of solve CPU `cpu`, or "unpinned" for each when the run has none.
void add_cpu_facts(std::map<std::string, std::string>& s, [[maybe_unused]] std::optional<int> cpu) {
  for (const std::string_view key : kCpuKeys) {
    s.insert_or_assign(std::string(key), std::string(cpu ? kUnavailable : kUnpinned));
  }
#if defined(__linux__)
  if (!cpu) {
    return;
  }
  const std::filesystem::path cpu_dir =
      std::filesystem::path("/sys/devices/system/cpu") / ("cpu" + std::to_string(*cpu));
  s.insert_or_assign("governor", sys_fact(cpu_dir / "cpufreq/scaling_governor"));
  s.insert_or_assign("cpu_max_khz", sys_fact(cpu_dir / "cpufreq/cpuinfo_max_freq"));
  s.insert_or_assign("core_id", sys_fact(cpu_dir / "topology/core_id"));
#endif
}

}  // namespace

std::map<std::string, std::string> collect_system_facts(std::optional<int> cpu) {
  std::map<std::string, std::string> s;
#if defined(__linux__)
  const std::filesystem::path sys = "/sys/devices/system";
  s.insert_or_assign("clocksource", sys_fact(sys / "clocksource/clocksource0/current_clocksource"));
  s.insert_or_assign("smt", sys_fact(sys / "cpu/smt/control"));
  s.insert_or_assign("nohz_full", sys_fact(sys / "cpu/nohz_full"));
  s.insert_or_assign("cmdline", sys_fact("/proc/cmdline"));
  s.insert_or_assign("cpu_model", read_cpu_model("/proc/cpuinfo"));
  add_throttle_facts(s);
  add_uname_and_limits(s);
#else
  for (const std::string_view key : kSystemKeys) {
    s.insert_or_assign(std::string(key), std::string(kUnavailable));
  }
#endif
  add_cpu_facts(s, cpu);
  if (const auto problem = key_set_problem(s, kSystemKeys)) {
    throw Error("run facts: " + *problem);
  }
  return s;
}

void write_manifest(const std::filesystem::path& path, const RunManifest& m) {
  check_manifest_fields(m);
  toml::table doc;
  doc.insert("run", run_table(m));
  doc.insert("external", externals_table(m.externals));
  if (m.paced) {
    doc.insert("paced", paced_table(*m.paced));
  }
  if (m.memory) {
    doc.insert("memory", memory_table(*m.memory));
  }
  if (m.tiling) {
    doc.insert("tiling", detail::tile_spec_table(*m.tiling));
  }
  doc.insert("outcome", outcome_table(m.summary, m.abort));
  doc.insert("system", string_table(m.system));
  doc.insert("build", string_table(m.build));
  std::ostringstream text;
  text << toml::toml_formatter{doc} << '\n';  // the formatter ends without a newline
  detail::write_text(path, text.str(), "manifest");
}

RunManifest read_manifest(const std::filesystem::path& path) {
  const std::string file = path.string();
  const toml::table doc = parse_manifest_file(path);
  detail::Fields top(doc, file, "manifest");
  RunManifest m;
  const toml::table& run = top.table("run");
  read_run(run, file, m);
  m.externals = read_externals(top.table("external"), file);
  read_paced_section(top, run, file, m);
  read_memory_section(top, run, file, m);
  if (const toml::table* tiling = top.table_opt("tiling")) {
    m.tiling = detail::read_tile_spec(*tiling, file);
  }
  read_outcome(top.table("outcome"), file, m);
  m.system = detail::read_system_table(top.table("system"), file);
  m.build = detail::read_build_table(top.table("build"), file);
  top.finish();
  return m;
}

void write_histograms(const std::filesystem::path& path,
                      std::span<const NamedHistogram> histograms) {
  detail::write_text(path, histogram_text(histograms), "latency");
}

namespace {

/// The rows of a histogram file read from `in`; errors name `file`.
std::vector<rt::Histogram> read_histogram_stream(std::istream& in, const std::string& file,
                                                 std::span<const std::string_view> quantities) {
  HistogramReader reader(file, quantities);
  std::string line;
  std::size_t number = 1;
  const bool has_header = static_cast<bool>(std::getline(in, line));
  if (in.bad()) {
    reader.fail(number, "read failed");
  }
  if (!has_header || line != kHistogramHeader) {
    reader.fail(number, "expected header '" + std::string(kHistogramHeader) + "'");
  }
  while (std::getline(in, line)) {
    reader.read_row(line, ++number);
  }
  if (in.bad()) {
    reader.fail(number + 1, "read failed");
  }
  return reader.finish(number);
}

/// The last row of a delay file, before its count: replies that got no
/// delay sample (rt::IoThread::unmatched).
constexpr std::string_view kUnmatchedRow = "replies,unmatched,";
constexpr std::array<std::string_view, 2> kDelayQuantities = {"round_trip", "outbound"};

[[noreturn]] void fail_line(const std::string& file, std::size_t line, std::string_view reason) {
  throw NetlistError(file + ":" + std::to_string(line) + ": " + std::string(reason));
}

/// A delay file's text before its last row, and that row's count (none
/// when the last row is not a newline-terminated `replies,unmatched,<n>`).
struct DelayText {
  std::string body;
  std::optional<std::uint64_t> unmatched;
};

DelayText split_unmatched(const std::string& text) {
  if (!text.ends_with('\n')) {
    return {.body = text, .unmatched = std::nullopt};
  }
  const std::string_view rows(text.data(), text.size() - 1);  // without the last LF
  const std::size_t lf = rows.rfind('\n');
  const std::size_t start = lf == std::string_view::npos ? 0 : lf + 1;
  const std::string_view last = rows.substr(start);
  if (!last.starts_with(kUnmatchedRow)) {
    return {.body = text, .unmatched = std::nullopt};
  }
  return {.body = text.substr(0, start),
          .unmatched = parse_integer<std::uint64_t>(last.substr(kUnmatchedRow.size()))};
}

}  // namespace

std::vector<rt::Histogram> read_histograms(const std::filesystem::path& path,
                                           std::span<const std::string_view> quantities) {
  std::ifstream in(path, std::ios::binary);
  if (!in) {
    throw NetlistError(path.string() + ": cannot be opened");
  }
  return read_histogram_stream(in, path.string(), quantities);
}

void write_latency(const std::filesystem::path& prefix, const rt::LatencyRecorder& rec) {
  const rt::LatencyHistograms& h = rec.histograms();
  const std::array<NamedHistogram, 3> named = {
      {{.quantity = "compute", .histogram = &h.compute},
       {.quantity = "wake", .histogram = &h.wake},
       {.quantity = "response", .histogram = &h.response}}};
  write_histograms(with_suffix(prefix, ".hist.csv"), named);
  detail::write_text(with_suffix(prefix, ".trace.csv"), trace_text(rec.trace()), "latency");
  detail::write_text(with_suffix(prefix, ".worst.csv"), trace_text(worst_sorted(rec)), "latency");
}

rt::LatencyHistograms read_latency_histograms(const std::filesystem::path& hist_csv) {
  constexpr std::array<std::string_view, 3> kQuantities = {"compute", "wake", "response"};
  auto h = read_histograms(hist_csv, kQuantities);
  return {
      .compute = std::move(h.at(0)), .wake = std::move(h.at(1)), .response = std::move(h.at(2))};
}

void write_delays(const std::filesystem::path& path, const rt::Histogram& round_trip,
                  const rt::Histogram& outbound, std::uint64_t unmatched) {
  const std::array<NamedHistogram, 2> named = {
      {{.quantity = kDelayQuantities[0], .histogram = &round_trip},
       {.quantity = kDelayQuantities[1], .histogram = &outbound}}};
  detail::write_text(
      path, histogram_text(named) + std::string(kUnmatchedRow) + std::to_string(unmatched) + "\n",
      "latency");
}

DelayHistograms read_delays(const std::filesystem::path& path) {
  const std::string file = path.string();
  const std::string text = detail::read_capped(path, detail::kDelayHistograms);
  const DelayText split = split_unmatched(text);
  if (!split.unmatched) {
    const auto lines = static_cast<std::size_t>(std::ranges::count(text, '\n'));
    fail_line(file, text.ends_with('\n') ? std::max<std::size_t>(lines, 1) : lines + 1,
              "expected the last row '" + std::string(kUnmatchedRow) + "<n>'");
  }
  std::istringstream body(split.body);
  auto h = read_histogram_stream(body, file, kDelayQuantities);
  return {.round_trip = std::move(h.at(0)),
          .outbound = std::move(h.at(1)),
          .unmatched = *split.unmatched};
}

}  // namespace dommel::io
