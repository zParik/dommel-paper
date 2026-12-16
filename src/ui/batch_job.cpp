#include "ui/batch_job.hpp"

#include "dommel/errors.hpp"

#include "io/capped_file.hpp"
#include "io/rt_results.hpp"
#include "ui/tui.hpp"
#include "ui/tui_view.hpp"
#include "util/sha256.hpp"
#include <ftxui/component/component.hpp>
#include <ftxui/component/event.hpp>
#include <ftxui/component/screen_interactive.hpp>
#include <ftxui/screen/terminal.hpp>
#include <signal.h>

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <format>
#include <fstream>
#include <map>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <utility>

namespace dommel::ui {

namespace {

std::string json_string(std::string_view v) {
  std::string out = "\"";
  for (const char c : v) {
    if (c == '"' || c == '\\') {
      out += '\\';
      out += c;
    } else if (static_cast<unsigned char>(c) < 0x20) {
      out += std::format("\\u{:04x}", static_cast<unsigned char>(c));
    } else {
      out += c;
    }
  }
  return out + "\"";
}

std::filesystem::path new_results_dir(const std::filesystem::path& out) {
  const auto now = std::chrono::floor<std::chrono::seconds>(std::chrono::system_clock::now());
  const std::string stem = std::format("batch-{:%Y%m%dT%H%M%SZ}", now);
  std::filesystem::create_directories(out);
  // A second batch in the same second gets a suffix instead of sharing.
  constexpr int kMaxSuffix = 100;
  for (int k = 1; k <= kMaxSuffix; ++k) {
    const std::filesystem::path dir = out / (k == 1 ? stem : std::format("{}-{}", stem, k));
    if (std::filesystem::create_directory(dir)) {
      return dir;
    }
  }
  throw Error("dommel batch: " + (out / stem).string() + " and its suffixes exist already");
}

void write_text(const std::filesystem::path& path, std::string_view text) {
  std::ofstream f(path, std::ios::binary);
  f << text;
  if (!f) {
    throw Error("dommel batch: failed writing " + path.string());
  }
}

void write_manifest(const std::filesystem::path& dir, std::span<const BatchCase> cases,
                    const BatchOptions& o) {
  const std::map<std::string, std::string> facts = io::build_facts();
  const std::string binary = io::detail::read_capped(o.program, io::detail::kDommelBinary);
  std::string m = "{\n";
  m += "  \"note\": \"dommel batch timings come from the machine as it was during the run and "
       "are indicative; this is not a controlled benchmark\",\n";
  m += "  \"git_sha\": " + json_string(facts.at("git_sha")) + ",\n";
  m += "  \"git_dirty\": " + json_string(facts.at("git_dirty")) + ",\n";
  m += "  \"binary\": " + json_string(o.program.string()) + ",\n";
  m += "  \"binary_sha256\": " + json_string(util::sha256_hex(binary)) + ",\n";
  m += std::format("  \"jobs\": {},\n", o.jobs);
  m += "  \"fidelity\": " + json_string(o.fidelity) + ",\n";
  m += "  \"run_options\": [";
  for (std::size_t i = 0; i < o.after_case.size(); ++i) {
    m += (i == 0 ? "" : ", ") + json_string(o.after_case[i]);
  }
  m += "],\n  \"keep_csv\": " + std::string(o.csv_dir ? "true" : "false") + ",\n";
  m += "  \"cases\": [";
  for (std::size_t i = 0; i < cases.size(); ++i) {
    const std::string text = io::detail::read_capped(cases[i].path, io::detail::kTomlFile);
    m += std::format("{}\n    {{\"case\": {}, \"path\": {}, \"sha256\": {}}}", i == 0 ? "" : ",",
                     json_string(cases[i].name), json_string(cases[i].path.string()),
                     json_string(util::sha256_hex(text)));
  }
  m += "\n  ]\n}\n";
  write_text(dir / "manifest.json", m);
}

std::atomic<int>* g_stop = nullptr;  // NOLINT: the plain run's SIGINT handler reads it.

extern "C" void on_sigint(int /*signal*/) {
  if (g_stop != nullptr) {
    int s = g_stop->load();
    if (s < static_cast<int>(BatchStop::Terminate)) {
      g_stop->store(s + 1);
    }
  }
}

struct BatchArgs {
  std::vector<std::filesystem::path> files;
  std::optional<std::filesystem::path> dir;
  std::optional<std::string> filter;
  std::size_t jobs = 1;
  bool keep_csv = false;
  bool plain = false;
  std::filesystem::path out = "dommel-out";
  std::vector<std::string> run_options;
  std::string fidelity = "EMT";
};

constexpr std::string_view kBatchUsage =
    "usage: dommel batch [dir | case.toml...] [--filter <glob>] [--jobs N] [--keep-csv]\n"
    "                    [--out <dir>] [--fidelity emt|rms] [--backend auto|eigen|klu]\n"
    "                    [--no-cda] [--t-end <s>] [--ui plain|pretty]\n";

std::optional<BatchArgs> parse_batch_args(std::span<const std::string_view> args,
                                          std::ostream& err) {
  BatchArgs a;
  const auto value = [&](std::size_t& i) -> std::optional<std::string> {
    if (i + 1 >= args.size()) {
      err << "dommel: error: batch: " << args[i] << " needs a value\n" << kBatchUsage;
      return std::nullopt;
    }
    return std::string(args[++i]);
  };
  for (std::size_t i = 0; i < args.size(); ++i) {
    const std::string_view x = args[i];
    std::optional<std::string> v;
    if (x == "--keep-csv") {
      a.keep_csv = true;
    } else if (x == "--no-cda") {
      a.run_options.emplace_back(x);
    } else if (x == "--filter" || x == "--jobs" || x == "--out" || x == "--ui" ||
               x == "--fidelity" || x == "--backend" || x == "--t-end") {
      if (!(v = value(i))) {
        return std::nullopt;
      }
      if (x == "--filter") {
        a.filter = *v;
      } else if (x == "--out") {
        a.out = *v;
      } else if (x == "--ui") {
        a.plain = *v == "plain";
      } else if (x == "--jobs") {
        try {
          const long long n = std::stoll(*v);
          if (n < 1) {
            throw std::invalid_argument("below 1");
          }
          a.jobs = static_cast<std::size_t>(n);
        } catch (const std::exception&) {
          err << "dommel: error: batch: --jobs takes a whole number from 1, got '" << *v << "'\n";
          return std::nullopt;
        }
      } else {
        if (x == "--fidelity") {
          a.fidelity = *v == "rms" ? "RMS" : "EMT";
        }
        a.run_options.emplace_back(x);
        a.run_options.push_back(*v);
      }
    } else if (x.starts_with("--")) {
      err << "dommel: error: batch: unknown option '" << x << "'\n" << kBatchUsage;
      return std::nullopt;
    } else {
      a.files.emplace_back(std::string(x));
    }
  }
  if (a.files.size() == 1 && std::filesystem::is_directory(a.files.front())) {
    a.dir = a.files.front();
    a.files.clear();
  }
  return a;
}

void print_end(BatchJob& job, std::ostream& out) {
  out << '\n';
  for (const std::string& l : batch_tldr(job.state().snapshot())) {
    out << l << '\n';
  }
  out << "results: " << job.dir().string() << '\n';
}

// Plain mode: the header, each row as its case ends, then the TL;DR.
int plain_batch(std::vector<BatchCase> cases, BatchOptions o, const std::filesystem::path& dir,
                std::ostream& out) {
  std::mutex print_mutex;
  out << summary_tsv({}) << std::flush;
  BatchJob job(std::move(cases), std::move(o), dir, [&](const BatchRow& row) {
    const std::scoped_lock lock(print_mutex);
    out << summary_tsv_row(row) << '\n' << std::flush;
  });
  g_stop = &job.state().stop;
  struct sigaction action {};
  action.sa_handler = on_sigint;
  sigemptyset(&action.sa_mask);
  struct sigaction previous {};
  sigaction(SIGINT, &action, &previous);
  job.join();
  sigaction(SIGINT, &previous, nullptr);
  g_stop = nullptr;
  const std::scoped_lock lock(print_mutex);
  print_end(job, out);
  return std::ranges::any_of(job.state().snapshot(),
                             [](const BatchRow& r) { return r.status != BatchStatus::Ok; })
             ? 1
             : 0;
}

// The Batch screen: the table live, Esc or Ctrl-C to stop, q to leave
// when every case has ended.
int screen_batch(std::vector<BatchCase> cases, BatchOptions o, const std::filesystem::path& dir,
                 std::ostream& out) {
  ftxui::ScreenInteractive screen = ftxui::ScreenInteractive::Fullscreen();
  screen.ForceHandleCtrlC(false);
  BatchJob job(
      std::move(cases), std::move(o), dir,
      [&screen](const BatchRow&) { screen.PostEvent(ftxui::Event::Custom); },
      [&screen] { screen.PostEvent(ftxui::Event::Custom); });
  std::size_t cursor = 0;
  auto view = ftxui::Renderer([&] {
    const auto w = static_cast<std::size_t>(std::max(ftxui::Terminal::Size().dimx, 0));
    const auto h = static_cast<std::size_t>(std::max(ftxui::Terminal::Size().dimy, 0));
    const bool done = job.state().done.load();
    const int stop = job.state().stop.load();
    const std::string title = std::format(" Dommel batch  {} cases  {}   {}", job.size(),
                                          done       ? "DONE"
                                          : stop > 0 ? "STOPPING after the running cases"
                                                     : "RUNNING",
                                          job.dir().string());
    const std::string keys = done ? " up/down move  q quit"
                                  : " up/down move  esc stop after the running cases (twice: "
                                    "terminate them)";
    return to_element(batch_screen(job.state().snapshot(), title, w, h, cursor, keys));
  });
  view = ftxui::CatchEvent(view, [&](const ftxui::Event& e) {
    const bool done = job.state().done.load();
    if (e == ftxui::Event::ArrowDown || e == ftxui::Event::ArrowUp) {
      cursor = e == ftxui::Event::ArrowDown ? std::min(cursor + 1, job.size() - 1)
                                            : (cursor == 0 ? 0 : cursor - 1);
    } else if (e == ftxui::Event::Escape || e == ftxui::Event::CtrlC) {
      if (done) {
        screen.Exit();
      } else {
        job.state().request_stop();
      }
    } else if (e == ftxui::Event::Character('q') && done) {
      screen.Exit();
    }
    return true;
  });
  screen.Loop(view);
  job.join();
  print_end(job, out);
  return 0;
}

}  // namespace

BatchJob::BatchJob(std::vector<BatchCase> cases, BatchOptions options,
                   const std::filesystem::path& out, std::function<void(const BatchRow&)> on_row,
                   std::function<void()> on_done)
    : cases_(std::move(cases)),
      options_(std::move(options)),
      dir_(new_results_dir(out)),
      state_(std::make_unique<BatchState>()) {
  if (options_.csv_dir) {
    options_.csv_dir = dir_;
  }
  write_manifest(dir_, cases_, options_);
  thread_ = std::jthread([this, on_row = std::move(on_row), on_done = std::move(on_done)] {
    try {
      run_batch(cases_, options_, *state_, [this, &on_row](std::size_t i) {
        const std::vector<BatchRow> rows = state_->snapshot();
        {
          const std::scoped_lock lock(file_mutex_);
          write_text(dir_ / "summary.tsv", summary_tsv(rows));
        }
        if (on_row) {
          on_row(rows.at(i));
        }
      });
      const std::scoped_lock lock(file_mutex_);
      write_text(dir_ / "summary.tsv", summary_tsv(state_->snapshot()));
    } catch (const std::exception& e) {
      const std::scoped_lock lock(state_->mutex);
      for (BatchRow& r : state_->rows) {
        if (r.status == BatchStatus::Pending || r.status == BatchStatus::Running) {
          r.status = BatchStatus::Failed;
          r.error = e.what();
        }
      }
      state_->done.store(true);
    }
    // The last row's callback ran before run_batch set `done`.
    if (on_done) {
      on_done();
    }
  });
}

BatchJob::~BatchJob() {
  state_->stop.store(static_cast<int>(BatchStop::Terminate));
  join();
}

void BatchJob::join() {
  if (thread_.joinable()) {
    thread_.join();
  }
}

int run_batch_job(std::vector<BatchCase> cases, BatchOptions o, const std::filesystem::path& out,
                  bool screen, std::ostream& os) {
  return screen ? screen_batch(std::move(cases), std::move(o), out, os)
                : plain_batch(std::move(cases), std::move(o), out, os);
}

std::string jobs_refusal(std::size_t jobs) {
  if (jobs == 1) {
    return "";
  }
  std::string meminfo;
  {
    std::ifstream f("/proc/meminfo");
    meminfo.assign(std::istreambuf_iterator<char>(f), {});
  }
  const std::optional<double> avail = mem_available_mib(meminfo);
  if (!avail) {
    return "dommel batch: --jobs above 1 needs MemAvailable from /proc/meminfo, which this "
           "system does not give";
  }
  const std::size_t cap = max_jobs(*avail, kLargestCasePeakMiB);
  if (jobs <= cap) {
    return "";
  }
  return std::format(
      "dommel batch: --jobs {} needs about {} x {:.0f} MiB (the largest committed case's measured "
      "peak); MemAvailable is {:.0f} MiB, which holds {}",
      jobs, jobs, kLargestCasePeakMiB, *avail, cap);
}

int batch_command(std::span<const std::string_view> args, std::ostream& out, std::ostream& err) {
  if (!args.empty() && (args.front() == "--help" || args.front() == "-h")) {
    out << kBatchUsage
        << "Runs each case as one `dommel run` child process, --jobs at a time (default 1),\n"
           "and writes <out>/batch-<UTC>/summary.tsv and manifest.json (and the CSVs with\n"
           "--keep-csv). The first Ctrl-C (Esc on the screen) stops after the running cases;\n"
           "a second terminates them. Timings come from a shared machine and are indicative:\n"
           "this is not a controlled benchmark.\n";
    return 0;
  }
  const std::optional<BatchArgs> a = parse_batch_args(args, err);
  if (!a) {
    return 2;
  }
  std::vector<BatchCase> cases;
  try {
    cases = select_cases(a->dir.value_or(a->files.empty() ? "cases" : "."), a->files, a->filter);
  } catch (const std::exception& e) {
    err << "dommel: error: batch: " << e.what() << '\n';
    return 2;
  }
  if (cases.empty()) {
    err << "dommel: error: batch: no runnable case matches\n";
    return 2;
  }
  if (const std::string why = jobs_refusal(a->jobs); !why.empty()) {
    err << "dommel: error: " << why << '\n';
    return 2;
  }
  BatchOptions o;
  o.program = self_program();
  o.before_case = {"run"};
  o.after_case = a->run_options;
  o.fidelity = a->fidelity;
  o.jobs = a->jobs;
  if (a->keep_csv) {
    o.csv_dir = std::filesystem::path(".");
  }
  try {
    return run_batch_job(std::move(cases), std::move(o), a->out, !a->plain && full_screen_ok(),
                         out);
  } catch (const std::exception& e) {
    err << "dommel: error: " << e.what() << '\n';
    return 1;
  }
}

}  // namespace dommel::ui
