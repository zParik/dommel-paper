#include "ui/batch_run.hpp"

#include "ui/tui_model.hpp"

#include <algorithm>
#include <array>
#include <cerrno>
#include <chrono>
#include <cstring>
#include <format>
#include <fstream>
#include <optional>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>

#if defined(__unix__) || defined(__APPLE__)
#include <fcntl.h>
#include <poll.h>
#include <signal.h>
#include <spawn.h>
#include <sys/resource.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

extern char** environ;  // NOLINT(readability-redundant-declaration): POSIX, for posix_spawn.
#define DOMMEL_BATCH_POSIX 1
#endif

namespace dommel::ui {

namespace {

// The stderr a child may leave in the summary lines kept: a guard on what
// the runner holds per case, far above a run summary (one line per
// specification).
constexpr std::size_t kMaxKeptBytes = 1024 * 1024;
constexpr int kPollMs = 200;
constexpr double kKibPerMib = 1024.0;

#ifdef DOMMEL_BATCH_POSIX

struct ChildResult {
  int status = 0;
  bool terminated = false;  ///< we sent SIGTERM
  double wall_s = 0.0;
  double peak_mib = 0.0;
  std::string kept;         ///< the summary lines of its stderr
  std::string spawn_error;  ///< posix_spawn's refusal, if any
};

class Fd {
 public:
  explicit Fd(int fd) : fd_(fd) {}
  Fd(const Fd&) = delete;
  Fd& operator=(const Fd&) = delete;
  ~Fd() {
    reset();
  }
  void reset() {
    if (fd_ >= 0) {
      ::close(fd_);
      fd_ = -1;
    }
  }
  [[nodiscard]] int get() const {
    return fd_;
  }

 private:
  int fd_;
};

// Appends the complete summary lines of `pending` to `kept`, leaving a
// partial last line in `pending`.
void keep_summary_lines(std::string& pending, std::string& kept) {
  std::size_t at = 0;
  while (true) {
    const std::size_t nl = pending.find('\n', at);
    if (nl == std::string::npos) {
      break;
    }
    const std::string_view line(pending.data() + at, nl - at);
    if (is_summary_line(line) && kept.size() + line.size() < kMaxKeptBytes) {
      kept.append(line);
      kept += '\n';
    }
    at = nl + 1;
  }
  pending.erase(0, at);
}

// VmHWM of a /proc/<pid>/status in KiB (nothing when absent: the process
// has exited, or the system has no /proc).
std::optional<double> vm_hwm_kib(const std::string& status_path) {
  std::ifstream f(status_path);
  for (std::string line; std::getline(f, line);) {
    if (line.starts_with("VmHWM:")) {
      try {
        return std::stod(line.substr(std::string_view("VmHWM:").size()));
      } catch (const std::exception&) {
        return std::nullopt;
      }
    }
  }
  return std::nullopt;
}

ChildResult run_child(const std::vector<std::string>& argv_text, const std::string& stdout_path,
                      const std::atomic<int>& stop) {
  ChildResult r;
  int pipe_fds[2] = {-1, -1};
  if (::pipe2(pipe_fds, O_CLOEXEC) != 0) {
    r.spawn_error = std::string("pipe2: ") + std::strerror(errno);
    return r;
  }
  Fd read_end(pipe_fds[0]);
  Fd write_end(pipe_fds[1]);
  posix_spawn_file_actions_t actions;
  posix_spawn_file_actions_init(&actions);
  posix_spawn_file_actions_addopen(&actions, 1, stdout_path.c_str(), O_WRONLY | O_CREAT | O_TRUNC,
                                   0644);
  posix_spawn_file_actions_adddup2(&actions, write_end.get(), 2);
  posix_spawnattr_t attr;
  posix_spawnattr_init(&attr);
  // Its own process group: the terminal's Ctrl-C reaches the batch only.
  posix_spawnattr_setflags(&attr, POSIX_SPAWN_SETPGROUP);
  posix_spawnattr_setpgroup(&attr, 0);
  std::vector<char*> argv;
  for (const std::string& a : argv_text) {
    argv.push_back(const_cast<char*>(a.c_str()));  // NOLINT: posix_spawn's char* const argv[]
  }
  argv.push_back(nullptr);
  // posix_spawn starts the child in the batch's own memory (vfork), and
  // exec carries that high-water mark into the child's ru_maxrss: wait4's
  // figure is the child's own peak only when it exceeds ours at the spawn.
  // Below that the peak is the child's VmHWM, read while it runs.
  const double own_hwm_kib = vm_hwm_kib("/proc/self/status").value_or(0.0);
  const auto start = std::chrono::steady_clock::now();
  pid_t pid = 0;
  const int rc = ::posix_spawn(&pid, argv.front(), &actions, &attr, argv.data(), environ);
  posix_spawn_file_actions_destroy(&actions);
  posix_spawnattr_destroy(&attr);
  write_end.reset();
  if (rc != 0) {
    r.spawn_error = std::format("posix_spawn {}: {}", argv_text.front(), std::strerror(rc));
    return r;
  }
  std::string pending;
  std::array<char, 4096> buf{};
  const std::string status_path = std::format("/proc/{}/status", pid);
  double sampled_kib = 0.0;
  while (true) {
    sampled_kib = std::max(sampled_kib, vm_hwm_kib(status_path).value_or(0.0));
    if (stop.load() >= static_cast<int>(BatchStop::Terminate) && !r.terminated) {
      ::kill(-pid, SIGTERM);
      r.terminated = true;
    }
    pollfd p{.fd = read_end.get(), .events = POLLIN, .revents = 0};
    const int ready = ::poll(&p, 1, kPollMs);
    if (ready < 0 && errno == EINTR) {
      continue;
    }
    if (ready == 0) {
      continue;
    }
    const ssize_t n = ::read(read_end.get(), buf.data(), buf.size());
    if (n < 0 && errno == EINTR) {
      continue;
    }
    if (n <= 0) {
      break;
    }
    pending.append(buf.data(), static_cast<std::size_t>(n));
    keep_summary_lines(pending, r.kept);
  }
  pending += '\n';
  keep_summary_lines(pending, r.kept);
  rusage usage{};
  while (::wait4(pid, &r.status, 0, &usage) < 0 && errno == EINTR) {
  }
  r.wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  // Linux reports ru_maxrss in KiB.
  const auto maxrss_kib = static_cast<double>(usage.ru_maxrss);
  r.peak_mib = (maxrss_kib > own_hwm_kib ? maxrss_kib : sampled_kib) / kKibPerMib;
  return r;
}

void finish_row(BatchRow& row, const ChildResult& c) {
  if (!c.spawn_error.empty()) {
    row.status = BatchStatus::Failed;
    row.error = c.spawn_error;
    return;
  }
  row.wall_s = c.wall_s;
  row.peak_mib = c.peak_mib;
  read_run_summary(c.kept, row);
  if (c.terminated) {
    row.status = BatchStatus::Cancelled;
  } else if (WIFEXITED(c.status) && WEXITSTATUS(c.status) == 0) {
    row.status = BatchStatus::Ok;
  } else {
    row.status = BatchStatus::Failed;
    if (row.error.empty()) {
      row.error = WIFSIGNALED(c.status) ? std::format("killed by signal {}", WTERMSIG(c.status))
                                        : std::format("exit status {}", WEXITSTATUS(c.status));
    }
  }
}

#endif

}  // namespace

std::filesystem::path self_program() {
  return std::filesystem::read_symlink("/proc/self/exe");
}

void run_batch(std::span<const BatchCase> cases, const BatchOptions& options, BatchState& state,
               const std::function<void(std::size_t)>& on_row) {
#ifndef DOMMEL_BATCH_POSIX
  (void)cases;
  (void)options;
  (void)state;
  (void)on_row;
  throw std::runtime_error("dommel batch needs a POSIX system (posix_spawn, wait4)");
#else
  if (options.jobs == 0) {
    throw std::invalid_argument("run_batch: jobs must be at least 1");
  }
  {
    const std::scoped_lock lock(state.mutex);
    state.rows.clear();
    for (const BatchCase& c : cases) {
      state.rows.push_back({.case_name = c.name, .fidelity = options.fidelity});
    }
  }
  state.done.store(false);
  std::atomic<std::size_t> next{0};
  const auto worker = [&] {
    while (state.stop.load() == static_cast<int>(BatchStop::None)) {
      const std::size_t i = next.fetch_add(1);
      if (i >= cases.size()) {
        return;
      }
      {
        const std::scoped_lock lock(state.mutex);
        state.rows[i].status = BatchStatus::Running;
      }
      ChildResult c;
      try {
        std::string out_path = "/dev/null";
        if (options.csv_dir) {
          const std::filesystem::path csv = *options.csv_dir / (cases[i].name + ".csv");
          std::filesystem::create_directories(csv.parent_path());
          out_path = csv.string();
        }
        std::vector<std::string> argv = {options.program.string()};
        argv.insert(argv.end(), options.before_case.begin(), options.before_case.end());
        argv.push_back(cases[i].path.string());
        argv.insert(argv.end(), options.after_case.begin(), options.after_case.end());
        c = run_child(argv, out_path, state.stop);
      } catch (const std::exception& e) {
        c.spawn_error = e.what();
      }
      const std::optional<double> t_end_s = read_case_facts(cases[i].path).t_end_s;
      {
        const std::scoped_lock lock(state.mutex);
        finish_row(state.rows[i], c);
        if (state.rows[i].status == BatchStatus::Ok) {
          state.rows[i].sim_s = t_end_s;
        }
      }
      if (on_row) {
        on_row(i);
      }
    }
  };
  std::vector<std::jthread> workers;
  for (std::size_t k = 0; k < std::min(options.jobs, std::max<std::size_t>(cases.size(), 1)); ++k) {
    workers.emplace_back(worker);
  }
  workers.clear();  // joins
  state.done.store(true);
#endif
}

}  // namespace dommel::ui
