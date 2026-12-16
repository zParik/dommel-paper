#pragma once
// Batch mode's runner: each case one `dommel run` child
// process in its own process group, a fixed number at a time, its stderr
// read for the run summary, its peak resident set from wait4. POSIX only.
#include "ui/batch.hpp"

#include <atomic>
#include <cstddef>
#include <filesystem>
#include <functional>
#include <mutex>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace dommel::ui {

struct BatchOptions {
  std::filesystem::path program;         ///< the binary to run (/proc/self/exe)
  std::vector<std::string> before_case;  ///< arguments before the case ("run")
  std::vector<std::string> after_case;   ///< run options after the case
  std::string fidelity = "EMT";          ///< the table's fidelity column
  std::size_t jobs = 1;
  std::optional<std::filesystem::path> csv_dir;  ///< --keep-csv: CSVs go here
};

/// Stop requests: the first stops after the running cases, the second
/// terminates them.
enum class BatchStop : int { None = 0, AfterRunning = 1, Terminate = 2 };

/// The rows the runner fills and the display reads, under `mutex`.
struct BatchState {
  std::mutex mutex;
  std::vector<BatchRow> rows;
  std::atomic<int> stop{0};
  std::atomic<bool> done{false};

  /// Raises the stop request one level (Ctrl-C, Esc).
  void request_stop() {
    int s = stop.load();
    while (s < static_cast<int>(BatchStop::Terminate) && !stop.compare_exchange_weak(s, s + 1)) {
    }
  }
  [[nodiscard]] std::vector<BatchRow> snapshot() {
    const std::scoped_lock lock(mutex);
    return rows;
  }
};

/// Runs `cases` (rows set up as Pending, one per case, before the first
/// child starts) and returns when every started child has exited.
/// `on_row` runs after each row's end, outside the lock. Error when the
/// platform has no posix_spawn.
void run_batch(std::span<const BatchCase> cases, const BatchOptions& options, BatchState& state,
               const std::function<void(std::size_t)>& on_row);

/// The path of the running binary (/proc/self/exe resolved).
[[nodiscard]] std::filesystem::path self_program();

}  // namespace dommel::ui
