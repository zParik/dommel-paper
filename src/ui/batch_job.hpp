#pragma once
// One batch run with its results directory
//: the runner on its own thread, manifest.json written at the
// start, summary.tsv rewritten after every case. Used by `dommel batch` and
// by the terminal view's Batch screen.
#include "ui/batch.hpp"
#include "ui/batch_run.hpp"

#include <cstddef>
#include <filesystem>
#include <functional>
#include <memory>
#include <mutex>
#include <ostream>
#include <span>
#include <string>
#include <string_view>
#include <thread>
#include <vector>

namespace dommel::ui {

class BatchJob {
 public:
  /// Creates `<out>/batch-<UTC>/` and writes its manifest. `on_row` runs on
  /// a runner thread after each case (after summary.tsv is rewritten);
  /// `on_done` once after the batch has ended (state().done is true), so a
  /// screen can redraw its finished state.
  BatchJob(std::vector<BatchCase> cases, BatchOptions options, const std::filesystem::path& out,
           std::function<void(const BatchRow&)> on_row, std::function<void()> on_done = {});
  BatchJob(const BatchJob&) = delete;
  BatchJob& operator=(const BatchJob&) = delete;
  /// Terminates running children and joins.
  ~BatchJob();

  [[nodiscard]] BatchState& state() {
    return *state_;
  }
  [[nodiscard]] const std::filesystem::path& dir() const {
    return dir_;
  }
  [[nodiscard]] std::size_t size() const {
    return cases_.size();
  }
  void join();

 private:
  std::vector<BatchCase> cases_;
  BatchOptions options_;
  std::filesystem::path dir_;
  std::unique_ptr<BatchState> state_;
  std::mutex file_mutex_;
  std::jthread thread_;
};

/// The jobs the machine's free memory holds at kLargestCasePeakMiB each;
/// "" when `jobs` fits, else the refusal naming both numbers.
[[nodiscard]] std::string jobs_refusal(std::size_t jobs);

/// Runs `cases` into `<out>/batch-<UTC>/`: the Batch screen when `screen`,
/// else plain lines (summary.tsv rows as cases end, then the TL;DR).
[[nodiscard]] int run_batch_job(std::vector<BatchCase> cases, BatchOptions o,
                                const std::filesystem::path& out, bool screen, std::ostream& os);

/// `dommel batch`: plain lines, or the Batch screen on a
/// terminal.
[[nodiscard]] int batch_command(std::span<const std::string_view> args, std::ostream& out,
                                std::ostream& err);

}  // namespace dommel::ui
