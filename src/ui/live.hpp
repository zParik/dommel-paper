#pragma once

#include "ui/style.hpp"

#include <atomic>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <iosfwd>
#include <string>
#include <string_view>
#include <thread>

namespace dommel::ui {

enum class Phase : std::uint8_t { Idle, Preparing, Running, Done };

/// What the simulation thread publishes after each chunk and the UI thread
/// reads. Plain atomics: the simulation never waits on the UI, and the UI
/// never touches the simulator.
struct Progress {
  std::atomic<Phase> phase{Phase::Idle};
  std::atomic<std::size_t> steps_done{0};
  std::atomic<std::size_t> steps_total{0};
  std::atomic<double> t_end_s{0.0};
  std::atomic<bool> cancel{false};  ///< Set by the UI; the run loop stops at the next chunk.
};

/// Steps per chunk that keep a chunk near `target_s` of wall time, given the
/// last chunk's `chunk` steps took `took_s`. Bounded to [1, remaining] and to
/// a doubling per call, so one slow chunk cannot make the next one huge.
[[nodiscard]] std::size_t next_chunk(std::size_t chunk, double took_s, double target_s,
                                     std::size_t remaining);

/// The status line of a run: spinner, phase, bar, percent, sim time, step
/// rate and time left. `rate_steps_s` and `eta_s` are negative when unknown.
[[nodiscard]] std::string status_line(const Painter& paint, Phase phase, std::size_t frame,
                                      double elapsed_s, std::size_t steps_done,
                                      std::size_t steps_total, double t_end_s, double rate_steps_s,
                                      std::size_t width);

/// Redraws one status line on `err` about ten times a second until it is
/// destroyed, then clears the line. Owns its thread; the destructor joins.
/// Only a pretty (coloured) painter should be given: a plain run starts none.
class LiveDisplay {
 public:
  LiveDisplay(std::ostream& err, const Painter& paint, const Progress& progress);
  LiveDisplay(const LiveDisplay&) = delete;
  LiveDisplay& operator=(const LiveDisplay&) = delete;
  ~LiveDisplay();

 private:
  void loop();

  std::ostream& err_;
  const Painter& paint_;
  const Progress& progress_;
  std::atomic<bool> stop_{false};
  std::thread thread_;
};

}  // namespace dommel::ui
