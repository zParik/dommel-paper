#pragma once

// What a run shows while it advances: each formula's score so far,
// the monitor's scored signals, and the feed a
// display thread reads between the run's advance() calls. Engine-free (no
// simulator type), so the terminal UI library reads it without linking the
// engine.

#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

namespace dommel {

/// One formula's score after the monitor's samples so far.
/// Every range of a monitor is a
/// minimum, so `rho` only falls as samples arrive: a scored rho < 0 is the
/// final sign, and `decided` is set then or once the monitor has read
/// the formula's last sample, its horizon.
struct LiveFormulaScore {
  bool scored = false;               ///< At least one instant of the range is scored.
  double rho = 0.0;                  ///< The running minimum of the range (unit of the template).
  double t_s = 0.0;                  ///< The instant of rho.
  double sample_t_s = 0.0;           ///< The binding sample in the instant's window.
  double checked_through_t_s = 0.0;  ///< The monitor's last sample read, or -1 before the first.
  double decided_at_t_s = 0.0;       ///< The horizon: the last sample the formula reads.
  bool decided = false;              ///< The sign of rho cannot change any more.
};

/// How a monitor signal is formed, as far as a plot needs it: the
/// fundamental voltage envelope's minimum or maximum of a bus, else another
/// signal (a frequency mean, a RoCoF quotient, a damping-derived signal).
enum class LiveTraceRule : std::uint8_t { Other, EnvelopeMin, EnvelopeMax };

/// One monitor signal of a live trace: its label as the monitor formats it,
/// its specification in case order, its rule and, for an envelope, its bus.
struct LiveTraceSignal {
  std::string label = {};
  std::size_t spec = 0;
  LiveTraceRule rule = LiveTraceRule::Other;
  int bus = 0;
};

/// Bit of LiveTraceView::states: the signal is present (not masked) at the
/// row (the fidelity trace's kPresentAtRow).
inline constexpr std::uint8_t kLivePresent = 1;

/// A monitor's signals at each of its samples, row-major (row r, signal i at
/// values[r * signals.size() + i]), sized at prepare() and never moved after
/// it. Rows below the count the run publishes are final.
struct LiveTraceView {
  double row_step_s = 0.0;
  std::size_t rows_planned = 0;
  const double* values = nullptr;
  const std::uint8_t* states = nullptr;
  std::vector<LiveTraceSignal> signals = {};
};

/// A copy of T per generation, handed from one writer thread to one reader
/// thread without a lock (a triple buffer): the writer fills the back slot
/// and swaps it with the middle one; the reader swaps the middle slot with
/// its front one when it is newer. Neither waits, and the reader never sees
/// a slot the writer is filling. Each slot carries its generation at both
/// ends, so a test can check a record is never torn.
template <class T>
class TripleBuffer {
 public:
  struct Slot {
    std::uint64_t generation_begin = 0;
    T value{};
    std::uint64_t generation_end = 0;
  };

  /// Each slot set to `prototype` (sizes a container once, outside any loop).
  void reset(const T& prototype) {
    for (Slot& s : slots_) {
      s = Slot{.generation_begin = 0, .value = prototype, .generation_end = 0};
    }
    back_ = 0;
    middle_.store(1, std::memory_order_relaxed);
    front_ = 2;
    generation_ = 0;
  }
  /// Writer: the slot to fill, stamped with the next generation at its
  /// start; publish() stamps its end.
  [[nodiscard]] T& back() {
    Slot& s = slots_.at(back_);
    s.generation_begin = generation_ + 1;
    return s.value;
  }
  /// Writer: publishes the back slot as the newest generation.
  void publish() {
    Slot& s = slots_.at(back_);
    ++generation_;
    s.generation_end = generation_;
    back_ = static_cast<std::uint8_t>(
        middle_.exchange(static_cast<std::uint8_t>(back_ | kFresh), std::memory_order_acq_rel) &
        kIndex);
  }
  /// Reader: the newest published slot (the same one again when nothing new
  /// was published since the last call).
  [[nodiscard]] const Slot& read() {
    if ((middle_.load(std::memory_order_relaxed) & kFresh) != 0) {
      front_ =
          static_cast<std::uint8_t>(middle_.exchange(front_, std::memory_order_acq_rel) & kIndex);
    }
    return slots_.at(front_);
  }

 private:
  static constexpr std::uint8_t kIndex = 3;
  static constexpr std::uint8_t kFresh = 4;
  std::array<Slot, 3> slots_{};
  std::uint8_t back_ = 0;
  std::atomic<std::uint8_t> middle_{1};
  std::uint8_t front_ = 2;
  std::uint64_t generation_ = 0;
};

/// A recorded column of the run's Result, by name, and where its rows live.
struct LiveColumn {
  std::string name = {};
  const double* data = nullptr;
};

/// A specification of the case as the display shows it: its name, template,
/// unit, where its constants come from (the engine's own citation, or "case
/// file"), its limit levels in its unit with their labels, the run's
/// sampling-bound estimate when known, and its formulas' range in the
/// formula list.
struct LiveBand {
  double level = 0.0;
  std::string label = {};
  /// The signal the band bounds: an envelope's under levels bound
  /// vt_fund_min, its over levels vt_fund_max; Other for a band on the
  /// specification's own signal (a frequency band).
  LiveTraceRule bounds = LiveTraceRule::Other;
};
struct LiveSpec {
  std::string name = {};
  std::string kind = {};
  std::string unit = {};
  std::string source = {};
  std::vector<LiveBand> bands = {};
  std::size_t first_formula = 0;
  std::size_t formulas = 0;
};
struct LiveFormula {
  static constexpr std::size_t kNoTrace = static_cast<std::size_t>(-1);
  std::string label = {};
  std::size_t spec = 0;
  /// The live trace (LiveLayout::traces) holding the signals this formula
  /// reads, kNoTrace when the run has no trace.
  std::size_t trace = kNoTrace;
  std::vector<std::size_t> signals = {};  ///< Indices into that trace's signals.
};

/// A mark on the time axis: an event (fault, opening, trip) or a scripted
/// perturbation's window.
struct LiveMark {
  double t_s = 0.0;
  double duration_s = 0.0;
  std::string label = {};
  bool attack = false;  ///< A scripted [[perturbation]] window, not a network event.
};

/// What the run thread resolves once after prepare(): the run's grid, its
/// recorded columns, its live traces (or why there are none), its
/// specifications and formulas, and its marks. Never changed after
/// LiveFeed::publish_layout().
struct LiveLayout {
  std::string fidelity = {};  ///< "EMT" or "RMS".
  double dt_s = 0.0;
  double t_end_s = 0.0;
  std::size_t rows_planned = 0;
  const double* time = nullptr;
  std::vector<LiveColumn> columns = {};
  std::vector<LiveTraceView> traces = {};
  std::string trace_note = {};  ///< Why there is no trace (empty when there is one).
  std::vector<LiveSpec> specs = {};
  std::vector<LiveFormula> formulas = {};
  std::vector<LiveMark> marks = {};
};

/// One relay element's trip margin after the run, as the engine's
/// TripMargin holds it: positive while
/// the element has not tripped, the distance by which its closest window
/// missed, in `unit`; that window starts at `t_s`. `scored` is false when the
/// device tripped on another element before this one had a whole window.
struct LiveTripMargin {
  std::string device = {};
  std::string element = {};  ///< the engine's element name ("27 < 0.45 pu for 0.15 s")
  std::string unit = {};
  bool scored = false;
  double margin = 0.0;
  bool tripped = false;
  bool tie = false;
  double t_s = 0.0;
};

/// One trip decision of the run (the engine's TripRecord).
struct LiveTrip {
  std::string device = {};
  std::vector<std::string> elements = {};
  double t_s = 0.0;
  bool after_the_run = false;  ///< decided at the end: recorded, nothing applied
};

/// The run's protection outcome: every element's margin and every trip.
struct LiveProtection {
  std::vector<LiveTripMargin> margins = {};
  std::vector<LiveTrip> trips = {};
};

/// The scores of one generation, in LiveLayout::formulas order.
using LiveScores = std::vector<LiveFormulaScore>;

/// The channel from the run thread to the display thread. The run thread
/// calls publish_layout() once after prepare(), then publish_counts() and the
/// scores' publish() after each advance(); the display thread reads layout()
/// (null until published), the counts and the newest scores. Rows below a
/// published count are written before the count's release store and never
/// written again, so the display reads them without a lock.
class LiveFeed {
 public:
  static constexpr std::size_t kMaxTraces = 2;

  /// Run thread: the layout, once per run, before any count.
  void publish_layout(LiveLayout layout) {
    if (ready_.load(std::memory_order_relaxed)) {
      throw std::logic_error("LiveFeed: the layout is published once per feed (one feed per run)");
    }
    if (layout.traces.size() > kMaxTraces) {
      throw std::invalid_argument("LiveFeed: at most kMaxTraces = 2 traces (common and native)");
    }
    layout_ = std::move(layout);
    scores_.reset(LiveScores(layout_.formulas.size()));
    ready_.store(true, std::memory_order_release);
  }
  /// Run thread: the rows recorded and each trace's rows, after advance().
  void publish_counts(std::size_t rows, std::span<const std::size_t> trace_rows) {
    for (std::size_t i = 0; i < trace_rows.size() && i < kMaxTraces; ++i) {
      trace_rows_.at(i).store(trace_rows[i], std::memory_order_release);
    }
    rows_.store(rows, std::memory_order_release);
  }
  [[nodiscard]] TripleBuffer<LiveScores>& scores() {
    return scores_;
  }

  /// Display thread: the layout once published, else null.
  [[nodiscard]] const LiveLayout* layout() const {
    return ready_.load(std::memory_order_acquire) ? &layout_ : nullptr;
  }
  [[nodiscard]] std::size_t rows() const {
    return rows_.load(std::memory_order_acquire);
  }
  [[nodiscard]] std::size_t trace_rows(std::size_t i) const {
    return trace_rows_.at(i).load(std::memory_order_acquire);
  }

  /// Run thread, after the last chunk: each specification's sampling bound
  /// estimate in layout order, which
  /// only the finished scores carry.
  void publish_bounds(std::vector<double> bound_estimates) {
    bounds_ = std::move(bound_estimates);
    bounds_ready_.store(true, std::memory_order_release);
  }
  /// Display thread: the bound estimates, null until the run published them.
  [[nodiscard]] const std::vector<double>* bounds() const {
    return bounds_ready_.load(std::memory_order_acquire) ? &bounds_ : nullptr;
  }

  /// Run thread, after the last chunk: the relays' margins and trips.
  void publish_protection(LiveProtection protection) {
    protection_ = std::move(protection);
    protection_ready_.store(true, std::memory_order_release);
  }
  /// Display thread: the protection outcome, null until the run published it.
  [[nodiscard]] const LiveProtection* protection() const {
    return protection_ready_.load(std::memory_order_acquire) ? &protection_ : nullptr;
  }

  /// Run thread, before the run: the owner of the simulator whose rows the
  /// layout points into, kept alive with the feed so the display keeps the
  /// run after the run's own scope ends, and how to write the run's files
  /// (its CSV and manifest) into a directory.
  void keep(std::shared_ptr<const void> owner,
            std::function<void(const std::filesystem::path&)> write_run) {
    owner_ = std::move(owner);
    write_run_ = std::move(write_run);
  }
  /// Display thread, after the run has ended: writes the run's files into
  /// `dir` (throws when no run handed its result over).
  void write_run(const std::filesystem::path& dir) const {
    if (!write_run_) {
      throw std::logic_error("LiveFeed: no run handed its result over (keep() was not called)");
    }
    write_run_(dir);
  }

 private:
  std::vector<double> bounds_;
  std::atomic<bool> bounds_ready_{false};
  LiveProtection protection_;
  std::atomic<bool> protection_ready_{false};
  std::shared_ptr<const void> owner_;
  std::function<void(const std::filesystem::path&)> write_run_;
  LiveLayout layout_;
  std::atomic<bool> ready_{false};
  std::atomic<std::size_t> rows_{0};
  std::array<std::atomic<std::size_t>, kMaxTraces> trace_rows_{};
  TripleBuffer<LiveScores> scores_;
};

}  // namespace dommel
