#pragma once

// The bookkeeping of a run that both engines share: the
// probe columns and the rows they record, the cursor over the run's event
// steps, and the clamp of an advance() to the steps left. The EMT engine
// (src/emt/simulator.cpp) and the RMS engine (src/rms/simulator.cpp) differ
// in what a probe samples and how a step is solved, not in these.

#include "dommel/errors.hpp"
#include "dommel/result.hpp"

#include "emt/grid_time.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <format>
#include <functional>
#include <optional>
#include <set>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::emt::detail {

// record() and take() run every step; their indices are bounded by the
// loops that produce them.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

/// The probe columns of a run and the rows they record. `Probe` is the
/// engine's own description of how one column is sampled. The names are
/// kept here and the Result is built at plan() (and, before it, on demand
/// by result()), so adding P probes costs O(P log P) (rebuilding the
/// Result per probe copied and sorted every name each time).
template <class Probe>
class RunRecorder {
 public:
  /// Adds the column `name`, sampled through `p`; a name recorded already
  /// is ignored (its first binding stays). Error "probe <name>: probes must
  /// be added before prepare()" when `prepared`.
  void add(std::string name, const Probe& p, bool prepared) {
    if (prepared) {
      throw Error("probe " + name + ": probes must be added before prepare()");
    }
    if (!recorded_.insert(name).second) {
      return;
    }
    names_.push_back(std::move(name));
    probes_.push_back(p);
  }

  /// The columns added so far besides time: what plan() will allocate per
  /// row (the memory plan, rt::result_bytes, counts them).
  [[nodiscard]] std::size_t probe_count() const {
    return probes_.size();
  }

  /// The rows a run of `n_steps` steps records at `stride` (Options::
  /// record_every): stride 0 keeps only row 0, stride N >= 1 the steps 0,
  /// N, 2N, ... (a last step short of a multiple of N is not recorded).
  /// The previous run's columns are released before the new ones are
  /// built, so this holds one copy of the rows at its peak, the copy the
  /// memory plan counts.
  void plan(std::size_t n_steps, std::size_t stride) {
    const std::size_t rows = stride == 0 ? 1 : (n_steps / stride) + 1;
    result_ = Result{};
    result_ = Result(names_, rows);
    samples_.assign(probes_.size(), 0.0);
    planned_ = true;
  }

  /// The next row, at t = row * stride * dt on the step grid (grid_time);
  /// rows are recorded in order, so the result's own row count is the one
  /// bookkeeper of the row index. `sample(p)` is the value of probe `p`.
  /// Allocation-free.
  template <class Sample>
  void record(std::size_t stride, double dt, const Sample& sample) {
    const std::size_t row = result_.rows();
    for (std::size_t p = 0; p < probes_.size(); ++p) {
      samples_[p] = sample(probes_[p]);
    }
    result_.record(grid_time(row * stride, dt), samples_);
  }

  /// Before the first plan(), the probe columns with no row: a run that an
  /// error ends before prepare() writes this header.
  /// Built here, on the first call after an add(), so
  /// adding P probes stays O(P log P). The planned rows from plan() on.
  /// Not safe for concurrent calls before plan(): the first one writes.
  [[nodiscard]] const Result& result() const {
    // add() only appends, so equal counts mean equal names.
    if (!planned_ && result_.names().size() != names_.size()) {
      result_ = Result(names_, 0);
    }
    return result_;
  }

 private:
  std::vector<std::string> names_;
  std::set<std::string, std::less<>> recorded_;
  std::vector<Probe> probes_;
  mutable Result result_;  // the header alone before plan(), built lazily by result()
  bool planned_ = false;
  std::vector<double> samples_;  // one per probe, the row record() hands to result_
};

/// The refusal of a probe added after prepare(), at the engines' probe()
/// before any lookup: a transducer probe registers in its set before the
/// recorder sees it, so a late one must not get that far. Its last words say so, which the
/// recorder's own refusal of a late probe does not, so a test can tell which of the two refused.
[[nodiscard]] inline std::string probe_after_prepare(std::string_view spec) {
  return "probe " + std::string(spec) +
         ": probes must be added before prepare(); refused before anything registers it";
}

/// What a run-time trip did: its event step
/// is in the run, or it is not below the run's step count (a decision at
/// t_end, or one whose breaker time passes it), so nothing is applied and
/// the waveform is the run's own; the decision is still a trip of the run.
enum class RunTimeTrip : std::uint8_t { Scheduled, AfterTheRun };

/// `r` when it names one of a run's `count` relayed devices; else an Error
/// naming the index and the count (an index that names no device is a
/// caller's error, never a silent return). The relays address
/// devices by name (each engine's relayed_device), so an index comes from
/// that lookup.
[[nodiscard]] inline std::size_t checked_relay_index(std::size_t r, std::size_t count) {
  if (r >= count) {
    throw Error(std::format(
        "trip: relayed device index {} of {} (an index comes from the lookup of a relayed "
        "device by its name)",
        r, count));
  }
  return r;
}

/// The refusal of a second decision for relayed device `device` in one run.
[[nodiscard]] inline std::string tripped_already(const std::string& device) {
  return "relayed device '" + device +
         "': tripped already (each relayed device trips at most once)";
}

/// The event steps of a run, consumed in step order, with run-time slots:
/// a decision made during the run (a relay's trip)
/// adds a step that has not been taken yet.
class EventCursor {
 public:
  /// Starts over on `steps`, which are sorted and made unique here
  /// (sorted_unique), for a run of `n_steps` steps with `runtime_slots`
  /// schedule() calls reserved: the capacity is the unique steps plus the
  /// slots, so schedule() never allocates. May allocate: called by
  /// prepare().
  void reset(std::vector<std::size_t> steps, std::size_t runtime_slots, std::size_t n_steps) {
    sorted_unique(steps);
    steps.reserve(steps.size() + runtime_slots);
    steps_ = std::move(steps);
    next_ = 0;
    next_step_ = 0;
    runtime_slots_ = runtime_slots;
    scheduled_ = 0;
    n_steps_ = n_steps;
  }
  /// Whether grid step k is an event step; consumes the steps up to k, so
  /// a step is an event step exactly once.
  bool take(std::size_t k) {
    bool event = false;
    while (next_ < steps_.size() && steps_[next_] <= k) {
      event = event || steps_[next_] == k;
      ++next_;
    }
    next_step_ = k + 1;
    return event;
  }
  /// Makes grid step k an event step during the run, in one of the slots
  /// reserved at reset(). The bound is on the cursor's state: k may not be
  /// below the next step to be taken (an event cannot act on a step already
  /// solved; before the first take() that is step 0, so a decision on row 0
  /// may schedule step 0), k must be below the run's n_steps (a decision
  /// whose step is past the run is recorded by its caller, not scheduled),
  /// and the calls are at most the slots (each relayed device trips at most
  /// once). Each refusal is an Error naming its invariant and leaves the
  /// cursor unchanged. A step already in the list (a fault's, another
  /// device's, an injector breakpoint's) adds nothing: it stays one event
  /// step. Returns whether k is a new event step. Allocation-free.
  bool schedule(std::size_t k) {
    check_schedule(k);
    const auto first = steps_.begin() + static_cast<std::ptrdiff_t>(next_);
    const auto at = std::lower_bound(first, steps_.end(), k);
    ++scheduled_;
    if (at != steps_.end() && *at == k) {
      return false;
    }
    steps_.insert(at, k);
    return true;
  }
  /// schedule(k)'s refusals without its insertion, so a caller can check k
  /// before it changes anything else.
  void check_schedule(std::size_t k) const {
    if (scheduled_ == runtime_slots_) {
      throw Error(std::format(
          "run-time event step {}: all {} run-time slots of the run are used (each relayed "
          "device trips at most once)",
          k, runtime_slots_));
    }
    if (k < next_step_) {
      throw Error(std::format(
          "run-time event step {}: below the next step to be taken, {} (an event cannot act on "
          "a step already solved)",
          k, next_step_));
    }
    if (k >= n_steps_) {
      throw Error(std::format(
          "run-time event step {}: not below the run's {} steps (a decision whose event step "
          "is past the run is recorded, not scheduled)",
          k, n_steps_));
    }
  }
  /// The event steps of the run.
  [[nodiscard]] std::size_t size() const {
    return steps_.size();
  }
  /// The event steps, sorted and unique (the RMS engine's second cursor
  /// holds the breakpoints that are not among them).
  [[nodiscard]] std::span<const std::size_t> steps() const {
    return steps_;
  }

 private:
  std::vector<std::size_t> steps_;
  std::size_t next_ = 0;       // the first entry not consumed by take()
  std::size_t next_step_ = 0;  // the next step to be taken: the last take()'s k + 1
  std::size_t runtime_slots_ = 0;
  std::size_t scheduled_ = 0;  // schedule() calls so far
  std::size_t n_steps_ = 0;
};

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

/// Relayed target `r` of `relayed` trips
/// at event step `k`; the refusals and the bookkeeping both engines' trip()
/// share. Every refusal comes first, before anything changes or is
/// recorded: an r that names no target (checked_relay_index), a
/// target with a decision of this run already (Error naming
/// `device_name(r)`), a k the cursor refuses (EventCursor::check_schedule).
/// A k not below `n_steps` is AfterTheRun: the decision is recorded and
/// nothing is applied. Otherwise the target's store gets its trip step, k
/// joins `events`, and `apply(target, k, new_step)` writes the engine's own
/// part (new_step: k was not an event step before). A Target has `store`
/// (with trip_at), `device` and `decided`; `relayed` is a container of
/// them. Allocation-free when `apply` is.
template <class Targets, class DeviceName, class Apply>
RunTimeTrip schedule_trip(Targets& relayed, std::size_t r, std::size_t k, std::size_t n_steps,
                          EventCursor& events, const DeviceName& device_name, const Apply& apply) {
  auto& t = relayed.at(checked_relay_index(r, relayed.size()));
  if (t.decided) {
    throw Error(tripped_already(device_name(r)));
  }
  if (k >= n_steps) {
    t.decided = true;
    return RunTimeTrip::AfterTheRun;
  }
  events.check_schedule(k);
  t.store->trip_at(t.device, k);
  const bool new_step = events.schedule(k);
  apply(t, k, new_step);
  t.decided = true;
  return RunTimeTrip::Scheduled;
}

/// A device's own protection decision (a store's internal_trip, both
/// engines): the element's name (a literal of the store) and the value its
/// count completed on.
struct InternalTrip {
  std::string_view element;
  double value = 0.0;
};

/// Each target of `relayed` at an index of
/// `polled` (the devices with a protection of their own, resolved at
/// prepare()) without a decision, whose store decided at grid step n
/// (internal_trip), trips at event step n through `schedule(r, n)`, which
/// returns whether n was past the run; `disarm(r)` then disarms its relays:
/// one trip per device, the first decision wins either way round.
/// A Target has `store`, `device`, `decided`,
/// `internal`, `internal_step` and `internal_after_run`. Both engines' one
/// loop; allocation-free when `schedule` and `disarm` are.
template <class Targets, class Schedule, class Disarm>
void trip_internal(Targets& relayed, std::span<const std::size_t> polled, std::size_t n,
                   const Schedule& schedule, const Disarm& disarm) {
  for (const std::size_t r : polled) {
    auto& t = relayed.at(r);
    if (t.decided) {
      continue;
    }
    if (const std::optional<InternalTrip> it = t.store->internal_trip(t.device)) {
      t.internal_after_run = schedule(r, n);
      t.internal = it;
      t.internal_step = n;
      disarm(r);
    }
  }
}

/// The devices' own trips of `relayed` appended
/// to `out` as TripRecords beside the relays' (the device's name by
/// `name_of(r)`, the step n in `sample` and `event_step`, t_n = n dt_s); a
/// Finished outcome becomes a Trip.
template <class Targets, class Name>
void append_internal_trips(OutcomeRecord& out, const Targets& relayed, const Name& name_of,
                           double dt_s) {
  for (std::size_t r = 0; r < relayed.size(); ++r) {
    const auto& t = relayed.at(r);
    if (!t.internal) {
      continue;
    }
    out.trips.push_back({.device = name_of(r),
                         .elements = {std::string(t.internal->element)},
                         .values = {t.internal->value},
                         .sample = t.internal_step,
                         .t_s = static_cast<double>(t.internal_step) * dt_s,
                         .after_the_run = t.internal_after_run,
                         .event_step = t.internal_step});
    if (out.kind == OutcomeKind::Finished) {
      out.kind = OutcomeKind::Trip;
    }
  }
}

/// The step an advance() of `steps` from step `step` stops at: clamped to
/// the run's `n_steps`.
[[nodiscard]] inline std::size_t advance_end(std::size_t step, std::size_t steps,
                                             std::size_t n_steps) {
  return step + std::min(steps, n_steps - step);
}

}  // namespace dommel::emt::detail
