#pragma once

// A fixed set of worker threads for one task at a time: run(count, f) calls
// f(i) once for every i in [0, count) on the calling thread and the workers,
// and returns when all have finished. The items are handed out dynamically,
// so which thread runs which item is not reproducible; a caller keeps its
// results deterministic by making each item's work independent of the
// others' (disjoint outputs, no reduction across items), as the loop
// network's block solves do.
//
// The threads are created once, in the constructor, and joined in the
// destructor. run() allocates nothing: the task is passed by pointer, and
// the hand-out is one atomic word, so the pool may serve the time loop.
// With threads == 1 no worker thread exists and
// run() is a plain loop.

#include <atomic>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <mutex>
#include <thread>
#include <type_traits>
#include <vector>

namespace dommel::util {

class WorkerPool {
 public:
  /// The most threads a pool takes: a resource-safety bound on what one
  /// option can start, well above the core count of any machine the engine
  /// is measured on.
  static constexpr std::size_t kMaxThreads = 64;

  /// `threads` in [1, kMaxThreads], the calling thread counted; Error
  /// otherwise.
  explicit WorkerPool(std::size_t threads);
  ~WorkerPool();
  WorkerPool(const WorkerPool&) = delete;
  WorkerPool& operator=(const WorkerPool&) = delete;
  WorkerPool(WorkerPool&&) = delete;
  WorkerPool& operator=(WorkerPool&&) = delete;

  [[nodiscard]] std::size_t threads() const {
    return workers_.size() + 1;
  }
  /// The calling thread's index among its pool's threads: i for the i-th
  /// worker thread of the pool that owns it, 0 for any other thread (the one
  /// that calls run()). Per-thread scratch of a run's items is indexed by it.
  [[nodiscard]] static std::size_t lane();

  /// f(i) for every i in [0, count), count below 2^32; returns when every
  /// call has returned. f is called as const from several threads at once,
  /// so what it captures by reference must be safe to share. f must not
  /// throw: an exception on a worker thread ends the process. Not
  /// reentrant: f must not call run().
  template <class F>
  void run(std::size_t count, F&& f) {
    using Fn = std::remove_reference_t<F>;
    run_erased(
        count, [](const void* ctx, std::size_t i) { (*static_cast<const Fn*>(ctx))(i); },
        static_cast<const void*>(&f));
  }

 private:
  using Thunk = void (*)(const void*, std::size_t);
  struct Task {
    Thunk fn = nullptr;
    const void* ctx = nullptr;
    std::size_t count = 0;
  };

  void run_erased(std::size_t count, Thunk fn, const void* ctx);
  void worker();
  /// Runs items of `task` while the cursor's generation is `generation`.
  void drain(const Task& task, std::uint64_t generation);

  std::vector<std::jthread> workers_;
  std::mutex mutex_;
  std::condition_variable wake_;
  std::atomic<bool> stop_ = false;
  std::atomic<std::size_t> sleeping_ = 0;  // workers waiting on wake_
  std::uint64_t generation_ = 0;           // under mutex_: the task the workers wake for
  Task task_;                              // under mutex_ when written, read after the wake
  // The hand-out: generation in the high 32 bits, the next item in the low
  // 32. A worker that wakes late finds another generation and stops.
  std::atomic<std::uint64_t> cursor_{0};
  std::atomic<std::size_t> done_{0};  // items of the current task finished
};

}  // namespace dommel::util
