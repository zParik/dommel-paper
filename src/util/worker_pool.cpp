#include "util/worker_pool.hpp"

#include "dommel/errors.hpp"

#include <format>
#include <limits>

namespace dommel::util {

namespace {

// Set once by each worker thread at its start; a thread belongs to one pool.
thread_local std::size_t t_lane = 0;

constexpr unsigned kGenerationShift = 32;
constexpr std::uint64_t kItemMask = (std::uint64_t{1} << kGenerationShift) - 1;
// A worker that finished a run looks for the next one this many times
// (each a yield, about a microsecond on an idle core) before it sleeps on
// the condition variable: the certificate's runs come about a millisecond
// apart, and a sleeping worker takes tens of microseconds to wake, so the
// run's items would go to the threads already awake. Bounded: a worker
// never spins longer than this between runs.
constexpr int kSpinRounds = 4000;

}  // namespace

WorkerPool::WorkerPool(std::size_t threads) {
  if (threads < 1 || threads > kMaxThreads) {
    throw Error(
        std::format("worker pool: threads must be in [1, {}], got {}", kMaxThreads, threads));
  }
  workers_.reserve(threads - 1);
  for (std::size_t i = 1; i < threads; ++i) {
    workers_.emplace_back([this, i] {
      t_lane = i;
      worker();
    });
  }
}

std::size_t WorkerPool::lane() {
  return t_lane;
}

WorkerPool::~WorkerPool() {
  {
    const std::lock_guard<std::mutex> lock(mutex_);
    stop_.store(true, std::memory_order_release);
  }
  wake_.notify_all();
  // The jthreads join on destruction.
}

void WorkerPool::run_erased(std::size_t count, Thunk fn, const void* ctx) {
  if (count > kItemMask) {
    throw Error(std::format("worker pool: at most {} items per run, got {}", kItemMask, count));
  }
  if (workers_.empty()) {
    for (std::size_t i = 0; i < count; ++i) {
      fn(ctx, i);
    }
    return;
  }
  Task task{.fn = fn, .ctx = ctx, .count = count};
  std::uint64_t generation = 0;
  {
    const std::lock_guard<std::mutex> lock(mutex_);
    task_ = task;
    generation = ++generation_;
    done_.store(0, std::memory_order_relaxed);
    cursor_.store(generation << kGenerationShift, std::memory_order_release);
  }
  if (sleeping_.load(std::memory_order_acquire) > 0) {
    wake_.notify_all();
  }
  drain(task, generation);
  // Bounded by the items still running on the workers, each of which
  // finishes its item and counts it.
  while (done_.load(std::memory_order_acquire) < count) {
    std::this_thread::yield();
  }
}

void WorkerPool::drain(const Task& task, std::uint64_t generation) {
  std::uint64_t cursor = cursor_.load(std::memory_order_acquire);
  while ((cursor >> kGenerationShift) == generation && (cursor & kItemMask) < task.count) {
    if (cursor_.compare_exchange_weak(cursor, cursor + 1, std::memory_order_acq_rel,
                                      std::memory_order_acquire)) {
      task.fn(task.ctx, static_cast<std::size_t>(cursor & kItemMask));
      done_.fetch_add(1, std::memory_order_acq_rel);
      cursor = cursor_.load(std::memory_order_acquire);
    }
  }
}

void WorkerPool::worker() {
  std::uint64_t seen = 0;
  for (;;) {  // bounded: leaves when stop_ is set by the destructor
    // The next generation, by spinning first (kSpinRounds), then asleep.
    std::uint64_t cursor = cursor_.load(std::memory_order_acquire);
    for (int round = 0; round < kSpinRounds && (cursor >> kGenerationShift) == seen; ++round) {
      if (stop_.load(std::memory_order_acquire)) {
        return;
      }
      std::this_thread::yield();
      cursor = cursor_.load(std::memory_order_acquire);
    }
    Task task;
    if ((cursor >> kGenerationShift) != seen) {
      // task_ was written before cursor_'s release store of this generation.
      seen = cursor >> kGenerationShift;
      const std::lock_guard<std::mutex> lock(mutex_);
      task = task_;
    } else {
      std::unique_lock<std::mutex> lock(mutex_);
      sleeping_.fetch_add(1, std::memory_order_acq_rel);
      wake_.wait(lock,
                 [&] { return stop_.load(std::memory_order_acquire) || generation_ != seen; });
      sleeping_.fetch_sub(1, std::memory_order_acq_rel);
      if (stop_.load(std::memory_order_acquire)) {
        return;
      }
      seen = generation_;
      task = task_;
    }
    drain(task, seen);
  }
}

}  // namespace dommel::util
