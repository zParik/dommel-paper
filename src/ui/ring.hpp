#pragma once

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace dommel::ui {

/// A fixed-capacity ring: push() overwrites the oldest element once full, so
/// what a view keeps per sample is bounded however long the run is. The
/// capacity is set at construction, before the run starts.
template <class T>
class Ring {
 public:
  explicit Ring(std::size_t capacity) : data_(capacity) {
    if (capacity == 0) {
      throw std::invalid_argument("Ring: capacity must be at least 1");
    }
  }

  void push(const T& value) {
    data_.at(next_) = value;
    next_ = (next_ + 1) % data_.size();
    size_ = std::min(size_ + 1, data_.size());
  }

  /// Forgets every element; the capacity stays.
  void clear() {
    next_ = 0;
    size_ = 0;
  }

  [[nodiscard]] std::size_t size() const {
    return size_;
  }
  [[nodiscard]] std::size_t capacity() const {
    return data_.size();
  }

  /// The `i`-th oldest element, `i` < size().
  [[nodiscard]] const T& at(std::size_t i) const {
    if (i >= size_) {
      throw std::out_of_range("Ring: index past the stored elements");
    }
    const std::size_t oldest = size_ == data_.size() ? next_ : 0;
    return data_.at((oldest + i) % data_.size());
  }

 private:
  std::vector<T> data_;
  std::size_t next_ = 0;
  std::size_t size_ = 0;
};

}  // namespace dommel::ui
