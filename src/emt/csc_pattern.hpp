#pragma once

// The compressed sparse column pattern of a square matrix, how one is built
// from structural nonzeros, and where an entry sits in its value array: the
// pattern machinery both engines' sparse systems use (the EMT circuit,
// src/emt/circuit.hpp, and the RMS network, src/rms/network.hpp), apart
// from the EMT circuit itself so that the RMS network does not include it.

#include "util/index.hpp"

#include <algorithm>
#include <span>
#include <utility>
#include <vector>

namespace dommel::emt::detail {

/// Compressed sparse column, square, 0-based. Pattern fixed after analyse().
struct CscPattern {
  int n = 0;
  std::vector<int> col_ptr;
  std::vector<int> row_idx;
};

/// Collects (row, col) coordinates of the structural nonzeros of the MNA
/// matrix at build time, dropping ground (-1), and turns them into the CSC
/// pattern. Element kinds add their entries directly (add,
/// add_two_terminal) or as raw coordinates (raw(), ground dropped in
/// build()); device stores add theirs in DeviceStore::collect_pattern.
class PatternBuilder {
 public:
  void add(int row, int col) {
    if (row >= 0 && col >= 0) {
      coords_.emplace_back(col, row);
    }
  }
  void add_two_terminal(int a, int b) {
    add(a, a);
    add(a, b);
    add(b, a);
    add(b, b);
  }
  /// Every pair of `nodes`: the dense block a device couples its terminals
  /// through (ground entries are dropped, as in add).
  void add_block(std::span<const int> nodes) {
    for (const int a : nodes) {
      for (const int b : nodes) {
        add(a, b);
      }
    }
  }

  /// Raw (row, col) coordinates for element kinds implemented elsewhere;
  /// ground entries are dropped in build().
  std::vector<std::pair<int, int>>& raw() {
    return raw_;
  }

  /// Sorts by (col, row), drops duplicates and returns the CSC pattern of an
  /// n x n matrix.
  CscPattern build(int n);

 private:
  std::vector<std::pair<int, int>> coords_;  // (col, row)
  std::vector<std::pair<int, int>> raw_;     // (row, col), may include ground
};

/// Position of entry (row, col) in `p`'s value array, or -1 if (row, col) is
/// not in the pattern or row or col is ground (-1).
[[nodiscard]] int slot_or_absent(const CscPattern& p, int row, int col);

/// Position of entry (row, col) in `p`'s value array, or -1 if row or col is
/// ground (-1). Throws `Error` if the entry is not in the pattern.
[[nodiscard]] int find_slot(const CscPattern& p, int row, int col);

/// Calls `f(row, col, slot)` for every entry of `p`, column by column and
/// by ascending row within a column: the order of its value array.
template <class F>
void for_each_entry(const CscPattern& p, F&& f) {
  for (int col = 0; col < p.n; ++col) {
    for (int slot = p.col_ptr[util::uz(col)]; slot < p.col_ptr[util::uz(col) + 1]; ++slot) {
      f(p.row_idx[util::uz(slot)], col, slot);
    }
  }
}

}  // namespace dommel::emt::detail
