#include "emt/csc_pattern.hpp"

#include "dommel/errors.hpp"

#include "util/index.hpp"

#include <algorithm>
#include <cstddef>
#include <string>
#include <vector>

namespace dommel::emt::detail {

CscPattern PatternBuilder::build(int n) {
  for (const auto& [row, col] : raw_) {
    add(row, col);
  }
  std::ranges::sort(coords_);
  const auto dup = std::ranges::unique(coords_);
  coords_.erase(dup.begin(), dup.end());
  CscPattern p;
  p.n = n;
  p.col_ptr.assign(util::uz(n) + 1, 0);
  p.row_idx.reserve(coords_.size());
  for (const auto& [col, row] : coords_) {
    ++p.col_ptr.at(util::uz(col) + 1);
    p.row_idx.push_back(row);
  }
  for (std::size_t j = 0; j < util::uz(n); ++j) {
    p.col_ptr.at(j + 1) += p.col_ptr.at(j);
  }
  return p;
}

int slot_or_absent(const CscPattern& p, int row, int col) {
  if (row < 0 || col < 0) {
    return -1;
  }
  const auto first = p.row_idx.begin() + p.col_ptr.at(util::uz(col));
  const auto last = p.row_idx.begin() + p.col_ptr.at(util::uz(col) + 1);
  const auto it = std::lower_bound(first, last, row);
  return it == last || *it != row ? -1 : static_cast<int>(it - p.row_idx.begin());
}

int find_slot(const CscPattern& p, int row, int col) {
  if (row < 0 || col < 0) {
    return -1;
  }
  const int slot = slot_or_absent(p, row, col);
  if (slot < 0) {
    throw Error("find_slot: entry (" + std::to_string(row) + ", " + std::to_string(col) +
                ") is not in the sparsity pattern");
  }
  return slot;
}

}  // namespace dommel::emt::detail
