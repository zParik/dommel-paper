#include "emt/klu_fixed_solve.hpp"

#include "dommel/errors.hpp"

#include <bit>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <vector>

namespace dommel::emt::detail {

namespace {

// klu_version.h's Unit for a real factor is double, and its Int for the
// int32 API is int32_t; the copy below reads LUbx through both.
static_assert(sizeof(double) % sizeof(std::int32_t) == 0);

[[noreturn]] void layout_error(const std::string& field, const std::string& what) {
  throw dommel::SolverError("KLU " + std::to_string(KLU_MAIN_VERSION) + "." +
                            std::to_string(KLU_SUB_VERSION) + "." +
                            std::to_string(KLU_SUBSUB_VERSION) +
                            ": the storage layout is not the one the fixed-pattern solve reads"
                            ": field " +
                            field + ": " + what);
}

// klu_version.h's UNITS(Int, len): a column's int32 indices padded to whole
// doubles, after which its values start.
std::size_t index_units(int len) {
  const auto bytes = static_cast<std::size_t>(len) * sizeof(std::int32_t);
  return (bytes + sizeof(double) - 1) / sizeof(double);
}

bool is_singleton(const klu_symbolic& sym, int block) {
  return sym.R[block + 1] - sym.R[block] == 1;
}

void check_permutation(const int* p, int n, const char* field) {
  std::vector<char> seen(static_cast<std::size_t>(n), 0);
  for (int k = 0; k < n; ++k) {
    if (p[k] < 0 || p[k] >= n || seen[static_cast<std::size_t>(p[k])] != 0) {
      layout_error(field, "entry " + std::to_string(k) + " breaks a permutation of 0.." +
                              std::to_string(n - 1));
    }
    seen[static_cast<std::size_t>(p[k])] = 1;
  }
}

void check_blocks(const klu_symbolic& sym, const klu_numeric& num) {
  if (num.n != sym.n || num.nblocks != sym.nblocks) {
    layout_error("n, nblocks", "the numeric object disagrees with the symbolic one");
  }
  if (sym.R[0] != 0 || sym.R[sym.nblocks] != sym.n) {
    layout_error("R", "the blocks do not span 0..n");
  }
  for (int block = 0; block < sym.nblocks; ++block) {
    if (sym.R[block + 1] <= sym.R[block]) {
      layout_error("R", "block " + std::to_string(block) + " is empty");
    }
  }
}

/// One column's packed indices and values lie inside LUbx[block], and its
/// local row indices are strictly below (L) or above (U) the diagonal.
void check_column(const klu_numeric& num, int block, int k, int k1, int k2, bool lower) {
  const int start = lower ? num.Lip[k] : num.Uip[k];
  const int len = lower ? num.Llen[k] : num.Ulen[k];
  const char* field = lower ? "Lip, Llen" : "Uip, Ulen";
  if (start < 0 || len < 0 ||
      static_cast<std::size_t>(start) + index_units(len) + static_cast<std::size_t>(len) >
          num.LUsize[block]) {
    layout_error(
        field, "column " + std::to_string(k) + " lies outside LUbx[" + std::to_string(block) + "]");
  }
  const auto* idx =
      reinterpret_cast<const std::int32_t*>(static_cast<const double*>(num.LUbx[block]) + start);
  const int local = k - k1;
  for (int p = 0; p < len; ++p) {
    const bool ok = lower ? (idx[p] > local && idx[p] < k2 - k1) : (idx[p] >= 0 && idx[p] < local);
    if (!ok) {
      layout_error(lower ? "LUbx (L indices)" : "LUbx (U indices)",
                   "column " + std::to_string(k) + " has local row " + std::to_string(idx[p]));
    }
  }
}

/// Every block larger than 1-by-1 has its storage; the column lengths add
/// up to KLU's own counts (klu_kernel.c adds Llen + 1 and Ulen + 1 per
/// column, a singleton adds 1 to each).
void check_factors(const klu_symbolic& sym, const klu_numeric& num) {
  long long l_count = 0;
  long long u_count = 0;
  for (int block = 0; block < sym.nblocks; ++block) {
    const int k1 = sym.R[block];
    const int k2 = sym.R[block + 1];
    l_count += k2 - k1;
    u_count += k2 - k1;
    if (is_singleton(sym, block)) {
      continue;
    }
    if (num.LUbx[block] == nullptr) {
      layout_error("LUbx", "block " + std::to_string(block) + " has no storage");
    }
    for (int k = k1; k < k2; ++k) {
      check_column(num, block, k, k1, k2, true);
      check_column(num, block, k, k1, k2, false);
      l_count += num.Llen[k];
      u_count += num.Ulen[k];
    }
  }
  if (l_count != num.lnz || u_count != num.unz) {
    layout_error("lnz, unz", "the column lengths do not add up to KLU's counts");
  }
}

/// Off-diagonal column k's rows lie in blocks before k's.
void check_off_diagonal(const klu_symbolic& sym, const klu_numeric& num) {
  if (num.Offp[0] != 0 || num.Offp[sym.n] != num.nzoff) {
    layout_error("Offp", "the pointers do not span 0..nzoff");
  }
  for (int block = 0; block < sym.nblocks; ++block) {
    for (int k = sym.R[block]; k < sym.R[block + 1]; ++k) {
      for (int p = num.Offp[k]; p < num.Offp[k + 1]; ++p) {
        if (num.Offi[p] < 0 || num.Offi[p] >= sym.R[block]) {
          layout_error("Offi", "column " + std::to_string(k) + " has row " +
                                   std::to_string(num.Offi[p]) + " outside the earlier blocks");
        }
      }
    }
  }
}

void check_layout(const klu_symbolic& sym, const klu_numeric& num) {
  check_blocks(sym, num);
  check_permutation(num.Pnum, sym.n, "Pnum");
  check_permutation(sym.Q, sym.n, "Q");
  check_factors(sym, num);
  check_off_diagonal(sym, num);
}

/// A right-hand side with no zero and no repeated magnitude, so that a
/// wrong value, index or order shows in the solution's bits.
std::vector<double> probe_rhs(std::size_t n) {
  std::vector<double> b(n);
  for (std::size_t i = 0; i < n; ++i) {
    b[i] = 1.0 + (0.6180339887498949 * static_cast<double>(i + 1));
  }
  return b;
}

// The U run's chunk: most U columns with entries hold 1 to 3, so one chunk
// of 4 covers them and the chunk loop's exit is the same on most columns.
constexpr int kChunk = 4;
// Scratch slots past x[n] that the padding entries write, in rotation, so
// consecutive pads do not chain through one slot's store and load.
constexpr std::size_t kPadSlots = 64;
// A padding entry's value: x[slot] -= 0 * xk changes no x[0..n).
constexpr double kZero = 0.0;

}  // namespace

void KluFixedSolve::build(klu_symbolic& sym, klu_numeric& num, klu_common& common) {
  check_layout(sym, num);
  const auto n = static_cast<std::size_t>(sym.n);
  pnum_.assign(num.Pnum, num.Pnum + n);
  q_.assign(sym.Q, sym.Q + n);
  rs_.assign(num.Rs != nullptr ? n : 0, 0.0);
  x_.assign(n + kPadSlots, 0.0);
  pads_ = 0;
  for (auto* v : {&flat_row_, &flat_col_, &u_k_, &u_end_, &u_row_, &div_k_}) {
    v->clear();
  }
  flat_src_.clear();
  u_src_.clear();
  phases_.clear();
  open_phase();
  for (int block = sym.nblocks - 1; block >= 0; --block) {
    schedule_block(sym, num, block);
  }
  close_phase();
  flat_val_.assign(flat_src_.size(), 0.0);
  u_val_.assign(u_src_.size(), 0.0);
  u_diag_.assign(u_k_.size(), 0.0);
  div_diag_.assign(div_k_.size(), 0.0);
  built_from_ = &num;
  built_lubx_.assign(num.LUbx, num.LUbx + sym.nblocks);
  built_offx_ = num.Offx;
  built_udiag_ = num.Udiag;
  refresh(num);
  check_against_klu_solve(sym, num, common);
}

void KluFixedSolve::check_against_klu_solve(klu_symbolic& sym, klu_numeric& num,
                                            klu_common& common) {
  const auto n = static_cast<std::size_t>(sym.n);
  std::vector<double> want = probe_rhs(n);
  std::vector<double> got = want;
  if (klu_solve(&sym, &num, sym.n, 1, want.data(), &common) == 0) {
    throw dommel::SolverError("SparseLu(KLU): klu_solve failed on the layout check");
  }
  solve(got);
  for (std::size_t i = 0; i < n; ++i) {
    if (std::bit_cast<std::uint64_t>(got[i]) != std::bit_cast<std::uint64_t>(want[i])) {
      layout_error("solve", "entry " + std::to_string(i) + " differs from klu_solve's");
    }
  }
}

void KluFixedSolve::refresh(const klu_numeric& num) {
  if (&num != built_from_) {
    layout_error("Numeric", "refresh() on a numeric object build() did not read");
  }
  // klu_refactor rewrites the values in place; the schedule's
  // pointers are valid only while it does.
  for (std::size_t b = 0; b < built_lubx_.size(); ++b) {
    if (num.LUbx[b] != built_lubx_[b]) {
      layout_error("LUbx", "klu_refactor moved block " + std::to_string(b) + "'s storage");
    }
  }
  if (num.Offx != built_offx_ || num.Udiag != built_udiag_) {
    layout_error("Offx, Udiag", "klu_refactor moved the off-diagonal or diagonal values");
  }
  // klu_refactor allocates Rs when the factorisation was unscaled and the
  // refactorisation is scaled; the schedule was sized without it.
  if ((num.Rs != nullptr) != !rs_.empty()) {
    layout_error("Rs", "the row scaling changed between klu_factor and klu_refactor");
  }
  const auto* udiag = static_cast<const double*>(num.Udiag);
  for (std::size_t e = 0; e < flat_src_.size(); ++e) {
    flat_val_[e] = *flat_src_[e];
  }
  for (std::size_t e = 0; e < u_src_.size(); ++e) {
    u_val_[e] = *u_src_[e];
  }
  for (std::size_t c = 0; c < u_k_.size(); ++c) {
    u_diag_[c] = udiag[u_k_[c]];
  }
  for (std::size_t c = 0; c < div_k_.size(); ++c) {
    div_diag_[c] = udiag[div_k_[c]];
  }
  for (std::size_t k = 0; k < rs_.size(); ++k) {
    rs_[k] = num.Rs[k];
  }
}

void KluFixedSolve::solve(std::span<double> b) {
  const std::size_t n = pnum_.size();
  double* x = x_.data();
  for (std::size_t k = 0; k < n; ++k) {
    x[k] = b[static_cast<std::size_t>(pnum_[k])];
  }
  // The row-scaling division in a loop of its own: contiguous, so the
  // compiler packs two divisions per instruction; each is still correctly
  // rounded, so the quotients are klu_solve's.
  const double* rs = rs_.data();
  for (std::size_t k = 0; k < rs_.size(); ++k) {
    x[k] = x[k] / rs[k];
  }
  for (const Phase& ph : phases_) {
    flat(ph.flat_begin, ph.flat_end);
    upper(ph.u_begin, ph.u_end);
    divide(ph.div_begin, ph.div_end);
  }
  for (std::size_t k = 0; k < n; ++k) {
    b[static_cast<std::size_t>(q_[k])] = x[k];
  }
}

void KluFixedSolve::open_phase() {
  phases_.push_back({.flat_begin = static_cast<int>(flat_row_.size()),
                     .flat_end = 0,
                     .u_begin = static_cast<int>(u_k_.size()),
                     .u_end = 0,
                     .div_begin = static_cast<int>(div_k_.size()),
                     .div_end = 0});
}

void KluFixedSolve::close_phase() {
  phases_.back().flat_end = static_cast<int>(flat_row_.size());
  phases_.back().u_end = static_cast<int>(u_k_.size());
  phases_.back().div_end = static_cast<int>(div_k_.size());
}

/// A flat edge after a U column or a division of the open phase
/// starts the next phase, so the replay keeps klu_solve's order.
void KluFixedSolve::add_flat(int row, int col, const double* src) {
  const Phase& ph = phases_.back();
  if (static_cast<int>(u_k_.size()) > ph.u_begin ||
      static_cast<int>(div_k_.size()) > ph.div_begin) {
    close_phase();
    open_phase();
  }
  flat_row_.push_back(row);
  flat_col_.push_back(col);
  flat_src_.push_back(src);
}

/// Column k's entries, padded to whole chunks with entries that
/// subtract 0 * x[k] from scratch slots past x[n].
void KluFixedSolve::add_u_column(const klu_numeric& num, int block, int k, int k1) {
  u_k_.push_back(k);
  const double* xp = static_cast<const double*>(num.LUbx[block]) + num.Uip[k];
  const auto* ui = reinterpret_cast<const std::int32_t*>(xp);
  const double* ux = xp + index_units(num.Ulen[k]);
  const int len = num.Ulen[k];
  for (int p = 0; p < len; ++p) {
    u_row_.push_back(k1 + ui[p]);
    u_src_.push_back(ux + p);
  }
  const int padded = ((len + kChunk - 1) / kChunk) * kChunk;
  const std::size_t n = pnum_.size();
  for (int p = len; p < padded; ++p) {
    u_row_.push_back(static_cast<int>(n + (pads_++ % kPadSlots)));
    u_src_.push_back(&kZero);
  }
  u_end_.push_back(static_cast<int>(u_row_.size()));
}

/// Block `block`'s share of the solve: L as flat edges, U
/// columns with entries as a U run, columns without as divisions, then
/// F as flat edges. A singleton's Lip, Uip, Llen and Ulen are unwritten.
void KluFixedSolve::schedule_block(const klu_symbolic& sym, const klu_numeric& num, int block) {
  const int k1 = sym.R[block];
  const int k2 = sym.R[block + 1];
  const bool singleton = k2 - k1 == 1;
  if (!singleton) {
    for (int k = k1; k < k2; ++k) {
      const double* xp = static_cast<const double*>(num.LUbx[block]) + num.Lip[k];
      const auto* li = reinterpret_cast<const std::int32_t*>(xp);
      const double* lx = xp + index_units(num.Llen[k]);
      for (int p = 0; p < num.Llen[k]; ++p) {
        add_flat(k1 + li[p], k, lx + p);
      }
    }
  }
  for (int k = k2 - 1; k >= k1; --k) {
    if (!singleton && num.Ulen[k] > 0) {
      add_u_column(num, block, k, k1);
    } else {
      div_k_.push_back(k);
    }
  }
  if (block > 0) {
    const auto* offx = static_cast<const double*>(num.Offx);
    for (int k = k1; k < k2; ++k) {
      for (int p = num.Offp[k]; p < num.Offp[k + 1]; ++p) {
        add_flat(num.Offi[p], k, offx + p);
      }
    }
  }
}

// The kernels index raw arrays with int: KLU's own index type.
void KluFixedSolve::flat(int begin, int end) {
  double* x = x_.data();
  const int* row = flat_row_.data();
  const int* col = flat_col_.data();
  const double* val = flat_val_.data();
  for (int e = begin; e < end; ++e) {
    x[row[e]] -= val[e] * x[col[e]];
  }
}

void KluFixedSolve::upper(int begin, int end) {
  double* x = x_.data();
  const int* row = u_row_.data();
  const double* val = u_val_.data();
  const int* kk = u_k_.data();
  const int* stop = u_end_.data();
  const double* diag = u_diag_.data();
  int e = begin == 0 ? 0 : stop[begin - 1];
  for (int c = begin; c < end; ++c) {
    const int k = kk[c];
    const double xk = x[k] / diag[c];
    x[k] = xk;
    for (; e < stop[c]; e += kChunk) {
      x[row[e]] -= val[e] * xk;
      x[row[e + 1]] -= val[e + 1] * xk;
      x[row[e + 2]] -= val[e + 2] * xk;
      x[row[e + 3]] -= val[e + 3] * xk;
    }
  }
}

void KluFixedSolve::divide(int begin, int end) {
  double* x = x_.data();
  const int* kk = div_k_.data();
  const double* diag = div_diag_.data();
  for (int c = begin; c < end; ++c) {
    x[kk[c]] = x[kk[c]] / diag[c];
  }
}

}  // namespace dommel::emt::detail
