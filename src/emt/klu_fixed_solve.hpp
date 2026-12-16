#pragma once

#include <klu.h>

#include <cstddef>
#include <span>
#include <vector>

namespace dommel::emt::detail {

/// klu_solve for one right-hand side, replayed on a schedule of flat arrays
/// fixed at factorisation. klu_solve finds
/// each column's index and value arrays inside KLU's packed per-block
/// storage at every solve, and its inner loops end at a different count on
/// almost every column. build() lays the same operations out once, in
/// klu_solve's order, as runs whose loops have few data-dependent exits;
/// solve() replays them, and the solution is bit-equal to klu_solve's.
///
/// The schedule reads KLU's internal storage (klu_version.h's GET_POINTER).
/// build() checks that storage field by field and checks one solve against
/// klu_solve bit for bit; it throws SolverError naming the KLU version and
/// the field when either check fails, so a SuiteSparse update that changes
/// the layout stops the run instead of solving with wrong numbers.
class KluFixedSolve {
 public:
  /// Builds the schedule after klu_factor. Allocates. `common` is the one
  /// the factors were made with (the check calls klu_solve).
  void build(klu_symbolic& sym, klu_numeric& num, klu_common& common);

  /// Copies the values after klu_refactor, which keeps the pattern and
  /// rewrites the values in place. Allocates nothing.
  void refresh(const klu_numeric& num);

  /// b = A^-1 b, as klu_solve(sym, num, n, 1, b) would compute it.
  void solve(std::span<double> b);

 private:
  /// A flat run, a U run and a division run, replayed in that order.
  struct Phase {
    int flat_begin = 0;
    int flat_end = 0;
    int u_begin = 0;
    int u_end = 0;
    int div_begin = 0;
    int div_end = 0;
  };

  void schedule_block(const klu_symbolic& sym, const klu_numeric& num, int block);
  void add_flat(int row, int col, const double* src);
  void add_u_column(const klu_numeric& num, int block, int k, int k1);
  void check_against_klu_solve(klu_symbolic& sym, klu_numeric& num, klu_common& common);
  void open_phase();
  void close_phase();
  void flat(int begin, int end);
  void upper(int begin, int end);
  void divide(int begin, int end);

  std::vector<int> pnum_;
  std::vector<int> q_;
  std::vector<double> rs_;
  std::vector<double> x_;  // n entries, then the padding's scratch slots
  std::size_t pads_ = 0;
  std::vector<int> flat_row_;
  std::vector<int> flat_col_;
  std::vector<double> flat_val_;
  std::vector<const double*> flat_src_;
  std::vector<int> u_k_;
  std::vector<int> u_end_;
  std::vector<int> u_row_;
  std::vector<double> u_val_;
  std::vector<const double*> u_src_;
  std::vector<double> u_diag_;
  std::vector<int> div_k_;
  std::vector<double> div_diag_;
  std::vector<Phase> phases_;
  const klu_numeric* built_from_ = nullptr;  // the object the sources point into
  // The arrays the sources point into, as build() saw them: refresh()
  // refuses to read through them if klu_refactor moved one.
  std::vector<const void*> built_lubx_;
  const void* built_offx_ = nullptr;
  const void* built_udiag_ = nullptr;
};

}  // namespace dommel::emt::detail
