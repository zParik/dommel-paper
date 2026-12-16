#include "emt/loop_network.hpp"

#include "dommel/errors.hpp"

#include "emt/circuit.hpp"
#include "emt/complex_lu.hpp"
#include "emt/device.hpp"
#include "emt/pole_orders.hpp"
#include "util/index.hpp"
#include "util/magnitude.hpp"
#include "util/simd_clones.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <iterator>
#include <limits>
#include <numbers>
#include <utility>

namespace dommel::emt::detail {

using cd = std::complex<double>;
using util::divide;
using util::magnitude;

namespace {

/// The positive-sequence injection a^-j at phase j.
const std::array<cd, 3> kPositive = {cd{1.0, 0.0}, cd{-0.5, -std::numbers::sqrt3 / 2.0},
                                     cd{-0.5, std::numbers::sqrt3 / 2.0}};

/// Normwise backward error accepted after refinement. It does not
/// bound the terminal's error (kappa times it, kappa not computed), so a
/// solve also needs kMaxTerminalError. Kept pivots near
/// w = -1, where a terminal capacitor's or a floating inductor node's
/// entries span seven decades, stall at 2.7e-9 (measured at a relay's
/// run-time topology on the 9-bus inverter case).
constexpr double kMaxBackwardError = 1e-8;
/// Steps of iterative refinement before the kept pivots count as lost: a
/// pivot sequence chosen at another frequency or topology converges in one
/// or two when it is a fair preconditioner.
constexpr int kRefinementSteps = 3;
/// Largest negative-sequence response per unit positive-sequence response
/// the scalar loop accepts: far above rounding (1.3e-9 measured on the
/// weakening bench, a 1e-6 ohm switch beside 0.1 pu inductors), far below a
/// coupling that could move a winding.
constexpr double kMaxUnbalance = 1e-6;
/// Unit roundoff of IEEE double (2^-53).
constexpr double kUnitRoundoff = 0x1p-53;
/// Largest estimated error of a terminal's (Z_1, Z_2) per |Z_1| an accepted
/// solve may carry: a decade below kMaxUnbalance, so a balanced
/// network reads at most 2e-7 against it, and above the floor of fresh
/// pivots on the certificate's benches (2.9e-8 measured).
constexpr double kMaxTerminalError = 1e-7;

void add_slot(std::vector<double>& v, int slot, double y) {
  if (slot >= 0) {
    v[util::uz(slot)] += y;
  }
}

void add_conductance_to(std::vector<double>& v, const CscPattern& p, int a, int b, double g) {
  add_slot(v, find_slot(p, a, a), g);
  add_slot(v, find_slot(p, a, b), -g);
  add_slot(v, find_slot(p, b, a), -g);
  add_slot(v, find_slot(p, b, b), g);
}

/// |re| + |im|: within a factor sqrt 2 of the modulus, which is all a
/// backward-error test needs, without a square root per entry.
double abs1(cd z) {
  return std::abs(z.real()) + std::abs(z.imag());
}

void add_c(std::span<cd> v, int slot, cd y) {
  if (slot >= 0) {
    v[util::uz(slot)] += y;
  }
}

/// A terminal's positive- and negative-sequence parts of the phase
/// response v, Z_1 = (1/3) sum_j v_j a^j and Z_2 = (1/3) sum_j v_j a^-j.
std::array<cd, 2> sequence_parts(const cd* v, std::size_t stride,
                                 const std::array<int, 3>& terminal) {
  cd z1{};
  cd z2{};
  for (std::size_t j = 0; j < 3; ++j) {
    const cd x = v[util::uz(terminal.at(j)) * stride];
    z1 += x * std::conj(kPositive.at(j));
    z2 += x * kPositive.at(j);
  }
  return {z1 / 3.0, z2 / 3.0};
}

/// d -= A x over a block of kSolveBlock columns, A in CSC with its values,
/// x and d as (re, im) pairs of doubles in the block layout (loop_network.hpp,
/// at()). The hot loop of the residual, cloned for AVX2 (util/simd_clones.hpp);
/// a free function because a member with target_clones crashes Clang's
/// debug-info emission (clang 23.1.5). The CSC walk is written out rather
/// than through for_each_entry so that it sits inside the clone.
DOMMEL_SIMD_CLONES void subtract_product_block(const CscPattern& p, std::span<const cd> values,
                                               const double* x, double* d) {
  // NOLINTNEXTLINE(cppcoreguidelines-pro-type-reinterpret-cast): (re, im) pairs;
  // no std::complex member is called inside the clone (see complex_lu.cpp).
  const double* v = reinterpret_cast<const double*>(values.data());
  std::array<double, 2 * kSolveBlock> xc{};
  for (int col = 0; col < p.n; ++col) {
    std::copy_n(x + (2 * util::uz(col) * kSolveBlock), xc.size(), xc.begin());
    for (int s = p.col_ptr[util::uz(col)]; s < p.col_ptr[util::uz(col) + 1]; ++s) {
      const double ar = v[2 * util::uz(s)];
      const double ai = v[(2 * util::uz(s)) + 1];
      double* dr = d + (2 * util::uz(p.row_idx[util::uz(s)]) * kSolveBlock);
      for (std::size_t c = 0; c < kSolveBlock; ++c) {
        const double br = xc[2 * c];
        const double bi = xc[(2 * c) + 1];
        dr[2 * c] -= (ar * br) - (ai * bi);
        dr[(2 * c) + 1] -= (ar * bi) + (ai * br);
      }
    }
  }
}

/// A line's delay operator d = z^m0 ((1 - f) + f z) (line_phasor_admittance),
/// written in w = 1/z: d = w^-m0 ((1 - f) + f / w), a polynomial in w.
cd line_delay(int m0, double f, cd w) {
  cd wp{1.0, 0.0};
  for (int k = 0; k < -m0 - 1; ++k) {
    wp *= w;
  }
  return wp * (((1.0 - f) * w) + f);
}

}  // namespace

void LoopStamp::add(int row, int col, cd y) {
  const std::size_t k = next_++;
  if (!record_ && k < slots_.size() && slots_[k].row == row && slots_[k].col == col) {
    add_c(values_, slots_[k].slot, y);
    return;
  }
  const int slot = find_slot(p_, row, col);
  if (record_) {
    slots_.push_back({.row = row, .col = col, .slot = slot});
  }
  add_c(values_, slot, y);
}

namespace {

/// The loop network's pattern: the circuit's, each line's coupling between
/// its ends (the time-step matrix decouples them, the loop matrix does not)
/// and every
/// store's collect_loop_pattern.
CscPattern loop_pattern(const Circuit& c, std::span<const std::unique_ptr<DeviceStore>> devices) {
  PatternBuilder pb;
  const CscPattern& p = c.pattern;
  for_each_entry(p, [&](int row, int col, int) { pb.add(row, col); });
  for (std::size_t e = 0; e < c.lines.a.size(); ++e) {
    pb.add(c.lines.a[e], c.lines.b[e]);
    pb.add(c.lines.b[e], c.lines.a[e]);
  }
  for (const auto& d : devices) {
    if (LoopModel* model = d->loop_model()) {
      model->collect_loop_pattern(pb);
    }
  }
  return pb.build(c.n);
}

/// The position of the phase letter in an unknown's name: the last ".a",
/// ".b" or ".c" that ends the name or is followed by "." (a branch's
/// internal node "<branch>.a.m"); npos when there is none.
std::size_t phase_letter(const std::string& nm) {
  for (std::size_t i = nm.size(); i >= 2; --i) {
    const std::size_t p = i - 1;
    if (nm[p - 1] == '.' && nm[p] >= 'a' && nm[p] <= 'c' && (i == nm.size() || nm[i] == '.')) {
      return p;
    }
  }
  return std::string::npos;
}

/// Each unknown's phase triple, from its name: one stem with ".a",
/// ".b" or ".c" where phase_letter finds it. Empty when any unknown has no
/// such name or a triple is not complete; then the network has no sequence
/// split.
std::vector<std::array<int, 3>> phase_triples(const std::vector<std::string>& names) {
  std::vector<std::string> stems;
  std::vector<std::array<int, 3>> out;
  for (std::size_t k = 0; k < names.size(); ++k) {
    const std::string& nm = names[k];
    const std::size_t at = phase_letter(nm);
    if (at == std::string::npos) {
      return {};
    }
    std::string stem = nm;
    stem[at] = '*';
    const auto it = std::ranges::find(stems, stem);
    const std::size_t t =
        it == stems.end() ? stems.size() : util::uz(static_cast<int>(it - stems.begin()));
    if (it == stems.end()) {
      stems.push_back(stem);
      out.push_back({-1, -1, -1});
    }
    int& slot = out[t].at(util::uz(nm[at] - 'a'));
    if (slot >= 0) {
      return {};
    }
    slot = static_cast<int>(k);
  }
  const bool complete = std::ranges::all_of(
      out, [](const std::array<int, 3>& t) { return t[0] >= 0 && t[1] >= 0 && t[2] >= 0; });
  return complete ? out : std::vector<std::array<int, 3>>{};
}

}  // namespace

/// The sequence networks of a block-circulant loop matrix: the
/// triples' pattern, its entries' slots in the full pattern (row phase
/// major, -1 where the full pattern has no entry), the values and their LU.
struct LoopNetwork::Sequences {
  std::vector<std::array<int, 3>> triples;
  CscPattern pattern;
  /// Entries whose block is diagonal (one element per phase, the common
  /// case of a network built from a RAW case): index and diagonal slots.
  std::vector<std::pair<std::size_t, std::array<int, 3>>> diagonal;
  /// Every other entry: index and its nine slots.
  std::vector<std::pair<std::size_t, std::array<int, 9>>> general;
  std::vector<cd> values;
  std::unique_ptr<ComplexLu> lu;
  bool renew = true;  // the next determinant factorises afresh
  /// The terminals' solves on the
  /// positive-sequence network: their system (n 0 when a terminal is not a
  /// phase triple), the factors on the kept pivots, the fresh fallback's,
  /// and the kept pivots.
  TerminalSystem terminal;
  std::unique_ptr<ComplexLu> terminal_lu;
  std::unique_ptr<ComplexLu> terminal_fresh_lu;
  KeptPivots kept;
};

namespace {

std::unique_ptr<LoopNetwork::Sequences> make_sequences(const Circuit& c, const CscPattern& p,
                                                       bool klu) {
  std::vector<std::array<int, 3>> triples = phase_triples(c.unknown_names);
  if (triples.empty()) {
    return nullptr;
  }
  std::vector<int> triple_of(util::uz(p.n), -1);
  for (std::size_t t = 0; t < triples.size(); ++t) {
    for (const int k : triples[t]) {
      triple_of[util::uz(k)] = static_cast<int>(t);
    }
  }
  PatternBuilder pb;
  for_each_entry(p, [&](int row, int col, int) {
    pb.add(triple_of[util::uz(row)], triple_of[util::uz(col)]);
  });
  auto q = std::make_unique<LoopNetwork::Sequences>();
  q->pattern = pb.build(static_cast<int>(triples.size()));
  for_each_entry(q->pattern, [&](int row, int col, int) {
    const std::array<int, 3>& rt = triples[util::uz(row)];
    const std::array<int, 3>& ct = triples[util::uz(col)];
    std::array<int, 9> sl{};
    for (std::size_t i = 0; i < 3; ++i) {
      for (std::size_t j = 0; j < 3; ++j) {
        sl.at((3 * i) + j) = slot_or_absent(p, rt.at(i), ct.at(j));
      }
    }
    const std::size_t e = q->diagonal.size() + q->general.size();
    // Only the three diagonal slots present: the block is diagonal.
    if (std::ranges::count(sl, -1) == 6 && sl[0] >= 0 && sl[4] >= 0 && sl[8] >= 0) {
      q->diagonal.push_back({e, {sl[0], sl[4], sl[8]}});
    } else {
      q->general.emplace_back(e, sl);
    }
  });
  q->triples = std::move(triples);
  q->values.assign(q->diagonal.size() + q->general.size(), cd{});
  q->lu = make_complex_lu(q->pattern, klu);
  return q;
}

/// Block `sl`'s nine entries of `full`, an absent one 0.
template <class T>
std::array<T, 9> block_of(const std::array<int, 9>& sl, std::span<const T> full) {
  std::array<T, 9> v{};
  for (std::size_t k = 0; k < 9; ++k) {
    v.at(k) = sl.at(k) < 0 ? T{} : full[util::uz(sl.at(k))];
  }
  return v;
}

/// Whether a block is [[a, b, b], [b, a, b], [b, b, a]] bit for bit.
template <class T>
bool symmetric_circulant(const std::array<T, 9>& v) {
  const T a = v[0];
  const T b = v[1];
  return v[4] == a && v[8] == a && v[2] == b && v[3] == b && v[5] == b && v[6] == b && v[7] == b;
}

/// The sequence network s's values from the full ones, false at a
/// block that is not circulant bit for bit. A diagonal block's b is the
/// zero of its absent entries, so its values are a + 2 b and a - b as for
/// any other block, to the bit.
bool sequence_values(LoopNetwork::Sequences& q, std::span<const cd> full, int s) {
  const cd b_absent{};
  for (const auto& [e, d] : q.diagonal) {
    const cd a = full[util::uz(d[0])];
    if (!(full[util::uz(d[1])] == a && full[util::uz(d[2])] == a)) {
      return false;
    }
    q.values[e] = s == 0 ? a + (2.0 * b_absent) : a - b_absent;
  }
  for (const auto& [e, sl] : q.general) {
    const std::array<cd, 9> v = block_of(sl, full);
    if (!symmetric_circulant(v)) {
      return false;
    }
    q.values[e] = s == 0 ? v[0] + (2.0 * v[1]) : v[0] - v[1];
  }
  return true;
}

/// Whether a coefficient array the values are built
/// from (fixed_, ind_ or cap_) is block circulant bit for bit. The values
/// at one point can round to circulant when an array is not (a large fixed
/// conductance absorbing a last-bit difference of the inductive part), and
/// then fail at another point of the search.
bool coefficients_circulant(const LoopNetwork::Sequences& q, std::span<const double> full) {
  for (const auto& [e, d] : q.diagonal) {
    const double a = full[util::uz(d[0])];
    if (!(full[util::uz(d[1])] == a && full[util::uz(d[2])] == a)) {
      return false;
    }
  }
  return std::ranges::all_of(
      q.general, [full](const auto& g) { return symmetric_circulant(block_of(g.second, full)); });
}

}  // namespace

LoopNetwork::LoopNetwork(const Circuit& c, std::span<const std::unique_ptr<DeviceStore>> devices,
                         std::vector<std::array<int, 3>> terminals, bool klu, std::size_t threads)
    : LoopNetwork(c, devices, std::move(terminals), klu, threads, false) {}

LoopNetwork::LoopNetwork(LaneTag, const Circuit& c,
                         std::span<const std::unique_ptr<DeviceStore>> devices,
                         std::vector<std::array<int, 3>> terminals, bool klu)
    : LoopNetwork(c, devices, std::move(terminals), klu, 1, true) {}

LoopNetwork::LoopNetwork(const Circuit& c, std::span<const std::unique_ptr<DeviceStore>> devices,
                         std::vector<std::array<int, 3>> terminals, bool klu, std::size_t threads,
                         bool is_lane)
    : c_(c),
      devices_(devices),
      terminals_(std::move(terminals)),
      p_(loop_pattern(c, devices)),
      pool_(threads),
      is_lane_(is_lane) {
  const std::size_t nnz = p_.row_idx.size();
  fixed_.assign(nnz, 0.0);
  ind_.assign(nnz, 0.0);
  cap_.assign(nnz, 0.0);
  stamp_lumped();
  stamp_transformers();
  stamp_coupled_inductors();
  collect_branch_terms();
  set_switches(c);
  structural_orders();
  values_.assign(nnz, cd{});
  full_.size(p_, values_, terminals_.size());
  unbalanced_.assign(terminals_.size(), 0);
  terminal_error_.assign(terminals_.size(), 0.0);
  backward_errors_.assign(terminals_.size(), 0.0);
  unbalance_.assign(terminals_.size(), 0.0);
  rounding_.assign(terminals_.size(), 0.0);
  set_rhs(full_);
  lu_ = make_complex_lu(p_, klu);
  fresh_lu_ = make_complex_lu(p_, klu);
  kept_.values.assign(nnz, cd{});
  seq_ = make_sequences(c, p_, klu);
  if (seq_) {
    size_positive_terminals(klu);
  }
  if (!is_lane) {
    // One lane per thread of the pool; the calling thread is lane 0
    // (this network).
    for (std::size_t i = 1; i < threads; ++i) {
      lanes_.push_back(std::make_unique<LoopNetwork>(LaneTag{}, c, devices, terminals_, klu));
    }
  }
  // The devices' slot map, from one fill (w = 0, z at infinity, where every
  // stamp is finite).
  record_stamps_ = true;
  fill_values(cd{0.0, 0.0});
  record_stamps_ = false;
}

void LoopNetwork::stamp_lumped() {
  const Circuit& c = c_;
  const auto& rs = c.resistors;
  for (std::size_t e = 0; e < rs.g.size(); ++e) {
    add_conductance_to(fixed_, p_, rs.a[e], rs.b[e], rs.g[e]);
  }
  const auto& ls = c.inductors;
  for (std::size_t e = 0; e < ls.g.size(); ++e) {
    add_conductance_to(ind_, p_, ls.a[e], ls.b[e], ls.g[e]);
  }
  const auto& cs = c.capacitors;
  for (std::size_t e = 0; e < cs.g.size(); ++e) {
    add_conductance_to(cap_, p_, cs.a[e], cs.b[e], cs.g[e]);
  }
  const auto& vs = c.voltage_sources;
  for (std::size_t e = 0; e < vs.row.size(); ++e) {
    const int k = vs.row[e];
    add_slot(fixed_, find_slot(p_, vs.pos[e], k), 1.0);
    add_slot(fixed_, find_slot(p_, k, vs.pos[e]), 1.0);
    add_slot(fixed_, find_slot(p_, vs.neg[e], k), -1.0);
    add_slot(fixed_, find_slot(p_, k, vs.neg[e]), -1.0);
  }
}

void LoopNetwork::stamp_transformers() {
  const auto& tr = c_.transformers;
  for (std::size_t e = 0; e < tr.n.size(); ++e) {
    const int k = tr.row[e];
    const std::array<int, 4> nodes = {tr.mid[e], tr.p2[e], tr.s1[e], tr.s2[e]};
    const std::array<double, 4> coef = {1.0, -1.0, -tr.n[e], tr.n[e]};
    for (std::size_t q = 0; q < 4; ++q) {
      add_slot(fixed_, find_slot(p_, k, nodes.at(q)), coef.at(q));
      add_slot(fixed_, find_slot(p_, nodes.at(q), k), coef.at(q));
    }
    if (tr.series[e] != 0) {
      const int a = tr.p1[e];
      const int b = tr.mid[e];
      series_.push_back({.slot = {find_slot(p_, a, a), find_slot(p_, a, b), find_slot(p_, b, a),
                                  find_slot(p_, b, b)},
                         .r_ohm = tr.r[e],
                         .lh_ohm = tr.lh[e]});
    }
  }
}

void LoopNetwork::stamp_coupled_inductors() {
  const auto& ci = c_.coupled_inductors;
  for (std::size_t e = 0; e < ci.n.size(); ++e) {
    for (std::size_t k = 0; k < ci.n[e]; ++k) {
      for (std::size_t j = 0; j < ci.n[e]; ++j) {
        const std::size_t base = e * kMaxWindings;
        const double g = ci.g[(e * kMaxWindings * kMaxWindings) + (k * kMaxWindings) + j];
        const int fk = ci.from[base + k];
        const int tk = ci.to[base + k];
        const int fj = ci.from[base + j];
        const int tj = ci.to[base + j];
        add_slot(ind_, find_slot(p_, fk, fj), g);
        add_slot(ind_, find_slot(p_, fk, tj), -g);
        add_slot(ind_, find_slot(p_, tk, fj), -g);
        add_slot(ind_, find_slot(p_, tk, tj), g);
      }
    }
  }
}

void LoopNetwork::collect_branch_terms() {
  const auto& ln = c_.lines;
  for (std::size_t e = 0; e < ln.g.size(); ++e) {
    const int a = ln.a[e];
    const int b = ln.b[e];
    const double q = ln.tau_steps[e];
    const double m0 = std::floor(-q);
    lines_.push_back({.slot = {find_slot(p_, a, a), find_slot(p_, a, b), find_slot(p_, b, a),
                               find_slot(p_, b, b)},
                      .g_s = ln.g[e],
                      .m0 = static_cast<int>(m0),
                      .f = -q - m0});
  }
  const auto& sw = c_.switches;
  for (std::size_t e = 0; e < sw.a.size(); ++e) {
    const int a = sw.a[e];
    const int b = sw.b[e];
    switches_.push_back({.slot = {find_slot(p_, a, a), find_slot(p_, a, b), find_slot(p_, b, a),
                                  find_slot(p_, b, b)},
                         .g_on_s = sw.g_on[e],
                         .g_off_s = sw.g_off[e]});
  }
  closed_.assign(sw.a.size(), 0);
}

LoopNetwork::~LoopNetwork() = default;

LoopNetwork& LoopNetwork::lane(std::size_t i) {
  if (i == 0) {
    return *this;
  }
  if (i > lanes_.size()) {
    throw Error(std::format("LoopNetwork::lane: lane {} of {}", i, lane_count()));
  }
  return *lanes_[i - 1];
}

void LoopNetwork::begin_lanes() {
  if (util::WorkerPool::lane() != 0) {
    throw Error("LoopNetwork::run_lanes: called from a lane's thread");
  }
  if (kept_.generation == 0) {
    throw Error("LoopNetwork::run_lanes: no pivots are kept yet; solve on this network first");
  }
  // The values this network's pivots were chosen on, factorised afresh: the
  // same pattern, values and routine give the same pivots.
  const auto sync = [](ComplexLu& lu, KeptPivots& lane, const KeptPivots& kept,
                       const CscPattern& p) {
    if (lane.synced == kept.generation) {
      return;
    }
    if (!lu.factor(p, kept.values, true)) {
      throw SolverError("LoopNetwork::run_lanes: a lane refused the kept pivots' factorisation");
    }
    lane.generation = kept.generation;
    lane.synced = kept.generation;
  };
  for (const std::unique_ptr<LoopNetwork>& lane : lanes_) {
    std::ranges::copy(closed_, lane->closed_.begin());
    sync(*lane->lu_, lane->kept_, kept_, p_);
    // The positive-sequence pivots once this network has chosen them;
    // until then every lane solves on the three-phase matrix (positive_solve()).
    if (seq_ && seq_->kept.generation != 0) {
      sync(*lane->seq_->terminal_lu, lane->seq_->kept, seq_->kept, seq_->pattern);
    }
  }
  lanes_running_ = true;
}

void LoopNetwork::end_lanes() {
  lanes_running_ = false;
  for (const std::unique_ptr<LoopNetwork>& lane : lanes_) {
    for (std::size_t t = 0; t < terminals_.size(); ++t) {
      unbalanced_[t] = static_cast<char>(unbalanced_[t] | lane->unbalanced_[t]);
      unbalance_[t] = std::max(unbalance_[t], lane->unbalance_[t]);
      rounding_[t] = std::max(rounding_[t], lane->rounding_[t]);
    }
    lane->clear_unbalanced();
    factorisations_ += lane->factorisations_;
    pivot_fallbacks_ += lane->pivot_fallbacks_;
    terminal_columns_solved_ += lane->terminal_columns_solved_;
    positive_terminal_solves_ += lane->positive_terminal_solves_;
    lane->positive_terminal_solves_ = 0;
    lane->factorisations_ = 0;
    lane->pivot_fallbacks_ = 0;
    lane->terminal_columns_solved_ = 0;
  }
}

bool LoopNetwork::factor_kept(ComplexLu& lu, KeptPivots& kept, const CscPattern& p,
                              std::span<const cd> values, bool fresh) {
  const bool renew = fresh || kept.generation == 0;
  const bool ok = lu.factor(p, values, renew);
  if (renew) {
    // A refused factorisation leaves no factors, so the next call
    // chooses pivots afresh and records them then.
    if (ok) {
      std::ranges::copy(values, kept.values.begin());
      ++kept.generation;
    } else {
      kept.generation = 0;
    }
  }
  return ok;
}

bool LoopNetwork::factor_lu_on_kept() {
  if (!renew_ && kept_.generation != 0) {
    if (lu_->factor(p_, values_, false) && lu_->multipliers_bounded()) {
      return true;
    }
    ++pivot_fallbacks_;
  }
  const bool ok = factor_kept(*lu_, kept_, p_, values_, true);
  renew_ = !ok;
  return ok;
}

void LoopNetwork::clear_unbalanced() {
  std::ranges::fill(unbalanced_, 0);
  std::ranges::fill(unbalance_, 0.0);
  std::ranges::fill(rounding_, 0.0);
}

double LoopNetwork::h_s() const {
  return c_.h;
}

void LoopNetwork::set_switches(const Circuit& c) {
  set_switches(c.switches.closed);
}

void LoopNetwork::set_switches(std::span<const char> closed) {
  if (closed.size() != closed_.size()) {
    throw Error("LoopNetwork::set_switches: one state per switch is needed");
  }
  std::ranges::copy(closed, closed_.begin());
  // The determinant's pivots are kept per topology.
  renew_ = true;
  if (seq_) {
    seq_->renew = true;
  }
}

void LoopNetwork::fill_values(cd w) {
  // An inductor's g (1 + w) / (1 - w), a capacitor's g (1 - w) / (1 + w).
  const cd q_l = divide(1.0 + w, 1.0 - w);
  const cd q_c = divide(1.0 - w, 1.0 + w);
  for (std::size_t s = 0; s < values_.size(); ++s) {
    values_[s] = fixed_[s] + (q_l * ind_[s]) + (q_c * cap_[s]);
  }
  for (std::size_t e = 0; e < switches_.size(); ++e) {
    const SwitchTerms& t = switches_[e];
    const double g = closed_[e] != 0 ? t.g_on_s : t.g_off_s;
    add_c(values_, t.slot[0], g);
    add_c(values_, t.slot[1], -g);
    add_c(values_, t.slot[2], -g);
    add_c(values_, t.slot[3], g);
  }
  for (const SeriesTerms& t : series_) {
    const cd y = divide(1.0, t.r_ohm + (t.lh_ohm * q_c));
    add_c(values_, t.slot[0], y);
    add_c(values_, t.slot[1], -y);
    add_c(values_, t.slot[2], -y);
    add_c(values_, t.slot[3], y);
  }
  for (const LineTerms& t : lines_) {
    const cd d = line_delay(t.m0, t.f, w);
    const cd den = 1.0 - (d * d);
    const cd y11 = t.g_s * divide(1.0 + (d * d), den);
    const cd y12 = -2.0 * t.g_s * divide(d, den);
    add_c(values_, t.slot[0], y11);
    add_c(values_, t.slot[1], y12);
    add_c(values_, t.slot[2], y12);
    add_c(values_, t.slot[3], y11);
  }
  LoopStamp stamp(p_, values_, w, c_.h, stamp_slots_, record_stamps_);
  for (const auto& d : devices_) {
    if (LoopModel* model = loop_model_for(*d, LoopUse::Stamp)) {
      model->loop_stamp(stamp);
    }
  }
  full_.set_norm();
}

void LoopNetwork::TerminalSystem::size(const CscPattern& pattern, const std::vector<cd>& vals,
                                       std::size_t terminals) {
  p = &pattern;
  values = &vals;
  n = util::uz(pattern.n);
  const std::size_t blocks = (terminals + kSolveBlock - 1) / kSolveBlock;
  rhs.assign(blocks * n * kSolveBlock, cd{});
  x.assign(blocks * n * kSolveBlock, cd{});
  d.assign(blocks * n * kSolveBlock, cd{});
  work.assign(blocks * n * kSolveBlock, cd{});
  r.assign(n, cd{});
  column.assign(n, cd{});
  best_x.assign(n, cd{});
  best_d.assign(n, cd{});
  transposed.assign(n, cd{});
  floor.assign(n, 0.0);
  std::vector<int> per_row(n, 0);
  for (const int row_index : pattern.row_idx) {
    ++per_row[util::uz(row_index)];
  }
  max_row_entries = per_row.empty() ? 0 : std::ranges::max(per_row);
}

void LoopNetwork::TerminalSystem::set_norm() {
  std::ranges::fill(floor, 0.0);
  for_each_entry(*p, [&](int row_index, int /*col*/, int slot) {
    floor[util::uz(row_index)] += abs1((*values)[util::uz(slot)]);
  });
  a_norm = 0.0;
  for (const double row_sum : floor) {
    a_norm = std::max(a_norm, row_sum);
  }
}

void LoopNetwork::size_positive_terminals(bool klu) {
  Sequences& q = *seq_;
  std::vector<std::size_t> row;
  for (const std::array<int, 3>& terminal : terminals_) {
    const auto it = std::ranges::find(q.triples, terminal);
    if (it == q.triples.end()) {
      return;  // a terminal that is not a phase triple: the three-phase matrix alone
    }
    row.push_back(static_cast<std::size_t>(std::distance(q.triples.begin(), it)));
  }
  if (row.empty()) {
    return;
  }
  q.terminal.size(q.pattern, q.values, terminals_.size());
  std::vector<std::size_t> diagonal;
  for (const std::size_t r : row) {
    const int slot = slot_or_absent(q.pattern, static_cast<int>(r), static_cast<int>(r));
    if (slot < 0) {
      diagonal.clear();  // no determinant ratios; terminal_impedances() serves
      break;
    }
    diagonal.push_back(util::uz(slot));
  }
  // The ratios need the factors' determinant, which only KLU gives.
  if (klu && !diagonal.empty()) {
    q.terminal.diagonal = std::move(diagonal);
    q.terminal.shunted.assign(q.values.size(), cd{});
  }
  q.terminal.row = std::move(row);
  set_rhs(q.terminal);
  q.terminal_lu = make_complex_lu(q.pattern, klu);
  q.terminal_fresh_lu = make_complex_lu(q.pattern, klu);
  q.kept.values.assign(q.values.size(), cd{});
}

bool LoopNetwork::positive_solve(bool fresh_allowed) {
  // A loop matrix whose blocks are
  // all [[a, b, b], [b, a, b], [b, b, a]] bit for bit maps a
  // positive-sequence vector to one, so the terminals' responses are those
  // of the network of the a - b alone and Z_2 is zero by structure.
  if (!seq_ || seq_->terminal.n == 0 || !sequence_values(*seq_, values_, 1)) {
    return false;
  }
  if (seq_->kept.generation == 0 && (is_lane_ || lanes_running_ || !fresh_allowed)) {
    // pivots are chosen outside the lanes' runs alone, so no solve
    // depends on the lane that met a point first; and only where a fresh
    // factorisation, which allocates, is allowed.
    return false;
  }
  if (kept_.generation == 0) {
    // lu_'s pivots are those of the first terminal solve, on either system,
    // so the determinants' pivots do not depend on the system the terminals
    // took. A refusal leaves none kept, as in factor_kept().
    (void)factor_kept(*lu_, kept_, p_, values_, true);
  }
  seq_->terminal.set_norm();
  return true;
}

std::array<cd, 2> LoopNetwork::terminal_parts(const TerminalSystem& s, const cd* v,
                                              std::size_t stride, std::size_t t) const {
  if (!s.row.empty()) {
    // On the positive-sequence network Z_2 is zero by structure.
    return {v[s.row[t] * stride], cd{}};
  }
  return sequence_parts(v, stride, terminals_[t]);
}

double LoopNetwork::backward_error_of(TerminalSystem& s, const cd* x, std::size_t x_stride,
                                      const cd* b, std::size_t b_stride) {
  // Normwise backward error of x in the |re| + |im| modulus,
  // ||r|| / (||A|| ||x|| + ||b||) with infinity norms (Rigal and Gaches); it
  // leaves r = b - A x in s.r. (A componentwise test reads rounding as total
  // failure on a source's MNA row, whose exact terms are all zero.)
  // ||A|| is the same for every column solved at w: set_norm() keeps it.
  double x_norm = 0.0;
  double b_norm = 0.0;
  for (std::size_t i = 0; i < s.n; ++i) {
    s.r[i] = b[i * b_stride];
    x_norm = std::max(x_norm, abs1(x[i * x_stride]));
    b_norm = std::max(b_norm, abs1(b[i * b_stride]));
  }
  const std::vector<cd>& values = *s.values;
  for_each_entry(*s.p, [&](int row, int col, int slot) {
    s.r[util::uz(row)] -= values[util::uz(slot)] * x[util::uz(col) * x_stride];
  });
  double r_norm = 0.0;
  for (std::size_t i = 0; i < s.n; ++i) {
    r_norm = std::max(r_norm, abs1(s.r[i]));
  }
  const double scale = (s.a_norm * x_norm) + b_norm;
  return scale > 0.0 ? r_norm / scale : 0.0;
}

double LoopNetwork::residual_into_correction(TerminalSystem& s, std::size_t t) {
  const double be = backward_error_of(s, s.x.data() + s.at(0, t), kSolveBlock,
                                      s.rhs.data() + s.at(0, t), kSolveBlock);
  for (std::size_t i = 0; i < s.n; ++i) {
    s.d[s.at(i, t)] = s.r[i];
  }
  return be;
}

void LoopNetwork::residual_block(TerminalSystem& s, std::size_t b, std::size_t last) {
  // d = b - A x on every column of the block; the columns past the last
  // terminal have zero b and zero x, so their residual is zero. x's row is
  // copied first, so the compiler knows d's row is the only store.
  const std::size_t n = s.n;
  const std::size_t base = b * n * kSolveBlock;
  for (std::size_t k = base; k < base + (n * kSolveBlock); ++k) {
    s.d[k] = s.rhs[k];
  }
  // NOLINTBEGIN(cppcoreguidelines-pro-type-reinterpret-cast): std::complex's
  // layout is the (re, im) pair of doubles the sweep addresses.
  double* d = reinterpret_cast<double*>(s.d.data() + base);
  const double* x = reinterpret_cast<const double*>(s.x.data() + base);
  // NOLINTEND(cppcoreguidelines-pro-type-reinterpret-cast)
  subtract_product_block(*s.p, *s.values, x, d);
  for (std::size_t t = b * kSolveBlock; t < std::min(last, (b + 1) * kSolveBlock); ++t) {
    double norm_x = 0.0;
    double norm_b = 0.0;
    double norm_r = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      norm_x = std::max(norm_x, abs1(s.x[s.at(i, t)]));
      norm_b = std::max(norm_b, abs1(s.rhs[s.at(i, t)]));
      norm_r = std::max(norm_r, abs1(s.d[s.at(i, t)]));
    }
    const double scale = (s.a_norm * norm_x) + norm_b;
    backward_errors_[t] = scale > 0.0 ? norm_r / scale : 0.0;
  }
}

void LoopNetwork::solve_column(TerminalSystem& s, ComplexLu& lu, std::span<cd> x, std::size_t t) {
  ++terminal_columns_solved_;
  for (std::size_t i = 0; i < s.n; ++i) {
    s.column[i] = x[s.at(i, t)];
  }
  lu.solve(s.column, 1);
  for (std::size_t i = 0; i < s.n; ++i) {
    x[s.at(i, t)] = s.column[i];
  }
}

void LoopNetwork::solve_block_terminals(TerminalSystem& s, ComplexLu& lu, std::size_t b,
                                        std::size_t last) {
  const std::size_t columns = std::min(kSolveBlock, last - (b * kSolveBlock));
  const std::span<cd> x = s.block(s.x, b);
  std::ranges::copy(s.block(s.rhs, b), x.begin());
  lu.solve_block(x, columns, s.block(s.work, b));
  residual_block(s, b, last);
  lu.solve_block(s.block(s.d, b), columns, s.block(s.work, b));
}

bool LoopNetwork::solve_terminals(TerminalSystem& s, ComplexLu& lu, std::size_t first,
                                  std::size_t count, bool required) {
  // The correction d = LU^-1 r estimates the error of x, and its
  // terminal part the error of the terminal's (Z_1, Z_2); x is accepted
  // when that estimate and the normwise backward error both hold, else
  // corrected and tested again (bounded: kRefinementSteps corrections).
  // The backward error alone does not bound the terminal's error: a solve
  // with a huge component in a near-null direction has a tiny one. The
  // first corrections of the terminals first .. first + count - 1 take one
  // multi-column solve. When the estimate is not `required` (no fresh
  // factorisation is left to try), a solve that meets the backward error
  // is accepted with its estimate, which the balance test then carries as
  // its margin.
  if (count == 1) {
    for (std::size_t i = 0; i < s.n; ++i) {
      s.x[s.at(i, first)] = s.rhs[s.at(i, first)];
    }
    solve_column(s, lu, s.x, first);
    backward_errors_[first] = residual_into_correction(s, first);
    solve_column(s, lu, s.d, first);
  } else {
    // Whole blocks from the start of one.
    if (first % kSolveBlock != 0) {
      throw Error("LoopNetwork::solve_terminals: a multi-column range starts a block");
    }
    const std::size_t last = first + count;
    const std::size_t b0 = first / kSolveBlock;
    const std::size_t blocks = (count + kSolveBlock - 1) / kSolveBlock;
    terminal_columns_solved_ += 2 * count;
    lu.prepare_solves();
    for (std::size_t k = 0; k < blocks; ++k) {
      solve_block_terminals(s, lu, b0 + k, last);
    }
  }
  for (std::size_t t = first; t < first + count; ++t) {
    if (!refine_terminal(s, lu, t, required)) {
      return false;
    }
  }
  return true;
}

bool LoopNetwork::refine_terminal(TerminalSystem& s, ComplexLu& lu, std::size_t t, bool required) {
  const std::size_t n = s.n;
  cd* x = s.x.data() + s.at(0, t);  // column t, entries x[i * kSolveBlock]
  cd* d = s.d.data() + s.at(0, t);
  // The iterate that meets the backward error with the least estimate,
  // kept with its own correction: refinement on poor pivots is not
  // monotone, so the last iterate need not be the best one, and the
  // corrected reading of terminal_impedances() must be the accepted
  // iterate's.
  double best = -1.0;
  for (int step = 0;; ++step) {  // bounded: leaves at step kRefinementSteps
    last_error_ = backward_errors_[t];
    const std::array<cd, 2> zx = terminal_parts(s, x, kSolveBlock, t);
    const std::array<cd, 2> zd = terminal_parts(s, d, kSolveBlock, t);
    terminal_error_[t] = std::max(magnitude(zd[0]), magnitude(zd[1])) / magnitude(zx[0]);
    if (last_error_ <= kMaxBackwardError && terminal_error_[t] <= kMaxTerminalError) {
      break;
    }
    if (last_error_ <= kMaxBackwardError && (best < 0.0 || terminal_error_[t] < best)) {
      best = terminal_error_[t];
      for (std::size_t i = 0; i < n; ++i) {
        s.best_x[i] = x[i * kSolveBlock];
        s.best_d[i] = d[i * kSolveBlock];
      }
      best_error_ = last_error_;
    }
    if (step == kRefinementSteps) {
      last_terminal_error_ = terminal_error_[t];
      if (required || best < 0.0) {
        return false;
      }
      // The best iterate, its estimate the balance margin.
      for (std::size_t i = 0; i < n; ++i) {
        x[i * kSolveBlock] = s.best_x[i];
        d[i * kSolveBlock] = s.best_d[i];
      }
      terminal_error_[t] = best;
      last_error_ = best_error_;
      break;
    }
    for (std::size_t i = 0; i < n; ++i) {
      x[i * kSolveBlock] += d[i * kSolveBlock];
    }
    backward_errors_[t] = residual_into_correction(s, t);
    solve_column(s, lu, s.d, t);
  }
  return true;
}

void LoopNetwork::admittances(cd w, std::span<cd> y, bool fresh_allowed) {
  solve_terminals_at(w, 0, terminals_.size(), fresh_allowed);
  all_columns_ = true;
  for (std::size_t t = 0; t < terminals_.size(); ++t) {
    y[t] = terminal_admittance(t);
  }
}

cd LoopNetwork::admittance(cd w, std::size_t t, bool fresh_allowed) {
  // Column t alone, its kept-pivot
  // acceptance and fresh fallback decided on that column.
  if (t >= terminals_.size()) {
    throw Error(std::format("LoopNetwork::admittance: terminal {} of {}", t, terminals_.size()));
  }
  solve_terminals_at(w, t, 1, fresh_allowed);
  all_columns_ = false;
  return terminal_admittance(t);
}

LoopNetwork::Solve LoopNetwork::solve_terminals_on(TerminalSystem& s, ComplexLu& kept_lu,
                                                   ComplexLu& fresh_lu, KeptPivots& kept,
                                                   std::size_t first, std::size_t count,
                                                   bool fresh_allowed) {
  last_error_ = -1.0;
  last_terminal_error_ = -1.0;
  solved_ = &s;
  // A fresh fallback goes to its own factors and leaves the kept
  // pivots alone, so the pivots later solves keep do not depend on where
  // earlier fallbacks fell.
  solved_by_ = &kept_lu;
  if (factor_kept(kept_lu, kept, *s.p, *s.values, false) &&
      solve_terminals(s, kept_lu, first, count, fresh_allowed)) {
    return Solve::kAccepted;
  }
  if (!fresh_allowed) {
    return Solve::kKeptPivotsLost;
  }
  last_error_ = -1.0;
  last_terminal_error_ = -1.0;
  solved_by_ = &fresh_lu;
  return fresh_lu.factor(*s.p, *s.values, true) && solve_terminals(s, fresh_lu, first, count, false)
             ? Solve::kAccepted
             : Solve::kRefused;
}

void LoopNetwork::solve_terminals_at(cd w, std::size_t first, std::size_t count,
                                     bool fresh_allowed) {
  fill_values(w);
  ++factorisations_;
  // On the positive-sequence network where the matrix is block
  // circulant and that network's solve is accepted, else on the
  // three-phase matrix, which alone decides a refusal: a zero of Y_1 is an
  // exactly singular positive-sequence network, where the three-phase
  // factorisation's rounding still gives the refined reading.
  if (positive_solve(fresh_allowed) &&
      solve_terminals_on(seq_->terminal, *seq_->terminal_lu, *seq_->terminal_fresh_lu, seq_->kept,
                         first, count, fresh_allowed) == Solve::kAccepted) {
    ++positive_terminal_solves_;
    return;
  }
  const Solve solve =
      solve_terminals_on(full_, *lu_, *fresh_lu_, kept_, first, count, fresh_allowed);
  if (solve == Solve::kKeptPivotsLost) {
    throw SolverError(std::format(
        "damper certificate: the loop network's kept pivots lost accuracy at w = ({}, {}), "
        "backward error {:.3e}, terminal error estimate {:.3e}",
        w.real(), w.imag(), last_error_, last_terminal_error_));
  }
  if (solve == Solve::kRefused) {
    throw SolverError(std::format(
        "damper certificate: the loop network is singular or ill-conditioned at w = ({}, {}), "
        "backward error {:.3e}, terminal error estimate {:.3e} (-1: a zero pivot)",
        w.real(), w.imag(), last_error_, last_terminal_error_));
  }
}

cd LoopNetwork::terminal_admittance(std::size_t t) {
  const TerminalSystem& s = *solved_;
  const std::array<cd, 2> z = terminal_parts(s, s.x.data() + s.at(0, t), kSolveBlock, t);
  // Balanced only when the bound |Z_2| + error holds, so a verdict never rests
  // on the rounding of the solve. The unbalance carries the solve's
  // error estimate as its margin, as the flag does;
  // a zero Z_1 (a pole of Y_1 on the contour) is not proven
  // balanced. On the positive-sequence network Z_2 is zero by structure and the
  // estimate alone is the unbalance.
  const double z1 = magnitude(z[0]);
  double delta = z1 > 0.0 ? (magnitude(z[1]) / z1) + terminal_error_[t]
                          : std::numeric_limits<double>::infinity();
  if (!(delta <= kMaxUnbalance) && z1 > 0.0) {
    // Above the threshold, the rounding the correction cannot see
    // decides whether the computed Z_2 is the solve's error or the network's.
    const double rho = rounding_level(t, z1);
    rounding_[t] = std::max(rounding_[t], rho);
    if (magnitude(z[1]) / z1 <= terminal_error_[t] + rho) {
      delta += rho;  // within the solve's resolution: carried as the margin
    } else {
      unbalanced_[t] = 1;  // the scalar loop does not hold this terminal
    }
  } else if (!(delta <= kMaxUnbalance)) {
    unbalanced_[t] = 1;
  }
  unbalance_[t] = std::max(unbalance_[t], delta);
  return divide(1.0, z[0]);
}

double LoopNetwork::rounding_level(std::size_t t, double z1) {
  // The part of terminal t's error that the residual correction cannot see is
  // l(A^-1 dr), dr the rounding of
  // the computed residual, |dr_i| <= gamma (|b_i| + sum_j |a_ij| |x_j|) with
  // gamma = sqrt(2) gamma_{k+2} for rows of at most k entries (Higham,
  // Accuracy and Stability of Numerical Algorithms, 2nd ed., section 3.6).
  // |l(A^-1 dr)| <= |A^-T l|^T |dr|: one transposed solve per functional,
  // Z_1's and Z_2's. On the positive-sequence network Z_1's alone,
  // and one more unit of rounding per entry: its values a - b are each
  // rounded once, |dA| <= u |A|, which enters as |dA| |x| beside |dr|.
  // Allocation-free.
  TerminalSystem& s = *solved_;
  const std::size_t n = s.n;
  const CscPattern& p = *s.p;
  const std::vector<cd>& values = *s.values;
  const cd* x = s.x.data() + s.at(0, t);  // column t, entries x[i * kSolveBlock]
  const cd* b = s.rhs.data() + s.at(0, t);
  const double k = static_cast<double>(s.max_row_entries + 2 + (s.row.empty() ? 0 : 1));
  const double gamma = std::numbers::sqrt2 * (k * kUnitRoundoff) / (1.0 - (k * kUnitRoundoff));
  for (std::size_t i = 0; i < n; ++i) {
    s.floor[i] = magnitude(b[i * kSolveBlock]);
  }
  for (int col = 0; col < p.n; ++col) {
    const double xc = magnitude(x[util::uz(col) * kSolveBlock]);
    for (int e = p.col_ptr[util::uz(col)]; e < p.col_ptr[util::uz(col) + 1]; ++e) {
      s.floor[util::uz(p.row_idx[util::uz(e)])] += magnitude(values[util::uz(e)]) * xc;
    }
  }
  const std::size_t parts = s.row.empty() ? 2 : 1;
  double worst = 0.0;
  for (std::size_t part = 0; part < parts; ++part) {
    std::ranges::fill(s.transposed, cd{});
    if (!s.row.empty()) {
      s.transposed[s.row[t]] = cd{1.0, 0.0};
    }
    for (std::size_t j = 0; s.row.empty() && j < 3; ++j) {
      // sequence_parts: Z_1 = (1/3) sum_j x_j conj(a_j), Z_2 = (1/3) sum_j x_j a_j.
      const cd a = kPositive.at(j);
      s.transposed[util::uz(terminals_[t].at(j))] += (part == 0 ? std::conj(a) : a) / 3.0;
    }
    solved_by_->solve_transposed(s.transposed);
    double sum = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      sum += magnitude(s.transposed[i]) * s.floor[i];
    }
    worst = std::max(worst, gamma * sum);
  }
  return worst / z1;
}

void LoopNetwork::terminal_impedances(std::span<cd> z, bool corrected) {
  const std::size_t terms = terminals_.size();
  if (z.size() != terms * terms) {
    throw Error("LoopNetwork::terminal_impedances: the matrix needs terminals^2 entries");
  }
  if (!all_columns_) {
    throw Error(
        "LoopNetwork::terminal_impedances: the last solve was admittance() of one column; "
        "the other columns are stale; call admittances() first");
  }
  // Column t of z from column t of the solves alone.
  const TerminalSystem& s = *solved_;
  for (std::size_t t = 0; t < terms; ++t) {
    const cd* x = s.x.data() + s.at(0, t);  // column t, entries x[i * kSolveBlock]
    const cd* d = s.d.data() + s.at(0, t);
    for (std::size_t seen = 0; seen < terms; ++seen) {
      cd v = terminal_parts(s, x, kSolveBlock, seen)[0];
      if (corrected) {
        v += terminal_parts(s, d, kSolveBlock, seen)[0];
      }
      z[(seen * terms) + t] = v;
    }
  }
}

void LoopNetwork::matrix_at(cd w, std::span<cd> dense) {
  const std::size_t n = util::uz(c_.n);
  if (dense.size() != n * n) {
    throw Error("LoopNetwork::matrix_at: the dense matrix needs n x n entries");
  }
  fill_values(w);
  std::ranges::fill(dense, cd{});
  for_each_entry(p_, [&](int row, int col, int s) {
    dense[(util::uz(col) * n) + util::uz(row)] += values_[util::uz(s)];
  });
}

std::size_t LoopNetwork::unknowns() const {
  return util::uz(c_.n);
}

void LoopNetwork::solve_at(cd w, std::span<const cd> b, std::span<cd> x) {
  const std::size_t n = util::uz(c_.n);
  if (b.size() != n || x.size() != n) {
    throw Error("LoopNetwork::solve_at: the vectors need one entry per unknown");
  }
  fill_values(w);
  ++factorisations_;
  if (!factor_kept(*lu_, kept_, p_, values_, true)) {
    throw SolverError(std::format("refine sizing: the loop network is singular at w = ({}, {})",
                                  w.real(), w.imag()));
  }
  std::ranges::copy(b, x.begin());
  lu_->solve(x, 1);
  double err = backward_error_of(full_, x.data(), 1, b.data(), 1);
  // Iterative refinement with the same factors (bounded: kRefinementSteps).
  for (int step = 0; step < kRefinementSteps && err > kMaxBackwardError; ++step) {
    lu_->solve(full_.r, 1);
    for (std::size_t i = 0; i < n; ++i) {
      x[i] += full_.r[i];
    }
    err = backward_error_of(full_, x.data(), 1, b.data(), 1);
  }
  if (err > kMaxBackwardError) {
    throw SolverError(std::format(
        "refine sizing: a loop network solve at w = ({}, {}) reached backward error {:.3e} "
        "above {:.0e}",
        w.real(), w.imag(), err, kMaxBackwardError));
  }
}

void LoopNetwork::structural_orders() {
  // Each pole's residue rank from the graph, after the ideal sources'
  // homogeneous constraints merge or ground their nodes.
  const auto& vs = c_.voltage_sources;
  std::vector<std::array<int, 2>> src;
  for (std::size_t e = 0; e < vs.pos.size(); ++e) {
    src.push_back({vs.pos[e], vs.neg[e]});
  }
  const std::vector<int> cls = contracted_classes(c_.node_count, src);
  std::vector<SignedEdge> edges;
  for (std::size_t e = 0; e < c_.capacitors.a.size(); ++e) {
    edges.push_back({.a = c_.capacitors.a[e], .b = c_.capacitors.b[e], .sigma = 1});
  }
  k_cap_ = signed_rank(cls, edges);
  line_groups_.clear();
  for (std::size_t e = 0; e < lines_.size(); ++e) {
    const LineTerms& t = lines_[e];
    if (std::ranges::any_of(line_groups_,
                            [&](const LineGroup& g) { return g.m0 == t.m0 && g.f == t.f; })) {
      continue;
    }
    std::array<int, 2> k{};
    for (const int sigma : {1, -1}) {
      edges.clear();
      for (std::size_t j = e; j < lines_.size(); ++j) {
        if (lines_[j].m0 == t.m0 && lines_[j].f == t.f) {
          edges.push_back({.a = c_.lines.a[j], .b = c_.lines.b[j], .sigma = sigma});
        }
      }
      k.at(sigma > 0 ? 0 : 1) = signed_rank(cls, edges);
    }
    line_groups_.push_back({.m0 = t.m0, .f = t.f, .k_plus = k[0], .k_minus = k[1]});
  }
  note_shared_roots();
}

void LoopNetwork::note_shared_roots() {
  // An integer delay (f = 0) puts d(-1) = +-1, so its
  // group shares the pole z = -1 with the capacitors and with every other
  // integer-delay group; the joint rank there is not built.
  shared_root_.clear();
  int integer_groups = 0;
  for (std::size_t e = 0; e < lines_.size(); ++e) {
    if (lines_[e].f != 0.0) {
      continue;
    }
    if (std::ranges::any_of(
            lines_.begin(), lines_.begin() + static_cast<std::ptrdiff_t>(e),
            [&](const LineTerms& t) { return t.f == 0.0 && t.m0 == lines_[e].m0; })) {
      continue;
    }
    ++integer_groups;
    if (integer_groups > 1 || k_cap_ > 0) {
      shared_root_ = c_.lines.name[e];
      return;
    }
  }
}

ScaledComplex LoopNetwork::counted(cd w) {
  if (!shared_root_.empty()) {
    throw NetlistError(std::format(
        "refine sizing: line {} has a whole-step delay, so its poles share z = -1 with the "
        "capacitors or another such line; the joint pole order there is not built",
        shared_root_));
  }
  ScaledComplex f = determinant(w);
  // The factor (1 + w) k_C - m_-1 times, divided when negative.
  const int k = k_cap_ - nyquist_order_;
  const cd cap = k >= 0 ? 1.0 + w : util::divide(1.0, 1.0 + w);
  for (int i = 0; i < std::abs(k); ++i) {
    f = f * cap;
  }
  for (const LineGroup& g : line_groups_) {
    const cd d = line_delay(g.m0, g.f, w);
    for (int i = 0; i < g.k_plus; ++i) {
      f = f * (1.0 - d);
    }
    for (int i = 0; i < g.k_minus; ++i) {
      f = f * (1.0 + d);
    }
  }
  return f;
}

ScaledComplex LoopNetwork::counted_audit(cd w) {
  // The order n_1 at z = 1 divided out, (1 - w) taken -n_1 times.
  ScaledComplex f = counted(w);
  const cd unit = unit_order_ <= 0 ? 1.0 - w : util::divide(1.0, 1.0 - w);
  for (int i = 0; i < std::abs(unit_order_); ++i) {
    f = f * unit;
  }
  return f;
}

bool LoopNetwork::has_phase_triples() const {
  // A lane holds the sequence networks for its terminals' solves
  // alone; the determinants' sequence split is this network's.
  return seq_ != nullptr && !is_lane_;
}

bool LoopNetwork::circulant_at(cd w) {
  if (!has_phase_triples()) {
    return false;
  }
  if (!coefficients_circulant(*seq_, fixed_) || !coefficients_circulant(*seq_, ind_) ||
      !coefficients_circulant(*seq_, cap_)) {
    return false;
  }
  fill_values(w);
  return sequence_values(*seq_, values_, 1);
}

void LoopNetwork::set_sequence(int s) {
  if (s < -1 || s > 1 || (s >= 0 && !has_phase_triples())) {
    throw Error("LoopNetwork::set_sequence: -1, or 0 or 1 on a network with phase triples");
  }
  sequence_ = s;
  if (seq_) {
    seq_->renew = true;  // pivots per sequence network
  }
}

bool LoopNetwork::terminal_shunt_ratios(cd w, std::span<const cd> shunts, std::span<cd> ratio,
                                        std::span<double> error) {
  // The open loop as a ratio of sparse determinants.
  const std::size_t terms = terminals_.size();
  if (shunts.size() != ratio.size() * terms || error.size() != ratio.size()) {
    throw Error(
        "LoopNetwork::terminal_shunt_ratios: one shunt per terminal and one error per "
        "ratio");
  }
  if (!seq_ || seq_->terminal.diagonal.empty() || seq_->kept.generation == 0) {
    return false;
  }
  fill_values(w);
  if (!sequence_values(*seq_, values_, 1)) {
    return false;
  }
  Sequences& q = *seq_;
  TerminalSystem& s = q.terminal;
  // det(scale (A_1 + S)) on the kept pivots; false when they meet a zero pivot.
  const auto determinant_of = [&](const cd* shunt, double scale, ScaledComplex& det) {
    std::ranges::copy(q.values, s.shunted.begin());
    for (std::size_t t = 0; shunt != nullptr && t < terms; ++t) {
      s.shunted[s.diagonal[t]] += shunt[t];
    }
    for (cd& v : s.shunted) {
      v *= scale;
    }
    ++factorisations_;
    if (!q.terminal_lu->factor(q.pattern, s.shunted, false)) {
      return false;
    }
    det = q.terminal_lu->determinant();
    return !is_zero(det);
  };
  ScaledComplex plain;
  ScaledComplex probe;
  if (!determinant_of(nullptr, 1.0, plain) || !determinant_of(nullptr, kProbeScale, probe)) {
    return false;
  }
  // Every ratio before any is written: a refused set leaves the outputs alone.
  std::array<cd, kMaxShuntSets> g{};
  std::array<double, kMaxShuntSets> e{};
  if (ratio.size() > kMaxShuntSets) {
    throw Error("LoopNetwork::terminal_shunt_ratios: more shunt sets than kMaxShuntSets");
  }
  for (std::size_t k = 0; k < ratio.size(); ++k) {
    ScaledComplex shunted;
    ScaledComplex shunted_probe;
    const cd* shunt = shunts.data() + (k * terms);
    if (!determinant_of(shunt, 1.0, shunted) ||
        !determinant_of(shunt, kProbeScale, shunted_probe)) {
      return false;
    }
    g.at(k) = detail::ratio(shunted, plain);
    const double size = magnitude(g.at(k));
    e.at(k) = size > 0.0 ? magnitude(detail::ratio(shunted_probe, probe) - g.at(k)) / size
                         : std::numeric_limits<double>::infinity();
  }
  std::ranges::copy_n(g.begin(), static_cast<std::ptrdiff_t>(ratio.size()), ratio.begin());
  std::ranges::copy_n(e.begin(), static_cast<std::ptrdiff_t>(error.size()), error.begin());
  return true;
}

ScaledComplex LoopNetwork::sequence_determinant(cd w) {
  fill_values(w);
  ++factorisations_;
  if (!sequence_values(*seq_, values_, sequence_)) {
    throw SolverError(std::format(
        "refine sizing: the loop network is not block circulant at w = ({}, {}), which its "
        "sequence split needs",
        w.real(), w.imag()));
  }
  if (!factor_on_kept(*seq_->lu, seq_->pattern, seq_->values, seq_->renew)) {
    throw SolverError(std::format("refine sizing: sequence network {} is singular at w = ({}, {})",
                                  sequence_, w.real(), w.imag()));
  }
  return seq_->lu->determinant();
}

std::vector<RealPole> LoopNetwork::real_poles() const {
  std::vector<RealPole> all;
  for (const SeriesTerms& t : series_) {
    if (t.lh_ohm > 0.0) {  // a resistive series branch, 1 / r, has no pole
      all.push_back({.z = series_rl_pole(t.r_ohm, t.lh_ohm), .rank = 1});
    }
  }
  for (const auto& d : devices_) {
    if (LoopModel* model = loop_model_for(*d, LoopUse::Poles)) {
      model->loop_poles(c_.h, all);
    }
  }
  std::ranges::sort(all, {}, &RealPole::z);
  std::vector<RealPole> out;
  for (const RealPole& p : all) {
    if (!out.empty() && out.back().z == p.z) {
      out.back().rank += p.rank;
    } else {
      out.push_back(p);
    }
  }
  // A block-circulant residue R at one place is R_0 + R_1 + R_1 in
  // the sequence basis, so rank R_1 <= rank R / 2 <= (sum of the ranks) / 2.
  // The three phases of a branch put bitwise-equal places here, since the
  // circulance test that admits the sequence search is bitwise.
  if (sequence_ == 1) {
    for (RealPole& p : out) {
      p.rank /= 2;
    }
    std::erase_if(out, [](const RealPole& p) { return p.rank == 0; });
  }
  return out;
}

int LoopNetwork::alternation_order() const {
  return free_components_at_minus_one(true);
}

int LoopNetwork::alternation_order_without_open_switches() const {
  return free_components_at_minus_one(false);
}

namespace {

/// Each ideal winding's mid node joins its secondary node; two
/// joins are the winding's constraint only with p2 and s2 on ground.
void join_ideal_windings(const Circuit& c, NodeUnionFind& uf) {
  const auto& tr = c.transformers;
  for (std::size_t e = 0; e < tr.n.size(); ++e) {
    if (tr.p2[e] >= 0 || tr.s2[e] >= 0) {
      throw NetlistError(std::format(
          "refine sizing: the ideal winding of '{}' has its primary or secondary return off "
          "ground; the alternation order at z = -1 is derived only for windings returned to "
          "ground",
          c.unknown_names.at(util::uz(tr.row[e]))));
    }
    uf.unite(tr.mid[e], tr.s1[e]);
  }
}

}  // namespace

int LoopNetwork::free_components_at_minus_one(bool open_switches_join) const {
  // At w = -1 the resistors, the capacitors (an infinite admittance
  // ties its nodes), the switches' present conductances, the ideal sources'
  // constraints and the ideal windings' constraints remain; ground is the
  // extra class node_count.
  // A transformer's internal node (mid, an unknown beyond the nodes) is a
  // node too; the source and winding rows are not.
  NodeUnionFind uf(util::uz(c_.n));
  const auto join = [&uf](int a, int b) { uf.unite(a, b); };
  for (std::size_t e = 0; e < c_.resistors.a.size(); ++e) {
    join(c_.resistors.a[e], c_.resistors.b[e]);
  }
  for (std::size_t e = 0; e < c_.capacitors.a.size(); ++e) {
    join(c_.capacitors.a[e], c_.capacitors.b[e]);
  }
  for (std::size_t e = 0; e < switches_.size(); ++e) {
    const bool closed = closed_[e] != 0;
    if ((closed || open_switches_join) &&
        (closed ? switches_[e].g_on_s : switches_[e].g_off_s) > 0.0) {
      join(c_.switches.a[e], c_.switches.b[e]);
    }
  }
  for (std::size_t e = 0; e < c_.voltage_sources.pos.size(); ++e) {
    join(c_.voltage_sources.pos[e], c_.voltage_sources.neg[e]);
  }
  // A device's loop stamp that joins nodes at w = -1 (an
  // inverter's damper couples its three phases there).
  for (const auto& d : devices_) {
    if (LoopModel* model = d->loop_model()) {
      model->connect_nyquist_paths(uf);
    }
  }
  join_ideal_windings(c_, uf);
  const auto& tr = c_.transformers;
  std::vector<int> nodes(util::uz(c_.node_count));
  std::iota(nodes.begin(), nodes.end(), 0);  // NOLINT(modernize-use-ranges): see NodeUnionFind
  for (const int m : tr.mid) {
    if (m >= c_.node_count) {
      nodes.push_back(m);
    }
  }
  std::vector<char> seen(util::uz(c_.n) + 1, 0);
  seen[uf.root(ground)] = 1;
  int free_components = 0;
  for (const int k : nodes) {
    const std::size_t r = uf.root(k);
    free_components += seen[r] == 0 ? 1 : 0;
    seen[r] = 1;
  }
  return free_components;
}

bool LoopNetwork::factor_on_kept(ComplexLu& lu, const CscPattern& p, std::span<const cd> values,
                                 bool& renew) {
  // The kept pivots when their refactorisation keeps every
  // multiplier within KLU's tolerance, else new pivots here.
  if (!renew) {
    if (lu.factor(p, values, false) && lu.multipliers_bounded()) {
      return true;
    }
    ++pivot_fallbacks_;
  }
  const bool ok = lu.factor(p, values, true);
  renew = !ok;
  return ok;
}

ScaledComplex LoopNetwork::determinant(cd w) {
  if (sequence_ >= 0) {
    return sequence_determinant(w);
  }
  fill_values(w);
  ++factorisations_;
  if (!factor_lu_on_kept()) {
    throw SolverError(std::format("refine sizing: the loop network is singular at w = ({}, {})",
                                  w.real(), w.imag()));
  }
  return lu_->determinant();
}

void LoopNetwork::set_rhs(TerminalSystem& s) const {
  std::ranges::fill(s.rhs, cd{});
  for (std::size_t t = 0; t < terminals_.size(); ++t) {
    if (!s.row.empty()) {
      s.rhs[s.at(s.row[t], t)] = cd{1.0, 0.0};
      continue;
    }
    for (std::size_t j = 0; j < 3; ++j) {
      const int k = terminals_[t][j];
      if (k >= 0) {
        s.rhs[s.at(util::uz(k), t)] = kPositive.at(j);
      }
    }
  }
}

}  // namespace dommel::emt::detail
