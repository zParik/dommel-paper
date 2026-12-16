#include "emt/pole_orders.hpp"

#include "dommel/errors.hpp"

#include "util/index.hpp"

#include <numeric>
#include <utility>

namespace dommel::emt::detail {

namespace {

/// Union-find over node classes with a parity per link (v_x = (-1)^p
/// v_parent), and per root whether its component is unbalanced (a cycle
/// forces v = -v) or grounded.
class SignedSets {
 public:
  explicit SignedSets(std::size_t n) : parent_(n), parity_(n, 0), dead_(n, 0) {
    std::iota(parent_.begin(), parent_.end(), std::size_t{0});
  }

  /// Root of x and the parity of x against it.
  std::pair<std::size_t, int> find(std::size_t x) {
    int p = 0;
    std::size_t r = x;
    while (parent_[r] != r) {  // bounded by the set count
      p ^= parity_[r];
      r = parent_[r];
    }
    return {r, p};
  }

  /// Imposes v_a = sigma v_b.
  void join(std::size_t a, std::size_t b, int sigma) {
    const int want = sigma < 0 ? 1 : 0;
    const auto [ra, pa] = find(a);
    const auto [rb, pb] = find(b);
    if (ra == rb) {
      if ((pa ^ pb) != want) {
        dead_[ra] = 1;  // the cycle is unbalanced: every v in it is 0
      }
      return;
    }
    parent_[rb] = ra;
    parity_[rb] = pa ^ pb ^ want;
    dead_[ra] = static_cast<char>(dead_[ra] | dead_[rb]);
  }

  void kill(std::size_t x) {
    dead_[find(x).first] = 1;
  }

  [[nodiscard]] bool dead(std::size_t root) const {
    return dead_[root] != 0;
  }

 private:
  std::vector<std::size_t> parent_;
  std::vector<int> parity_;
  std::vector<char> dead_;
};

}  // namespace

std::vector<int> contracted_classes(int node_count, std::span<const std::array<int, 2>> sources) {
  if (node_count < 0) {
    throw Error("contracted_classes: a negative node count");
  }
  const std::size_t n = util::uz(node_count);
  SignedSets s(n + 1);  // index n is ground
  auto idx = [n](int k) { return k < 0 ? n : util::uz(k); };
  for (const auto& src : sources) {
    s.join(idx(src[0]), idx(src[1]), 1);
  }
  const std::size_t g = s.find(n).first;
  std::vector<int> cls(n);
  for (std::size_t k = 0; k < n; ++k) {
    const std::size_t r = s.find(k).first;
    cls[k] = r == g ? -1 : static_cast<int>(r);
  }
  return cls;
}

int signed_rank(std::span<const int> cls, std::span<const SignedEdge> edges) {
  const std::size_t n = cls.size();
  SignedSets s(n + 1);  // index n is ground
  std::vector<char> touched(n, 0);
  auto idx = [&](int k) {
    if (k >= static_cast<int>(n)) {
      throw Error("signed_rank: a node outside the circuit");
    }
    const int c = k < 0 ? -1 : cls[util::uz(k)];
    if (c >= 0) {
      touched[util::uz(c)] = 1;
    }
    return c < 0 ? n : util::uz(c);
  };
  for (const SignedEdge& e : edges) {
    s.join(idx(e.a), idx(e.b), e.sigma);
  }
  s.kill(n);  // ground holds v = 0
  int nodes = 0;
  int free_components = 0;
  for (std::size_t k = 0; k < n; ++k) {
    if (touched[k] == 0) {
      continue;
    }
    ++nodes;
    const std::size_t r = s.find(k).first;
    if (r == k && !s.dead(r)) {
      ++free_components;  // a balanced component away from ground: one free v
    }
  }
  return nodes - free_components;
}

}  // namespace dommel::emt::detail
