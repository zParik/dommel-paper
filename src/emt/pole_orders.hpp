#pragma once

// The structural pole orders of the loop determinant:
// the rank of each pole's residue matrix, from the
// circuit's graph alone. A residue a_e u_e u_e^T with u_e = e_a - sigma e_b
// (ground dropped) and a_e of one sign per pole has the rank of the signed
// incidence of its edges, after the nodes an ideal voltage source ties
// together are merged and the ones it ties to ground are grounded.

#include <array>
#include <cstddef>
#include <span>
#include <vector>

namespace dommel::emt::detail {

/// One element's residue direction: nodes a, b (-1 ground), and sigma =
/// +1 (u = e_a - e_b) or -1 (u = e_a + e_b).
struct SignedEdge {
  int a = -1;
  int b = -1;
  int sigma = 1;
};

/// Node classes after the homogeneous constraints of ideal voltage sources:
/// class of every node, -1 when it is tied to ground. `sources` holds each
/// source's (pos, neg) pair.
[[nodiscard]] std::vector<int> contracted_classes(int node_count,
                                                  std::span<const std::array<int, 2>> sources);

/// The rank of sum_e a_e u_e u_e^T over `edges` with node classes `cls`
/// (a_e of one sign): the signed incidence rank, nodes touched minus the
/// balanced components that do not reach ground.
[[nodiscard]] int signed_rank(std::span<const int> cls, std::span<const SignedEdge> edges);

}  // namespace dommel::emt::detail
