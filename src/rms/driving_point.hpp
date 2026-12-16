#pragma once

// The driving-point impedance of the RMS network at a bus:
// Z_kk = [Y_aug^{-1}]_kk with Y_aug's
// values at prepare(), what a device at slot k sees with every other
// injection held. A store reads it in DeviceStore::check_step to bound
// what its terminal voltage can reach. Internal to src/rms.

#include "dommel/emt/backend.hpp"

#include "emt/sparse_lu.hpp"

#include <complex>
#include <memory>
#include <vector>

namespace dommel::rms::detail {

class Network;

/// Z_kk of `net` at its current values: one sparse LU of Y_aug's real 2N x
/// 2N form on the network's own pattern (the backend's), formed at the
/// first query, and one solve per query. A run whose stores ask nothing
/// factors nothing. prepare() only: it allocates. Borrows `net`, which must
/// outlive it.
class DrivingPointImpedance {
 public:
  DrivingPointImpedance(const Network& net, emt::Backend backend) : net_(net), backend_(backend) {}

  /// Z_kk at slot `slot` [pu, system base]. SolverError naming the bus when
  /// Y_aug is singular (no driving-point impedance exists), std::out_of_range
  /// for a slot outside the network.
  [[nodiscard]] std::complex<double> at(int slot);

 private:
  const Network& net_;
  emt::Backend backend_;
  std::unique_ptr<emt::detail::SparseLu> lu_;
  std::vector<double> rhs_;
};

}  // namespace dommel::rms::detail
