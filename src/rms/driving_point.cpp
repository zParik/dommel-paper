#include "rms/driving_point.hpp"

#include "dommel/errors.hpp"

#include "rms/network.hpp"
#include "rms/newton.hpp"

#include <algorithm>
#include <complex>
#include <cstddef>
#include <format>
#include <stdexcept>

namespace dommel::rms::detail {

std::complex<double> DrivingPointImpedance::at(int slot) {
  const std::size_t n = net_.size();
  if (slot < 0 || static_cast<std::size_t>(slot) >= n) {
    throw std::out_of_range(std::format("DrivingPointImpedance: slot {} of {}", slot, n));
  }
  if (!lu_) {
    lu_ = make_jacobian_lu(backend_);
    lu_->analyse(net_.pattern());
    try {
      lu_->factor(net_.values());
    } catch (const SolverError& e) {
      lu_.reset();
      throw SolverError(
          std::format("rms: Y_aug is singular at prepare() (no driving-point "
                      "impedance at bus {}): {}",
                      net_.bus_number(slot), e.what()));
    }
    rhs_.assign(2 * n, 0.0);
  }
  // Y_R x = e_k in the real form: the real rows first, then the
  // imaginary ones, so Z_kk = x_k + j x_{k+N}.
  std::ranges::fill(rhs_, 0.0);
  const auto k = static_cast<std::size_t>(slot);
  rhs_.at(k) = 1.0;
  lu_->solve(rhs_);
  return {rhs_.at(k), rhs_.at(k + n)};
}

}  // namespace dommel::rms::detail
