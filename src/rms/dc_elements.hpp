#pragma once

// The element list of the stator DC model's network:
// every inductor and every conductance of the case's R-L element
// network with the capacitors open, on the system base, as the network and
// the device stores contribute them at prepare. Internal to src/rms.

#include <cstddef>
#include <limits>
#include <vector>

namespace dommel::rms::detail {

class DeviceStore;  // src/rms/device.hpp

/// The end of a DC element that is ground (a machine's internal node, or
/// the neutral of a shunt element).
inline constexpr int kGround = -1;

/// TimedChange::branch and DcElements::Inductor::branch of something that
/// is not a case branch.
inline constexpr std::size_t kNoBranch = std::numeric_limits<std::size_t>::max();

struct DcElements {
  /// One inductor of the DC network: its current x flows from `from` to `to`
  /// (a slot or kGround) through r_pu + j x_pu [pu, system base, x_pu > 0],
  /// behind the ideal ratio `ratio` : 1 at the from end, so its incidence
  /// coefficients are `ratio` at `from` and -1 at `to`
  /// (matrix A).
  struct Inductor {
    int from;
    int to;
    double ratio;
    double r_pu;
    double x_pu;
    /// The Case::branches index of a branch's series inductor, kNoBranch
    /// for every other element: an opening sets it absent.
    std::size_t branch;
    /// The store whose device `device` the element belongs to (a GENROU
    /// stator, a ZIP load's inductor), null for the network's own: the
    /// store says when it is in service (DeviceStore::dc_presence).
    const DeviceStore* owner;
    std::size_t device;
  };
  /// A conductance g_pu from `slot` to ground [pu, system base].
  struct Conductance {
    int slot;
    double g_pu;
  };
  std::vector<Inductor> inductors;
  std::vector<Conductance> conductances;
};

}  // namespace dommel::rms::detail
