#include "dommel/grid/case.hpp"

#include "dommel/errors.hpp"

#include <cmath>
#include <cstddef>
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>

namespace dommel::grid {

std::size_t Case::bus_index(int number) const {
  for (std::size_t i = 0; i < buses.size(); ++i) {
    if (buses.at(i).number == number) {
      return i;
    }
  }
  throw NetlistError("unknown bus number " + std::to_string(number));
}

namespace {

void check_finite(double value, const std::string& what) {
  if (!std::isfinite(value)) {
    throw NetlistError(what + " must be finite");
  }
}

/// Union-find over bus indices, used to group buses into islands connected
/// by in-service branches.
class DisjointSet {
 public:
  explicit DisjointSet(std::size_t n) : parent_(n) {
    // std::ranges::iota (clang-tidy's modernize-use-ranges suggestion) is
    // absent from libstdc++ 14 and the matching libc++, the pinned CI
    // toolchain's standard libraries, though the compilers otherwise accept
    // C++23 (found when the pinned toolchain compiled it).
    // NOLINTNEXTLINE(modernize-use-ranges)
    std::iota(parent_.begin(), parent_.end(), std::size_t{0});
  }

  std::size_t find(std::size_t x) {
    while (parent_.at(x) != x) {
      parent_.at(x) = parent_.at(parent_.at(x));
      x = parent_.at(x);
    }
    return x;
  }

  void unite(std::size_t a, std::size_t b) {
    a = find(a);
    b = find(b);
    if (a != b) {
      parent_.at(a) = b;
    }
  }

 private:
  std::vector<std::size_t> parent_;
};

}  // namespace

bool branch_active(const Case& c, const Branch& branch) {
  const auto isolated = [&](int number) {
    return c.buses.at(c.bus_index(number)).type == BusType::Isolated;
  };
  return branch.in_service && !isolated(branch.from) && !isolated(branch.to);
}

namespace {

using BusIndex = std::unordered_map<int, std::size_t>;

/// Bus number -> index, throwing on a repeated number.
BusIndex index_unique_buses(const Case& c) {
  BusIndex bus_of;
  bus_of.reserve(c.buses.size());
  for (std::size_t i = 0; i < c.buses.size(); ++i) {
    const Bus& bus = c.buses.at(i);
    if (!bus_of.emplace(bus.number, i).second) {
      throw NetlistError("duplicate bus number " + std::to_string(bus.number));
    }
  }
  return bus_of;
}

void check_bus_fields(const Case& c) {
  for (const Bus& bus : c.buses) {
    const std::string owner = "bus " + std::to_string(bus.number);
    if (!std::isfinite(bus.base_kv) || bus.base_kv <= 0.0) {
      throw NetlistError(owner + ": base_kv must be finite and positive");
    }
    check_finite(bus.vm, owner + " vm");
    check_finite(bus.va_deg, owner + " va_deg");
    check_finite(bus.pd, owner + " pd");
    check_finite(bus.qd, owner + " qd");
    check_finite(bus.gs, owner + " gs");
    check_finite(bus.bs, owner + " bs");
  }
}

std::size_t require_bus(const BusIndex& bus_of, int number, const std::string& owner) {
  const auto it = bus_of.find(number);
  if (it == bus_of.end()) {
    throw NetlistError(owner + ": unknown bus " + std::to_string(number));
  }
  return it->second;
}

void check_generators(const Case& c, const BusIndex& bus_of) {
  for (const Generator& gen : c.generators) {
    const std::string owner = "generator '" + gen.id + "' at bus " + std::to_string(gen.bus);
    require_bus(bus_of, gen.bus, owner);
    if (gen.reg_bus != 0) {
      require_bus(bus_of, gen.reg_bus, owner + " regulated bus (reg_bus)");
    }
    check_finite(gen.pg, owner + " pg");
    check_finite(gen.qg, owner + " qg");
    check_finite(gen.qmax, owner + " qmax");
    check_finite(gen.qmin, owner + " qmin");
    if (gen.qmax < gen.qmin) {
      throw NetlistError(owner + ": qmax " + std::to_string(gen.qmax) + " pu is below qmin " +
                         std::to_string(gen.qmin) + " pu");
    }
    check_finite(gen.vg, owner + " vg");
    check_finite(gen.mbase, owner + " mbase");
  }
}

void check_loads(const Case& c, const BusIndex& bus_of) {
  for (const Load& load : c.loads) {
    const std::string owner = "load '" + load.id + "' at bus " + std::to_string(load.bus);
    require_bus(bus_of, load.bus, owner);
    check_finite(load.p, owner + " p");
    check_finite(load.q, owner + " q");
    check_finite(load.ip, owner + " ip");
    check_finite(load.iq, owner + " iq");
    check_finite(load.yp, owner + " yp");
    check_finite(load.yq, owner + " yq");
  }
}

/// Checks every branch and joins the buses of each active one: a branch
/// through an isolated bus joins nothing (see branch_active).
DisjointSet join_islands(const Case& c, const BusIndex& bus_of) {
  DisjointSet islands(c.buses.size());
  for (const Branch& branch : c.branches) {
    const std::string owner =
        "branch " + std::to_string(branch.from) + "-" + std::to_string(branch.to);
    check_finite(branch.r, owner + " r");
    check_finite(branch.x, owner + " x");
    check_finite(branch.b, owner + " b");
    check_finite(branch.tap, owner + " tap");
    const std::size_t from_idx = require_bus(bus_of, branch.from, owner);
    const std::size_t to_idx = require_bus(bus_of, branch.to, owner);
    if (branch_active(c, branch)) {
      islands.unite(from_idx, to_idx);
    }
  }
  return islands;
}

/// Every island that contains at least one non-isolated bus must have
/// exactly one slack bus; an island made entirely of isolated buses (or a
/// single isolated bus with no branches at all) is not part of the active
/// network and is not required to have one.
void check_one_slack_per_island(const Case& c, DisjointSet& islands) {
  std::unordered_map<std::size_t, int> slack_count;
  std::unordered_map<std::size_t, bool> has_active_bus;
  std::unordered_map<std::size_t, int> sample_bus_number;
  for (std::size_t i = 0; i < c.buses.size(); ++i) {
    const Bus& bus = c.buses.at(i);
    const std::size_t root = islands.find(i);
    sample_bus_number.try_emplace(root, bus.number);
    if (bus.type != BusType::Isolated) {
      has_active_bus[root] = true;
    }
    if (bus.type == BusType::Slack) {
      ++slack_count[root];
    }
  }
  for (const auto& [root, active] : has_active_bus) {
    if (!active) {
      continue;
    }
    const int count = slack_count.contains(root) ? slack_count.at(root) : 0;
    if (count != 1) {
      throw NetlistError("island containing bus " + std::to_string(sample_bus_number.at(root)) +
                         " has " + std::to_string(count) + " slack bus(es), expected exactly 1");
    }
  }
}

/// Largest NTP1 PSS/E accepts (POM 30.1 section 4.1.1.6: "NTP1 must be
/// between 2 and 9999").
constexpr int kMaxTapPositions = 9999;
constexpr int kMinTapPositions = 2;

/// A control's own fields: finite, ordered, and its case position on its
/// grid.
void check_tap_control_fields(const TapControl& control, const Case& c) {
  const std::string& owner = control.source;
  if (control.branch >= c.branches.size() || !c.branches.at(control.branch).is_transformer) {
    throw NetlistError(owner + ": tap control does not name a transformer branch");
  }
  check_finite(control.vm_lo, owner + " tap control vm_lo");
  check_finite(control.vm_hi, owner + " tap control vm_hi");
  check_finite(control.tap_lo, owner + " tap control tap_lo");
  check_finite(control.tap_hi, owner + " tap control tap_hi");
  if (!(control.vm_lo < control.vm_hi) || !(control.tap_lo < control.tap_hi)) {
    throw NetlistError(owner + ": tap control needs vm_lo < vm_hi and tap_lo < tap_hi");
  }
  if (control.positions < kMinTapPositions || control.positions > kMaxTapPositions ||
      control.position0 < 0 || control.position0 >= control.positions) {
    throw NetlistError(owner + ": tap control has " + std::to_string(control.positions) +
                       " positions and case position " + std::to_string(control.position0) +
                       " (positions must be 2..9999, the case position one of them)");
  }
  const double step =
      (control.tap_hi - control.tap_lo) / static_cast<double>(control.positions - 1);
  const double ratio = control.tap_lo + (static_cast<double>(control.position0) * step);
  const double tap = c.branches.at(control.branch).tap;
  if (std::abs(tap - ratio) > kTapGridTol) {
    throw NetlistError(owner + ": transformer ratio " + std::to_string(tap) + " is not the ratio " +
                       std::to_string(ratio) + " of its case position " +
                       std::to_string(control.position0));
  }
}

/// A control on an active transformer must reach its controlled bus: that
/// bus is not isolated and lies in the transformer's island.
void check_tap_control_reach(const TapControl& control, const Case& c, const BusIndex& bus_of,
                             DisjointSet& islands) {
  const std::size_t q = require_bus(bus_of, control.controlled_bus, control.source);
  const Branch& branch = c.branches.at(control.branch);
  if (!branch_active(c, branch)) {
    return;
  }
  if (c.buses.at(q).type == BusType::Isolated ||
      islands.find(q) != islands.find(bus_of.at(branch.from))) {
    throw NetlistError(control.source + ": transformer " + std::to_string(branch.from) + "-" +
                       std::to_string(branch.to) + " controls bus " +
                       std::to_string(control.controlled_bus) +
                       ", which is isolated or in another island");
  }
}

/// A branch carries at most one control, and the controls of one bus
/// share one band.
void check_tap_control_groups(const Case& c) {
  std::unordered_map<std::size_t, const TapControl*> by_branch;
  std::unordered_map<int, const TapControl*> by_bus;
  for (const TapControl& control : c.tap_controls) {
    if (!by_branch.try_emplace(control.branch, &control).second) {
      throw NetlistError(control.source + ": transformer already has a tap control (" +
                         by_branch.at(control.branch)->source + ")");
    }
    const auto [it, first] = by_bus.try_emplace(control.controlled_bus, &control);
    if (!first && (it->second->vm_lo != control.vm_lo || it->second->vm_hi != control.vm_hi)) {
      throw NetlistError(control.source + ": controls bus " +
                         std::to_string(control.controlled_bus) + " with a band different from " +
                         it->second->source);
    }
  }
}

void check_tap_controls(const Case& c, const BusIndex& bus_of, DisjointSet& islands) {
  for (const TapControl& control : c.tap_controls) {
    check_tap_control_fields(control, c);
    check_tap_control_reach(control, c, bus_of, islands);
  }
  check_tap_control_groups(c);
}

}  // namespace

void validate(const Case& case_to_check) {
  const BusIndex bus_of = index_unique_buses(case_to_check);
  check_bus_fields(case_to_check);
  check_generators(case_to_check, bus_of);
  check_loads(case_to_check, bus_of);
  DisjointSet islands = join_islands(case_to_check, bus_of);
  check_one_slack_per_island(case_to_check, islands);
  check_tap_controls(case_to_check, bus_of, islands);
}

}  // namespace dommel::grid
