// build::tile: copies of a base case joined at interface buses by ParaEMT's
// tie and compensation rule.

#include "dommel/build/tile.hpp"

#include "dommel/errors.hpp"

#include "util/elementary.hpp"
#include "util/magnitude.hpp"

#include <algorithm>
#include <climits>
#include <cmath>
#include <complex>
#include <cstddef>
#include <format>
#include <string>
#include <utility>

namespace dommel::build {

namespace {

/// Two base kV closer than this are the same level (ParaEMT's test,
/// Lib_BW_CreateLargeCases.py:337).
constexpr double kSameKvTolerance = 1e-5;

int largest_bus(const grid::Case& base) {
  int largest = 0;
  for (const grid::Bus& b : base.buses) {
    largest = std::max(largest, b.number);
  }
  return largest;
}

/// The smallest power of ten above every base bus number, checked so that
/// the largest renumbered bus of `copies` copies stays within INT_MAX.
int stride_for(const grid::Case& base, long long copies) {
  const long long largest = largest_bus(base);
  long long stride = 10;
  while (stride <= largest) {  // bounded: largest <= INT_MAX < 10^10, so at most 9 steps
    stride *= 10;
  }
  if (copies - 1 > (INT_MAX - largest) / stride) {
    throw NetlistError("tiling: bus numbers would exceed " + std::to_string(INT_MAX));
  }
  return static_cast<int>(stride);
}

bool has_live_generator(const grid::Case& base, int bus) {
  return std::ranges::any_of(
      base.generators, [bus](const grid::Generator& g) { return g.bus == bus && g.in_service; });
}

void check_interface_bus(const grid::Case& base, int bus) {
  if (std::ranges::none_of(base.buses, [bus](const grid::Bus& b) { return b.number == bus; })) {
    throw NetlistError("tiling: interface bus " + std::to_string(bus) + " is not in the case");
  }
  const grid::BusType type = base.buses.at(base.bus_index(bus)).type;
  if (type != grid::BusType::PV && type != grid::BusType::Slack) {
    throw NetlistError("tiling: interface bus " + std::to_string(bus) +
                       " is a PQ bus; an interface bus must be a PV or slack bus");
  }
  if (!has_live_generator(base, bus)) {
    throw NetlistError("tiling: interface bus " + std::to_string(bus) +
                       " has no in-service generator");
  }
}

void check_solution(const grid::Case& base, const pf::Solution& sol) {
  if (sol.vm.size() != base.buses.size() || sol.p_gen.size() != base.generators.size()) {
    throw NetlistError(
        std::format("tiling: the solution has {} buses and {} generators; the case has {} and {}",
                    sol.vm.size(), sol.p_gen.size(), base.buses.size(), base.generators.size()));
  }
}

/// One tie's line and the flow it carries out of each end at the base
/// solution, without its charging.
struct Tie {
  double r = 0.0;
  double x = 0.0;
  std::complex<double> s_from;
  std::complex<double> s_to;
};

double solved_generation(const grid::Case& base, const pf::Solution& sol, int bus) {
  double p = 0.0;
  for (std::size_t g = 0; g < base.generators.size(); ++g) {
    const grid::Generator& gen = base.generators[g];
    p += gen.bus == bus && gen.in_service ? sol.p_gen.at(g) : 0.0;
  }
  return p;
}

/// The tie from base bus `f` to base bus `t`, named by its first tiled pair
/// `from`-`to` in errors.
Tie tie_between(const grid::Case& base, const pf::Solution& sol, int f, int t,
                std::pair<int, int> named) {
  const std::size_t i = base.bus_index(f);
  const std::size_t k = base.bus_index(t);
  const std::string name = std::to_string(named.first) + "-" + std::to_string(named.second);
  const double kv_f = base.buses[i].base_kv;
  const double kv_t = base.buses[k].base_kv;
  if (std::abs(kv_f - kv_t) >= kSameKvTolerance) {
    throw NetlistError(std::format(
        "tiling: the tie {} joins base kV {:g} and {:g}; transformer ties are not supported", name,
        kv_f, kv_t));
  }
  const double cap_pu = kTieFlowCapMw / base.base_mva;
  const double p_star = std::min({solved_generation(base, sol, f) * kTieGenerationShare,
                                  solved_generation(base, sol, t) * kTieGenerationShare, cap_pu});
  if (!(p_star > 0.0)) {
    throw NetlistError(std::format(
        "tiling: the tie {} has a design flow of {:g} pu; it must be positive", name, p_star));
  }
  const std::complex<double> vf = util::polar(sol.vm.at(i), sol.va_rad.at(i));
  const std::complex<double> vt = util::polar(sol.vm.at(k), sol.va_rad.at(k));
  double x = sol.vm.at(i) * sol.vm.at(k) *
             util::sine(std::abs(sol.va_rad.at(i) - sol.va_rad.at(k))) / p_star;
  x = std::abs(x) < kTieMinXPu ? kTieFallbackXPu : x;
  const double r = x / kTieXOverR;
  const std::complex<double> current = util::divide(vf - vt, std::complex<double>(r, x));
  return {.r = r, .x = x, .s_from = vf * std::conj(current), .s_to = vt * std::conj(-current)};
}

void add_buses(grid::Case& out, const grid::Case& solved, int n, int offset) {
  for (grid::Bus b : solved.buses) {
    b.number += offset;
    if (n > 0) {
      b.name += "#" + std::to_string(n);
      b.type = b.type == grid::BusType::Slack ? grid::BusType::PV : b.type;
    }
    out.buses.push_back(std::move(b));
  }
}

void add_generators_and_loads(grid::Case& out, const grid::Case& solved, int offset) {
  for (grid::Generator g : solved.generators) {
    g.bus += offset;
    if (g.reg_bus != 0) {
      g.reg_bus += offset;
    }
    out.generators.push_back(std::move(g));
  }
  for (grid::Load l : solved.loads) {
    l.bus += offset;
    out.loads.push_back(std::move(l));
  }
}

void add_branches_and_taps(grid::Case& out, const grid::Case& solved, int offset) {
  const std::size_t branch_offset = out.branches.size();
  for (grid::Branch br : solved.branches) {
    br.from += offset;
    br.to += offset;
    out.branches.push_back(std::move(br));
  }
  for (grid::TapControl tc : solved.tap_controls) {
    tc.branch += branch_offset;
    tc.controlled_bus += offset;
    out.tap_controls.push_back(std::move(tc));
  }
}

template <class Record>
void append_shifted(std::vector<Record>& out, const std::vector<Record>& records, int offset) {
  for (Record r : records) {
    r.bus += offset;
    out.push_back(std::move(r));
  }
}

void add_dynamics(grid::Dynamics& out, const grid::Dynamics& base, int offset) {
  append_shifted(out.machines, base.machines, offset);
  append_shifted(out.exciters, base.exciters, offset);
  append_shifted(out.governors, base.governors, offset);
  append_shifted(out.stabilisers, base.stabilisers, offset);
  append_shifted(out.ibrs, base.ibrs, offset);
  append_shifted(out.gfls, base.gfls, offset);
}

grid::Load& tie_load(grid::Case& c, int bus) {
  const auto it = std::ranges::find_if(
      c.loads, [bus](const grid::Load& l) { return l.bus == bus && l.id == "tie"; });
  if (it != c.loads.end()) {
    return *it;
  }
  return c.loads.emplace_back(grid::Load{.bus = bus,
                                         .id = "tie",
                                         .p = 0.0,
                                         .q = 0.0,
                                         .ip = 0.0,
                                         .iq = 0.0,
                                         .yp = 0.0,
                                         .yq = 0.0,
                                         .in_service = true});
}

/// Adds `s`, the flow out of `bus` into a tie, to the bus's injection.
void compensate(grid::Case& c, int bus, std::complex<double> s) {
  if (s.real() > 0.0) {
    const auto gen = std::ranges::find_if(
        c.generators, [bus](const grid::Generator& g) { return g.bus == bus && g.in_service; });
    if (gen == c.generators.end()) {
      throw Error("tiling: tie bus " + std::to_string(bus) + " lost its generator");
    }
    gen->pg += s.real();
  } else if (s.real() < 0.0) {
    tie_load(c, bus).p -= s.real();
  }
  if (s.imag() > 0.0) {
    c.buses.at(c.bus_index(bus)).bs += s.imag();
  } else if (s.imag() < 0.0) {
    tie_load(c, bus).q -= s.imag();
  }
}

void add_tie(grid::Case& c, const Tie& tie, int from, int to) {
  c.branches.push_back({.from = from,
                        .to = to,
                        .id = "tie",
                        .r = tie.r,
                        .x = tie.x,
                        .b = kTieChargingPu,
                        .tap = 1.0,
                        .in_service = true,
                        .is_transformer = false});
  compensate(c, from, tie.s_from);
  compensate(c, to, tie.s_to);
}

int side(const TileSpec& s, Side which) {
  return s.interface_buses.at(static_cast<std::size_t>(which));
}

/// The ties of an r x c layout: copy (i, j)'s right bus to (i, j+1)'s left
/// bus, and its down bus to (i+1, j)'s up bus.
void add_ties(grid::Case& out, const grid::Case& base, const pf::Solution& sol, const TileSpec& s,
              int stride) {
  const auto bus = [&](int i, int j, Side which) {
    return side(s, which) + (((i * s.cols) + j) * stride);
  };
  for (int i = 0; i < s.rows; ++i) {
    for (int j = 0; j + 1 < s.cols; ++j) {
      const Tie t = tie_between(base, sol, side(s, Side::Right), side(s, Side::Left),
                                {bus(i, j, Side::Right), bus(i, j + 1, Side::Left)});
      add_tie(out, t, bus(i, j, Side::Right), bus(i, j + 1, Side::Left));
    }
  }
  for (int i = 0; i + 1 < s.rows; ++i) {
    for (int j = 0; j < s.cols; ++j) {
      const Tie t = tie_between(base, sol, side(s, Side::Down), side(s, Side::Up),
                                {bus(i, j, Side::Down), bus(i + 1, j, Side::Up)});
      add_tie(out, t, bus(i, j, Side::Down), bus(i + 1, j, Side::Up));
    }
  }
}

}  // namespace

void check_spec(const grid::Case& base, const TileSpec& spec) {
  if (spec.rows < 1 || spec.cols < 1) {
    throw NetlistError("tiling: rows and cols must be >= 1");
  }
  for (const int bus : spec.interface_buses) {
    check_interface_bus(base, bus);
  }
}

Tiled tile(const grid::Case& base, const grid::Dynamics* dynamics, const TileSpec& spec,
           const pf::Solution& base_solution) {
  check_solution(base, base_solution);
  check_spec(base, spec);
  const long long copies = static_cast<long long>(spec.rows) * spec.cols;
  if (copies == 1) {
    return {.network = base,
            .dynamics = dynamics != nullptr ? std::optional(*dynamics) : std::nullopt};
  }
  const int stride = stride_for(base, copies);
  const grid::Case solved = pf::with_solution(base, base_solution);
  grid::Case network;
  network.base_mva = base.base_mva;
  network.f_hz = base.f_hz;
  grid::Dynamics copied;
  for (int n = 0; n < static_cast<int>(copies); ++n) {
    add_buses(network, solved, n, n * stride);
    add_generators_and_loads(network, solved, n * stride);
    add_branches_and_taps(network, solved, n * stride);
    if (dynamics != nullptr) {
      add_dynamics(copied, *dynamics, n * stride);
    }
  }
  add_ties(network, base, base_solution, spec, stride);
  return {.network = std::move(network),
          .dynamics = dynamics != nullptr ? std::optional(std::move(copied)) : std::nullopt};
}

}  // namespace dommel::build
