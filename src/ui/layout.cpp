#include "ui/layout.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <deque>
#include <format>
#include <functional>
#include <limits>
#include <map>
#include <span>
#include <stdexcept>
#include <system_error>
#include <utility>

namespace dommel::ui {

namespace {

constexpr std::uint64_t kSeed = 0x5eed;
constexpr std::size_t kUnreached = std::numeric_limits<std::size_t>::max();

// SplitMix64 (Steele, Lea and Flood, "Fast splittable pseudorandom number
// generators", OOPSLA 2014): integer steps only, the same stream on every
// platform.
class SplitMix64 {
 public:
  explicit SplitMix64(std::uint64_t seed) : state_(seed) {}
  std::uint64_t next() {
    std::uint64_t z = (state_ += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30U)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27U)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31U);
  }
  // [0, 1) from the top 53 bits and one exact division by 2^53.
  double unit() {
    constexpr int kMantissaBits = 53;
    constexpr int kDropBits = 64 - kMantissaBits;
    return static_cast<double>(next() >> static_cast<unsigned>(kDropBits)) /
           std::ldexp(1.0, kMantissaBits);
  }

 private:
  std::uint64_t state_;
};

using Adjacency = std::vector<std::vector<std::size_t>>;

Adjacency adjacency(const Network& net) {
  Adjacency adj(net.buses.size());
  for (const NetBranch& b : net.branches) {
    const std::size_t i = net.index_of(b.from);
    const std::size_t j = net.index_of(b.to);
    if (i != j) {
      adj[i].push_back(j);
      adj[j].push_back(i);
    }
  }
  for (auto& a : adj) {
    std::ranges::sort(a);
    a.erase(std::ranges::unique(a).begin(), a.end());
  }
  return adj;
}

// Hop distances from `from` to every bus (kUnreached across components).
std::vector<std::size_t> hops_from(const Adjacency& adj, std::size_t from) {
  std::vector<std::size_t> d(adj.size(), kUnreached);
  std::deque<std::size_t> queue{from};
  d[from] = 0;
  while (!queue.empty()) {
    const std::size_t i = queue.front();
    queue.pop_front();
    for (const std::size_t j : adj[i]) {
      if (d[j] == kUnreached) {
        d[j] = d[i] + 1;
        queue.push_back(j);
      }
    }
  }
  return d;
}

// The components, each in bus order, largest first (ties: lowest bus index).
std::vector<std::vector<std::size_t>> components(const Adjacency& adj) {
  std::vector<std::vector<std::size_t>> out;
  std::vector<bool> seen(adj.size(), false);
  for (std::size_t i = 0; i < adj.size(); ++i) {
    if (seen[i]) {
      continue;
    }
    const std::vector<std::size_t> d = hops_from(adj, i);
    std::vector<std::size_t> comp;
    for (std::size_t j = 0; j < adj.size(); ++j) {
      if (d[j] != kUnreached) {
        comp.push_back(j);
        seen[j] = true;
      }
    }
    out.push_back(std::move(comp));
  }
  std::ranges::stable_sort(out, std::greater<>{}, &std::vector<std::size_t>::size);
  return out;
}

struct Component {
  std::vector<std::size_t> buses;  // indices into the network's buses
  std::vector<double> d;           // hop table, k x k
  [[nodiscard]] double dist(std::size_t a, std::size_t b) const {
    return d[(a * buses.size()) + b];
  }
};

double stress_of(const Component& c, std::span<const double> x, std::span<const double> y) {
  double s = 0.0;
  const std::size_t k = c.buses.size();
  for (std::size_t a = 0; a < k; ++a) {
    for (std::size_t b = a + 1; b < k; ++b) {
      const double dij = c.dist(a, b);
      const double e = std::hypot(x[a] - x[b], y[a] - y[b]) - dij;
      s += e * e / (dij * dij);
    }
  }
  return s;
}

// One localised majorisation sweep (GKN04, section 2.3), node by node.
void sweep(const Component& c, std::vector<double>& x, std::vector<double>& y) {
  const std::size_t k = c.buses.size();
  for (std::size_t a = 0; a < k; ++a) {
    double nx = 0.0;
    double ny = 0.0;
    double wsum = 0.0;
    for (std::size_t b = 0; b < k; ++b) {
      if (b == a) {
        continue;
      }
      const double dij = c.dist(a, b);
      const double w = 1.0 / (dij * dij);
      const double dx = x[a] - x[b];
      const double dy = y[a] - y[b];
      const double len = std::hypot(dx, dy);
      nx += w * x[b];
      ny += w * y[b];
      if (len > 0.0) {
        nx += w * dij * dx / len;
        ny += w * dij * dy / len;
      }
      wsum += w;
    }
    x[a] = nx / wsum;
    y[a] = ny / wsum;
  }
}

// Lays out one component from the shared stream; returns the sweeps run.
std::size_t lay_out(const Component& c, SplitMix64& rng, std::vector<double>& x,
                    std::vector<double>& y) {
  const std::size_t k = c.buses.size();
  const double side = std::sqrt(static_cast<double>(k));
  x.assign(k, 0.0);
  y.assign(k, 0.0);
  for (std::size_t a = 0; a < k; ++a) {
    x[a] = rng.unit() * side;
    y[a] = rng.unit() * side;
  }
  if (k < 2) {
    x[0] = 0.0;
    y[0] = 0.0;
    return 0;
  }
  double s = stress_of(c, x, y);
  std::size_t n = 0;
  while (n < kMaxSweeps && s > 0.0) {
    sweep(c, x, y);
    ++n;
    const double next = stress_of(c, x, y);
    const bool settled = (s - next) <= kStressTolerance * s;
    s = next;
    if (settled) {
      break;
    }
  }
  return n;
}

Component component_of(const Adjacency& adj, std::vector<std::size_t> buses) {
  Component c{.buses = std::move(buses), .d = {}};
  const std::size_t k = c.buses.size();
  c.d.resize(k * k);
  for (std::size_t a = 0; a < k; ++a) {
    const std::vector<std::size_t> h = hops_from(adj, c.buses[a]);
    for (std::size_t b = 0; b < k; ++b) {
      c.d[(a * k) + b] = static_cast<double>(h[c.buses[b]]);
    }
  }
  return c;
}

[[noreturn]] void bad_row(std::string_view source, std::size_t line, std::string_view why) {
  throw std::runtime_error(std::format("{}:{}: {}", source, line, why));
}

template <typename T>
T parse_number(std::string_view cell, std::string_view source, std::size_t line) {
  T v{};
  const auto [end, ec] = std::from_chars(cell.data(), cell.data() + cell.size(), v);
  if (ec != std::errc{} || end != cell.data() + cell.size()) {
    bad_row(source, line, std::format("'{}' is not a number", cell));
  }
  return v;
}

}  // namespace

std::size_t Network::index_of(int number) const {
  const auto it = std::ranges::find(buses, number, &NetBus::number);
  if (it == buses.end()) {
    throw std::out_of_range(std::format("network: no bus {}", number));
  }
  return static_cast<std::size_t>(it - buses.begin());
}

std::string topology_text(const Network& net) {
  std::vector<int> buses;
  buses.reserve(net.buses.size());
  for (const NetBus& b : net.buses) {
    buses.push_back(b.number);
  }
  std::ranges::sort(buses);
  std::vector<std::pair<int, int>> ends;
  ends.reserve(net.branches.size());
  for (const NetBranch& b : net.branches) {
    ends.emplace_back(std::min(b.from, b.to), std::max(b.from, b.to));
  }
  std::ranges::sort(ends);
  std::string out = std::format("layout {}\nbuses", kLayoutVersion);
  for (const int b : buses) {
    out += std::format(" {}", b);
  }
  out += "\nbranches";
  for (const auto& [a, b] : ends) {
    out += std::format(" {}-{}", a, b);
  }
  return out + "\n";
}

double layout_stress(const Network& net, const Layout& layout) {
  const Adjacency adj = adjacency(net);
  double s = 0.0;
  for (std::vector<std::size_t>& buses : components(adj)) {
    const Component c = component_of(adj, std::move(buses));
    std::vector<double> x;
    std::vector<double> y;
    for (const std::size_t i : c.buses) {
      x.push_back(layout.x.at(i));
      y.push_back(layout.y.at(i));
    }
    s += stress_of(c, x, y);
  }
  return s;
}

Layout stress_layout(const Network& net) {
  if (net.buses.size() > kMaxLayoutBuses) {
    throw std::invalid_argument(std::format(
        "network diagram: {} buses; the layout handles at most kMaxLayoutBuses = {} (its hop "
        "table is 8 n^2 bytes)",
        net.buses.size(), kMaxLayoutBuses));
  }
  const Adjacency adj = adjacency(net);
  Layout out{.x = std::vector<double>(net.buses.size(), 0.0),
             .y = std::vector<double>(net.buses.size(), 0.0),
             .sweeps = 0};
  SplitMix64 rng(kSeed);
  double cursor = 0.0;
  for (std::vector<std::size_t>& buses : components(adj)) {
    const Component c = component_of(adj, std::move(buses));
    std::vector<double> x;
    std::vector<double> y;
    out.sweeps = std::max(out.sweeps, lay_out(c, rng, x, y));
    const double x0 = *std::ranges::min_element(x);
    const double y0 = *std::ranges::min_element(y);
    double x1 = x0;
    for (std::size_t a = 0; a < c.buses.size(); ++a) {
      out.x[c.buses[a]] = x[a] - x0 + cursor;
      out.y[c.buses[a]] = y[a] - y0;
      x1 = std::max(x1, x[a]);
    }
    cursor += (x1 - x0) + 1.0;
  }
  return out;
}

std::string layout_csv(const Network& net, const Layout& layout) {
  std::string out = std::format("# dommel network layout, version {}, {} sweeps\nbus,x,y\n",
                                kLayoutVersion, layout.sweeps);
  for (std::size_t i = 0; i < net.buses.size(); ++i) {
    out += std::format("{},{:.17g},{:.17g}\n", net.buses[i].number, layout.x[i], layout.y[i]);
  }
  return out;
}

Layout read_layout_csv(const Network& net, std::string_view text, std::string_view source) {
  std::map<int, std::pair<double, double>> at;
  bool header = false;
  std::size_t line_no = 0;
  while (!text.empty()) {
    const std::size_t nl = text.find('\n');
    std::string_view line = text.substr(0, nl);
    text = nl == std::string_view::npos ? std::string_view{} : text.substr(nl + 1);
    ++line_no;
    if (!line.empty() && line.back() == '\r') {
      line.remove_suffix(1);
    }
    if (line.empty() || line.front() == '#') {
      continue;
    }
    if (!header) {
      if (line != "bus,x,y") {
        bad_row(source, line_no, "the header must be 'bus,x,y'");
      }
      header = true;
      continue;
    }
    const std::size_t c1 = line.find(',');
    const std::size_t c2 = c1 == std::string_view::npos ? c1 : line.find(',', c1 + 1);
    if (c2 == std::string_view::npos || line.find(',', c2 + 1) != std::string_view::npos) {
      bad_row(source, line_no, "a row needs three cells: bus,x,y");
    }
    const int bus = parse_number<int>(line.substr(0, c1), source, line_no);
    const double x = parse_number<double>(line.substr(c1 + 1, c2 - c1 - 1), source, line_no);
    const double y = parse_number<double>(line.substr(c2 + 1), source, line_no);
    if (!std::isfinite(x) || !std::isfinite(y)) {
      bad_row(source, line_no, "coordinates must be finite");
    }
    at[bus] = {x, y};
  }
  Layout out;
  for (const NetBus& b : net.buses) {
    const auto it = at.find(b.number);
    if (it == at.end()) {
      throw std::runtime_error(std::format(
          "{}: bus {} of the case has no row (it is not this case's layout)", source, b.number));
    }
    out.x.push_back(it->second.first);
    out.y.push_back(it->second.second);
  }
  return out;
}

}  // namespace dommel::ui
