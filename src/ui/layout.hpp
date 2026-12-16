#pragma once
// The network diagram's model and its automatic layout
//: buses,
// in-service branches and the devices at each bus, laid out by stress
// majorisation (Gansner, Koren and North, "Graph drawing by stress
// majorization", GD 2004, equation (1) and section 2.3) from a fixed
// SplitMix64 start, so the same topology gives the same coordinates.
// Pure: no engine, no file.
#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::ui {

enum class DeviceKind : std::uint8_t { Machine, Inverter, Load };

struct NetBus {
  int number = 0;
  std::string name = {};
};
struct NetBranch {
  int from = 0;
  int to = 0;
  std::string id = {};
  bool transformer = false;
};
struct NetDevice {
  int bus = 0;
  std::string name = {};  ///< "<bus>_<id>", as the probes name it
  DeviceKind kind = DeviceKind::Machine;
};
/// A case's network as the diagram draws it. Branches out of service are
/// not listed; every branch end is a listed bus.
struct Network {
  std::vector<NetBus> buses;
  std::vector<NetBranch> branches;
  std::vector<NetDevice> devices;
  /// Index of bus `number` in `buses`; throws std::out_of_range naming it.
  [[nodiscard]] std::size_t index_of(int number) const;
};

/// Bus coordinates in layout units (one unit is one hop), same order as
/// Network::buses.
struct Layout {
  std::vector<double> x;
  std::vector<double> y;
  std::size_t sweeps = 0;  ///< majorisation sweeps run (0 for a file)
};

/// The layout's version, part of the cache key: a change to the algorithm
/// or its constants bumps it, so no stale drawing is reused.
inline constexpr int kLayoutVersion = 1;
/// The largest network laid out: its n x n hop table is 8 n^2 bytes
/// (4096 buses: 134 MB).
inline constexpr std::size_t kMaxLayoutBuses = 4096;
/// Sweep bound and stop rule (spec): at most 400 sweeps, stop when a sweep
/// changes the stress by less than 1e-5 relative.
inline constexpr std::size_t kMaxSweeps = 400;
inline constexpr double kStressTolerance = 1e-5;

/// The canonical text of the topology the layout depends on (sorted bus
/// numbers, sorted in-service branch end pairs, the layout version); its
/// hash is the cache key.
[[nodiscard]] std::string topology_text(const Network& net);

/// The stress of `layout` for `net` (equation (1), components separate).
[[nodiscard]] double layout_stress(const Network& net, const Layout& layout);

/// The stress-majorisation layout of `net`: components laid out one by one
/// and placed left to right, largest first, one unit apart. Throws
/// std::invalid_argument above kMaxLayoutBuses.
[[nodiscard]] Layout stress_layout(const Network& net);

/// The layout as the cache file: a comment line with the version and the
/// sweep count, a "bus,x,y" header, one row per bus.
[[nodiscard]] std::string layout_csv(const Network& net, const Layout& layout);
/// A layout file read back (the cache or a hand-edited `--layout` file).
/// Throws std::runtime_error naming `source` and the line for a malformed
/// row, and the first bus of `net` the file does not place.
[[nodiscard]] Layout read_layout_csv(const Network& net, std::string_view text,
                                     std::string_view source);

}  // namespace dommel::ui
