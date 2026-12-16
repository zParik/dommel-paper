#pragma once

// A [tiling] table (build::TileSpec) in TOML, shared by the grid case
// reader and the run manifest. Internal.

#include "dommel/build/tile.hpp"

#include "io/toml_fields.hpp"
#include <toml++/toml.hpp>

#include <array>
#include <climits>
#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>
#include <utility>

namespace dommel::io::detail {

/// `interface_buses`: exactly four integers that fit an int.
inline std::array<int, 4> read_interface_buses(Fields& f, std::string_view source_name) {
  const toml::array& a = f.array("interface_buses");
  std::array<int, 4> buses{};
  if (a.size() != buses.size()) {
    fail(a, source_name,
         "tiling: 'interface_buses' must have 4 entries (up, right, down, left), got " +
             std::to_string(a.size()));
  }
  for (std::size_t k = 0; k < buses.size(); ++k) {
    const auto v = a.at(k).value_exact<std::int64_t>();
    if (!v) {
      fail(a, source_name, "tiling: 'interface_buses' entries must be integers");
    }
    if (*v < INT_MIN || *v > INT_MAX) {
      fail(a, source_name, "tiling: 'interface_buses' entries must fit an int");
    }
    buses.at(k) = static_cast<int>(*v);
  }
  return buses;
}

/// The keys of a [tiling] table `t`, every one required, no other: rows and
/// cols (>= 1) and interface_buses. NetlistError "<file>:<line>: tiling:
/// ..." at the key.
inline build::TileSpec read_tile_spec(const toml::table& t, std::string_view source_name) {
  Fields f(t, source_name, "tiling");
  build::TileSpec spec;
  spec.rows = f.int32("rows");
  spec.cols = f.int32("cols");
  for (const auto& [key, value] : {std::pair{"rows", spec.rows}, std::pair{"cols", spec.cols}}) {
    if (value < 1) {
      fail(*t.get(key), source_name, std::string("tiling: '") + key + "' must be >= 1");
    }
  }
  spec.interface_buses = read_interface_buses(f, source_name);
  f.finish();
  return spec;
}

/// `spec` as the table read_tile_spec reads.
inline toml::table tile_spec_table(const build::TileSpec& spec) {
  toml::array buses;
  for (const int b : spec.interface_buses) {
    buses.push_back(b);
  }
  toml::table t;
  t.insert("rows", spec.rows);
  t.insert("cols", spec.cols);
  t.insert("interface_buses", std::move(buses));
  return t;
}

}  // namespace dommel::io::detail
