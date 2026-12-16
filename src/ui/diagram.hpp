#pragma once
// The network diagram drawn from a Network and its Layout
//: as
// SVG for files and the report, and as braille text for the terminal's
// Network screen. Both read one DiagramView, colour buses by a quantity at
// one time, mark the fault, tripped, opened and attacked elements, and cull
// labels by the same priority rule. Pure: strings in, strings out.
#include "ui/fleet.hpp"
#include "ui/layout.hpp"
#include "ui/plot.hpp"
#include "ui/svg.hpp"

#include <cstddef>
#include <cstdint>
#include <functional>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::ui {

enum class DiagramColour : std::uint8_t { None, Voltage, State };

/// Up to this many buses every bus is labelled and devices are drawn as
/// glyphs beside their bus; above it devices become a mark on the bus,
/// loads are not drawn and at most this many labels are placed (spec,
/// "Level of detail").
inline constexpr std::size_t kDetailBuses = 60;

struct DiagramMarks {
  std::vector<std::pair<int, std::string>> faults;  ///< bus, "fault 1.000 to 1.083 s"
  std::vector<std::string> tripped;                 ///< device names
  std::vector<std::pair<int, int>> opened;          ///< branch ends
  std::vector<std::string> attacked;                ///< device names
};

struct DiagramView {
  const Network* net = nullptr;
  const Layout* layout = nullptr;
  DiagramColour colour = DiagramColour::None;
  /// Per bus (Network order): `vt` at t [pu], nothing when not recorded.
  std::vector<std::optional<double>> vm_pu = {};
  /// Per device (Network order): the inverter's state at t (State colour).
  std::vector<std::optional<InverterState>> states = {};
  std::optional<double> t_s = {};
  DiagramMarks marks = {};
  std::string title = {};
};

/// The half-width h of the diverging voltage scale: max |v - 1| over the
/// recorded buses, rounded up to 1, 2 or 5 times a power of ten (0.01 when
/// every bus is at exactly 1 pu or none is recorded).
[[nodiscard]] double voltage_half_width(const std::vector<std::optional<double>>& vm_pu);

/// Bus indices in label priority order (spec, "Label culling"): faulted
/// buses, buses of tripped or attacked devices, the three buses with the
/// extreme coloured value, generator and inverter buses, then the rest by
/// degree; ties by bus number.
[[nodiscard]] std::vector<std::size_t> label_priority(const DiagramView& view);

/// The diagram as one `<svg>` element, 1200 px wide, its height from the
/// layout's aspect ratio clamped to [400, 1200] px.
[[nodiscard]] std::string render_diagram_svg(const DiagramView& view, Theme theme);

/// A recorded column's value at the instant being drawn, by column name
/// ("vt(7)", "rt_mode(3_1)"), or nothing when not recorded.
using ColumnValue = std::function<std::optional<double>(std::string_view)>;
/// Fills `view`'s colour slots at time `t_s` from `value`: vt(<bus>) for each
/// bus, and each inverter's fleet state from its mode columns.
void colour_view(DiagramView& view, double t_s, const ColumnValue& value);

/// The part of the layout shown on screen: `zoom` 1 shows it all; the
/// centre is in layout fractions [0, 1].
struct DiagramViewport {
  double zoom = 1.0;
  double cx = 0.5;
  double cy = 0.5;
};
/// The diagram as `rows` lines of `width` columns of braille and labels; a
/// label is placed only where its cells are free.
[[nodiscard]] std::vector<StyledLine> render_diagram_text(const DiagramView& view,
                                                          std::size_t width, std::size_t rows,
                                                          DiagramViewport port);

}  // namespace dommel::ui
