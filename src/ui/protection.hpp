#pragma once
// The relays' outcome for people: one row per relay, its binding element first,
// in plain words with the ANSI device number, the setting, the distance to a
// trip with its unit, and when the closest approach happened. The engine's
// developer provenance (rho, -rho, the references to the derivation notes, the
// sampling bound remark) stays in the engine log; nothing here prints it.

#include "dommel/live_feed.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <set>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::ui {

enum class ElementKind : std::uint8_t {
  Undervoltage,
  Overvoltage,
  Underfrequency,
  Overfrequency,
  Rocof,
};

/// One relay element's setting, read from the engine's element name
/// (src/protection/relay.cpp: "27 < 0.45 pu for 0.15 s", "81U curve 3 <=
/// 57.94913 Hz for 3.6226 s", "RoCoF > 2.5 Hz/s").
struct ElementInfo {
  ElementKind kind = ElementKind::Undervoltage;
  std::string ansi;                  ///< "27", "59", "81U", "81O", "81R"
  std::optional<std::string> curve;  ///< the curve point ("3", "closing"), if one
  std::string comparison;            ///< "<", "<=", ">", ">="
  double pickup = 0.0;
  std::string unit;
  double delay_s = 0.0;
};

/// The element's setting, or nullopt for a name of another form (a
/// device's own protection such as "dc_uv").
[[nodiscard]] std::optional<ElementInfo> parse_element(std::string_view name);

/// "81U underfrequency", "81U underfrequency, curve point 3", "27 undervoltage".
[[nodiscard]] std::string element_words(const ElementInfo& e);
/// "< 57.95 Hz for 3.62 s", ">= 1.2 pu for 0.5 s", "> 2.5 Hz/s".
[[nodiscard]] std::string setting_words(const ElementInfo& e);

/// `v` to three significant figures, plain notation ("0.077", "2.05", "123").
[[nodiscard]] std::string sig3(double v);
/// A time in seconds to 3 decimals ("5.904 s").
[[nodiscard]] std::string seconds3(double t_s);

/// One element of a relay as shown.
struct ProtectionElement {
  std::string element;  ///< element_words, or the engine's name when it has no known form
  std::string setting;  ///< setting_words, or empty
  std::string margin;   ///< "0.077 pu from tripping", "TRIPPED", ...
  std::string when;     ///< "at 5.904 s" (closest approach or trip), or empty
  bool tripped = false;
  /// The margin over the setting's distance from nominal (1 pu, the
  /// network frequency, 0 Hz/s): the share of the band left. Ranks
  /// elements of different units; tripped and unscored elements rank first.
  double headroom = 0.0;
};

/// One relay: its elements worst first, so elements.front() binds.
struct ProtectionDevice {
  std::string device;
  std::optional<double> trip_t_s;
  std::vector<ProtectionElement> elements;
};

/// Every relayed device, tripped ones first (earliest trip first), then by
/// the binding element's headroom.
[[nodiscard]] std::vector<ProtectionDevice> protection_devices(const LiveProtection& p,
                                                               double f_nominal_hz);

/// "Protection: 0 of 30 relays tripped; closest 30_G 59 overvoltage, 0.077 pu
/// from tripping at 5.904 s".
[[nodiscard]] std::string protection_summary(const std::vector<ProtectionDevice>& devices);

/// The panel's rows: a header, then per device its binding element, and
/// every element when the device is in `expanded`; `cursor` (a device
/// index) is marked and kept in view within `rows` lines.
[[nodiscard]] std::vector<std::string> protection_lines(
    const std::vector<ProtectionDevice>& devices, const std::set<std::string>& expanded,
    std::size_t cursor, std::size_t rows);

/// Every element of every device as TSV with a header row.
[[nodiscard]] std::string protection_tsv(const std::vector<ProtectionDevice>& devices);

/// The focused device's binding element as one sentence.
[[nodiscard]] std::string protection_sentence(const ProtectionDevice& d);

}  // namespace dommel::ui
