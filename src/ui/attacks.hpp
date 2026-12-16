#pragma once
// The terminal view's scripted attacks: the case's [[perturbation]] records and those
// loaded or composed in the view, each on or off, and the editor's form.
// Every record is checked by the engine's own cyber::validate. Attacks act
// only inside the simulation: a record is an injector on a signal of a
// simulated device; nothing here opens a socket, a
// device or a network interface.
#include "dommel/cyber/params.hpp"

#include <array>
#include <cstddef>
#include <filesystem>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::ui {

struct AttackEntry {
  cyber::Params record;
  bool on = true;
  bool from_case = false;  ///< the case file's own record (runs as the case does)
  /// The name of the case record this entry replaces (an edited case
  /// record): the run turns that record off and adds this one.
  std::optional<std::string> replaces = std::nullopt;
};

/// The editor's fields, in form order.
enum class AttackField : std::uint8_t {
  Name,
  Class,
  Device,
  Signal,  ///< the signal, or the parameter of class "parameter"
  T0,
  Duration,
  Magnitude,
  Tau,
  Rise,
  SourceStart,
  SourceLength,
};
inline constexpr std::size_t kAttackFields = 11;
inline constexpr std::size_t kMaxFieldChars = 64;

[[nodiscard]] std::string_view field_label(AttackField f);

/// The editor's text, one string per field; an empty optional field is
/// absent.
struct AttackForm {
  std::array<std::string, kAttackFields> text{};
  std::size_t field = 0;
  std::string error;                   ///< the last refusal, word for word
  std::optional<std::size_t> editing;  ///< the entry the form replaces
};

/// The form of `p` (every field as attacks_toml writes it).
[[nodiscard]] AttackForm form_of(const cyber::Params& p);

/// The record the form spells, after cyber::validate; nothing, with
/// `error` set to the reason (a field that is not a number, an unknown
/// class or signal, or cyber::validate's message), otherwise.
[[nodiscard]] std::optional<cyber::Params> record_of(const AttackForm& form, std::string& error);

class AttackList {
 public:
  /// The case's own records (marked from_case, on).
  void set_case_records(std::span<const cyber::Params> records);
  [[nodiscard]] const std::vector<AttackEntry>& entries() const {
    return entries_;
  }
  void toggle(std::size_t i);
  /// Removes a record the view added (a case's own record is turned off
  /// instead: the case file is not edited).
  void remove(std::size_t i);
  /// Adds `p` (or replaces entry `at`); refuses a name another entry uses
  /// with cyber::check_name_unused's message.
  void put(cyber::Params p, std::optional<std::size_t> at);
  /// Adds the records of an attack file (io::read_attack_file); all or none.
  void load(const std::filesystem::path& path);
  /// Writes the view's records that are on as an attack file
  /// (io::attacks_toml), creating its directory; the case's own records
  /// stay in the case file, so the file adds to the case as --attacks does.
  void save(const std::filesystem::path& path) const;
  /// The view's records that are on: what the run adds to the case.
  [[nodiscard]] std::vector<cyber::Params> added_on() const;
  /// The case's own records that are off: the run leaves them out.
  [[nodiscard]] std::vector<std::string> case_off() const;
  /// Whether the run differs from the case file's own run.
  [[nodiscard]] bool changes_the_case() const;

 private:
  std::vector<AttackEntry> entries_;
};

/// The list's rows as shown ("[x] bias vt 32_G +0.05, 7 s to 9 s  (case)").
[[nodiscard]] std::vector<std::string> attack_rows(const AttackList& list);

/// The window label of a record, as the plots mark it.
[[nodiscard]] std::string attack_label(const cyber::Params& p);

}  // namespace dommel::ui
