#include "stl/fidelity_trace.hpp"

#include "dommel/errors.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <format>
#include <span>
#include <utility>

namespace dommel::stl {

FidelityTrace::FidelityTrace(TraceLayout layout) : layout_(std::move(layout)) {
  if (layout_.stride == 0) {
    throw Error("stl::FidelityTrace: a stride of 0 samples per judged instant");
  }
  if (layout_.stride > kMaxChangeStride) {
    throw Error(std::format(
        "stl::FidelityTrace: a stride of {} samples per judged instant, above the {} a flag's "
        "change word holds",
        layout_.stride, kMaxChangeStride));
  }
  if (layout_.last_sample % layout_.stride != 0) {
    throw Error(std::format(
        "stl::FidelityTrace: the monitor's last sample {} is not a multiple of the stride {}: the "
        "judged instants s_0 must end on the run's last sample",
        layout_.last_sample, layout_.stride));
  }
  if (layout_.phases.size() != layout_.phase_labels.size() ||
      layout_.flags.size() != layout_.flag_labels.size()) {
    throw Error("stl::FidelityTrace: a phase or flag source without its label");
  }
}

std::size_t FidelityTrace::rows() const {
  return on() ? (layout_.last_sample / layout_.stride) + 1 : 0;
}

std::size_t FidelityTrace::bytes() const {
  const std::size_t per_flag = sizeof(std::uint8_t) + sizeof(std::uint16_t);
  const std::size_t per_row = (signals() * (sizeof(double) + sizeof(std::uint8_t))) +
                              (phase_slots() * kPhaseParts * sizeof(double)) + (flags() * per_flag);
  return (rows() * per_row) + signals() + (flags() * (per_flag + sizeof(std::uint8_t)));
}

void FidelityTrace::allocate() {
  const std::size_t n = rows();
  value_.assign(n * signals(), 0.0);
  state_.assign(n * signals(), 0);
  phase_.assign(n * phase_slots() * kPhaseParts, 0.0);
  flag_state_.assign(n * flags(), 0);
  flag_change_.assign(n * flags(), 0);
  pending_state_.assign(signals(), 0);
  pending_flag_.assign(flags(), 0);
  pending_change_.assign(flags(), 0);
  last_on_.assign(flags(), 0);
  recorded_ = 0;
}

// Per-sample code below indexes with operator[]: every index was sized by
// allocate() and checked against the row count.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

// The seen bits of every flag at sample j, and its change word: sample j
// lies (j - 1) / stride * stride + offset, offset 1 to the stride, after the
// previous row's sample; sample 0 has no sample before it, so no change.
void FidelityTrace::note_flags(std::size_t j) {
  const std::size_t offset = j == 0 ? 0 : j - (((j - 1) / layout_.stride) * layout_.stride);
  for (std::size_t f = 0; f < flags(); ++f) {
    const std::uint8_t on = *layout_.flags[f] != 0.0 ? 1 : 0;
    pending_flag_[f] |= on != 0 ? kSeenOn : kSeenOff;
    if (j != 0 && on != last_on_[f]) {
      pending_change_[f] = change_offset(pending_change_[f]) == 0
                               ? static_cast<std::uint16_t>(offset)
                               : static_cast<std::uint16_t>(pending_change_[f] | kChangedAgain);
    }
    last_on_[f] = on;
  }
}

void FidelityTrace::sample(std::size_t j, std::span<const double> value,
                           std::span<const std::uint8_t> present) {
  const std::size_t s = signals();
  if (value.size() != s || present.size() != s) {
    throw Error(std::format("stl::FidelityTrace: {} values and {} presences for {} signals",
                            value.size(), present.size(), s));
  }
  for (std::size_t i = 0; i < s; ++i) {
    pending_state_[i] |= present[i] != 0 ? kSeenPresent : kSeenAbsent;
  }
  note_flags(j);
  if (j % layout_.stride != 0) {
    return;
  }
  const std::size_t row = j / layout_.stride;
  if (row != recorded_ || row >= rows()) {
    throw Error(std::format(
        "stl::FidelityTrace: sample {} gives row {} after {} rows of {}: the samples come in "
        "order from 0 to the monitor's last sample",
        j, row, recorded_, rows()));
  }
  for (std::size_t i = 0; i < s; ++i) {
    value_[(row * s) + i] = value[i];
    state_[(row * s) + i] =
        static_cast<std::uint8_t>(pending_state_[i] | (present[i] != 0 ? kPresentAtRow : 0));
    pending_state_[i] = 0;
  }
  for (std::size_t p = 0; p < phase_slots(); ++p) {
    const double* src = layout_.phases[p];
    for (std::size_t k = 0; k < kPhaseParts; ++k) {
      phase_[(((row * phase_slots()) + p) * kPhaseParts) + k] = src[k];
    }
  }
  for (std::size_t f = 0; f < flags(); ++f) {
    flag_state_[(row * flags()) + f] = pending_flag_[f];
    flag_change_[(row * flags()) + f] =
        static_cast<std::uint16_t>(pending_change_[f] | (last_on_[f] != 0 ? kOnAtRow : 0));
    pending_flag_[f] = 0;
    pending_change_[f] = 0;
  }
  ++recorded_;
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

FidelityTrace FidelityTrace::detached() const {
  FidelityTrace out = *this;
  std::ranges::fill(out.layout_.phases, nullptr);
  std::ranges::fill(out.layout_.flags, nullptr);
  out.pending_state_.clear();
  out.pending_flag_.clear();
  out.pending_change_.clear();
  out.last_on_.clear();
  return out;
}

std::size_t FidelityTrace::first_event_row() const {
  return (layout_.first_event_sample + layout_.stride - 1) / layout_.stride;
}

void FidelityTrace::check_row(std::size_t row) const {
  if (row >= recorded_) {
    throw Error(std::format("stl::FidelityTrace: row {} of {} recorded", row, recorded_));
  }
}

std::span<const double> FidelityTrace::values(std::size_t row) const {
  check_row(row);
  return std::span<const double>(value_).subspan(row * signals(), signals());
}

std::span<const std::uint8_t> FidelityTrace::states(std::size_t row) const {
  check_row(row);
  return std::span<const std::uint8_t>(state_).subspan(row * signals(), signals());
}

std::span<const double, kPhaseParts> FidelityTrace::phases(std::size_t row,
                                                           std::size_t slot) const {
  check_row(row);
  if (slot >= phase_slots()) {
    throw Error(std::format("stl::FidelityTrace: phase slot {} of {}", slot, phase_slots()));
  }
  return std::span<const double>(phase_)
      .subspan(((row * phase_slots()) + slot) * kPhaseParts)
      .first<kPhaseParts>();
}

std::span<const std::uint8_t> FidelityTrace::flag_states(std::size_t row) const {
  check_row(row);
  return std::span<const std::uint8_t>(flag_state_).subspan(row * flags(), flags());
}

std::span<const std::uint16_t> FidelityTrace::flag_changes(std::size_t row) const {
  check_row(row);
  return std::span<const std::uint16_t>(flag_change_).subspan(row * flags(), flags());
}

}  // namespace dommel::stl
