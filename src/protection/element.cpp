#include "protection/element.hpp"

#include "dommel/errors.hpp"

#include "stl/operators.hpp"
#include "stl/specification.hpp"

#include <cstddef>

namespace dommel::protection {

std::size_t element_samples(double delay_s, double h_s) {
  return stl::duration_samples(delay_s, h_s) + 1;
}

Element::Element(stl::Direction direction, double pickup, std::size_t samples)
    : direction_(direction), pickup_(pickup), samples_(samples) {
  if (samples_ == 0) {
    throw Error("Element: N_e = 0 samples (N_e = n(T_e) + 1 >= 1)");
  }
}

bool Element::sample(double x) {
  if (!armed_) {
    return false;
  }
  if (stl::past_pickup(direction_, stl::element_mu(direction_, pickup_, x))) {
    ++count_;
  } else {
    count_ = 0;
  }
  return count_ >= samples_;
}

void Element::reset_timer() {
  count_ = 0;
}

void Element::retune(double pickup, std::size_t samples) {
  if (samples == 0) {
    throw Error("Element::retune: N_e = 0 samples (N_e = n(T_e) + 1 >= 1)");
  }
  pickup_ = pickup;
  samples_ = samples;
}

}  // namespace dommel::protection
