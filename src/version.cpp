#include "dommel/version.hpp"

#include "version_config.hpp"

namespace dommel {

std::string_view version() noexcept {
  return detail::kVersion;
}

}  // namespace dommel
