#include "ui/deferred.hpp"

namespace dommel::ui {

void DeferredBuf::release() {
  if (released_) {
    return;
  }
  released_ = true;
  sink_ << held_ << std::flush;
  held_.clear();
  held_.shrink_to_fit();
}

DeferredBuf::int_type DeferredBuf::overflow(int_type ch) {
  if (traits_type::eq_int_type(ch, traits_type::eof())) {
    return traits_type::not_eof(ch);
  }
  const char c = traits_type::to_char_type(ch);
  return xsputn(&c, 1) == 1 ? ch : traits_type::eof();
}

std::streamsize DeferredBuf::xsputn(const char* data, std::streamsize count) {
  if (count <= 0) {
    return 0;
  }
  const auto n = static_cast<std::size_t>(count);
  if (!released_ && held_.size() + n > max_bytes_) {
    release();
  }
  if (released_) {
    sink_.write(data, count);
  } else {
    held_.append(data, n);
  }
  return count;
}

}  // namespace dommel::ui
