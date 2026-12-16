#pragma once

#include <cstddef>
#include <ostream>
#include <streambuf>
#include <string>

namespace dommel::ui {

/// A stream buffer that holds everything written to it until `release()`,
/// which writes the held text to `sink` and makes every later write go to
/// `sink` at once. The pretty run view captures the plain CLI's diagnostics
/// with it to draw the summary box; a run that turns out to need plain output
/// (a real-time session) releases it and loses no byte and no order.
///
/// The held text is bounded by `max_bytes`: a diagnostic stream of a run is a
/// few lines, so a run that writes more releases itself instead of growing.
class DeferredBuf : public std::streambuf {
 public:
  DeferredBuf(std::ostream& sink, std::size_t max_bytes) : sink_(sink), max_bytes_(max_bytes) {}

  /// The text held so far (empty after release()).
  [[nodiscard]] const std::string& held() const {
    return held_;
  }

  /// Writes the held text to the sink and passes later writes through.
  void release();

 protected:
  int_type overflow(int_type ch) override;
  std::streamsize xsputn(const char* data, std::streamsize count) override;

 private:
  std::ostream& sink_;
  std::size_t max_bytes_;
  std::string held_;
  bool released_ = false;
};

}  // namespace dommel::ui
