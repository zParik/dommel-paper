#include "dommel/errors.hpp"

#include "io/rt_transport.hpp"

#include <span>
#include <string>
#include <string_view>

#if defined(__linux__)
#include "io/rt_shm_layout.hpp"
#include "rt/clock.hpp"
#include "rt/frame.hpp"
#include "rt/spsc_ring.hpp"
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <cerrno>
#include <chrono>
#include <cstdint>
#include <format>
#include <memory>
#include <thread>
#endif

namespace dommel::io {

void check_shm_name(std::string_view name) {
  if (name.size() < 2 || name.front() != '/' || name.find('/', 1) != std::string_view::npos) {
    throw NetlistError("shm: endpoint '" + std::string(name) + "' must be \"/<name>\"");
  }
}

#if defined(__linux__)

namespace {

constexpr auto kSegmentBytes = static_cast<off_t>(sizeof(shm::Layout));
// Owner read and write: the controller runs as the same user.
constexpr mode_t kSegmentMode = 0600;

std::string path_of(std::string_view name) {
  return "/dev/shm" + std::string(name);
}

/// Calls `done` every millisecond until it returns true (then true) or the
/// deadline passes (then false). Setup only, never the step path.
template <class Done>
bool poll_until(std::int64_t give_up_ns, Done done) {
  while (!done()) {  // bounded by give_up_ns
    if (rt::now_ns() >= give_up_ns) {
      return false;
    }
    std::this_thread::sleep_for(std::chrono::milliseconds(1));
  }
  return true;
}

}  // namespace

struct ShmTransport::Impl {
  std::string name;
  // Set by an O_EXCL create, cleared once the name is removed: never unlink
  // another run's segment.
  bool creator = false;
  int fd = -1;
  void* mapping = MAP_FAILED;
  shm::Layout* layout = nullptr;
  std::unique_ptr<rt::SpscRing<shm::Slot>> out;  // this end sends here
  std::unique_ptr<rt::SpscRing<shm::Slot>> in;   // and receives here

  Impl() = default;
  Impl(const Impl&) = delete;
  Impl& operator=(const Impl&) = delete;
  Impl(Impl&&) = delete;
  Impl& operator=(Impl&&) = delete;
  // Also runs when the constructor throws half way.
  ~Impl() {
    if (mapping != MAP_FAILED) {
      munmap(mapping, sizeof(shm::Layout));
    }
    if (fd >= 0) {
      close(fd);
    }
    if (creator) {
      shm_unlink(name.c_str());
    }
  }

  void map() {
    mapping = mmap(nullptr, sizeof(shm::Layout), PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
    if (mapping == MAP_FAILED) {
      const int e = errno;
      throw Error("shm: cannot map " + path_of(name) + ": " + detail::system_message(e));
    }
  }

  void make_rings(rt::RingHeader& out_header, std::span<shm::Slot> out_slots,
                  rt::RingHeader& in_header, std::span<shm::Slot> in_slots) {
    out = std::make_unique<rt::SpscRing<shm::Slot>>(out_header, out_slots);
    in = std::make_unique<rt::SpscRing<shm::Slot>>(in_header, in_slots);
  }

  /// A frame from the attaching end proves that both ends
  /// map the segment, and a mapping outlives its name, so the creator
  /// removes the name at the first one. From then on nothing is left in
  /// /dev/shm however the run ends, SIGKILL included.
  void release_name() {
    if (!creator) {
      return;
    }
    creator = false;  // from here the name may be another run's
    if (shm_unlink(name.c_str()) != 0) {
      const int e = errno;
      if (e == ENOENT) {
        return;  // the name is gone already (removed by hand), which is the aim
      }
      throw Error("shm: cannot remove " + path_of(name) + ": " + detail::system_message(e));
    }
  }

  void create();
  void attach(double timeout_s);
  /// True once shm_open finds the segment; Error for a failure other than
  /// "not there yet".
  bool try_open();
  /// True once the creator has sized the segment; Error for a size of
  /// another version.
  [[nodiscard]] bool sized() const;
  void check_header() const;
  [[noreturn]] void not_ready(double timeout_s) const {
    throw Error(std::format("shm: {} exists but its creator did not mark it ready within {:g} s",
                            name, timeout_s));
  }
};

void ShmTransport::Impl::create() {
  fd = shm_open(name.c_str(), O_CREAT | O_EXCL | O_RDWR, kSegmentMode);
  if (fd < 0) {
    const int e = errno;
    if (e == EEXIST) {
      throw Error(std::format(
          "shm: {0} already exists (left by a crashed run? remove it with rm {0})", path_of(name)));
    }
    throw Error("shm: cannot create " + path_of(name) + ": " + detail::system_message(e));
  }
  creator = true;
  if (ftruncate(fd, kSegmentBytes) != 0) {
    const int e = errno;
    throw Error("shm: cannot size " + path_of(name) + ": " + detail::system_message(e));
  }
  map();
  // Starts the lifetime of the header, counters and slots (rt_shm_layout.hpp).
  layout = std::construct_at(static_cast<shm::Layout*>(mapping));
  layout->magic = shm::kMagic;
  layout->version = shm::kVersion;
  layout->layout_bytes = static_cast<std::uint32_t>(sizeof(shm::Layout));
  make_rings(layout->to_controller, layout->to_controller_slots, layout->to_dommel,
             layout->to_dommel_slots);
  layout->ready.store(1, std::memory_order_release);
}

bool ShmTransport::Impl::try_open() {
  fd = shm_open(name.c_str(), O_RDWR, 0);
  const int e = errno;
  if (fd < 0 && e != ENOENT) {
    throw Error("shm: cannot open " + path_of(name) + ": " + detail::system_message(e));
  }
  return fd >= 0;
}

bool ShmTransport::Impl::sized() const {
  struct stat st {};
  if (fstat(fd, &st) != 0) {
    const int e = errno;
    throw Error("shm: cannot stat " + path_of(name) + ": " + detail::system_message(e));
  }
  if (st.st_size != 0 && st.st_size != kSegmentBytes) {
    throw Error(std::format(
        "shm: {} was built by another Dommel version (a segment of {} bytes; this version's "
        "has {})",
        path_of(name), st.st_size, kSegmentBytes));
  }
  return st.st_size == kSegmentBytes;
}

void ShmTransport::Impl::check_header() const {
  if (layout->magic != shm::kMagic || layout->version != shm::kVersion ||
      layout->layout_bytes != sizeof(shm::Layout)) {
    throw Error(std::format(
        "shm: {} was built by another Dommel version (magic {:#x}, version {}, layout {} "
        "bytes; this version writes {:#x}, {}, {})",
        path_of(name), layout->magic, layout->version, layout->layout_bytes, shm::kMagic,
        shm::kVersion, sizeof(shm::Layout)));
  }
}

void ShmTransport::Impl::attach(double timeout_s) {
  const std::int64_t give_up_ns =
      detail::deadline_ns(timeout_s, "shm: " + name + ": the attach timeout");
  if (!poll_until(give_up_ns, [this] { return try_open(); })) {
    throw Error(std::format("shm: no shared-memory endpoint {} within {:g} s", name, timeout_s));
  }
  if (!poll_until(give_up_ns, [this] { return sized(); })) {
    not_ready(timeout_s);
  }
  map();
  // The creator's object, seen through this mapping (rt_shm_layout.hpp).
  layout = static_cast<shm::Layout*>(mapping);
  if (!poll_until(give_up_ns,
                  [this] { return layout->ready.load(std::memory_order_acquire) == 1; })) {
    not_ready(timeout_s);
  }
  check_header();
  make_rings(layout->to_dommel, layout->to_dommel_slots, layout->to_controller,
             layout->to_controller_slots);
}

ShmTransport::ShmTransport(std::string_view name, ShmRole role, double attach_timeout_s)
    : impl_(std::make_unique<Impl>()) {
  check_shm_name(name);
  impl_->name = name;
  if (role == ShmRole::Create) {
    impl_->create();
  } else {
    impl_->attach(attach_timeout_s);
  }
}

ShmTransport::~ShmTransport() = default;

bool ShmTransport::send(std::span<const std::byte> frame) {
  if (frame.size() > rt::kMaxFrameBytes) {
    throw Error(std::format("shm: a frame of {} bytes does not fit a {}-byte slot", frame.size(),
                            rt::kMaxFrameBytes));
  }
  shm::Slot slot;
  slot.bytes = static_cast<std::uint32_t>(frame.size());
  std::ranges::copy(frame, slot.data.begin());
  return impl_->out->try_push(slot);
}

std::size_t ShmTransport::receive(std::span<std::byte> buffer) {
  detail::check_receive_buffer(buffer.size());
  shm::Slot slot;
  if (!impl_->in->try_pop(slot)) {
    return 0;
  }
  impl_->release_name();
  if (slot.bytes == 0) {
    throw Error("shm: empty frame from " + impl_->name);
  }
  if (slot.bytes > rt::kMaxFrameBytes) {
    throw Error(std::format("shm: {} holds a frame of {} bytes, more than {} (a corrupted segment)",
                            impl_->name, slot.bytes, rt::kMaxFrameBytes));
  }
  std::copy_n(slot.data.begin(), slot.bytes, buffer.begin());
  return slot.bytes;
}

#else

namespace {
[[noreturn]] void linux_only() {
  throw NetlistError("transport \"shm\" is supported on Linux only");
}
}  // namespace

struct ShmTransport::Impl {};

ShmTransport::ShmTransport(std::string_view /*name*/, ShmRole /*role*/,
                           double /*attach_timeout_s*/) {
  linux_only();
}
ShmTransport::~ShmTransport() = default;
bool ShmTransport::send(std::span<const std::byte> /*frame*/) {
  linux_only();
}
std::size_t ShmTransport::receive(std::span<std::byte> /*buffer*/) {
  linux_only();
}

#endif

}  // namespace dommel::io
