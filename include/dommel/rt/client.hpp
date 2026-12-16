#pragma once

// The controller's side of an [[external]] table:
// attach to the case's endpoint, receive
// requests, send replies. A C++ controller process links dommel and uses
// this header. Dommel's own SEXS is served by serve_sexs(); a controller
// of another model implements it itself (the parameter records of
// include/dommel/control/params.hpp are public, the blocks are not). The
// frames are the VILLAS raw layout
// with Dommel's conventions (src/rt/frame.hpp).
//
// The client binds only the address the case configures for the
// controller, loopback unless the table sets allow_non_loopback, and it
// exchanges frames with Dommel's address only, so no packet reaches a real
// network interface by default.

#include "dommel/io/grid_case.hpp"
#include "dommel/rt/config.hpp"

#include <cstdint>
#include <filesystem>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <string_view>

namespace dommel::rt {

/// What a request asks of the controller.
/// Initial: request 0 (value 0 on the wire is 0); its exports are the
/// initial state, the controller initialises from them, does not step, and
/// replies the initial value of each import (for SEXS, Efd_0 itself).
/// Trapezoidal (wire value 0) and BackwardEulerHalf (wire value 1): request
/// j >= 1 follows solve j, and the controller steps once with that rule:
/// the trapezoidal rule over h, or backward Euler over h/2 (each of the two
/// half solves of a CDA event step), where h is the case's dt.
enum class SolveRule : std::uint8_t { Initial, Trapezoidal, BackwardEulerHalf };

struct Request {
  /// 0: the initial state; j: after solve j.
  std::uint64_t seq = 0;
  /// The solve's simulated time [ns].
  std::int64_t t_ns = 0;
  /// Initial exactly for request 0; unused on an end-of-run frame.
  SolveRule rule = SolveRule::Initial;
  /// The table's exports in its order; valid until the next receive().
  std::span<const double> exports;
  /// Set on Dommel's last frame of a run (no exports), to how the run
  /// ended: completed, aborted by an error (a miss under abort, a reply
  /// timeout) or stopped on request (SIGINT, SIGTERM). Dommel sends it on
  /// every end while the link works; a run whose transport failed sends
  /// none, so a controller still needs its receive timeout.
  std::optional<RunEnd> end_of_run;
};

class Client {
 public:
  /// Reads the case file, then as below.
  Client(const std::filesystem::path& case_path, std::string_view external,
         double connect_timeout_s, std::span<const std::filesystem::path> config_files = {});
  /// Connects to external `external` of `gc`: shared memory attaches to
  /// `endpoint`, waiting up to connect_timeout_s for Dommel to create it;
  /// UDP binds `endpoint` and exchanges frames with `bind` only, and
  /// receive() sends a hello every 10 ms until the first request arrives.
  /// On either transport, receive() waits for the first request at least
  /// until connect_timeout_s after construction (Dommel may take a while
  /// to start).
  /// NetlistError "client: no external '<name>' in the case" and for an address
  /// the loopback rule refuses (io::check_loopback, applied to an edited
  /// GridCase too, so an edit cannot open a route to a real interface); Error
  /// for a timeout outside [0, 1e9] s, a Loopback external (an in-process link,
  /// rt::Session::loopback), a transport failure and a config file it cannot
  /// read.
  ///
  /// `config_files`: the files this controller reads (its parameters, its
  /// own configuration). The client reports io::config_hash of them, its two
  /// lowest bits cleared (rt::hello_stamp), in its hellos: over UDP in each
  /// hello it sends until the first request, over shared memory in one hello
  /// it sends on attaching. Dommel records the hash in the run manifest and
  /// the replay log. Empty:
  /// nothing is reported (0).
  Client(const io::GridCase& gc, std::string_view external, double connect_timeout_s,
         std::span<const std::filesystem::path> config_files = {});
  ~Client();
  /// A moved-from client may only be destroyed or assigned to.
  Client(Client&&) noexcept;
  Client& operator=(Client&&) noexcept;
  Client(const Client&) = delete;
  Client& operator=(const Client&) = delete;

  /// The next request, waiting up to timeout_s (at least one poll; before
  /// the first request, at least until the connect deadline). Until the
  /// first request it sleeps 1 ms between polls; afterwards it yields, so a
  /// waiting controller keeps one core busy for lockstep latency. Error
  /// "client: no request from Dommel within <t> s" after it; Error
  /// "client: malformed frame: ..." for a frame that is not a request of
  /// this table's length, and "client: malformed request: ..." for a hello
  /// from Dommel, a request 0 whose value 0 is not 0, and a later request
  /// whose value 0 is neither 0 nor 1.
  [[nodiscard]] Request receive(double timeout_s);
  /// Replies to the request last received, `seq`, with the imports in the
  /// table's order. The reply's time is this process's monotonic clock
  /// (CLOCK_MONOTONIC on Linux, std::chrono::steady_clock elsewhere) at
  /// that request's receipt.
  /// Error for a `seq` that is not the request awaiting a reply (each
  /// request takes one reply; an end-of-run frame takes none), a count
  /// other than the table's imports, a value that is not finite, and a
  /// transport that does not take the frame within 1 s.
  void reply(std::uint64_t seq, std::span<const double> imports);
  /// Over UDP: a warning when the system granted less receive buffer than
  /// the client asked for (room for the requests Dommel may send ahead
  /// within reply_timeout_s), naming the knob; a controller that lags
  /// further loses requests, which receive() then reports. Nothing over
  /// shared memory or when the grant covers the request. A controller
  /// program prints it at startup.
  [[nodiscard]] std::optional<std::string> receive_buffer_shortfall() const;
  /// How the run ended, once receive() has returned its end-of-run frame;
  /// nothing before.
  [[nodiscard]] std::optional<RunEnd> run_end() const noexcept;

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

/// Serves external `external` of the case with Dommel's own SEXS
/// (the record of the machine whose efd it imports: initialised by request
/// 0, stepped by every later one) until the end-of-run frame, waiting up to timeout_s to connect
/// and for each request; returns the number of requests served. The SEXS is
/// configured by the case alone, so the client reports the hash of the
/// case's files (GridCase::source_files; none for a GridCase not read from
/// a file). Throws what Client and its calls throw, and NetlistError for an
/// external that is not an exciter Dommel can serve (rt::SexsService).
std::uint64_t serve_sexs(const std::filesystem::path& case_path, std::string_view external,
                         double timeout_s);
std::uint64_t serve_sexs(const io::GridCase& gc, std::string_view external, double timeout_s);
/// The same over a client the caller opened (to print its
/// receive_buffer_shortfall first, say).
std::uint64_t serve_sexs(Client& client, const io::GridCase& gc, std::string_view external,
                         double timeout_s);

}  // namespace dommel::rt
