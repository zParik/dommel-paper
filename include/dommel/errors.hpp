#pragma once

#include <stdexcept>
#include <string>

namespace dommel {

class Error : public std::runtime_error {
 public:
  using std::runtime_error::runtime_error;
};

class NetlistError : public Error {
 public:
  using Error::Error;
};

class SolverError : public Error {
 public:
  using Error::Error;
};

/// A run that ended because it was asked to stop (the `dommel` CLI turns
/// SIGINT and SIGTERM into such a request), not because it failed.
/// `signal()` is the number of the signal that asked; `dommel` exits with
/// 128 + that number, the status a shell gives a process the signal ended.
class StopRequested : public Error {
 public:
  StopRequested(int signal, const std::string& what) : Error(what), signal_(signal) {}
  [[nodiscard]] int signal() const noexcept {
    return signal_;
  }

 private:
  int signal_;
};

}  // namespace dommel
