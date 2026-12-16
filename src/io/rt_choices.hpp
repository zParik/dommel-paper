#pragma once

// The spelling of the [realtime] enumerations, shared by the case reader
// (grid_case_toml.cpp) and the run manifests (rt_results.cpp) so a key's
// accepted values and its written values cannot drift. Internal.

#include "dommel/rt/config.hpp"

#include "io/toml_fields.hpp"

namespace dommel::io::detail {

inline constexpr Choices<rt::Mode, 2> kModes = {
    {{"lockstep", rt::Mode::Lockstep}, {"paced", rt::Mode::Paced}}};
inline constexpr Choices<rt::Scheduling, 2> kSchedulings = {
    {{"normal", rt::Scheduling::Normal}, {"fifo", rt::Scheduling::Fifo}}};
inline constexpr Choices<rt::WaitStrategy, 2> kWaits = {
    {{"busy", rt::WaitStrategy::Busy}, {"sleep", rt::WaitStrategy::Sleep}}};
inline constexpr Choices<rt::MissPolicy, 3> kPolicies = {{{"abort", rt::MissPolicy::Abort},
                                                          {"catch_up", rt::MissPolicy::CatchUp},
                                                          {"hold", rt::MissPolicy::Hold}}};

}  // namespace dommel::io::detail
