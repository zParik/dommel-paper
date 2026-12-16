#include "build/case_topology.hpp"

#include "dommel/errors.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <format>
#include <map>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

namespace dommel::build::detail {

namespace {

using Complex = std::complex<double>;

/// "t = <value>" for messages.
std::string at_time(double t) {
  return "t = " + std::to_string(t) + " s";
}

void check_event_time(double t, const std::string& what) {
  if (!std::isfinite(t) || t < 0.0) {
    throw NetlistError(what + ": event time must be finite and nonnegative (" + at_time(t) + ")");
  }
}

/// One requested breaker toggle of a branch.
struct Toggle {
  double t;
  bool close;
};

/// The index of the branch `from`-`to` with `id` for a `kind` event, which
/// must exist once, be in service and be built.
std::size_t find_event_branch(const grid::Case& c, const Topology& topo, int from, int to,
                              const std::string& id, std::string_view kind) {
  const std::string what = std::string(kind) + " " + branch_label(from, to, id);
  std::optional<std::size_t> found;
  for (std::size_t i = 0; i < c.branches.size(); ++i) {
    const grid::Branch& br = c.branches.at(i);
    if (br.from == from && br.to == to && br.id == id) {
      if (found) {
        throw NetlistError(what + ": more than one branch has this from, to and id");
      }
      found = i;
    }
  }
  if (!found) {
    throw NetlistError(what + ": no branch with this from, to and id in the case");
  }
  if (!c.branches.at(*found).in_service) {
    throw NetlistError(what + ": the branch is out of service");
  }
  if (!topo.branch.at(*found)) {
    throw NetlistError(what + ": the branch ends at an isolated bus and is not built");
  }
  return *found;
}

/// The index of the in-service, built generator `bus`/`id` of a gen_trip or
/// a relay (`what` names it in the refusal). The optional stays local to
/// this small function, where clang-tidy's unchecked-optional-access flow
/// analysis sees its guard.
std::size_t find_generator(const grid::Case& c, const Topology& topo, int bus,
                           const std::string& id, const std::string& what) {
  std::optional<std::size_t> found;
  for (std::size_t i = 0; i < c.generators.size(); ++i) {
    const grid::Generator& gen = c.generators.at(i);
    if (gen.bus == bus && gen.id == id && generator_is_built(c, topo, gen)) {
      found = i;
    }
  }
  if (!found) {
    throw NetlistError(what + ": no in-service generator with this bus and id (at a built bus)");
  }
  return *found;
}

void check_bus_fault(const grid::Case& c, const Topology& topo, const BusFault& f) {
  const std::string what = "bus_fault at bus " + std::to_string(f.bus);
  if (!topo.bus.at(c.bus_index(f.bus))) {  // bus_index throws for an unknown bus
    throw NetlistError(
        what + ": the bus is isolated or has nothing in service attached, so it is not built");
  }
  check_event_time(f.t, what);
  if (!std::isfinite(f.duration) || f.duration <= 0.0) {
    throw NetlistError(what + ": duration must be finite and positive");
  }
  if (!std::isfinite(f.r_pu) || f.r_pu <= 0.0) {
    throw NetlistError(what + ": r_pu must be finite and positive");
  }
}

/// A gen_trip's generator index, validated.
std::size_t resolve_gen_trip(const grid::Case& c, const Topology& topo, const GenTrip& g,
                             bool machines) {
  const std::string what = "gen_trip " + gen_label(g.bus, g.id);
  if (!machines) {
    throw NetlistError(what + ": generator trips need machine models (build with grid::Dynamics)");
  }
  check_event_time(g.t, what);
  return find_generator(c, topo, g.bus, g.id, what);
}

/// A branch's toggle times in time order; each open must find the breaker
/// closed and each close find it open, starting closed.
std::vector<double> breaker_toggle_times(const grid::Branch& br, std::vector<Toggle> list) {
  const std::string label = branch_label(br.from, br.to, br.id);
  std::ranges::stable_sort(list, {}, &Toggle::t);
  bool closed = true;
  std::vector<double> times;
  for (std::size_t k = 0; k < list.size(); ++k) {
    const Toggle& tg = list.at(k);
    if (k > 0 && tg.t == list.at(k - 1).t) {
      throw NetlistError("branch " + label + ": two breaker events at " + at_time(tg.t));
    }
    if (tg.close == closed) {
      throw NetlistError(std::string(tg.close ? "branch_close " : "branch_open ") + label + " at " +
                         at_time(tg.t) + ": the breaker is already " +
                         (closed ? "closed" : "open"));
    }
    closed = tg.close;
    times.push_back(tg.t);
  }
  return times;
}

bool has_generator(const grid::Case& c, int bus, const std::string& id) {
  return std::ranges::any_of(c.generators,
                             [&](const grid::Generator& g) { return g.bus == bus && g.id == id; });
}

bool has_machine_record(const grid::Dynamics& dyn, int bus, const std::string& id) {
  return std::ranges::any_of(
      dyn.machines, [&](const grid::MachineDynamics& m) { return m.bus == bus && m.id == id; });
}

/// Every [[ibr]] record names a generator of the case, once, that has no
/// machine record.
void check_ibr_records(const grid::Case& c, const grid::Dynamics& dyn) {
  for (const auto& r : dyn.ibrs) {
    if (std::ranges::count_if(dyn.ibrs, [&](const grid::IbrDynamics& o) {
          return o.bus == r.bus && o.id == r.id;
        }) > 1) {
      throw NetlistError("ibr record " + gen_label(r.bus, r.id) + ": duplicated");
    }
    if (!has_generator(c, r.bus, r.id)) {
      throw NetlistError("ibr record " + gen_label(r.bus, r.id) +
                         ": no generator with this bus and id in the case");
    }
    if (has_machine_record(dyn, r.bus, r.id)) {
      throw NetlistError("ibr record " + gen_label(r.bus, r.id) +
                         ": the generator also has a machine record (one or the other)");
    }
  }
}

/// Every [[ibr_gfl]] record names a generator of the case, once, that has
/// no machine or [[ibr]] record. The EMT builder builds it
/// (devices::GflAvgStore); the RMS builder refuses it until its RMS form
/// exists (rms/system.cpp make_system).
void check_gfl_records(const grid::Case& c, const grid::Dynamics& dyn) {
  for (const auto& r : dyn.gfls) {
    if (std::ranges::count_if(dyn.gfls, [&](const grid::GflDynamics& o) {
          return o.bus == r.bus && o.id == r.id;
        }) > 1) {
      throw NetlistError(r.who() + ": duplicated");
    }
    if (!has_generator(c, r.bus, r.id)) {
      throw NetlistError(r.who() + ": no generator with this bus and id in the case");
    }
    if (has_machine_record(dyn, r.bus, r.id) ||
        std::ranges::any_of(
            dyn.ibrs, [&](const grid::IbrDynamics& o) { return o.bus == r.bus && o.id == r.id; })) {
      throw NetlistError(r.who() +
                         ": the generator also has a machine or an ibr record (one or the other)");
    }
  }
}

/// Every control record of `role` names a machine record.
template <class Rec>
void check_control_records(const grid::Dynamics& dyn, const std::vector<Rec>& recs,
                           std::string_view role) {
  for (const auto& r : recs) {
    if (!has_machine_record(dyn, r.bus, r.id)) {
      throw NetlistError(std::string(role) + " record " + gen_label(r.bus, r.id) +
                         ": no machine record with this bus and id");
    }
  }
}

/// Fills `slot` with the `role` record `value` of `gen`, once.
template <class T, class V>
void claim_control(std::optional<T>& slot, const V& value, std::string_view role,
                   const grid::Generator& gen) {
  if (slot) {
    throw NetlistError(std::string(role) + " record " + gen_label(gen.bus, gen.id) +
                       ": duplicated");
  }
  slot = value;
}

/// grid::branch_active() of every branch of `c`, in `Case::branches` order.
std::vector<bool> active_branches(const grid::Case& c) {
  std::vector<bool> active(c.branches.size(), false);
  for (std::size_t i = 0; i < c.branches.size(); ++i) {
    active.at(i) = grid::branch_active(c, c.branches.at(i));
  }
  return active;
}

}  // namespace

std::string branch_label(int from, int to, const std::string& id) {
  return std::to_string(from) + "-" + std::to_string(to) + "#" + id;
}

std::string gen_label(int bus, const std::string& id) {
  return "bus " + std::to_string(bus) + " id '" + id + "'";
}

std::string generator_name(int bus, const std::string& id) {
  return std::to_string(bus) + "_" + id;
}

bool load_is_built(const grid::Case& c, const Topology& topo, const grid::Load& load) {
  return load.in_service && topo.bus.at(c.bus_index(load.bus));
}

bool generator_is_built(const grid::Case& c, const Topology& topo, const grid::Generator& gen) {
  return gen.in_service && topo.bus.at(c.bus_index(gen.bus));
}

namespace {

/// Marks bus `number` of `c` as built in `t` unless it is isolated.
void attach_bus(const grid::Case& c, Topology& t, int number) {
  const std::size_t i = c.bus_index(number);
  if (c.buses.at(i).type != grid::BusType::Isolated) {
    t.bus.at(i) = true;
  }
}

}  // namespace

Topology built_topology(const grid::Case& c) {
  Topology t{.bus = std::vector<bool>(c.buses.size(), false), .branch = active_branches(c)};
  const auto attach = [&](int number) { attach_bus(c, t, number); };
  for (std::size_t i = 0; i < c.branches.size(); ++i) {
    if (t.branch.at(i)) {
      attach(c.branches.at(i).from);
      attach(c.branches.at(i).to);
    }
  }
  for (const grid::Load& l : c.loads) {
    if (l.in_service) {
      attach(l.bus);
    }
  }
  for (const grid::Generator& g : c.generators) {
    if (g.in_service) {
      attach(g.bus);
    }
  }
  for (const grid::Bus& b : c.buses) {
    if (b.gs != 0.0 || b.bs != 0.0) {
      attach(b.number);
    }
  }
  return t;
}

ResolvedEvents resolve_events(const grid::Case& c, const Topology& topo,
                              const std::vector<Event>& events, bool machines) {
  ResolvedEvents out;
  std::map<std::size_t, std::vector<Toggle>> toggles;
  for (std::size_t e = 0; e < events.size(); ++e) {
    const Event& ev = events.at(e);
    if (const auto* f = std::get_if<BusFault>(&ev)) {
      check_bus_fault(c, topo, *f);
      out.faults.emplace_back(e, *f);
    } else if (const auto* o = std::get_if<BranchOpen>(&ev)) {
      const std::size_t i = find_event_branch(c, topo, o->from, o->to, o->id, "branch_open");
      check_event_time(o->t, "branch_open " + branch_label(o->from, o->to, o->id));
      toggles[i].push_back({.t = o->t, .close = false});
    } else if (const auto* cl = std::get_if<BranchClose>(&ev)) {
      const std::size_t i = find_event_branch(c, topo, cl->from, cl->to, cl->id, "branch_close");
      check_event_time(cl->t, "branch_close " + branch_label(cl->from, cl->to, cl->id));
      toggles[i].push_back({.t = cl->t, .close = true});
    } else {
      const auto& g = std::get<GenTrip>(ev);
      if (!out.gen_trips.emplace(resolve_gen_trip(c, topo, g, machines), g.t).second) {
        throw NetlistError("gen_trip " + gen_label(g.bus, g.id) +
                           ": the generator already has a trip");
      }
    }
  }
  for (auto& [i, list] : toggles) {
    out.branch_toggles.emplace(i, breaker_toggle_times(c.branches.at(i), std::move(list)));
  }
  return out;
}

void resolve_relayed(const grid::Case& c, const Topology& topo,
                     const std::vector<RelayedGenerator>& relayed, bool machines,
                     ResolvedEvents& events) {
  for (const RelayedGenerator& r : relayed) {
    const std::string what = "relayed generator " + gen_label(r.bus, r.id);
    if (!machines) {
      throw NetlistError(what +
                         ": a relay trips a machine or an inverter model (build with "
                         "grid::Dynamics)");
    }
    const std::size_t gi = find_generator(c, topo, r.bus, r.id, what);
    if (events.gen_trips.contains(gi)) {
      throw NetlistError(what +
                         ": the generator also has a gen_trip (its breaker's scheduled toggle "
                         "would reclose a breaker the relay opened)");
    }
    if (!events.relayed.insert(gi).second) {
      throw NetlistError(what +
                         ": named twice (one relay per device, so a device trips at most "
                         "once)");
    }
  }
}

std::vector<std::string> relayed_device_names(const grid::Case& c, const ResolvedEvents& events) {
  std::vector<std::string> names;
  for (const std::size_t gi : events.relayed) {  // a std::set: ascending, the case order
    const grid::Generator& gen = c.generators.at(gi);
    names.push_back(generator_name(gen.bus, gen.id));
  }
  return names;
}

GenrouParams genrou_params(const grid::MachineDynamics& md, const grid::Generator& gen,
                           const grid::Bus& bus, double f_hz) {
  return GenrouParams{.mbase_mva = md.mbase.value_or(gen.mbase),
                      .vbase_kv = bus.base_kv,
                      .f_hz = f_hz,
                      .H = md.H,
                      .D = md.D,
                      .Ra = md.Ra,
                      .Xd = md.Xd,
                      .Xq = md.Xq,
                      .Xdp = md.Xdp,
                      .Xqp = md.Xqp,
                      .Xdpp = md.Xdpp,
                      .Xl = md.Xl,
                      .Td0p = md.Td0p,
                      .Td0pp = md.Td0pp,
                      .Tq0p = md.Tq0p,
                      .Tq0pp = md.Tq0pp,
                      .S10 = md.S10,
                      .S12 = md.S12};
}

control::WeccIbrParams wecc_ibr_params(const grid::IbrDynamics& rec, const grid::Generator& gen,
                                       const grid::Bus& bus, double f_hz) {
  return control::WeccIbrParams{.mbase_mva = rec.mbase.value_or(gen.mbase),
                                .vbase_kv = bus.base_kv,
                                .f_hz = f_hz,
                                .regc = rec.regc,
                                .reec = rec.reec,
                                .reec_d = rec.reec_d,
                                .repc = rec.repc,
                                .pll = rec.pll,
                                .tvm_s = rec.tvm.value_or(0.0)};
}

const grid::IbrDynamics* ibr_record(const grid::Dynamics& dyn, const grid::Generator& gen) {
  const auto it = std::ranges::find_if(
      dyn.ibrs, [&](const grid::IbrDynamics& r) { return r.bus == gen.bus && r.id == gen.id; });
  return it == dyn.ibrs.end() ? nullptr : &*it;
}

const grid::GflDynamics* gfl_record(const grid::Dynamics& dyn, const grid::Generator& gen) {
  const auto it = std::ranges::find_if(
      dyn.gfls, [&](const grid::GflDynamics& r) { return r.bus == gen.bus && r.id == gen.id; });
  return it == dyn.gfls.end() ? nullptr : &*it;
}

const grid::MachineDynamics& machine_record(const grid::Dynamics& dyn, const grid::Generator& gen) {
  const grid::MachineDynamics* found = nullptr;
  for (const auto& m : dyn.machines) {
    if (m.bus == gen.bus && m.id == gen.id) {
      if (found != nullptr) {
        throw NetlistError("machine record " + gen_label(gen.bus, gen.id) + ": duplicated");
      }
      found = &m;
    }
  }
  if (found == nullptr) {
    throw NetlistError("generator " + gen_label(gen.bus, gen.id) +
                       ": no machine record in the dynamics");
  }
  return *found;
}

void check_dynamics_against_case(const grid::Case& c, const grid::Dynamics& dyn) {
  for (const auto& m : dyn.machines) {
    if (!has_generator(c, m.bus, m.id)) {
      throw NetlistError("machine record " + gen_label(m.bus, m.id) +
                         ": no generator with this bus and id in the case");
    }
  }
  check_ibr_records(c, dyn);
  check_gfl_records(c, dyn);
  check_control_records(dyn, dyn.exciters, "exciter");
  check_control_records(dyn, dyn.governors, "governor");
  check_control_records(dyn, dyn.stabilisers, "stabiliser");
}

namespace {

/// check_build_inputs' sizes: `solution` sized to `c`'s buses, and to its
/// generators when there are dynamics.
void check_solution_sizes(const grid::Case& c, const pf::Solution& solution, bool dynamics,
                          const std::string& prefix) {
  if (solution.vm.size() != c.buses.size() || solution.va_rad.size() != c.buses.size()) {
    throw NetlistError(prefix +
                       "solution is not sized to solved_case (bus count/order must match)");
  }
  if (dynamics && (solution.p_gen.size() != c.generators.size() ||
                   solution.q_gen.size() != c.generators.size())) {
    throw NetlistError(prefix + "solution p_gen/q_gen are not sized to solved_case.generators");
  }
}

}  // namespace

void check_build_inputs(const grid::Case& c, const pf::Solution& solution,
                        const grid::Dynamics* dynamics, const Topology& topo, std::string_view who,
                        SharedBus shared) {
  const std::string prefix = std::string(who) + ": ";
  check_solution_sizes(c, solution, dynamics != nullptr, prefix);
  const bool may_share = shared == SharedBus::AllowWithDynamics && dynamics != nullptr;
  std::map<int, int> in_service_gens_at_bus;
  for (const grid::Generator& gen : c.generators) {
    if (generator_is_built(c, topo, gen)) {
      ++in_service_gens_at_bus[gen.bus];
    }
  }
  for (const auto& [bus, count] : in_service_gens_at_bus) {
    if (count > 1 && !may_share) {
      throw NetlistError(prefix + "bus " + std::to_string(bus) +
                         " has more than one in-service generator (not supported here: two "
                         "ideal sources on the same node pair leave the network singular, and "
                         "only the EMT builder with dynamics takes several units on one bus)");
    }
  }
  if (dynamics != nullptr) {
    check_dynamics_against_case(c, *dynamics);
  }
}

GeneratorControls controls_of(const grid::Dynamics& dyn, const grid::Generator& gen) {
  const auto mine = [&](const auto& r) { return r.bus == gen.bus && r.id == gen.id; };
  GeneratorControls out;
  for (const auto& r : dyn.exciters) {
    if (mine(r)) {
      claim_control(out.sexs, r.sexs, "exciter", gen);
    }
  }
  for (const auto& r : dyn.governors) {
    if (mine(r)) {
      claim_control(out.governor, r.params, "governor", gen);
    }
  }
  for (const auto& r : dyn.stabilisers) {
    if (mine(r)) {
      claim_control(out.ieeest, r.ieeest, "stabiliser", gen);
    }
  }
  return out;
}

std::string load_name(int bus, const std::string& id) {
  return std::to_string(bus) + ".load#" + id;
}

namespace {

/// ZIP split of one load component (P or Q) at 1 pu: total and fractions.
struct ZipSplit {
  double total, z, i, p;
};

/// Components whose sum is within this fraction of their size cancel at
/// 1 pu to rounding and have no meaningful split.
constexpr double kZipCancelRelTol = 1e-9;

ZipSplit zip_split(double p, double ip, double yp, const std::string& what) {
  const double total = p + ip + yp;
  const double size = std::abs(p) + std::abs(ip) + std::abs(yp);
  if (size == 0.0) {
    return {.total = 0.0, .z = 0.0, .i = 0.0, .p = 1.0};
  }
  if (std::abs(total) <= kZipCancelRelTol * size) {
    throw NetlistError(what + ": ZIP components are nonzero but sum to 0 at 1 pu (no split)");
  }
  return {.total = total, .z = yp / total, .i = ip / total, .p = p / total};
}

}  // namespace

ZipLoadParams zip_load_params(const grid::Load& load, const grid::Bus& bus, double base_mva,
                              double f_hz, double v0_pu) {
  const std::string what = "load " + std::to_string(load.bus) + "/" + load.id;
  if (v0_pu <= kZipBreakPu) {
    // The power flow's load record is the ZIP law at V0 only above
    // the break; at or below it the device would draw S(V0) (V0 / v_break)^2
    // of the break's value and start off the power flow in both fidelities.
    throw NetlistError(std::format(
        "{}: the solved voltage V0 = {} pu is at or below the ZIP break kZipBreakPu = {} pu; the "
        "load could not start at the power flow",
        what, v0_pu, kZipBreakPu));
  }
  const ZipSplit ps = zip_split(load.p, load.ip, load.yp, what);
  const ZipSplit qs = zip_split(load.q, load.iq, load.yq, what);
  return ZipLoadParams{.base_mva = base_mva,
                       .vbase_kv = bus.base_kv,
                       .f_hz = f_hz,
                       .p0_pu = ps.total,
                       .q0_pu = qs.total,
                       .pz = ps.z,
                       .pi = ps.i,
                       .pp = ps.p,
                       .qz = qs.z,
                       .qi = qs.i,
                       .qp = qs.p,
                       .v_break = kZipBreakPu,
                       .v_pf_pu = v0_pu};
}

Complex load_power_at(const grid::Load& load, double v0_pu) {
  const double p0 = load.p + (load.ip * v0_pu) + (load.yp * v0_pu * v0_pu);
  const double q0 = load.q + (load.iq * v0_pu) + (load.yq * v0_pu * v0_pu);
  return Complex{p0, q0};
}

Complex load_admittance_pu(const grid::Load& load, double v0_pu) {
  return std::conj(load_power_at(load, v0_pu)) / (v0_pu * v0_pu);
}

void require_passive_load(const grid::Load& load, double v0_pu) {
  const double p0 = load_power_at(load, v0_pu).real();
  if (p0 < 0.0) {
    throw NetlistError("load " + std::to_string(load.bus) + "/" + load.id +
                       ": negative real power (P = " + std::to_string(p0) +
                       " pu) cannot be represented as a constant impedance; use loads_as_zip");
  }
}

}  // namespace dommel::build::detail
