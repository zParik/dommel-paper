#include "emt/device.hpp"

#include "dommel/netlist.hpp"

#include "devices/external_io.hpp"
#include "devices/genrou.hpp"
#include "devices/gfl_avg.hpp"
#include "devices/wecc_ibr.hpp"
#include "devices/zip_load.hpp"
#include "util/enum_names.hpp"

#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace dommel::emt::detail {

std::optional<std::string> DeviceStore::loop_refusal(LoopUse use) const {
  const std::string noun(device_noun());
  switch (use) {
    case LoopUse::Stamp:
      return "the damper certificate has no loop "
             "model of a " +
             noun + "; it cannot share a network with an inverter's explicit damper";
    case LoopUse::States:
      return "the refinement's sizing has no loop model of a " + noun;
    case LoopUse::Poles:
      return "the refinement's sizing has no loop poles of a " + noun;
  }
  util::unreachable_enum("DeviceStore::loop_refusal", "LoopUse");
}

LoopModel* loop_model_for(DeviceStore& store, LoopUse use) {
  if (LoopModel* model = store.loop_model()) {
    return model;
  }
  if (const std::optional<std::string> refusal = store.loop_refusal(use)) {
    throw NetlistError(*refusal);
  }
  return nullptr;
}

std::vector<std::unique_ptr<DeviceStore>> make_device_stores(const Netlist& net, double h) {
  // One entry per device kind with Netlist records.
  std::vector<std::unique_ptr<DeviceStore>> stores;
  if (auto genrou = devices::make_genrou_store(net, h)) {
    stores.push_back(std::move(genrou));
  }
  if (auto zip_load = devices::make_zip_load_store(net, h)) {
    stores.push_back(std::move(zip_load));
  }
  if (auto ibr = devices::make_wecc_ibr_store(net)) {
    stores.push_back(std::move(ibr));
  }
  if (auto gfl = devices::make_gfl_avg_store(net, h)) {
    stores.push_back(std::move(gfl));
  }
  // Last in solve order: its update() reads what the other stores' update()
  // wrote, and its inject() sets machine inputs after GENROU's inject().
  if (auto external = devices::make_external_io_store(net, stores)) {
    stores.push_back(std::move(external));
  }
  return stores;
}

}  // namespace dommel::emt::detail
