#include "model/ModelFactory.h"

#include "model/analytic/AnalyticModel.h"
#include "model/generalff/GeneralFFModel.h"
#include "model/molecular_pes/PeroxideReference.h"
#include "model/molecular_pes/SmallMoleculeModel.h"
#include "model/pair/LennardJonesModel.h"
#include "model/pair/LiquidNeModel.h"
#include "model/pair/SilveraGoldmanModel.h"
#include "model/water/FlexibleWaterModel.h"

#if PSIPIMD_ENABLE_PACE
#include "model/pace/PaceModel.h"
#endif

namespace psiqmd::pimd {

namespace {
[[maybe_unused, noreturn]] void disabled(const std::string& type, const char* option) {
    throw std::invalid_argument("model.type " + type + " requires a build with -DPSIPIMD_ENABLE_" + option + "=ON");
}
}  // namespace

std::unique_ptr<AbstractModel> create_model(const input::Json& section) {
    const auto type = input::name(section.at("type"), "model.type");
    if (type == "md1d" || type == "oho" || type == "cosine") { return create_analytic_model(section); }
    if (type == "liquidne") { return std::make_unique<LiquidNeModel>(section); }
    if (type == "lj") { return std::make_unique<LennardJonesModel>(section); }
    if (type == "sg") { return std::make_unique<SilveraGoldmanModel>(section); }
    if (type == "h2o2_kch") {
        input::fields(section, "model", {"type"});
        return std::make_unique<PeroxideReference>();
    }
    if (type == "spcfw_intramolecular" || type == "water_spcfw" || type == "water_qtip4pf") {
        return std::make_unique<FlexibleWaterModel>(section);
    }
    if (type == "generalff") { return std::make_unique<GeneralFFModel>(section); }
    if (type == "smallmol") {
        input::fields(section, "model", {"type", "species"});
        return std::make_unique<SmallMoleculeModel>(parse_species(input::name(section.at("species"), "model.species")));
    }
    if (type == "pace" || type == "water_pace") {
#if PSIPIMD_ENABLE_PACE
        return std::make_unique<PaceModel>(section);
#else
        disabled(type, "PACE");
#endif
    }
    throw std::invalid_argument("unsupported model.type " + type);
}

System read_model_system(const input::Json& section, const AbstractModel& model) {
    auto system = model.default_system();
    if (section.contains("reader")) {
        input::fields(section, "system", {"reader", "isotopes"});
        if (system.physical_mass.empty() || section.at("reader") != model.parameters().at("type")) {
            throw std::invalid_argument("unsupported system.reader for selected model.type");
        }
        if (section.contains("isotopes")) {
            if (system.atom_types.empty()) {
                throw std::invalid_argument("system.isotopes requires model atom labels");
            }
            system = input::isotope_system(std::move(system), section.at("isotopes"));
        }
    } else {
        // Check fixed dimensions before expanding isotope masses by the requested dimension.
        if (section.contains("isotopes") && !system.atom_types.empty() &&
            (section.at("dimension") != system.dimension ||
             section.at("isotopes").size() != system.atom_types.size())) {
            throw std::invalid_argument("system.dimension or system.isotopes count differs from the model");
        }
        auto explicit_system = input::read_system(section);
        // Preserve molecular identity for file import even with bare Cartesian masses.
        if (explicit_system.atom_types.empty()) { explicit_system.atom_types = std::move(system.atom_types); }
        system = std::move(explicit_system);
    }
    model.validate_system(system);
    return system;
}

}  // namespace psiqmd::pimd
