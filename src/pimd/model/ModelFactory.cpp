#include "model/ModelFactory.h"

#include "model/analytic/AnalyticModel.h"
#include "model/generalff/GeneralFFModel.h"
#include "model/molecular_pes/SmallMoleculeModel.h"
#include "model/pair/LennardJonesModel.h"
#include "model/pair/LiquidNeModel.h"
#include "model/pair/SilveraGoldmanModel.h"
#include "model/water/FlexibleWaterModel.h"
#if PSIPIMD_ENABLE_MBX
#include "model/mbx/MbxModel.h"
#endif
#if PSIPIMD_ENABLE_PACE
#include "model/pace/PaceModel.h"
#endif
#if PSIPIMD_ENABLE_PYTHON || PSIPIMD_ENABLE_PYOPENMM
#include "model/python/PythonModel.h"
#endif
#if PSIPIMD_ENABLE_QM
#include "model/qm/QmModel.h"
#endif

namespace psiqmd::pimd {

namespace {
[[maybe_unused, noreturn]] void disabled(const std::string& type, const char* option) {
    throw std::invalid_argument("model.type " + type + " requires a build with -DPSIPIMD_ENABLE_" + option + "=ON");
}
}  // namespace

std::unique_ptr<AbstractModel> create_model(const input::Json& section, const ModelContext& context) {
    const auto type = input::name(section.at("type"), "model.type");
    if (type == "md1d" || type == "oho" || type == "cosine") { return create_analytic_model(section); }
    if (type == "liquidne") { return std::make_unique<LiquidNeModel>(section); }
    if (type == "lj") { return std::make_unique<LennardJonesModel>(section); }
    if (type == "sg") { return std::make_unique<SilveraGoldmanModel>(section); }
    if (type == "water_spcfw" || type == "water_qtip4pf") {
        return std::make_unique<FlexibleWaterModel>(section);
    }
    if (type == "generalff") { return std::make_unique<GeneralFFModel>(section); }
    if (type == "smallmol") {
        input::fields(section, "model", {"type", "species"});
        return std::make_unique<SmallMoleculeModel>(parse_species(input::name(section.at("species"), "model.species")));
    }
    if (type == "mbx") {
#if PSIPIMD_ENABLE_MBX
        return std::make_unique<MbxModel>(section);
#else
        disabled(type, "MBX");
#endif
    }
    if (type == "pace" || type == "water_pace") {
#if PSIPIMD_ENABLE_PACE
        return std::make_unique<PaceModel>(section);
#else
        disabled(type, "PACE");
#endif
    }
    if (type == "BOpyff" || type == "NPTpyff") {
#if PSIPIMD_ENABLE_PYTHON
        return create_python_model(section);
#else
        disabled(type, "PYTHON");
#endif
    }
    if (type == "pyopenmm") {
#if PSIPIMD_ENABLE_PYOPENMM
        return create_python_model(section);
#else
        disabled(type, "PYOPENMM");
#endif
    }
    if (type == "on-the-fly-QM") {
#if PSIPIMD_ENABLE_QM
        return std::make_unique<QmModel>(section, context);
#else
        disabled(type, "QM");
#endif
    }
    throw std::invalid_argument("unsupported model.type " + type);
}

System read_model_system(const input::Json& section, const AbstractModel& model) {
    if (section.contains("reader") && section.at("reader") != model.parameters().at("type")) {
        throw std::invalid_argument("unsupported system.reader for selected model.type");
    }
    auto system = input::read_system(section, model.default_system());
    model.validate_system(system);
    return system;
}

}  // namespace psiqmd::pimd
