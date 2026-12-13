#include "model/registry.h"

#include "model/molecular_pes/input.h"

namespace psiqmd::pimd {

const ModelRegistry& registered_models() {
    static const ModelRegistry models{
        {"smallmol", read_smallmol}
    };
    return models;
}

ModelDefinition read_model(const input::Json& section, const ModelRegistry& models) {
    const auto type = input::name(section.at("type"), "model.type");
    const auto it   = models.find(type);
    if (it == models.end() || !it->second) { throw std::invalid_argument("unsupported model.type " + type); }
    auto result = it->second(section);
    if (!result.make_potential || result.parameters.at("type") != type) {
        throw std::invalid_argument("invalid model binding for " + type);
    }
    return result;
}

ModelDefinition read_model_definition(const input::Json& section) {
    const auto type = input::name(section.at("type"), "model.type");
    if (registered_models().count(type)) { return read_model(section); }
    input::fields(section, "model", {"type", "parameters"});
    const auto parameters = section.value("parameters", input::Json::object());
    if (!parameters.is_object()) { throw std::invalid_argument("model.parameters must be an object"); }
    std::map<std::string, Real> values;
    for (const auto& [key, value] : parameters.items()) {
        values.emplace(key, input::number(value, "model.parameters"));
    }
    ModelDefinition model{};
    model.parameters = {
        {"type",       type  },
        {"parameters", values}
    };
    return model;
}

System read_model_system(const input::Json& section, const ModelDefinition& model) {
    if (!section.contains("reader")) {
        if (!section.contains("isotopes") || !model.default_system) { return input::read_system(section); }
        // Check the fixed molecular layout before expanding masses by the supplied dimension.
        const auto expected = model.default_system();
        if (section.at("dimension") != expected.dimension ||
            section.at("isotopes").size() != expected.atom_types.size()) {
            throw std::invalid_argument("system.dimension or system.isotopes count differs from the model");
        }
        auto system = input::read_system(section);
        if (system.atom_types != expected.atom_types) {
            throw std::invalid_argument("system.isotopes must follow the model atom order");
        }
        return system;
    }
    input::fields(section, "system", {"reader", "isotopes"});
    if (!model.default_system || section.at("reader") != model.parameters.at("type")) {
        throw std::invalid_argument("unsupported system.reader for selected model.type");
    }
    auto system = model.default_system();
    system.validate();
    if (section.contains("isotopes")) {
        if (system.atom_types.empty()) { throw std::invalid_argument("system.isotopes requires model atom labels"); }
        return input::isotope_system(std::move(system), section.at("isotopes"));
    }
    return system;
}

}  // namespace psiqmd::pimd
