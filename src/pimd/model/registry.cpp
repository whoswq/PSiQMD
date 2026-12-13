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
    if (!section.contains("reader")) { return input::read_system(section); }
    input::fields(section, "system", {"reader"});
    if (!model.default_system || section.at("reader") != model.parameters.at("type")) {
        throw std::invalid_argument("unsupported system.reader for selected model.type");
    }
    auto system = model.default_system();
    system.validate();
    return system;
}

}  // namespace psiqmd::pimd
