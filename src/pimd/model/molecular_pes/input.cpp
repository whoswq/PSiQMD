#include "model/molecular_pes/input.h"

#include "model/molecular_pes/smallmol.h"

namespace psiqmd::pimd {

ModelDefinition read_smallmol(const input::Json& section) {
    static const std::map<std::string, Species> molecules{
        {"#h2o",  Species::h2o },
        {"#h2o2", Species::h2o2},
        {"#ch2o", Species::ch2o},
        {"#ch4",  Species::ch4 },
        {"#nh3",  Species::nh3 },
        {"#h5o2", Species::h5o2}
    };

    input::fields(section, "model", {"type", "species"});
    const auto key   = input::name(section.at("species"), "model.species");
    const auto found = molecules.find(key);
    if (found == molecules.end()) { throw std::invalid_argument("unknown model.species " + key); }
    const auto species = found->second;
    return {
        section, [species](const System& system) { return smallmol(species, system); },
        [species] { return molecular_system(species); }, [species] { return reference_position(species); },
        [key](const input::Json& source) { return source.at("type") == "smallmol" && source.at("species") == key; }};
}

}  // namespace psiqmd::pimd
