// Cartesian interfaces and initial geometries from opendf d26e2b6e, smallmol_models.cpp.
#include "model/molecular_pes/MolecularSpecies.h"

#include <iterator>
#include <string_view>

#include "core/math/constants.h"
#include "core/math/element.h"

namespace psiqmd::pimd {

namespace {

constexpr const char* species_names[] = {"#h2o", "#h2o2", "#ch2o", "#ch4", "#nh3", "#h5o2"};

const char* atom_order(MolecularSpecies species) {
    switch (species) {
        case MolecularSpecies::h2o:
            return "HOH";
        case MolecularSpecies::h2o2:
            return "HOOH";
        case MolecularSpecies::ch2o:
            return "OCHH";
        case MolecularSpecies::ch4:
            return "CHHHH";
        case MolecularSpecies::nh3:
            return "NHHH";
        case MolecularSpecies::h5o2:
            return "OOHHHHH";
    }
    throw std::invalid_argument("unknown smallmol species");
}

}  // namespace

MolecularSpecies parse_species(const std::string& name) {
    for (std::size_t i = 0; i < std::size(species_names); ++i) {
        if (name == species_names[i]) { return static_cast<MolecularSpecies>(i); }
    }
    throw std::invalid_argument("unknown model.species " + name);
}

const char* species_name(MolecularSpecies species) {
    const auto index = static_cast<std::size_t>(species);
    if (index >= std::size(species_names)) { throw std::invalid_argument("unknown smallmol species"); }
    return species_names[index];
}

System molecular_system(MolecularSpecies species) {
    System system{3, {}, {}, {}};
    for (char symbol : std::string_view(atom_order(species))) {
        system.atom_types.emplace_back(1, symbol);
        const auto& atom = element(system.atom_types.back());
        system.physical_mass.insert(system.physical_mass.end(), 3, atom.default_mass_amu / units::au_2_amu);
    }
    return system;
}

Array reference_position(MolecularSpecies species) {
    switch (species) {
        case MolecularSpecies::h2o:
            return {1.6774683, -0.04038825, 0.0, -0.1297673, 0.06031243, 0.0, -0.48502213, 1.83515775, 0.0};
        case MolecularSpecies::h2o2: {
            Array position = {0.94675,   -0.0589902, 0.946786,  0.0210381,  0.0912028, 0.724262,
                              0.0912028, 0.0210381,  -0.724262, -0.0589902, 0.94675,   -0.946786};
            for (Real& x : position) { x /= units::au_2_ang; }
            return position;
        }
        case MolecularSpecies::nh3:
            return {-1.06177934e-04, 2.15768028e-02,  3.42533991e-01,  -2.15976276e-05,
                    1.79771702e+00,  -3.57864892e-01, -1.53189171e+00, -8.55617458e-01,
                    -3.85068918e-01, 1.53201949e+00,  -8.55508442e-01, -3.84475250e-01};
        case MolecularSpecies::ch2o:
            return {-1.13630895, 0.0,        0.0, 1.13829676, 0.0,         0.0,
                    2.23597444,  1.77170056, 0.0, 2.23597444, -1.77170056, 0.0};
        case MolecularSpecies::ch4:
            return {-1.97820724e-01,
                    0.0,
                    -1.03255617e-01,
                    -1.25110901e+00,
                    -1.68027626e+00,
                    -6.53035889e-01,
                    -1.25110901e+00,
                    1.68027626e+00,
                    -6.53035889e-01,
                    1.63296975e+00,
                    0.0,
                    -1.04304872e+00,
                    7.79592332e-02,
                    0.0,
                    1.93609483e+00};
        case MolecularSpecies::h5o2:
            return {2.2548680538959380,  0.0000000000000000,   0.0000000000000000, -2.2548680538959380,
                    0.0000000000000000,  0.0000000000000000,   0.0000000000000000, 0.0000000000000000,
                    0.12351034517818760, -3.0131947209202410,  1.4891837888367800, -0.74659800201376350,
                    -3.2015875646455780, -0.45448107994667310, 1.4981363721348660, 3.0131947209202410,
                    -1.4891837888367800, -0.74659800201376350, 3.2015875646455780, 0.45448107994667310,
                    1.4981363721348660};
    }
    throw std::invalid_argument("unknown smallmol species");
}

}  // namespace psiqmd::pimd
