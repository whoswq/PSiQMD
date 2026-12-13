// Cartesian interfaces and initial geometries from opendf d26e2b6e, smallmol_models.cpp.
#include "core/math/constants.h"
#include "model/molecular_pes/smallmol.h"

namespace psiqmd::pimd {
namespace {

const char* atom_order(Species species) {
    switch (species) {
        case Species::h2o:
            return "HOH";
        case Species::h2o2:
            return "HOOH";
        case Species::ch2o:
            return "OCHH";
        case Species::ch4:
            return "CHHHH";
        case Species::nh3:
            return "NHHH";
        case Species::h5o2:
            return "OOHHHHH";
    }
    throw std::invalid_argument("unknown smallmol species");
}

Real mass(char atom) {
    switch (atom) {
        case 'H':
            return units::mass_h;
        case 'C':
            return units::mass_c;
        case 'N':
            return units::mass_n;
        case 'O':
            return units::mass_o;
    }
    throw std::logic_error("missing isotopic mass");
}

}  // namespace

System molecular_system(Species species) {
    System system{3, {}, {}, {}};
    for (char element : std::string(atom_order(species))) {
        system.atom_types.emplace_back(1, element);
        system.physical_mass.insert(system.physical_mass.end(), 3, mass(element));
    }
    return system;
}

Array reference_position(Species species) {
    switch (species) {
        case Species::h2o:
            return {1.6774683, -0.04038825, 0.0, -0.1297673, 0.06031243, 0.0, -0.48502213, 1.83515775, 0.0};
        case Species::h2o2: {
            Array position = {0.94675,   -0.0589902, 0.946786,  0.0210381,  0.0912028, 0.724262,
                              0.0912028, 0.0210381,  -0.724262, -0.0589902, 0.94675,   -0.946786};
            for (Real& x : position) { x /= units::au_2_ang; }
            return position;
        }
        case Species::nh3:
            return {-1.06177934e-04, 2.15768028e-02,  3.42533991e-01,  -2.15976276e-05,
                    1.79771702e+00,  -3.57864892e-01, -1.53189171e+00, -8.55617458e-01,
                    -3.85068918e-01, 1.53201949e+00,  -8.55508442e-01, -3.84475250e-01};
        case Species::ch2o:
            return {-1.13630895, 0.0,        0.0, 1.13829676, 0.0,         0.0,
                    2.23597444,  1.77170056, 0.0, 2.23597444, -1.77170056, 0.0};
        case Species::ch4:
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
        case Species::h5o2:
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
