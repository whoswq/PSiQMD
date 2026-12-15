#include "SilveraGoldmanModel.h"

namespace psiqmd::pimd::pair {

SilveraGoldman::SilveraGoldman(const input::Json& section, Parameters& params) {
    params.read_sites(section, default_mass);
    input::fields(section, "model", {"type", "natom", "mass", "cell", "density", "neighbor_skin", "tail_correction"});
    params.cutoff = 16;
    if (section.value("tail_correction", true)) {
        const Real rc          = params.cutoff;
        const Real n           = params.count;
        const Real coefficient = -units::two_pi * n * n * c6 / (3 * rc * rc * rc);
        params.tail            = {coefficient, coefficient};
    }
    params.prepare(section, 1);
    params.metadata["damping_radius"] = damping_radius;
}

}  // namespace psiqmd::pimd::pair
