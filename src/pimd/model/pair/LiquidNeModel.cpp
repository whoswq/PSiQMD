#include "LiquidNeModel.h"

#include <stdexcept>

#include "core/math/element.h"

namespace psiqmd::pimd::pair {

LiquidNe::LiquidNe(const input::Json& section, Parameters& params) {
    input::fields(section, "model", {"type", "natom", "neighbor_skin"});
    params.count = input::count(section.value("natom", input::Json(216u)), "model.natom");
    if (params.count != 216) { throw std::invalid_argument("liquidne requires natom = 216"); }
    params.symbol = "Ne";
    params.mass   = element("Ne").default_mass_amu / units::au_2_amu;

    // The original reference cell uses a different nominal mass from the
    // dynamical mass. Only the former enters the density-to-volume conversion.
    constexpr Real mass         = 3.349339e-26;  // kg
    constexpr Real density      = 1.224e3;       // kg/m^3
    constexpr Real length       = 2.83834e-10;   // m
    const Real     edge         = std::pow(mass / density * params.count, 1. / 3.) / units::au_2_m;
    params.cutoff               = (2.5 * length / fit_bohr) / scale;
    auto settings               = section;
    settings["cell"]            = {edge, 0, 0, 0, edge, 0, 0, 0, edge};
    settings["tail_correction"] = false;
    // Keep the next shell of the reference lattice outside the neighbor buffer.
    params.prepare(settings, .4);
}

Array LiquidNe::lattice(int count, const Matrix3& cell) {
    const Real spacing = cell[0] / 6;
    Array      positions(3 * count);
    for (int i = 0; i < count; ++i) {
        positions[3 * i]     = (i % 6) * spacing;
        positions[3 * i + 1] = ((i / 6) % 6) * spacing;
        positions[3 * i + 2] = (i / 36) * spacing;
    }
    return positions;
}

}  // namespace psiqmd::pimd::pair
