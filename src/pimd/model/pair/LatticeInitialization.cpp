#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "LennardJonesModel.h"
#include "SilveraGoldmanModel.h"

namespace psiqmd::pimd::pair {

void Parameters::read_sites(const input::Json& section, Real default_mass) {
    count = input::count(section.at("natom"), "model.natom");
    mass  = default_mass;
    if (count > std::numeric_limits<int>::max() / NeighborList::kClusterSize) {
        throw std::invalid_argument("model.natom exceeds neighbor index range");
    }
    if (section.contains("mass")) {
        mass = input::quantity(section.at("mass"), "model.mass", units::Quantity::mass);
    } else if (mass == 0) {
        throw std::invalid_argument("lj requires model.mass");
    }
}

void Parameters::prepare(const input::Json& section, Real default_skin) {
    const auto buffer = section.value("neighbor_skin", input::Json(default_skin));
    skin              = buffer == 0 ? 0 : input::quantity(buffer, "model.neighbor_skin", units::Quantity::length);
    const Real radius = cutoff + skin;
    if (!(cutoff * cutoff > 0 && std::isfinite(radius * radius) && std::isfinite(tail.energy) &&
          std::isfinite(tail.pressure))) {
        throw std::invalid_argument("unrepresentable pair radius or tail coefficient");
    }
    metadata = {
        {"type", section.at("type")},
        {"natom", count},
        {"mass", mass},
        {"r_cutoff", cutoff},
        {"neighbor_skin", skin},
        {"tail_correction", section.value("tail_correction", true)}
    };

    if (section.contains("density") == section.contains("cell")) {
        throw std::invalid_argument("specify exactly one of model.density and model.cell");
    }
    if (section.contains("density")) {
        const Real density  = input::quantity(section.at("density"), "model.density", units::Quantity::density);
        const Real edge     = std::cbrt(count * mass / density);
        cell                = {edge, 0, 0, 0, edge, 0, 0, 0, edge};
        metadata["density"] = density;
    } else {
        cell             = input::quantity_array(section.at("cell"), "model.cell", units::Quantity::length);
        metadata["cell"] = cell;
    }
    geometry(cell);
}

Array LennardJones::lattice(int count, const Matrix3& cell) {
    // Preserve the original one-based site numbering, including perfect cubes.
    const int  side = static_cast<int>(std::pow(static_cast<Real>(count), 1. / 3.)) + 1;
    const Real step = 1. / side;
    Array      positions(3 * count);
    for (int i = 1; i <= count; ++i) {
        const Vector3 s{(i / (side * side)) * step, ((i / side) % side) * step, (i % side) * step};
        const auto    r = matrix3::transform(cell, s);
        std::copy(r.begin(), r.end(), positions.begin() + 3 * (i - 1));
    }
    return positions;
}

Array SilveraGoldman::lattice(int count, const Matrix3& cell) {
    // Minimize vacant sites, then the spread of side counts. Retain the
    // original lexicographic tie break for noncubic particle counts.
    const int          limit = static_cast<int>(std::ceil(std::cbrt(static_cast<Real>(count))));
    std::array<int, 3> shape{limit, limit, limit};
    int                volume = limit * limit * limit;
    int                span   = 0;
    for (int x = 1; x <= limit; ++x) {
        for (int y = 1; y <= limit; ++y) {
            const int z = (count - 1) / (x * y) + 1;
            if (z > limit) { continue; }
            const int sites  = x * y * z;
            const int spread = std::max({x, y, z}) - std::min({x, y, z});
            if (sites < volume || (sites == volume && spread < span)) {
                shape  = {x, y, z};
                volume = sites;
                span   = spread;
            }
        }
    }

    Array positions(3 * count);
    for (int i = 0; i < count; ++i) {
        const int     column = i / shape[2];
        const Vector3 s{(column / shape[1] + .5) / shape[0], (column % shape[1] + .5) / shape[1],
                        (i % shape[2] + .5) / shape[2]};
        const auto    r = matrix3::transform(cell, s);
        std::copy(r.begin(), r.end(), positions.begin() + 3 * i);
    }
    return positions;
}

}  // namespace psiqmd::pimd::pair
