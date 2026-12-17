#include "core/state/System.h"

#include <cmath>

namespace psiqmd::pimd {

void System::validate() const {
    if (!dimension || !ndof() || ndof() % dimension) {
        throw std::invalid_argument("system.physical_mass requires a positive multiple of system.dimension entries");
    }
    for (Real mass : physical_mass) {
        if (!(std::isfinite(mass) && mass > 0)) {
            throw std::invalid_argument("system.physical_mass must be finite and positive");
        }
    }
    const auto atoms = ndof() / dimension;
    if (!atom_types.empty() && atom_types.size() != atoms) {
        throw std::invalid_argument("system.atom_types requires one label per atom");
    }
    if (!atomic_numbers.empty() && atomic_numbers.size() != atoms) {
        throw std::invalid_argument("topology atomic_numbers requires one entry per atom");
    }
    for (const auto& type : atom_types) {
        if (type.empty()) { throw std::invalid_argument("empty system.atom_types label"); }
    }
    for (const auto& [first, second] : bonds) {
        if (first >= atoms || second >= atoms || first == second) {
            throw std::invalid_argument("system.bonds requires pairs of distinct atom indices in range");
        }
    }
}

void InitialConfiguration::validate(const System& system, std::size_t configurations) const {
    system.validate();
    const auto count = checked_product(configurations, system.ndof());
    if (!count || position.size() != count || (!momentum.empty() && momentum.size() != count)) {
        throw std::invalid_argument("initial position and optional momentum must have shape [configurations,D]");
    }
    if (!cell.empty() && cell.size() != checked_product(system.dimension, system.dimension)) {
        throw std::invalid_argument("initial cell must have shape [d,d]");
    }
    for (const Array* field : {&position, &momentum, &cell}) {
        for (Real value : *field) {
            if (!std::isfinite(value)) { throw std::invalid_argument("nonfinite initial configuration"); }
        }
    }
}

}  // namespace psiqmd::pimd
