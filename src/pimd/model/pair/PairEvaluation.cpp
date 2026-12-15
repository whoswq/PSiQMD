#include "PairEvaluation.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "LennardJonesModel.h"
#include "LiquidNeModel.h"
#include "SilveraGoldmanModel.h"

namespace psiqmd::pimd::pair {

PeriodicCell Parameters::geometry(ConstView h) const {
    if (h.size() != 9) { throw std::invalid_argument("pair model requires a 3x3 cell"); }
    PeriodicCell box(matrix3::from_view(h));
    if (box.shortest_vector() <= 2 * cutoff) {
        throw std::invalid_argument("pair model shortest lattice vector must exceed twice r_cutoff");
    }
    return box;
}

void Parameters::validate_layout(const EvaluationLayout& layout) const {
    if (layout.dimension != 3 || layout.ndof != 3u * count || !layout.has_cell) {
        throw std::invalid_argument("pair model requires natom Cartesian triples and a periodic cell");
    }
}

void Parameters::validate_system(const System& system) const {
    system.validate();
    validate_layout({system.ndof(), system.dimension, true, {}});
    if (!symbol.empty() && !std::all_of(system.atom_types.begin(), system.atom_types.end(),
                                        [this](const std::string& value) { return value == symbol; })) {
        throw std::invalid_argument("pair model element labels differ from " + symbol);
    }
    if (!system.bonds.empty() ||
        !std::all_of(system.physical_mass.begin(), system.physical_mass.end(), [this](Real m) { return m == mass; })) {
        throw std::invalid_argument("pair model requires unbonded sites with the specified model.mass");
    }
}

namespace {
template <class Kernel>
struct SingleSpecies {
    static constexpr bool skip_coincident = Kernel::skip_coincident;
    const Kernel&         radial;
    RadialValue           operator()(Real r2, int, int) const { return radial(r2); }
};
}  // namespace

template <class Kernel>
void PairEvaluation::evaluate(const Kernel& kernel, const Parameters& params, ConfigurationView configuration,
                              ModelResult result) {
    const auto positions = configuration.position;
    params.validate_layout({positions.size(), 3, !configuration.cell.empty(), {}});
    const auto box    = params.geometry(configuration.cell);
    const auto virial = result.virial;
    if (!result.hessian.empty() || !result.cell_derivative.empty() ||
        (!result.gradient.empty() && result.gradient.size() != positions.size()) ||
        (!virial.empty() && virial.size() != 9)) {
        throw std::invalid_argument("pair model supports only energy, Cartesian gradient and affine virial");
    }

    std::fill(virial.begin(), virial.end(), 0);
    const Real tail   = params.tail.energy / box.volume();
    const Real energy = tail + workspaces_[configuration.cache_index].evaluate(SingleSpecies<Kernel>{kernel}, box,
                                                                               params.cutoff, params.skin, positions,
                                                                               result.gradient, virial, pair_scratch_);
    if (!virial.empty()) {
        // The piston applies the separate mechanical cutoff correction.
        for (int i : {0, 4, 8}) { virial[i] -= tail; }
        for (Real value : virial) {
            if (!std::isfinite(value)) { throw std::domain_error("nonfinite pair virial"); }
        }
    }
    if (!std::isfinite(energy)) { throw std::domain_error("nonfinite pair energy"); }
    result.energy = energy;
}

template void PairEvaluation::evaluate(const LiquidNe&, const Parameters&, ConfigurationView, ModelResult);
template void PairEvaluation::evaluate(const LennardJones&, const Parameters&, ConfigurationView, ModelResult);
template void PairEvaluation::evaluate(const SilveraGoldman&, const Parameters&, ConfigurationView, ModelResult);

}  // namespace psiqmd::pimd::pair
