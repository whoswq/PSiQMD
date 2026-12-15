#include "WaterElectrostatics.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <string>

#include "WaterGeometry.h"
#include "model/electrostatics/Grid.h"
#include "model/electrostatics/coulomb_pair.h"
#include "model/pair/LennardJones.h"

namespace psiqmd::pimd::water {
namespace {
namespace es = electrostatics;
using input::Json;

int option(const Json& section, const char* key, int fallback) {
    if (!section.contains(key)) { return fallback; }
    const auto& n = section.at(key);
    if (!n.is_number_integer() || n < 0 || n.get<std::uint64_t>() > std::numeric_limits<int>::max()) {
        throw std::invalid_argument(std::string(key) + " requires a nonnegative int");
    }
    return n.get<int>();
}

es::PmeConfig mesh(const Parameters& p, ConstView cell, Json& metadata) {
    const int order   = option(metadata, "helpme_spline_order", 5);
    const int threads = option(metadata, "helpme_threads", 1);
    if (order < 3 || order > std::numeric_limits<int>::max() / 2 ||
        p.kmax > (std::numeric_limits<int>::max() - 1 - order) / 2) {
        throw std::invalid_argument("invalid water PME order or reciprocal range");
    }
    constexpr const char* keys[] = {"helpme_grid_a", "helpme_grid_b", "helpme_grid_c"};
    std::array<int, 3>    grid;
    for (int k = 0; k < 3; ++k) {
        const Real edge   = std::hypot(cell[k], cell[3 + k], cell[6 + k]);
        grid[k]           = es::grid_size(option(metadata, keys[k], 0), edge, p.kmax, order);
        metadata[keys[k]] = grid[k];
    }
    metadata["helpme_threads"]      = threads;
    metadata["helpme_spline_order"] = order;
    return {p.alpha, coulomb, order, grid, p.kmax, threads};
}

inline void scatter(int i, int j, const Vector3& delta, Real scale, View gradient, View virial) {
    Vector3 g{};
    for (int k = 0; k < 3; ++k) {
        g[k] = scale * delta[k];
        if (!gradient.empty()) {
            gradient[3 * i + k] += g[k];
            gradient[3 * j + k] -= g[k];
        }
    }
    if (!virial.empty()) { add_affine(virial, g, delta); }
}

inline Vector3 difference(ConstView x, int i, int j) {
    return {x[3 * i] - x[3 * j], x[3 * i + 1] - x[3 * j + 1], x[3 * i + 2] - x[3 * j + 2]};
}

// Sum the screened interaction of all sites first. Remove each intramolecular Coulomb
// interaction once, even when an unusually short cutoff omitted its direct-space part.
Real exclusions(const Parameters& p, const PeriodicCell& cell, ConstView sites, ConstView charges, View gradient,
                View virial) {
    Real energy = 0;
    for (int m = 0; m < static_cast<int>(charges.size()); m += 3) {
        for (int i = m; i < m + 2; ++i) {
            for (int j = i + 1; j < m + 3; ++j) {
                const Real qq = coulomb * charges[i] * charges[j];
                if (qq == 0) { continue; }
                const auto d  = cell.displacement(difference(sites, i, j));
                const Real r2 = vector3::squared_norm(d);
                if (!(r2 > 0)) { throw std::domain_error("coincident intramolecular water charge sites"); }
                const Real r     = std::sqrt(r2);
                const auto value = r2 < p.cutoff * p.cutoff
                                       ? es::coulomb_pair(r, -qq, Real(0), es::Coulomb::Full)
                                       : es::coulomb_pair(r, qq, p.alpha, es::Coulomb::ExcludedCorrection);
                energy += value.energy;
                scatter(i, j, d, value.gradient_over_r, gradient, virial);
            }
        }
    }
    return energy;
}

struct OxygenLJ {
    static constexpr bool skip_coincident = false;
    Real                  epsilon;
    Real                  sigma2;
    pair::RadialValue     operator()(Real r2, int, int) const { return pair::lj(r2, epsilon, sigma2); }
};

template <bool Tabulated>
struct Screened {
    static constexpr bool skip_coincident = false;
    ConstView             charges;
    const ErfcExpTable&   table;
    Real                  alpha;
    Real                  factor;

    es::PairValue<Real> operator()(Real r2, int i, int j) const {
        const Real qq = coulomb * charges[i] * charges[j];
        const Real r  = std::sqrt(r2);
        if constexpr (Tabulated) {
            // Preserve the source orthorhombic interpolation of both radial functions.
            Real screened, gaussian;
            table.eval(r, screened, gaussian);
            return es::screened_samples(1 / r, qq, screened, factor * gaussian);
        }
        return es::coulomb_pair(r, qq, alpha, es::Coulomb::Screened);
    }
};
}  // namespace

Nonbonded::Nonbonded(const Parameters& p, ConstView cell, std::size_t molecules, Json& metadata)
    : charges_(3 * molecules), gradient_(9 * molecules) {
    for (std::size_t i = 0; i < charges_.size(); i += 3) {
        charges_[i]     = p.negative;
        charges_[i + 1] = p.hydrogen;
        charges_[i + 2] = p.hydrogen;
    }
    const auto backend = metadata.value("electrostatics_backend", "ewald");
    if (backend == "pme") {
        pme_ = std::make_unique<es::PmeBackend>(mesh(p, cell, metadata));
    } else if (backend == "ewald") {
        const auto modes = es::DirectEwald::mode_count(p.kmax);
        // Do not spawn a team per MPI rank unless the user set a thread budget.
        const bool parallel = std::getenv("OMP_NUM_THREADS") && modes > 65536 / charges_.size();
        execution_          = {parallel, parallel, true};
    } else {
        throw std::invalid_argument("unsupported water electrostatics_backend " + backend);
    }
    metadata["electrostatics_backend"] = backend;
    table_.build(p.alpha, p.cutoff);
}

void Nonbonded::reset() { pairs_.clear(); }

Real Nonbonded::evaluate(const Parameters& p, const PeriodicCell& cell, ConstView oxygen, ConstView sites,
                         View gradient, View virial, std::size_t cache_index) {
    auto& lists  = pairs_[cache_index];
    Real  energy = 0;
    if (p.epsilon > 0) {
        energy += lists.oxygen.evaluate<9>(OxygenLJ{p.epsilon, p.sigma * p.sigma}, cell, p.cutoff, p.skin, oxygen,
                                           gradient, virial, pair_scratch_);
    }
    if (p.hydrogen == 0 && p.negative == 0) { return energy; }
    View       scratch = gradient.empty() ? View{} : View(gradient_);
    const Real factor  = -2 * p.alpha / std::sqrt(units::pi);
    if (cell.orthorhombic()) {
        energy += lists.charge.evaluate(Screened<true>{charges_, table_, p.alpha, factor}, cell, p.cutoff, p.skin,
                                        sites, scratch, virial, pair_scratch_);
    } else {
        energy += lists.charge.evaluate(Screened<false>{charges_, table_, p.alpha, factor}, cell, p.cutoff, p.skin,
                                        sites, scratch, virial, pair_scratch_);
    }
    energy += exclusions(p, cell, sites, charges_, scratch, virial);
    const es::SitesView coordinates{sites.data(), charges_.data(), charges_.size()};
    const auto&         modes =
        pme_ ? pme_->evaluate(coordinates, cell.matrix())
             : direct_.evaluate(coordinates, cell.matrix(), {p.alpha, p.kmax, coulomb}, false, execution_);
    energy += modes.energy();
    if (!gradient.empty()) {
        for (std::size_t i = 0; i < scratch.size(); ++i) { scratch[i] += modes.gradient[i]; }
        project_gradient(p, scratch, gradient);
    }
    // Reciprocal backends return the force virial W = -D.
    for (std::size_t i = 0; i < virial.size(); ++i) { virial[i] -= modes.virial[i]; }
    return energy;
}
}  // namespace psiqmd::pimd::water
