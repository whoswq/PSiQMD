#include "pme.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>
#include <utility>

#include "core/math/constants.h"
#include "self_correction.h"

#if PSIPIMD_ENABLE_HELPME
#include <omp.h>
#include <psiqmd_native_helpme.h>

#include <limits>
#endif

namespace psiqmd::pimd::electrostatics {
#if PSIPIMD_ENABLE_HELPME
namespace {

using PmeInstance = psiqmd_native_helpme::PMEInstance<double>;
using Matrix      = psiqmd_native_helpme::Matrix<double>;

void validate(const PmeConfig& config) {
    if (!std::isfinite(config.alpha) || !(config.alpha > 0) || !std::isfinite(config.coulomb) ||
        config.spline_order < 3 || config.kmax < 0 || config.threads < 0 || config.grid[0] < config.spline_order ||
        config.grid[1] < config.spline_order || config.grid[2] < config.spline_order) {
        throw std::invalid_argument("invalid PME configuration");
    }
    // helPME stores starting grid indices in short and multiplies dimensions as int.
    int points = 1;
    for (int n : config.grid) {
        if (n > std::numeric_limits<short>::max() || points > std::numeric_limits<int>::max() / n) {
            throw std::invalid_argument("PME grid exceeds helPME index limits");
        }
        points *= n;
    }
    // helPME partitions rows by requested thread count. A smaller OpenMP team
    // would silently leave some rows without an owner.
    const int threads = config.threads ? config.threads : omp_get_max_threads();
    if (threads > 1) {
        if (omp_get_dynamic() || omp_in_parallel() || threads > omp_get_thread_limit()) {
            throw std::invalid_argument("helpme_threads requires a fixed, available OpenMP team");
        }
        int actual = 0;
#pragma omp parallel num_threads(threads)
        {
#pragma omp single
            actual = omp_get_num_threads();
        }
        if (actual != threads) { throw std::invalid_argument("could not allocate helpme_threads OpenMP workers"); }
    }
}

}  // namespace
#endif

// Own the helPME plans and their reusable buffers for one configuration.
// The lattice and site data are supplied anew on every nonempty evaluation.
struct PmeBackend::Impl {
    PmeConfig config;
#if PSIPIMD_ENABLE_HELPME
    std::unique_ptr<PmeInstance> pme;

    // Workspace for N = count sites after resize.
    Matrix      charges;      // [N x 1] in units of e
    Matrix      coordinates;  // [N x 3] Cartesian positions in bohr
    Matrix      forces;       // [N x 3] Cartesian forces in Hartree/bohr
    Matrix      virial;       // [1 x 6] xx, xy, yy, xz, yz, zz in Hartree
    std::size_t count = 0;

    explicit Impl(const PmeConfig& c)
        : config(c),
          pme(std::make_unique<PmeInstance>()),
          charges(1, 1),
          coordinates(1, 3),
          forces(1, 3),
          virial(1, 6) {
        pme->setupCompressed(1, c.alpha, c.spline_order, c.grid[0], c.grid[1], c.grid[2], c.kmax, c.kmax, c.kmax,
                             c.coulomb, c.threads);
    }

    void resize(std::size_t n) {
        if (count == n) { return; }

        charges     = Matrix(n, 1);
        coordinates = Matrix(n, 3);
        forces      = Matrix(n, 3);
        count       = n;
    }
#else
    explicit Impl(const PmeConfig& c) : config(c) {}
#endif
};

PmeBackend::PmeBackend(const PmeConfig& config) { configure(config); }

PmeBackend::~PmeBackend() = default;

void PmeBackend::configure(const PmeConfig& config) {
#if PSIPIMD_ENABLE_HELPME
    validate(config);
    if (impl_ && impl_->config == config) { return; }

    // Keep the active plans intact until setup of the replacement succeeds.
    auto next = std::make_unique<Impl>(config);
    impl_     = std::move(next);
#else
    (void) config;
    throw std::runtime_error("PME requires PSIPIMD_ENABLE_HELPME=ON");
#endif
}

const ReciprocalResult& PmeBackend::evaluate(SitesView sites, const Cell& cell) {
#if PSIPIMD_ENABLE_HELPME

    if (!orthorhombic(cell)) { throw std::invalid_argument("PME requires a positive orthorhombic cell"); }
    for (std::size_t i = 0; i < sites.size; ++i) {
        if (!std::isfinite(sites.charges[i])) { throw std::invalid_argument("nonfinite PME charge"); }
        for (int a = 0; a < 3; ++a) {
            if (!std::isfinite(sites.coordinates[3 * i + a])) {
                throw std::invalid_argument("nonfinite PME coordinate");
            }
        }
    }

    auto& out      = result_;
    out.reciprocal = 0;
    out.self       = 0;
    out.virial.fill(0);
    out.gradient.resize(3 * sites.size);
    if (sites.size == 0) { return out; }

    // helPME accumulates into the force and virial buffers across calls.
    auto& work = *impl_;
    work.resize(sites.size);
    for (std::size_t i = 0; i < sites.size; ++i) {
        work.charges(i, 0) = sites.charges[i];
        for (int a = 0; a < 3; ++a) {
            work.coordinates(i, a) = sites.coordinates[3 * i + a];
            work.forces(i, a)      = 0;
        }
    }
    for (int a = 0; a < 6; ++a) { work.virial(0, a) = 0; }

    work.pme->setLatticeVectors(cell[0], cell[4], cell[8], 90., 90., 90., PmeInstance::LatticeType::XAligned);
    out.reciprocal = work.pme->computeEFVRec(0, work.charges, work.coordinates, work.forces, work.virial);
    out.self       = self_energy(sites, work.config.alpha, work.config.coulomb);

    // Convert forces to gradients and unpack the symmetric virial in row-major order.
    for (std::size_t i = 0; i < sites.size; ++i) {
        for (int a = 0; a < 3; ++a) { out.gradient[3 * i + a] = -work.forces(i, a); }
    }
    constexpr int virial_index[9] = {0, 1, 3, 1, 2, 4, 3, 4, 5};
    for (int a = 0; a < 9; ++a) { out.virial[a] = work.virial(0, virial_index[a]); }
    return out;
#else
    (void) sites;
    (void) cell;

    throw std::runtime_error("PME requires PSIPIMD_ENABLE_HELPME=ON");
#endif
}

}  // namespace psiqmd::pimd::electrostatics
