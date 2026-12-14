#include "pme.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>
#include <utility>

#include "core/math/constants.h"
#include "model/support/PeriodicCell.h"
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

// Return the angle between two columns of h in degrees. atan2 retains
// precision at small inclinations and through the orthogonal limit.
Real angle(const Matrix3& h, int i, int j) {
    const Real x   = h[3 + i] * h[6 + j] - h[6 + i] * h[3 + j];
    const Real y   = h[6 + i] * h[j] - h[i] * h[6 + j];
    const Real z   = h[i] * h[3 + j] - h[3 + i] * h[j];
    const Real dot = h[i] * h[j] + h[3 + i] * h[3 + j] + h[6 + i] * h[6 + j];
    return std::atan2(std::hypot(x, y, z), dot) * (180 / units::pi);
}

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
    auto effective = config;
    if (!effective.threads) { effective.threads = omp_get_max_threads(); }
    if (impl_ && impl_->config == effective) { return; }

    // Keep the active plans intact until setup of the replacement succeeds.
    auto next = std::make_unique<Impl>(effective);
    impl_     = std::move(next);
#else
    (void) config;
    throw std::runtime_error("PME requires PSIPIMD_ENABLE_HELPME=ON");
#endif
}

const ReciprocalResult& PmeBackend::evaluate(SitesView sites, const Cell& cell) {
#if PSIPIMD_ENABLE_HELPME

    const Real volume = cell_volume(cell);
    const auto frame  = align_lattice(cell);
    const auto q      = transpose(frame.qt);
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

    // The XAligned convention uses h = Q R with the lattice vectors of R
    // stored as rows in helPME. Rotate the charges' coordinates by Q^T.
    auto& work = *impl_;
    work.resize(sites.size);
    const auto length = [&cell](int i) { return std::hypot(cell[i], cell[3 + i], cell[6 + i]); };
    work.pme->setLatticeVectors(length(0), length(1), length(2), angle(cell, 1, 2), angle(cell, 0, 2),
                                angle(cell, 0, 1), PmeInstance::LatticeType::XAligned);
    // A nearly singular metric can lose the third height on conversion
    // from angles. Fail before passing a bad reciprocal matrix to the mesh.
    if (!(std::abs(work.pme->cellVolume() - volume) <= 1e-10 * volume)) {
        throw std::invalid_argument("PME cannot resolve triclinic cell volume from lattice angles");
    }

    // helPME accumulates into the force and virial buffers across calls.
    for (std::size_t i = 0; i < sites.size; ++i) {
        work.charges(i, 0)  = sites.charges[i];
        const auto position = transform(frame.qt, load_vector3(sites.coordinates + 3 * i));
        for (int a = 0; a < 3; ++a) {
            if (!std::isfinite(position[a])) { throw std::invalid_argument("nonfinite rotated PME coordinate"); }
            work.coordinates(i, a) = position[a];
            work.forces(i, a)      = 0;
        }
    }
    for (int a = 0; a < 6; ++a) { work.virial(0, a) = 0; }

    out.reciprocal = work.pme->computeEFVRec(0, work.charges, work.coordinates, work.forces, work.virial);
    out.self       = self_energy(sites, work.config.alpha, work.config.coulomb);

    // Convert forces to gradients. Rotate both indices of W to the input frame.
    for (std::size_t i = 0; i < sites.size; ++i) {
        const auto force = transform(q, load_vector3(&work.forces(i, 0)));
        for (int a = 0; a < 3; ++a) { out.gradient[3 * i + a] = -force[a]; }
    }
    constexpr int virial_index[9] = {0, 1, 3, 1, 2, 4, 3, 4, 5};
    Matrix3       aligned{};
    for (int a = 0; a < 9; ++a) { aligned[a] = work.virial(0, virial_index[a]); }
    out.virial = multiply(multiply(q, aligned), frame.qt);
    return out;
#else
    (void) sites;
    (void) cell;

    throw std::runtime_error("PME requires PSIPIMD_ENABLE_HELPME=ON");
#endif
}

}  // namespace psiqmd::pimd::electrostatics
