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

using Matrix = psiqmd_native_helpme::Matrix<Real>;

/// Single-worker compressed PME for point charges. Each site owns its splines.
/// Use the library's worker partitions when multiple threads share the mesh.
class PmeInstance final : public psiqmd_native_helpme::PMEInstance<Real> {
   public:
    Real evaluate_charges(const Matrix& q, const Matrix& positions, Matrix& forces, Matrix& virial) {
        if (nThreads_ == 1 && algorithmType_ == AlgorithmType::CompressedPME) {
            switch (splineOrder_) {
                case 5: return interpolate<5>(q, positions, forces, virial);
                case 6: return interpolate<6>(q, positions, forces, virial);
                case 8: return interpolate<8>(q, positions, forces, virial);
            }
        }
        return computeEFVRec(0, q, positions, forces, virial);
    }

   private:
    // Expand a reciprocal axis with helPME's existing matrix of basis values.
    // Form contiguous output tiles directly, avoiding two in-place transposes
    // per axis. Grid rows, coefficients and destination occupy disjoint buffers.
    static void expand(const Real* __restrict__ input, const Real* __restrict__ basis, Real* __restrict__ output,
                       int rows, int terms, int size) {
        constexpr int height = 4;
        constexpr int width  = 8;
        int           r      = 0;
        for (; r + height <= rows; r += height) {
            int x = 0;
            for (; x + width <= size; x += width) {
                Real tile[height][width]{};
                for (int k = 0; k < terms; ++k) {
                    for (int i = 0; i < height; ++i) {
#pragma omp simd
                        for (int j = 0; j < width; ++j) {
                            tile[i][j] += input[(r + i) * terms + k] * basis[k * size + x + j];
                        }
                    }
                }
                for (int i = 0; i < height; ++i) { std::copy_n(tile[i], width, output + (r + i) * size + x); }
            }
            for (int i = 0; i < height; ++i) {
                for (int j = x; j < size; ++j) {
                    Real sum = 0;
                    for (int k = 0; k < terms; ++k) { sum += input[(r + i) * terms + k] * basis[k * size + j]; }
                    output[(r + i) * size + j] = sum;
                }
            }
        }
        for (; r < rows; ++r) {
            std::fill_n(output + r * size, size, 0.);
            for (int k = 0; k < terms; ++k) {
#pragma omp simd
                for (int j = 0; j < size; ++j) { output[r * size + j] += input[r * terms + k] * basis[k * size + j]; }
            }
        }
    }

    // The two helPME workspaces alternate between each expansion and
    // permutation. Transform BAC -> CAB -> CBA in the same order as helPME.
    Real* inverse_grid(Real* input) {
        const int ka = numKSumTermsA_;
        const int kb = numKSumTermsB_;
        const int nb = gridDimensionB_;
        const int nc = gridDimensionC_;
        auto* first = reinterpret_cast<Real*>(workSpace1_.data());
        auto* out   = input == first ? reinterpret_cast<Real*>(workSpace2_.data()) : first;
        expand(input, compressionCoefficientsC_[0], out, ka * kb, numKSumTermsC_, nc);
        psiqmd_native_helpme::permuteABCtoCBA(out, kb, ka, nc, input);
        expand(input, compressionCoefficientsB_[0], out, nc * ka, kb, nb);
        psiqmd_native_helpme::permuteABCtoACB(out, nc, ka, nb, input);
        expand(input, compressionCoefficientsA_[0], out, nc * nb, ka, gridDimensionA_);
        return out;
    }

    using Entry = psiqmd_native_helpme::SplineCacheEntry<Real>;

    template <int Order>
    void prepare(const Matrix& positions) {
        const auto count = positions.nRows();
        splineCache_.reserve(count);
        while (splineCache_.size() < count) { splineCache_.emplace_back(Order, 1); }
        for (std::size_t i = 0; i < count; ++i) {
            auto& site = splineCache_[i];
            // Match helPME's fractional shift and wrap, including roundoff to 1.
            auto update = [&](auto& spline, int axis, int size) {
                const auto* r = positions[i];
                const Real s  = r[0] * recVecs_(0, axis) + r[1] * recVecs_(1, axis) +
                                r[2] * recVecs_(2, axis) - 1.e-6f;
                if (!std::isfinite(s)) { throw std::invalid_argument("nonfinite fractional PME coordinate"); }
                Real u = s - std::floor(s);
                if (u >= 1) { u = 0; }
                const Real grid  = size * u;
                const auto start = static_cast<short>(grid);
                spline.update(start, grid - start, Order, 1);
            };
            update(site.aSpline, 0, gridDimensionA_);
            update(site.bSpline, 1, gridDimensionB_);
            update(site.cSpline, 2, gridDimensionC_);
        }
    }

    // The mesh is stored in CBA order. Reuse each contiguous A row for all
    // three force components, wrapping at most once since Order <= grid size.
    template <int Order, bool Probe>
    Vector3 stencil(const Entry& site, Real charge, Real* grid) const {
        const int na = gridDimensionA_;
        const int nb = gridDimensionB_;
        const int nc = gridDimensionC_;
        const auto& a = site.aSpline;
        const auto& b = site.bSpline;
        const auto& c = site.cSpline;
        Vector3 field{};
        for (int k = 0; k < Order; ++k) {
            int z = c.startingGridPoint() + k;
            if (z >= nc) { z -= nc; }
            for (int j = 0; j < Order; ++j) {
                int y = b.startingGridPoint() + j;
                if (y >= nb) { y -= nb; }
                Real*      row   = grid + (z * nb + y) * na;
                const Real cb    = c[0][k] * b[0][j];
                Real       value = 0;
                Real       slope = 0;
                for (int i = 0; i < Order; ++i) {
                    int x = a.startingGridPoint() + i;
                    if (x >= na) { x -= na; }
                    if constexpr (Probe) {
                        value += row[x] * a[0][i];
                        slope += row[x] * a[1][i];
                    } else {
                        row[x] += charge * cb * a[0][i];
                    }
                }
                if constexpr (Probe) {
                    field[0] += cb * slope;
                    field[1] += c[0][k] * b[1][j] * value;
                    field[2] += c[1][k] * b[0][j] * value;
                }
            }
        }
        return field;
    }

    template <int Order>
    Real interpolate(const Matrix& q, const Matrix& positions, Matrix& forces, Matrix& virial) {
        sanityChecks(0, q, positions);
        prepare<Order>(positions);
        auto* grid = reinterpret_cast<Real*>(workSpace1_.data());
        std::fill_n(grid, gridDimensionA_ * gridDimensionB_ * gridDimensionC_, 0.);
        for (std::size_t i = 0; i < q.nRows(); ++i) { stencil<Order, false>(splineCache_[i], q(i, 0), grid); }

        auto*      density   = compressedForwardTransform(grid);
        Real*      convolved;
        const Real energy    = convolveEV(density, convolved, virial);
        auto*      potential = inverse_grid(convolved);
        for (std::size_t i = 0; i < q.nRows(); ++i) {
            const auto field = stencil<Order, true>(splineCache_[i], q(i, 0), potential);
            for (int a = 0; a < 3; ++a) {
                forces(i, a) -= q(i, 0) * (scaledRecVecs_(a, 0) * field[0] + scaledRecVecs_(a, 1) * field[1] +
                                            scaledRecVecs_(a, 2) * field[2]);
            }
        }
        return energy;
    }
};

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
    const Real alpha2 = config.alpha * config.alpha;
    if (!(alpha2 > 0 && std::isfinite(4 * alpha2) && std::isfinite(1 / (2 * alpha2)))) {
        throw std::invalid_argument("unrepresentable PME splitting parameter");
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
    const auto q      = matrix3::transpose(frame.qt);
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
        const auto position = matrix3::transform(frame.qt, vector3::load(sites.coordinates + 3 * i));
        for (int a = 0; a < 3; ++a) {
            if (!std::isfinite(position[a])) { throw std::invalid_argument("nonfinite rotated PME coordinate"); }
            work.coordinates(i, a) = position[a];
            work.forces(i, a)      = 0;
        }
    }
    for (int a = 0; a < 6; ++a) { work.virial(0, a) = 0; }

    out.reciprocal = work.pme->evaluate_charges(work.charges, work.coordinates, work.forces, work.virial);
    out.self       = self_energy(sites, work.config.alpha, work.config.coulomb);

    // Convert forces to gradients. Rotate both indices of W to the input frame.
    for (std::size_t i = 0; i < sites.size; ++i) {
        const auto force = matrix3::transform(q, vector3::load(&work.forces(i, 0)));
        for (int a = 0; a < 3; ++a) { out.gradient[3 * i + a] = -force[a]; }
    }
    constexpr int virial_index[9] = {0, 1, 3, 1, 2, 4, 3, 4, 5};
    Matrix3       aligned{};
    for (int a = 0; a < 9; ++a) { aligned[a] = work.virial(0, virial_index[a]); }
    out.virial = matrix3::multiply(matrix3::multiply(q, aligned), frame.qt);
    return out;
#else
    (void) sites;
    (void) cell;

    throw std::runtime_error("PME requires PSIPIMD_ENABLE_HELPME=ON");
#endif
}

}  // namespace psiqmd::pimd::electrostatics
