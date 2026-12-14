#include "ewald.h"

#include <cmath>
#include <complex>
#include <cstdint>
#include <stdexcept>

#include "core/math/constants.h"
#include "model/support/PeriodicCell.h"
#include "self_correction.h"

namespace psiqmd::pimd::electrostatics {

std::size_t DirectEwald::mode_count(int kmax) {
    if (kmax < 0) { throw std::invalid_argument("ewald_kmax must be nonnegative"); }
    const std::uint64_t width = 2ULL * kmax + 1;
    // (width^3 - 1)/2 modes. Divide the capacity first to avoid cubing an unchecked width.
    const std::uint64_t limit = std::vector<Mode>().max_size();
    if (width > (2 * limit + 1) / width / width) {
        throw std::invalid_argument("ewald_kmax exceeds reciprocal workspace capacity");
    }
    return static_cast<std::size_t>((width * width * width - 1) / 2);
}

void DirectEwald::configure(const Cell& cell, const EwaldConfig& config) {
    if (!std::isfinite(config.alpha) || config.alpha < 0 || config.kmax < 0 || !std::isfinite(config.coulomb)) {
        throw std::invalid_argument("invalid direct Ewald configuration");
    }
    if (initialized_ && cell == cell_ && config.alpha == config_.alpha && config.kmax == config_.kmax &&
        config.coulomb == config_.coulomb) {
        return;
    }

    // Keep the reciprocal index cube fixed in the input lattice basis.
    // The reduced basis used for minimum images would change its truncation.
    const Real volume = cell_volume(cell);
    Matrix3    reciprocal{};
    if (diagonal_cell(cell)) {
        // Preserve the original division order in fixed, axis-aligned boxes.
        for (int i : {0, 4, 8}) { reciprocal[i] = units::two_pi / cell[i]; }
    } else {
        reciprocal = transpose(inverse(cell));
        for (auto& entry : reciprocal) { entry *= units::two_pi; }
    }

    // Real charges give rho(-k) = conj(rho(k)). Keep one vector per pair and
    // double its energy weight for all observables. Omit the zero mode.
    // A changed cell requires new wave vectors on every NPT step. Keep the
    // allocation but invalidate partial results until the last mode succeeds.
    initialized_ = false;
    modes_.clear();
    const Real      alpha2 = config.alpha * config.alpha;
    const long long kmax   = config.kmax;
    if (config.alpha > 0) {
        modes_.reserve(mode_count(config.kmax));
        for (long long n1 = 0; n1 <= kmax; ++n1) {
            for (long long n2 = -kmax; n2 <= kmax; ++n2) {
                for (long long n3 = -kmax; n3 <= kmax; ++n3) {
                    if (n1 == 0 && (n2 < 0 || (n2 == 0 && n3 <= 0))) { continue; }

                    const Vector3 indices{static_cast<Real>(n1), static_cast<Real>(n2), static_cast<Real>(n3)};
                    const auto    k  = transform(reciprocal, indices);
                    const Real    k2 = squared_norm(k);
                    if (!(k2 > 0 && std::isfinite(k2))) { throw std::invalid_argument("invalid Ewald wave vector"); }
                    modes_.push_back(
                        {k, (4 * psiqmd::pimd::units::pi / volume) * std::exp(-k2 / (4 * alpha2)) / k2 * config.coulomb,
                         2 / k2 + 1 / (2 * alpha2)});
                }
            }
        }
    }

    // An empty mode list also replaces the previous cache when alpha or kmax is zero.
    cell_        = cell;
    config_      = config;
    initialized_ = true;
}

const ReciprocalResult& DirectEwald::evaluate(SitesView sites, const Cell& cell, const EwaldConfig& config,
                                              bool charge_derivatives, DirectExecution execution) {
    configure(cell, config);
    for (std::size_t i = 0; i < sites.size; ++i) {
        if (!std::isfinite(sites.charges[i])) { throw std::invalid_argument("nonfinite Ewald charge"); }
        for (int a = 0; a < 3; ++a) {
            if (!std::isfinite(sites.coordinates[3 * i + a])) {
                throw std::invalid_argument("nonfinite Ewald coordinate");
            }
        }
    }

    auto& out      = result_;
    out.reciprocal = 0;
    out.self       = 0;
    out.virial.fill(0);
    out.gradient.resize(3 * sites.size);
    out.charge_gradient.resize(charge_derivatives ? sites.size : 0);

    // Each iteration owns one structure factor. Finish all modes before evaluating sites.
    density_.resize(modes_.size());
#pragma omp parallel for if (execution.parallel_density)
    for (std::size_t m = 0; m < modes_.size(); ++m) {
        const auto& k  = modes_[m].k;
        Real        re = 0;
        Real        im = 0;
        for (std::size_t i = 0; i < sites.size; ++i) {
            const Real phase = dot(k, load_vector3(sites.coordinates + 3 * i));
            re += sites.charges[i] * std::cos(phase);
            im += sites.charges[i] * std::sin(phase);
        }
        density_[m] = {re, im};
    }

    // Each site sums modes in order and writes its own derivatives. The position
    // gradient has the opposite sign to the accumulated force.
#pragma omp parallel for if (execution.parallel_sites)
    for (std::size_t i = 0; i < sites.size; ++i) {
        const auto position = load_vector3(sites.coordinates + 3 * i);
        Real       fx       = 0;
        Real       fy       = 0;
        Real       fz       = 0;
        Real       dq       = 0;
        for (std::size_t m = 0; m < modes_.size(); ++m) {
            const auto& mode   = modes_[m];
            const auto& k      = mode.k;
            const Real  phase  = dot(k, position);
            const Real  c      = std::cos(phase);
            const Real  s      = std::sin(phase);
            const Real  factor = 2 * mode.factor * sites.charges[i] * (s * density_[m].real() - c * density_[m].imag());
            fx += factor * k[0];
            fy += factor * k[1];
            fz += factor * k[2];
            if (charge_derivatives) { dq += 2 * mode.factor * (c * density_[m].real() + s * density_[m].imag()); }
        }
        out.gradient[3 * i]     = -fx;
        out.gradient[3 * i + 1] = -fy;
        out.gradient[3 * i + 2] = -fz;
        if (charge_derivatives) { out.charge_gradient[i] = dq; }
    }

    // The cell derivative acts on both the volume and the reciprocal wave vector.
    for (std::size_t m = 0; m < modes_.size(); ++m) {
        const auto& mode   = modes_[m];
        const Real  energy = mode.factor * std::norm(density_[m]);
        out.reciprocal += energy;
        for (int a = 0; a < 3; ++a) {
            for (int b = 0; b < 3; ++b) {
                out.virial[3 * a + b] += energy * ((a == b ? 1.0 : 0.0) - mode.outer * mode.k[a] * mode.k[b]);
            }
        }
    }

    out.self =
        self_energy(sites, config.alpha, config.coulomb, charge_derivatives ? out.charge_gradient.data() : nullptr);
    return out;
}

}  // namespace psiqmd::pimd::electrostatics
