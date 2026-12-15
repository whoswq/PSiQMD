#include "ewald.h"

#include <algorithm>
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
        reciprocal = matrix3::transpose(matrix3::inverse(cell));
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
    if (config.alpha > 0 && kmax > 0) {
        if (!(alpha2 > 0 && std::isfinite(4 * alpha2) && std::isfinite(1 / (2 * alpha2)))) {
            throw std::invalid_argument("unrepresentable direct Ewald splitting parameter");
        }
        modes_.reserve(mode_count(config.kmax));
        for (long long n1 = 0; n1 <= kmax; ++n1) {
            for (long long n2 = -kmax; n2 <= kmax; ++n2) {
                for (long long n3 = -kmax; n3 <= kmax; ++n3) {
                    if (n1 == 0 && (n2 < 0 || (n2 == 0 && n3 <= 0))) { continue; }

                    const Vector3 indices{static_cast<Real>(n1), static_cast<Real>(n2), static_cast<Real>(n3)};
                    const auto    k  = matrix3::transform(reciprocal, indices);
                    const Real    k2 = vector3::squared_norm(k);
                    if (!(k2 > 0 && std::isfinite(k2))) { throw std::invalid_argument("invalid Ewald wave vector"); }
                    modes_.push_back(
                        {k, (4 * psiqmd::pimd::units::pi / volume) * std::exp(-k2 / (4 * alpha2)) / k2 * config.coulomb,
                         2 / k2 + 1 / (2 * alpha2)});
                }
            }
        }
    }

    // An empty mode list also replaces the previous cache when alpha or kmax is zero.
    reciprocal_  = reciprocal;
    cell_        = cell;
    config_      = config;
    initialized_ = true;
}

namespace {
// Real basis [1, cos(theta)..cos(k theta), sin(theta)..sin(k theta)].
// Form three rows by eight columns of moments at a time. The gradient
// contracts the transposed problem with sixteen independent sites.
constexpr int panel_rows    = 3;
constexpr int panel_columns = 8;
constexpr int site_lanes    = 16;

void harmonics(Real angle, int k, Real* values, Real* derivatives) {
    const Real c1  = std::cos(angle);
    const Real s1  = std::sin(angle);
    Real       c   = 1;
    Real       s   = 0;
    values[0]      = 1;
    derivatives[0] = 0;
    for (int n = 1; n <= k; ++n) {
        const Real next                   = c * c1 - s * s1;
        s                                 = s * c1 + c * s1;
        c                                 = next;
        values[n * site_lanes]            = c;
        values[(k + n) * site_lanes]      = s;
        derivatives[n * site_lanes]       = -n * s;
        derivatives[(k + n) * site_lanes] = n * c;
    }
}

// T[a,b,c] = sum_i q_i X[a,i] Y[b,i] Z[i,c]. The caller folds q into X.
// Each panel has one owner and accumulates sites in a fixed order.
void density_panel(std::size_t count, const Real* __restrict__ x, const Real* __restrict__ y,
                   const Real* __restrict__ z, int stride, Real* __restrict__ output) {
    for (int column = 0; column < stride; column += panel_columns) {
        Real sums[panel_rows][panel_columns]{};
        for (std::size_t i = 0; i < count; ++i) {
#if defined(__clang__)
#pragma unroll
#endif
            for (int b = 0; b < panel_rows; ++b) {
                const Real xy = x[i] * y[b * count + i];
#pragma omp simd
                for (int j = 0; j < panel_columns; ++j) { sums[b][j] += xy * z[i * stride + column + j]; }
            }
        }
        for (int b = 0; b < panel_rows; ++b) { std::copy_n(sums[b], panel_columns, output + b * stride + column); }
    }
}

// h[6,width,site_lanes] contains X,Y,Z then their angular derivatives.
// Contract the field against Z and Z' once per (a,b), then differentiate
// X Y Z along each axis. Site lanes remain independent throughout.
void gradient_block(const Real* __restrict__ h, const Real* __restrict__ field, int width, int pitch, int stride,
                    Real* __restrict__ dx, Real* __restrict__ dy, Real* __restrict__ dz) {
    const int   plane   = width * site_lanes;
    const Real* z       = h + 2 * plane;
    const Real* deriv_z = h + 5 * plane;
    for (int a = 0; a < width; ++a) {
        for (int b = 0; b < width; ++b) {
            const Real* row = field + (a * pitch + b) * stride;
            Real        value[site_lanes]{};
            Real        slope[site_lanes]{};
            for (int j = 0; j < width; ++j) {
#pragma omp simd
                for (int l = 0; l < site_lanes; ++l) {
                    value[l] += row[j] * z[j * site_lanes + l];
                    slope[l] += row[j] * deriv_z[j * site_lanes + l];
                }
            }
#pragma omp simd
            for (int l = 0; l < site_lanes; ++l) {
                const Real x = h[a * site_lanes + l];
                const Real y = h[plane + b * site_lanes + l];
                dx[l] += h[3 * plane + a * site_lanes + l] * y * value[l];
                dy[l] += x * h[4 * plane + b * site_lanes + l] * value[l];
                dz[l] += x * y * slope[l];
            }
        }
    }
}
}  // namespace

// Expand the product of (cos + i sin) in the same half cube as configure().
// Each signed mode gets its own weight, including in skew cells. Apply the
// transpose of that expansion to obtain half the energy derivative w.r.t. T.
// An offset of zero means the corresponding sine term is absent.
void DirectEwald::weight_moments(int pitch, int stride) {
    const int   k = config_.kmax;
    const Real* t = moments_.data();
    field_.assign(moments_.size(), 0.);
    Real*       f = field_.data();
    std::size_t m = 0;
    for (int a = 0; a <= k; ++a) {
        const int x = a ? k * pitch * stride : 0;
        for (int b = a ? -k : 0; b <= k; ++b) {
            const int sy  = b < 0 ? -1 : 1;
            const int row = (a * pitch + std::abs(b)) * stride;
            const int y   = b ? k * stride : 0;
            for (int c = (a || b) ? -k : 1; c <= k; ++c, ++m) {
                const int sz = c < 0 ? -1 : 1;
                const int p  = row + std::abs(c);
                const int z  = c ? k : 0;
                Real      re = t[p];
                Real      im = 0;
                if (x && y) { re -= sy * t[p + x + y]; }
                if (x && z) { re -= sz * t[p + x + z]; }
                if (y && z) { re -= sy * sz * t[p + y + z]; }
                if (x) { im += t[p + x]; }
                if (y) { im += sy * t[p + y]; }
                if (z) { im += sz * t[p + z]; }
                if (x && y && z) { im -= sy * sz * t[p + x + y + z]; }
                density_[m] = {re, im};

                re *= modes_[m].factor;
                im *= modes_[m].factor;
                f[p] += re;
                if (x && y) { f[p + x + y] -= sy * re; }
                if (x && z) { f[p + x + z] -= sz * re; }
                if (y && z) { f[p + y + z] -= sy * sz * re; }
                if (x) { f[p + x] += im; }
                if (y) { f[p + y] += sy * im; }
                if (z) { f[p + z] += sz * im; }
                if (x && y && z) { f[p + x + y + z] -= sy * sz * im; }
            }
        }
    }
}

void DirectEwald::factored_sum(SitesView sites, DirectExecution execution) {
    const auto n = sites.size;
    if (n == 0) {
        std::fill(density_.begin(), density_.end(), 0.);
        return;
    }
    const int  k          = config_.kmax;
    const int  width      = 2 * k + 1;
    const int  stride     = (width + panel_columns - 1) / panel_columns * panel_columns;
    const int  pitch      = (width + panel_rows - 1) / panel_rows * panel_rows;
    const int  block_size = 6 * width * site_lanes;
    const auto blocks     = (n - 1) / site_lanes + 1;
    const auto basis      = matrix3::transpose(reciprocal_);
    harmonics_.resize(checked_product(blocks, block_size));
    if (n % site_lanes) { std::fill_n(harmonics_.end() - block_size, block_size, 0.); }
    packed_.resize(checked_product(n, width + pitch + stride));
    Real* x = packed_.data();
    Real* y = x + width * n;
    Real* z = y + pitch * n;
    std::fill(y + width * n, z, 0.);
    for (std::size_t i = 0; i < n; ++i) {
        const auto angle = matrix3::transform(basis, vector3::load(sites.coordinates + 3 * i));
        auto*      h     = harmonics_.data() + (i / site_lanes) * block_size + i % site_lanes;
        for (int a = 0; a < 3; ++a) {
            auto* values = h + a * width * site_lanes;
            harmonics(angle[a], k, values, values + 3 * width * site_lanes);
        }
        for (int j = 0; j < width; ++j) {
            x[j * n + i]      = sites.charges[i] * h[j * site_lanes];
            y[j * n + i]      = h[(width + j) * site_lanes];
            z[i * stride + j] = h[(2 * width + j) * site_lanes];
        }
        std::fill(z + i * stride + width, z + (i + 1) * stride, 0.);
    }

    moments_.resize(width * pitch * stride);
#pragma omp parallel for if (execution.parallel_density)
    for (int r = 0; r < width * pitch; r += panel_rows) {
        density_panel(n, x + (r / pitch) * n, y + (r % pitch) * n, z, stride, moments_.data() + r * stride);
    }
    weight_moments(pitch, stride);

#pragma omp parallel for if (execution.parallel_sites)
    for (std::size_t block = 0; block < blocks; ++block) {
        Real dx[site_lanes]{};
        Real dy[site_lanes]{};
        Real dz[site_lanes]{};
        gradient_block(harmonics_.data() + block * block_size, field_.data(), width, pitch, stride, dx, dy, dz);
        const auto first = block * site_lanes;
        const auto count = std::min<std::size_t>(site_lanes, n - first);
        for (std::size_t j = 0; j < count; ++j) {
            const auto i = first + j;
            const auto g = matrix3::transform(reciprocal_, {dx[j], dy[j], dz[j]});
            for (int a = 0; a < 3; ++a) { result_.gradient[3 * i + a] = 2 * sites.charges[i] * g[a]; }
        }
    }
}

void DirectEwald::direct_sum(SitesView sites, bool charge_derivatives, DirectExecution execution) {
    auto& out = result_;
    // Each iteration owns one structure factor. Finish all modes before evaluating sites.

#pragma omp parallel for if (execution.parallel_density)
    for (std::size_t m = 0; m < modes_.size(); ++m) {
        const auto& k  = modes_[m].k;
        Real        re = 0;
        Real        im = 0;
        for (std::size_t i = 0; i < sites.size; ++i) {
            const Real phase = vector3::dot(k, vector3::load(sites.coordinates + 3 * i));
            re += sites.charges[i] * std::cos(phase);
            im += sites.charges[i] * std::sin(phase);
        }
        density_[m] = {re, im};
    }

    // Each site sums modes in order and writes its own derivatives. The position
    // gradient has the opposite sign to the accumulated force.
#pragma omp parallel for if (execution.parallel_sites)
    for (std::size_t i = 0; i < sites.size; ++i) {
        const auto position = vector3::load(sites.coordinates + 3 * i);
        Real       fx       = 0;
        Real       fy       = 0;
        Real       fz       = 0;
        Real       dq       = 0;
        for (std::size_t m = 0; m < modes_.size(); ++m) {
            const auto& mode   = modes_[m];
            const auto& k      = mode.k;
            const Real  phase  = vector3::dot(k, position);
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

    density_.resize(modes_.size());
    // Bound the phase workspace for very large reciprocal cubes.
    if (execution.factor_phases && !charge_derivatives && !modes_.empty() && config.kmax <= 32) {
        factored_sum(sites, execution);
    } else {
        direct_sum(sites, charge_derivatives, execution);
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
