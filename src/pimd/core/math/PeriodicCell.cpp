#include "PeriodicCell.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace psiqmd::pimd {

namespace {

// LLL reduction, QR sphere enumeration and grid error bounds follow
// opendf b82a6df5, utils/periodic_geometry.cpp, for force-field queries.
constexpr Matrix3 identity{1, 0, 0, 0, 1, 0, 0, 0, 1};
constexpr Real    epsilon         = std::numeric_limits<Real>::epsilon();
constexpr Real    image_tolerance = 1e-12;
constexpr Real    grid_budget     = 0x1p-26;

Real norm_inf(const Vector3& x) { return std::max({std::abs(x[0]), std::abs(x[1]), std::abs(x[2])}); }

Real row_norm(const Matrix3& a, int i) { return std::abs(a[3 * i]) + std::abs(a[3 * i + 1]) + std::abs(a[3 * i + 2]); }

Real norm_inf(const Matrix3& a) { return std::max({row_norm(a, 0), row_norm(a, 1), row_norm(a, 2)}); }

// Each update of the unimodular transform and lattice indices must still
// represent an exact integer in the arithmetic used for displacement.
Real checked_shift(Real integer) {
    if (!(std::abs(integer) < 0x1p52)) {
        throw std::invalid_argument("periodic lattice index exceeds coordinate precision");
    }
    return integer;
}

Vector3 original_shift(const Matrix3& u, const Vector3& reduced) {
    Vector3 n{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) { n[i] = checked_shift(n[i] + checked_shift(u[3 * i + j] * reduced[j])); }
    }
    return n;
}

// Large translations can cancel the short bond in raw - h n. Only CV queries
// need compensated products and sums (opendf 5cb1cca7, periodic_geometry.cpp).
template <bool compensate = false>
Vector3 residual(const Matrix3& h, const Vector3& raw, const Vector3& n) {
    Vector3 d = raw;
    for (int i = 0; i < 3; ++i) {
        Real correction = 0;
        for (int j = 0; j < 3; ++j) {
            if constexpr (compensate) {
                const Real product = -h[3 * i + j] * n[j];
                const Real sum     = d[i] + product;
                const Real delta   = sum - d[i];
                correction += std::fma(-h[3 * i + j], n[j], -product) + ((d[i] - (sum - delta)) + (product - delta));
                d[i] = sum;
            } else {
                d[i] = std::fma(-h[3 * i + j], n[j], d[i]);
            }
        }
        if constexpr (compensate) { d[i] += correction; }
    }
    return d;
}

void rotate_rows(Matrix3& a, int i, int j, Real cosine, Real sine) {
    for (int k = 0; k < 3; ++k) {
        const Real x = a[3 * i + k];
        const Real y = a[3 * j + k];
        a[3 * i + k] = cosine * x + sine * y;
        a[3 * j + k] = cosine * y - sine * x;
    }
}

// Each integer column subtraction or swap updates U. Recompute B = h U
// after each change to avoid propagating previous basis roundoff.
Matrix3 reduce_basis(const Matrix3& h, Matrix3& u, LatticeFrame& frame) {
    u             = identity;
    Matrix3 b     = h;
    frame         = align_lattice(b);
    const auto& r = frame.upper;

    int iterations = 0;
    int k          = 1;
    while (k < 3) {
        if (++iterations > 10000) { throw std::runtime_error("periodic lattice reduction did not converge"); }
        for (int j = k - 1; j >= 0; --j) {
            const Real n = checked_shift(std::floor(r[3 * j + k] / r[4 * j] + 0.5));
            if (n == 0) { continue; }
            for (int i = 0; i < 3; ++i) {
                u[3 * i + k] = checked_shift(u[3 * i + k] - checked_shift(n * u[3 * i + j]));
            }
            b     = matrix3::multiply(h, u);
            frame = align_lattice(b);
        }

        // Lovasz condition with delta = 3/4, allowing for roundoff.
        const Real previous = r[4 * (k - 1)];
        const Real coupling = r[3 * (k - 1) + k];
        const Real lhs      = r[4 * k] * r[4 * k];
        const Real rhs      = .75 * previous * previous - coupling * coupling;
        if (lhs >= rhs - 32 * epsilon * (std::abs(lhs) + std::abs(rhs))) {
            ++k;
            continue;
        }
        for (int i = 0; i < 3; ++i) { std::swap(u[3 * i + k], u[3 * i + k - 1]); }
        b     = matrix3::multiply(h, u);
        frame = align_lattice(b);
        k     = std::max(1, k - 1);
    }
    return b;
}

// Error in I - A B for the computed inverse A, including reconstruction
// of B from the original lattice and the integer basis change.
Real inverse_residual(const Matrix3& h, const Matrix3& u, const Matrix3& b, const Matrix3& a) {
    const auto product        = matrix3::multiply(a, b);
    Real       reconstruction = 0;
    Real       bound          = 0;
    for (int i = 0; i < 3; ++i) {
        Real basis_row   = 0;
        Real inverse_row = 0;
        for (int j = 0; j < 3; ++j) {
            inverse_row += std::abs(product[3 * i + j] - identity[3 * i + j]);
            for (int k = 0; k < 3; ++k) {
                basis_row += std::abs(h[3 * i + k] * u[3 * k + j]);
                inverse_row += 8 * epsilon * std::abs(a[3 * i + k] * b[3 * k + j]);
            }
        }
        reconstruction = std::max(reconstruction, 8 * epsilon * basis_row);
        bound          = std::max(bound, inverse_row);
    }
    return bound + norm_inf(a) * reconstruction;
}

// Enumerate integer offsets about a local reduced-basis origin. The triangular
// factors only prune candidates. Distances and tie breaks use the input basis.
template <bool unique>
class ImageSearch {
   public:
    ImageSearch(const Matrix3& h, const Matrix3& u, const LatticeFrame& frame, const Vector3& raw, const Vector3& base,
                const Vector3& local, Real padding, bool shortest)
        : h_(h),
          u_(u),
          r_(frame.upper),
          raw_(raw),
          base_(base),
          projected_(matrix3::transform(frame.qt, local)),
          padding_(padding),
          shortest_(shortest) {
        if constexpr (unique) {
            for (Real x : h_) { scale2_ += x * x; }
        }
    }

    Vector3 run() {
        if (shortest_) {
            // Any nonzero column bounds the shortest nonzero lattice vector.
            offset_[0] = 1;
        } else {
            // Babai nearest-plane seed supplies a finite search radius.
            for (int i = 2; i >= 0; --i) { offset_[i] = checked_shift(std::floor(center(i) + .5)); }
        }
        consider();
        enumerate(2, 0);
        if constexpr (unique) {
            if (std::isfinite(second_squared_) &&
                second_squared_ - best_squared_ <= image_tolerance * (scale2_ + second_squared_)) {
                throw std::domain_error("ambiguous periodic image in collective variable");
            }
        }
        return best_;
    }

   private:
    Real center(int k) const {
        Real value = projected_[k];
        for (int j = k + 1; j < 3; ++j) { value = std::fma(-r_[3 * k + j], offset_[j], value); }
        return value / r_[4 * k];
    }

    void consider() {
        Vector3 n{};
        for (int i = 0; i < 3; ++i) { n[i] = checked_shift(base_[i] + offset_[i]); }
        if (shortest_ && n == Vector3{}) { return; }
        const auto shift   = original_shift(u_, n);
        const auto d       = residual<unique>(h_, raw_, shift);
        const Real squared = vector3::squared_norm(d);
        if (!std::isfinite(squared)) { throw std::invalid_argument("periodic displacement overflow"); }
        if constexpr (unique) {
            // The Babai seed may be visited twice. Compare distinct shifts only.
            if (std::isfinite(best_squared_) && shift == best_shift_) { return; }
            if (squared >= best_squared_) {
                second_squared_ = std::min(second_squared_, squared);
                return;
            }
            second_squared_ = best_squared_;
        }
        Real error = 0;
        for (int i = 0; i < 3; ++i) {
            Real magnitude = std::abs(raw_[i]);
            for (int j = 0; j < 3; ++j) { magnitude += std::abs(h_[3 * i + j] * shift[j]); }
            error += 64 * epsilon * magnitude * (std::abs(d[i]) + epsilon * magnitude);
        }

        // Keep the strict minimum for the cutoff check. Resolve force-field
        // ties in the original basis even after integer column swaps.
        const Real tie = shortest_ ? 0 : error + best_error_;
        if (unique || squared < best_squared_ - tie ||
            (std::abs(squared - best_squared_) <= tie && shift < best_shift_)) {
            best_         = d;
            best_shift_   = shift;
            best_squared_ = squared;
            best_error_   = error;
        }
    }

    // Rows k+1 through 2 already contribute partial to the squared norm.
    void enumerate(int k, Real partial) {
        Real limit = best_squared_ + padding_ + best_error_;
        if constexpr (unique) {
            // Include all ties v-u <= t (||h||^2 + v) about the current best u.
            // Translating in either direction by the first reduced vector
            // bounds the excess squared distance of the runner-up by R00^2.
            const Real band = image_tolerance * (scale2_ + best_squared_) / (1 - image_tolerance);
            limit += std::min(band, r_[0] * r_[0]);
        }
        if (partial > limit) { return; }
        if (k < 0) {
            consider();
            return;
        }
        const Real midpoint = center(k);
        const Real radius   = std::sqrt(limit - partial) / r_[4 * k];
        const Real margin   = 32 * epsilon * (1 + std::abs(midpoint) + radius);
        const Real low      = checked_shift(std::ceil(midpoint - radius - margin));
        const Real high     = checked_shift(std::floor(midpoint + radius + margin));
        for (Real n = low; n <= high; ++n) {
            if (++visited_ > 1000000) { throw std::invalid_argument("periodic search exceeds supported conditioning"); }
            offset_[k]       = n;
            const Real delta = (n - midpoint) * r_[4 * k];
            enumerate(k - 1, partial + delta * delta);
        }
    }

    // Borrowed for one search. All cell and position lengths in bohr.
    const Matrix3& h_;          // [3,3] original basis
    const Matrix3& u_;          // [3,3] integer basis change
    const Matrix3& r_;          // [3,3] triangular factor of h U
    const Vector3& raw_;        // [3] unwrapped displacement
    const Vector3& base_;       // [3] local origin in reduced indices
    Vector3        projected_;  // [3] Q^T (raw - h U base)
    Real           padding_;    // Margin on squared distances in bohr^2
    bool           shortest_;   // Exclude the zero vector for shortest-vector queries

    Vector3 offset_{};      // [3] current candidate relative to base
    Vector3 best_{};        // [3] best residual, bohr
    Vector3 best_shift_{};  // [3] corresponding shift in original indices
    Real    best_squared_   = std::numeric_limits<Real>::infinity();
    Real    second_squared_ = std::numeric_limits<Real>::infinity();  // Nearest distinct squared length, bohr^2
    Real    scale2_         = 0;                                      // Squared Frobenius norm of h, bohr^2
    Real    best_error_     = 0;                                      // Squared-distance error bound in bohr^2
    int     visited_        = 0;
};

}  // namespace

LatticeFrame align_lattice(const Matrix3& h) {
    LatticeFrame result{identity, h};
    auto&        r  = result.upper;
    auto&        qt = result.qt;
    // Givens rotations avoid cancellation when a lower entry is already small.
    for (int k = 0; k < 3; ++k) {
        for (int i = k + 1; i < 3; ++i) {
            if (r[3 * i + k] == 0) { continue; }
            const Real length = std::hypot(r[4 * k], r[3 * i + k]);
            const Real cosine = r[4 * k] / length;
            const Real sine   = r[3 * i + k] / length;
            rotate_rows(r, k, i, cosine, sine);
            rotate_rows(qt, k, i, cosine, sine);
            r[3 * i + k] = 0;
        }
        if (!std::isfinite(r[4 * k]) || r[4 * k] == 0) { throw std::invalid_argument("singular periodic cell"); }
        if (r[4 * k] < 0) {
            for (int i = 0; i < 3; ++i) {
                r[3 * k + i]  = -r[3 * k + i];
                qt[3 * k + i] = -qt[3 * k + i];
            }
        }
    }
    return result;
}

Real cell_volume(const Matrix3& h) {
    const Real volume = matrix3::determinant(h);
    if (!(volume > 0 && std::isfinite(volume))) {
        throw std::invalid_argument("periodic cell requires positive finite volume");
    }
    return volume;
}

bool diagonal_cell(const Matrix3& h) {
    for (int i = 0; i < 9; ++i) {
        if (!std::isfinite(h[i]) || (i % 4 == 0 ? h[i] <= 0 : h[i] != 0)) { return false; }
    }
    return true;
}

PeriodicCell::PeriodicCell(const Matrix3& h) : h_(h), volume_(cell_volume(h)), orthorhombic_(diagonal_cell(h)) {
    if (orthorhombic_) {
        shortest_ = std::min({h[0], h[4], h[8]});
        for (int i : {0, 4, 8}) { inverse_[i] = 1 / h[i]; }
        return;
    }

    const auto b            = reduce_basis(h, transform_, frame_);
    inverse_                = matrix3::inverse(b);
    const Real inverse_norm = norm_inf(inverse_);
    residual_               = inverse_residual(h, transform_, b, inverse_);
    if (!(inverse_norm * norm_inf(b) < 1 / grid_budget && residual_ < grid_budget)) {
        throw std::invalid_argument("periodic cell has insufficient fractional precision");
    }
    // Bound ||B^{-1} - A||_inf by the geometric series in I - A B.
    inverse_error_ = residual_ / (1 - residual_) * inverse_norm;
    shortest_      = vector3::norm(search({}, true));
    if (!(shortest_ > 0)) { throw std::invalid_argument("singular periodic lattice"); }
    // Two distinct images inside this sphere would differ by less than
    // the shortest lattice length. Round the bound inward for near ties.
    const Real radius = .5 * shortest_ * (1 - 64 * (residual_ + epsilon));
    safe_radius2_     = radius * radius;
}

Real PeriodicCell::inverse_norm_bound() const {
    // B = h U. Image indices refer to h, so h^-1 = U B^-1 even for a large shear.
    const Real transform = orthorhombic_ ? 1 : norm_inf(transform_);
    return transform * (norm_inf(inverse_) + inverse_error_) * (1 + 32 * epsilon);
}

Vector3 PeriodicCell::fractional(const Vector3& position) const {
    for (Real x : position) {
        if (!std::isfinite(x)) { throw std::invalid_argument("nonfinite periodic coordinate"); }
    }
    const Real error = (inverse_error_ + 8 * epsilon * norm_inf(inverse_)) * norm_inf(position);
    if (!(error < grid_budget)) {
        throw std::invalid_argument("periodic coordinate has insufficient fractional precision");
    }
    return matrix3::transform(inverse_, position);
}

Vector3 PeriodicCell::search(const Vector3& raw, bool shortest) const {
    if (!shortest && vector3::squared_norm(raw) < safe_radius2_) { return raw; }
    auto base = fractional(raw);
    for (auto& x : base) { x = checked_shift(std::floor(x + .5)); }
    const auto local = residual(h_, raw, original_shift(transform_, base));
    if (!shortest && vector3::squared_norm(local) < safe_radius2_) { return local; }

    const Real scale   = norm_inf(frame_.upper) + norm_inf(local);
    const Real padding = 256 * (residual_ + epsilon) * scale * scale +
                         256 * epsilon * scale * (norm_inf(raw) + norm_inf(h_) * (1 + norm_inf(base)));
    return ImageSearch<false>(h_, transform_, frame_, raw, base, local, padding, shortest).run();
}

Vector3 PeriodicCell::displacement(const Vector3& raw) const {
    if (!orthorhombic_) { return search(raw, false); }
    // Keep the original GeneralFF bonded convention at an exact half edge.
    Vector3 d{};
    for (int k = 0; k < 3; ++k) {
        d[k] = raw[k] - h_[4 * k] * std::round(raw[k] / h_[4 * k]);
        if (!std::isfinite(d[k])) { throw std::invalid_argument("nonfinite periodic displacement"); }
    }
    return d;
}

Vector3 PeriodicCell::unique_displacement(const Vector3& raw) const {
    // Fractional coordinates only seed the search. There is no grid
    // precision requirement or safe-radius shortcut for the two-image test.
    auto base = matrix3::transform(inverse_, raw);
    for (auto& x : base) { x = checked_shift(std::floor(x + .5)); }
    if (orthorhombic_) {
        const auto d      = residual<true>(h_, raw, base);
        Real       gap    = std::numeric_limits<Real>::infinity();
        Real       scale2 = 0;
        for (int i = 0; i < 3; ++i) {
            const Real length = h_[4 * i];
            scale2 += length * length;
            gap = std::min(gap, length * (length - 2 * std::abs(d[i])));
        }
        if (!(gap > image_tolerance * (scale2 + vector3::squared_norm(d) + gap))) {
            throw std::domain_error("ambiguous periodic image in collective variable");
        }
        return d;
    }

    const auto local   = residual<true>(h_, raw, original_shift(transform_, base));
    const Real scale   = norm_inf(frame_.upper) + norm_inf(local);
    const Real padding = 256 * (residual_ + epsilon) * scale * scale +
                         256 * epsilon * scale * (norm_inf(raw) + norm_inf(h_) * (1 + norm_inf(base)));
    return ImageSearch<true>(h_, transform_, frame_, raw, base, local, padding, false).run();
}

PeriodicCell::Bin PeriodicCell::grid_shape(Real radius, int max_bins) const {
    if (!(radius > 0 && std::isfinite(radius)) || max_bins <= 0) {
        throw std::invalid_argument("invalid periodic grid radius or size");
    }
    Bin shape{};
    for (int i = 0; i < 3; ++i) {
        // A Cartesian separation below radius spans at most this width in
        // fractional coordinate i, including two binning and rounding errors.
        const Real width = radius * (row_norm(inverse_, i) + inverse_error_) * (1 + 32 * epsilon) + 4 * grid_budget;
        shape[i]         = static_cast<int>(std::clamp(std::floor(1 / width), 1., static_cast<Real>(max_bins)));
    }
    return shape;
}

PeriodicCell::Bin PeriodicCell::grid_cell(const Vector3& position, const Bin& shape) const {
    const auto x = fractional(position);
    Bin        cell{};
    for (int i = 0; i < 3; ++i) {
        const Real bin = std::floor((x[i] - std::floor(x[i])) * shape[i]);
        cell[i]        = bin >= shape[i] ? 0 : static_cast<int>(bin);
    }
    return cell;
}

}  // namespace psiqmd::pimd
