#include "solver/cv/ScalarCollectiveVariable.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "core/math/Matrix3.h"
#include "core/math/Vector3.h"
#include "core/types/NumericalFailure.h"

namespace psiqmd::pimd::cv {

namespace {
using vector3::cross;
using vector3::dot;

Vector3 scale(Real k, const Vector3& a) { return {k * a[0], k * a[1], k * a[2]}; }
Vector3 add(const Vector3& a, const Vector3& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
Vector3 subtract(const Vector3& a, const Vector3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }

Real length(const Vector3& a, Real epsilon) {
    const Real r = vector3::norm(a);
    if (!(std::isfinite(r) && r > epsilon)) { throw std::domain_error("singular CV bond"); }
    return r;
}

// The sine of the included angle controls the conditioning of the unit normal.
Real area(const Vector3& normal, Real a, Real b, Real sine_epsilon) {
    const Real r = vector3::norm(normal);
    if (!(std::isfinite(r) && r > a * b * sine_epsilon)) {
        throw std::domain_error("collinear CV bonds or degenerate plane");
    }
    return r;
}
}  // namespace

GeometryContext::GeometryContext(ConstView cell) {
    if (cell.empty()) { return; }
    const auto h     = matrix3::from_view(cell);
    const auto frame = align_lattice(h);
    Real       scale = 0;
    for (Real x : h) { scale = std::max(scale, std::abs(x)); }
    const Real threshold = 1e-12 * scale;
    if (!(matrix3::determinant(h) > threshold * scale * scale &&
          std::min({frame.upper[0], frame.upper[4], frame.upper[8]}) > threshold)) {
        throw std::invalid_argument("singular or ill-conditioned CV cell");
    }
    cell_.emplace(h);
}

Vector3 GeometryContext::displacement(const Vector3& from, const Vector3& to) const {
    const auto raw = subtract(to, from);
    return cell_ ? cell_->unique_displacement(raw) : raw;
}

void Workspace::add(std::size_t index, Real derivative) {
    if (derivative == 0) { return; }
    for (auto& entry : entries_) {
        if (entry.index == index) {
            entry.derivative += derivative;
            if (entry.derivative == 0) {
                entry = entries_.back();
                entries_.pop_back();
            }
            return;
        }
    }
    entries_.push_back({index, derivative});
}

void ScalarCollectiveVariable::evaluate(ConstView coordinates, const GeometryContext& geometry, Workspace& work) const {
    if (coordinates.size() != ndof_ || geometry.periodic() != periodic_ || work.entries_.capacity() < capacity_) {
        throw std::invalid_argument("incompatible CV coordinates, geometry or workspace");
    }
    work.entries_.clear();
    work.affine_ = 0;
    work.value_  = accumulate(coordinates, geometry, 1, work);
    if (!std::isfinite(work.value_) || !std::isfinite(work.affine_)) { throw NumericalFailure("nonfinite CV"); }
    for (const auto& entry : work.entries_) {
        if (!std::isfinite(entry.derivative)) { throw NumericalFailure("nonfinite CV Jacobian"); }
    }
}

// Definitions and atom orientation follow opendf 5cb1cca7, reaction_coordinate.cpp.
// Away from an image switch a bond's integer lattice shift is constant.
Real ScalarCollectiveVariable::accumulate(ConstView x, const GeometryContext& geometry, Real factor,
                                          Workspace& work) const {
    if (type_ == Type::combination) {
        Real value = offset_;
        for (const auto& term : terms_) {
            value += term.coefficient * term.coordinate->accumulate(x, geometry, factor * term.coefficient, work);
        }
        return value;
    }

    if (type_ == Type::component) {
        const Real value = x[indices_[0]];
        work.add(indices_[0], factor);
        if (affine_) { work.affine_ += factor * value; }
        return value;
    }

    const auto bond = [&](int i, int j) {
        return geometry.displacement(vector3::load(x.data() + 3 * indices_[i]),
                                     vector3::load(x.data() + 3 * indices_[j]));
    };
    const auto gradient = [&](int atom, const Vector3& g) {
        for (int k = 0; k < 3; ++k) { work.add(3 * indices_[atom] + k, factor * g[k]); }
    };

    if (type_ == Type::distance || type_ == Type::difference) {
        const auto distance = [&](int i, int j, Real sign) {
            const auto d = bond(i, j);
            const Real r = length(d, epsilon_);
            gradient(i, scale(-sign / r, d));
            gradient(j, scale(sign / r, d));
            return sign * r;
        };
        const int end   = type_ == Type::distance ? 1 : 2;
        Real      value = distance(0, end, 1);
        if (type_ == Type::difference) { value += distance(1, end, -1); }
        work.affine_ += factor * value;
        return value;
    }

    if (type_ == Type::angle) {
        const auto u      = bond(1, 0);
        const auto v      = bond(1, 2);
        const Real a      = length(u, epsilon_);
        const Real b      = length(v, epsilon_);
        const auto normal = cross(u, v);
        const Real s      = area(normal, a, b, sine_epsilon_);
        const auto n      = scale(1 / s, normal);
        const auto g0     = scale(1 / (a * a), cross(u, n));
        const auto g2     = scale(1 / (b * b), cross(n, v));
        gradient(0, g0);
        gradient(1, scale(-1, add(g0, g2)));
        gradient(2, g2);
        return std::atan2(s, dot(u, v));
    }

    if (type_ == Type::plane) {
        // d(n/|n|) projects dn onto the plane and divides it by |n|.
        const auto r       = bond(1, 0);
        const auto u       = bond(1, 2);
        const auto v       = bond(1, 3);
        const auto normal  = cross(u, v);
        const Real s       = area(normal, length(u, epsilon_), length(v, epsilon_), sine_epsilon_);
        const auto n       = scale(1 / s, normal);
        const Real value   = dot(r, n);
        const auto tangent = scale(1 / s, subtract(r, scale(value, n)));
        const auto g2      = cross(v, tangent);
        const auto g3      = cross(tangent, u);
        gradient(0, n);
        gradient(1, scale(-1, add(n, add(g2, g3))));
        gradient(2, g2);
        gradient(3, g3);
        work.affine_ += factor * value;
        return value;
    }

    // Oriented twist from a x b to b x c about the central bond b.
    // Rotating the entire chain cannot change this angle. This fixes the
    // b derivative in terms of the two terminal bond derivatives.
    const auto a  = bond(0, 1);
    const auto b  = bond(1, 2);
    const auto c  = bond(2, 3);
    const Real l  = length(b, epsilon_);
    const auto n  = cross(a, b);
    const auto m  = cross(b, c);
    const Real s1 = area(n, length(a, epsilon_), l, sine_epsilon_);
    const Real s2 = area(m, l, length(c, epsilon_), sine_epsilon_);
    const auto ga = scale(l / s1, scale(1 / s1, n));
    const auto gc = scale(l / s2, scale(1 / s2, m));
    const auto gb = scale(-1 / (l * l), add(scale(dot(a, b), ga), scale(dot(c, b), gc)));
    gradient(0, scale(-1, ga));
    gradient(1, subtract(ga, gb));
    gradient(2, subtract(gb, gc));
    gradient(3, gc);
    return std::atan2(dot(cross(n, m), scale(1 / l, b)), dot(n, m));
}

}  // namespace psiqmd::pimd::cv
