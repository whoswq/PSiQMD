#include "solver/pathintegral/Representation.h"

#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>

#include "core/math/constants.h"
#include "core/state/PhaseSpace.h"

namespace psiqmd::pimd::pathintegral {

namespace {
using Matrix = Eigen::Matrix<Real, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

void require_arrays(ConstView in, View out, std::size_t expected) {
    if (in.size() != expected || out.size() != expected || !in.data() || !out.data()) {
        throw std::invalid_argument("invalid path transform storage");
    }
    const std::less<const Real*> before;
    if (before(in.begin(), out.end()) && before(out.begin(), in.end())) {
        throw std::invalid_argument("overlapping path transform arrays");
    }
}

// Preserve the opendf real Fourier ordering, including the negative first Nyquist entry.
void uniform_basis(View modes, View spectrum) {
    const auto n        = spectrum.size();
    const Real flat     = std::sqrt(1.0 / n);
    const Real harmonic = std::sqrt(2.0 / n);
    std::fill_n(modes.begin(), n, flat);
    for (std::size_t k = 1; k < n; ++k) {
        const Real theta = units::two_pi * k / n;
        spectrum[k]      = 2 * (1 - std::cos(theta));
        for (std::size_t s = 0; s < n; ++s) {
            Real value;
            if (2 * k == n) {
                value = s % 2 ? flat : -flat;
            } else {
                const Real phase = units::two_pi * k * s / n;
                value            = harmonic * (2 * k < n ? std::cos(phase) : std::sin(phase));
            }
            modes[k * n + s] = value;
        }
    }
}

void weighted_basis(ConstView links, View modes, View spectrum) {
    const auto n       = links.size();
    Matrix     laplace = Matrix::Zero(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        const auto j         = (i + n - 1) % n;
        const Real stiffness = 1 / links[i];
        laplace(i, i) += stiffness;
        laplace(j, j) += stiffness;
        laplace(i, j) -= stiffness;
        laplace(j, i) -= stiffness;
    }
    if (!laplace.allFinite()) { throw std::invalid_argument("overflow in path spring matrix"); }
    Eigen::SelfAdjointEigenSolver<Matrix> solver(laplace);
    if (solver.info() != Eigen::Success || !(solver.eigenvalues()[1] > 0)) {
        throw std::invalid_argument("unresolved weighted path modes");
    }
    Eigen::Map<Matrix> rows(modes.data(), n, n);
    rows = solver.eigenvectors().transpose();
    rows.row(0).setConstant(1 / std::sqrt(Real(n)));
    std::copy_n(solver.eigenvalues().data(), n, spectrum.begin());
    spectrum[0] = 0;
}
}  // namespace

Transform::Transform(Representation basis, bool scaled, ConstView links, ConstView physical_mass, Real beta)
    : mass(phase_size(links.size(), physical_mass.size())),
      omega2(links.size()),
      basis_(basis),
      ndof_(physical_mass.size()),
      scale_(scaled ? std::sqrt(Real(links.size())) : 1),
      links_(links.begin(), links.end()) {
    const auto n      = links.size();
    const Real spring = n / (beta * beta);
    if (!(beta > 0 && spring > 0 && std::isfinite(spring))) {
        throw std::invalid_argument("invalid inverse temperature");
    }
    if (scaled && basis != Representation::normal_mode) { throw std::invalid_argument("scaled requires normal_mode"); }
    bool uniform = true;
    for (Real link : links) {
        if (!(link > 0 && std::isfinite(link) && std::isfinite(1 / link))) {
            throw std::invalid_argument("invalid path link");
        }
        uniform &= link == 1;
    }
    if (n == 1 && !uniform) { throw std::invalid_argument("one bead requires one unit link"); }
    if (basis == Representation::primitive && !uniform) {
        throw std::invalid_argument("primitive requires uniform links");
    }
    if (basis == Representation::staging) {
        bridge_.resize(n);
    } else {
        modes.resize(checked_product(n, n));
        eigenvalues_.resize(n);
        if (uniform) {
            uniform_basis(modes, eigenvalues_);
        } else {
            weighted_basis(links, modes, eigenvalues_);
            restore_modes(modes);
        }
    }

    Real elapsed = 0;
    for (std::size_t i = 0; i < n; ++i) {
        Real factor = 1;
        if (basis == Representation::staging) {
            // The conditional Gaussian for bead i has precision 1/elapsed + 1/next.
            const Real next = links[(i + 1) % n];
            bridge_[i]      = elapsed / (elapsed + next);
            if (i) { factor = (elapsed + next) / (elapsed * next); }
            omega2[i] = i ? spring : 0;
            elapsed += next;
        } else {
            omega2[i] = spring * eigenvalues_[i] * (scaled ? n : 1);
        }
        if (i && !(omega2[i] > 0 && std::isfinite(omega2[i]))) {
            throw std::invalid_argument("invalid spring frequency");
        }
        for (std::size_t j = 0; j < ndof_; ++j) {
            const Real m = factor * physical_mass[j];
            if (!(m > 0 && std::isfinite(m))) { throw std::invalid_argument("invalid sampling mass"); }
            mass[i * ndof_ + j] = m;
        }
    }
}

void Transform::restore_modes(ConstView saved) {
    if (basis_ != Representation::normal_mode || saved.size() != modes.size()) {
        throw std::invalid_argument("unexpected normal-mode basis shape");
    }
    const auto                     n = links_.size();
    const Eigen::Map<const Matrix> u(saved.data(), n, n);
    const Real                     tol = 128 * n * std::numeric_limits<Real>::epsilon();
    if (!u.allFinite() || (u.row(0).array() - 1 / std::sqrt(Real(n))).abs().maxCoeff() > tol ||
        (u * u.transpose() - Matrix::Identity(n, n)).cwiseAbs().maxCoeff() > tol) {
        throw std::invalid_argument("invalid orthogonal normal-mode basis or centroid");
    }
    const Real max_eigenvalue = *std::max_element(eigenvalues_.begin(), eigenvalues_.end());
    for (std::size_t k = 0; k < n; ++k) {
        for (std::size_t i = 0; i < n; ++i) {
            const auto j = (i + 1) % n;
            const Real v = (u(k, i) - u(k, (i + n - 1) % n)) / links_[i] + (u(k, i) - u(k, j)) / links_[j];
            if (!(std::abs(v - eigenvalues_[k] * u(k, i)) <= tol * max_eigenvalue)) {
                throw std::invalid_argument("inconsistent normal-mode basis and path links");
            }
        }
    }
    if (saved.data() != modes.data()) { std::copy(saved.begin(), saved.end(), modes.begin()); }
}

void Transform::rotate(ConstView source, View destination, bool transpose) const {
    require_arrays(source, destination, mass.size());
    if (modes.empty()) { throw std::invalid_argument("rotation requires a modal basis"); }
    const auto                     n = links_.size();
    const Eigen::Map<const Matrix> u(modes.data(), n, n);
    const Eigen::Map<const Matrix> x(source.data(), n, ndof_);
    Eigen::Map<Matrix>             out(destination.data(), n, ndof_);
    if (transpose) {
        out.noalias() = u.transpose() * x;
    } else {
        out.noalias() = u * x;
    }
}

void Transform::to_modes(ConstView x, View q) const {
    if (basis_ == Representation::normal_mode) {
        rotate(x, q, false);
        for (Real& value : q) { value /= scale_; }
        return;
    }
    require_arrays(x, q, mass.size());
    std::copy(x.begin(), x.end(), q.begin());
    if (basis_ == Representation::primitive) { return; }
    for (std::size_t i = 1; i < links_.size(); ++i) {
        const auto next = (i + 1) % links_.size();
        for (std::size_t j = 0; j < ndof_; ++j) {
            q[i * ndof_ + j] -= x[j] + bridge_[i] * (x[next * ndof_ + j] - x[j]);
        }
    }
}

void Transform::to_beads(ConstView q, View x) const {
    if (basis_ == Representation::normal_mode) {
        rotate(q, x, true);
        for (Real& value : x) { value *= scale_; }
        return;
    }
    require_arrays(q, x, mass.size());
    std::copy(q.begin(), q.end(), x.begin());
    if (basis_ == Representation::primitive) { return; }
    for (std::size_t i = links_.size() - 1; i > 0; --i) {
        const auto next = (i + 1) % links_.size();
        for (std::size_t j = 0; j < ndof_; ++j) {
            x[i * ndof_ + j] += x[j] + bridge_[i] * (x[next * ndof_ + j] - x[j]);
        }
    }
}

void Transform::momentum_from_beads(ConstView bead_p, View p) const {
    if (basis_ == Representation::normal_mode) {
        rotate(bead_p, p, false);
        for (Real& value : p) { value *= scale_; }
        return;
    }
    require_arrays(bead_p, p, mass.size());
    std::copy(bead_p.begin(), bead_p.end(), p.begin());
    if (basis_ == Representation::primitive) { return; }
    // A displacement of the first staging row translates every bead equally.
    for (std::size_t i = 1; i < links_.size(); ++i) {
        for (std::size_t j = 0; j < ndof_; ++j) {
            const auto index = i * ndof_ + j;
            p[j] += bead_p[index];
            p[index] += bridge_[i - 1] * p[index - ndof_];
        }
    }
}

void Transform::momentum_to_beads(ConstView p, View bead_p) const {
    if (basis_ == Representation::normal_mode) {
        rotate(p, bead_p, true);
        for (Real& value : bead_p) { value /= scale_; }
        return;
    }
    require_arrays(p, bead_p, mass.size());
    std::copy(p.begin(), p.end(), bead_p.begin());
    if (basis_ == Representation::primitive) { return; }
    for (std::size_t i = 1; i < links_.size(); ++i) {
        for (std::size_t j = 0; j < ndof_; ++j) {
            const auto index = i * ndof_ + j;
            bead_p[index] -= bridge_[i - 1] * p[index - ndof_];
            bead_p[j] -= bead_p[index];
        }
    }
}

void Transform::project_gradient(ConstView sampling, View integration) const {
    momentum_from_beads(sampling, integration);
    for (Real& value : integration) { value /= links_.size(); }
}

}  // namespace psiqmd::pimd::pathintegral
