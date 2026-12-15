#pragma once

/**
 * @file PeriodicCell.h
 * @brief Geometry of one instantaneous periodic cell. All vectors are Cartesian in bohr.
 */

#include <array>

#include "core/math/Matrix3.h"

namespace psiqmd::pimd {

// Positive-diagonal QR factorization of a nonsingular column basis h = Q R.
// Rotate positions by Q^T into the x-aligned frame required by helPME.
struct LatticeFrame {
    Matrix3 qt;     // [3,3] orthogonal matrix Q^T, row-major
    Matrix3 upper;  // [3,3] lattice vectors in the rotated frame, columns in bohr
};

LatticeFrame align_lattice(const Matrix3& h);

// Nonzero finite volume of a right-handed lattice in bohr^3.
Real cell_volume(const Matrix3& h);

// Exact positive diagonal test for the axis-aligned fast path.
bool diagonal_cell(const Matrix3& h);

// Geometry for the lattice h Z^3, row-major with lattice vectors in columns.
// Reduction preserves the supplied basis for electrostatics. Its integer transform
// and triangular factors are private to the closest-image search and grid.
class PeriodicCell {
   public:
    using Bin = std::array<int, 3>;

    explicit PeriodicCell(const Matrix3& h);
    const Matrix3& matrix() const { return h_; }
    bool           orthorhombic() const { return orthorhombic_; }
    Real           volume() const { return volume_; }
    Real           shortest_vector() const { return shortest_; }

    /// Upper bound on the infinity norm of the inverse input lattice, in bohr^-1.
    Real inverse_norm_bound() const;

    // Minimum-length raw - h n. For triclinic ties choose the lexicographically
    // smallest shift n in the original basis. Each call uses local workspace.
    Vector3 displacement(const Vector3& raw) const;

    /// CV query rejecting nonunique images using the two smallest squared distances.
    Vector3 unique_displacement(const Vector3& raw) const;

    // Reduced fractional grid. A pair closer than radius lies in the same or
    // adjacent periodic bins. Only use a shape returned for this cell.
    Bin grid_shape(Real radius, int max_bins) const;
    Bin grid_cell(const Vector3& position, const Bin& shape) const;

   private:
    Vector3 fractional(const Vector3& position) const;
    Vector3 search(const Vector3& raw, bool shortest) const;

    Matrix3 h_;             // [3,3] original cell, bohr
    Real    volume_;        // det h in bohr^3
    bool    orthorhombic_;  // Positive diagonal fast path
    Real    shortest_;      // Minimum nonzero lattice length in bohr

    // Real-space caches for the reduced basis B = h U.
    Matrix3      transform_{};      // [3,3] exactly represented integer U
    Matrix3      inverse_{};        // [3,3] B^{-1}, bohr^-1
    LatticeFrame frame_{};          // QR factors of B
    Real         residual_{};       // Infinity-norm bound for I - inverse_ B
    Real         inverse_error_{};  // Absolute infinity-norm error of inverse_, bohr^-1
    Real         safe_radius2_{};   // Squared unique-image radius, bohr^2
};

}  // namespace psiqmd::pimd
