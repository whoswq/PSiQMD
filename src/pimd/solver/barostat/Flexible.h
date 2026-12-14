// Diagonal and upper triangular affine subflows, with a frozen rate A = B/W.
#pragma once

#include "solver/barostat/Barostat.h"

namespace psiqmd::pimd {

// exp(dt A) and phi1(dt A) for h, R or their momentum counterparts.
// For Ek momentum, replace A by -(A + tr(A) I / ndof).
MatrixEvolution position_evolution(ConstView snapshot, Real dt_over_mass);
MatrixEvolution momentum_evolution(ConstView snapshot, Real dt_over_mass, std::size_t ndof);

// All arrays are complete disjoint Cartesian triples. Apply the linear map to
// each atom, adding the exact constant velocity / force integral in drift / kick.
void flexible_scale(View values, const Matrix3& map);
void flexible_drift(ParticleState& particles, ConstView mass, const MatrixEvolution& map, Real dt);
void flexible_kick(View momentum, ConstView gradient, const MatrixEvolution& map, Real dt);

}  // namespace psiqmd::pimd
