#pragma once

/**
 * @file bonded_kernels.h
 * @brief Energy, gradient, and virial for the bonded terms of the general force
 *        field: harmonic bonds, harmonic angles (+ Urey-Bradley), periodic
 *        (Fourier) proper/improper dihedrals.
 *
 * All quantities are atomic units. Each kernel accumulates into V (energy),
 * `dV` (gradient dU/dx; force = -dV) and, when `vir` is non-null, the 3x3 virial
 * `Vir[a*3+b] += sum_n (r_n)_a (F_n)_b`, written in a translation-invariant /
 * PBC-safe form using only bond displacement vectors.
 *
 * `Delta` is a callable `Vector3(int a, int b)` returning the
 * minimum-image displacement r_a - r_b. In vacuum it is a plain difference; the
 * same kernels work under PBC by passing a minimum-image delta.
 *
 * Only periodic proper and improper torsions are supported.
 */

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "core/math/Vector3.h"
#include "topology.h"

namespace psiqmd::pimd::generalff {
namespace bonded {

inline constexpr Real angle_sin_squared_floor = 1e-12;

/// Accumulate one two-body harmonic interaction U = 0.5 k (r - r0)^2 between
/// atoms (ai, aj). Shared by bonds and Urey-Bradley 1-3 springs.
inline void accumulate_harmonic_pair(int ai, int aj, Real k, Real r0, Real& V, Real* dV, Real* vir, const Vector3& d,
                                     Real r) {
    if (!(r > 0)) { throw std::domain_error("GeneralFF zero bond length"); }
    const Real dr = r - r0;
    V += 0.5 * k * dr * dr;
    if (dV == nullptr) { return; }
    const Real fr = k * dr / r;  // (dU/dr)/r
    Vector3    Fi;               // Force on atom i, hartree/bohr.
    for (int a = 0; a < 3; ++a) {
        const Real g = fr * d[a];  // dU/d(r_i)_a
        dV[3 * ai + a] += g;
        dV[3 * aj + a] -= g;
        Fi[a] = -g;
    }
    if (vir != nullptr) {
        for (int a = 0; a < 3; ++a) {
            for (int b = 0; b < 3; ++b) { vir[a * 3 + b] += d[a] * Fi[b]; }
        }
    }
}

template <class Delta>
inline void accumulate_harmonic_pair(int ai, int aj, Real k, Real r0, Real& V, Real* dV, Real* vir,
                                     const Delta& delta) {
    const auto d = delta(ai, aj);
    accumulate_harmonic_pair(ai, aj, k, r0, V, dV, vir, d, vector3::norm(d));
}

template <class Delta>
inline void accumulate_bond(const BondTerm& t, Real& V, Real* dV, Real* vir, const Delta& delta) {
    accumulate_harmonic_pair(t.i, t.j, t.k, t.r0, V, dV, vir, delta);
}

template <class Delta>
inline void accumulate_angle(const AngleTerm& t, Real& V, Real* dV, Real* vir, const Delta& delta, const Vector3& a,
                             const Vector3& b, Real ra, Real rb, Real cosT) {
    cosT             = std::max(Real(-1.0), std::min(Real(1.0), cosT));
    const Real theta = std::acos(cosT);
    const Real dth   = theta - t.theta0;
    V += 0.5 * t.k_theta * dth * dth;

    if (t.k_ub != 0.0) {  // optional Urey-Bradley 1-3 spring
        accumulate_harmonic_pair(t.i, t.k, t.k_ub, t.r_ub0, V, dV, vir, delta);
    }

    if (dV == nullptr) { return; }
    const Real sinT = std::sqrt(std::max(angle_sin_squared_floor, Real(1.0) - cosT * cosT));
    const Real pref = t.k_theta * dth / sinT;
    Vector3    Fi;  // Force on atom i, hartree/bohr.
    Vector3    Fk;  // Force on atom k, hartree/bohr.
    for (int x = 0; x < 3; ++x) {
        const Real gi = -pref * (b[x] / (ra * rb) - cosT * a[x] / (ra * ra));  // dU/d(r_i)
        const Real gk = -pref * (a[x] / (ra * rb) - cosT * b[x] / (rb * rb));  // dU/d(r_k)
        dV[3 * t.i + x] += gi;
        dV[3 * t.k + x] += gk;
        dV[3 * t.j + x] -= (gi + gk);  // gradient sums to zero
        Fi[x] = -gi;
        Fk[x] = -gk;
    }
    if (vir != nullptr) {  // W = r_ij (x) F_i + r_kj (x) F_k
        for (int x = 0; x < 3; ++x) {
            for (int y = 0; y < 3; ++y) { vir[x * 3 + y] += a[x] * Fi[y] + b[x] * Fk[y]; }
        }
    }
}

// Precomputed-geometry overloads above let callers validate and reuse the same
// minimum-image displacements, lengths and cosine. The ordinary entry points
// retain their existing arithmetic and Urey-Bradley accumulation order.
template <class Delta>
inline void accumulate_angle(const AngleTerm& t, Real& V, Real* dV, Real* vir, const Delta& delta) {
    const auto a  = delta(t.i, t.j);
    const auto b  = delta(t.k, t.j);
    const Real ra = vector3::norm(a);
    const Real rb = vector3::norm(b);
    if (!(ra > 0 && rb > 0)) { throw std::domain_error("GeneralFF undefined angle"); }
    accumulate_angle(t, V, dV, vir, delta, a, b, ra, rb, vector3::dot(a, b) / (ra * rb));
}

template <class Delta>
inline void accumulate_dihedral(const DihedralTerm& t, Real& V, Real* dV, Real* vir, const Delta& delta) {
    if (t.kind != DihedralKind::Periodic && t.kind != DihedralKind::PeriodicImproper) {
        throw std::invalid_argument("unsupported GeneralFF dihedral kind");
    }
    // Blondel-Karplus / GROMACS do_dih_fup formulation.
    const auto rij    = delta(t.i, t.j);
    const auto rkj    = delta(t.k, t.j);
    const auto rkl    = delta(t.k, t.l);
    const auto m      = vector3::cross(rij, rkj);
    const auto n      = vector3::cross(rkj, rkl);
    const Real m2     = vector3::squared_norm(m);
    const Real n2     = vector3::squared_norm(n);
    const Real rkjlen = vector3::norm(rkj);

    if (!(m2 > 0 && n2 > 0)) { throw std::domain_error("GeneralFF undefined dihedral"); }
    const Real orientation = vector3::dot(rij, n);
    const Real dot_normals = vector3::dot(m, n);
    const Real cosphi      = dot_normals / std::sqrt(m2 * n2);
    // Keep the existing acos arithmetic away from coplanarity. Near zero
    // or pi it amplifies roundoff after a lattice translation. Use sine
    // and cosine with the common factor |m| |n| in that limit.
    Real phi = 1 - cosphi * cosphi < angle_sin_squared_floor ? std::atan2(rkjlen * std::abs(orientation), dot_normals)
                                                             : std::acos(cosphi);
    if (orientation < 0) { phi = -phi; }

    Real ddphi = 0.0;  // dU/dphi
    for (std::size_t s = 0; s < t.k_n.size(); ++s) {
        const Real arg = t.n_n[s] * phi - t.delta_n[s];
        V += t.k_n[s] * (1.0 + std::cos(arg));
        ddphi += -t.k_n[s] * t.n_n[s] * std::sin(arg);
    }
    if (dV == nullptr) { return; }

    const Real a = -ddphi * rkjlen / m2;
    const Real b = ddphi * rkjlen / n2;
    const Real p = vector3::dot(rij, rkj) / (rkjlen * rkjlen);
    const Real q = vector3::dot(rkl, rkj) / (rkjlen * rkjlen);

    // Cartesian forces on the four atoms, hartree/bohr.
    Vector3 Fi;
    Vector3 Fj;
    Vector3 Fk;
    Vector3 Fl;
    for (int x = 0; x < 3; ++x) {
        Fi[x]        = a * m[x];
        Fl[x]        = b * n[x];
        const Real s = p * Fi[x] - q * Fl[x];
        Fj[x]        = -Fi[x] + s;
        Fk[x]        = -Fl[x] - s;
    }
    for (int x = 0; x < 3; ++x) {
        dV[3 * t.i + x] -= Fi[x];
        dV[3 * t.j + x] -= Fj[x];
        dV[3 * t.k + x] -= Fk[x];
        dV[3 * t.l + x] -= Fl[x];
    }
    if (vir != nullptr) {  // W = r_ij (x) F_i + r_kj (x) (F_k+F_l) - r_kl (x) F_l
        for (int x = 0; x < 3; ++x) {
            for (int y = 0; y < 3; ++y) {
                vir[x * 3 + y] += rij[x] * Fi[y] + rkj[x] * (Fk[y] + Fl[y]) - rkl[x] * Fl[y];
            }
        }
    }
}

}  // namespace bonded
}  // namespace psiqmd::pimd::generalff
