#pragma once

/**
 * @file topology.h
 * @brief Format-agnostic internal topology/parameter container for the general
 *        (AMBER/OPLS/GROMACS-class) classical force field.
 *
 * Both readers convert coordinates, parameters and masses to atomic units.
 * The model and its kernels consume the resulting topology in source atom order.
 * Angles are in radians.
 */

#include <cstdint>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#include "core/types/scalar.h"

namespace psiqmd::pimd::generalff {

/// One atom. `lj_type` indexes the LJ type axis of LJTypeTable.
struct AtomRecord {
    int         lj_type = 0;        ///< 0-based LJ type index
    Real        charge  = 0.0;      ///< partial charge, elementary-charge units (au)
    Real        mass    = 0.0;      ///< mass in m_e (au)
    int         mol_id  = 0;        ///< owning molecule index, [0, nmol)
    std::string name;               ///< topology atom name in source order
    int         atomic_number = 0;  ///< explicit topology element for isotope selection, zero if unavailable
};

/// Canonical LJ pair interaction, C12/C6 form: U(r) = C12/r^12 - C6/r^6.
/// Both Lorentz-Berthelot-combined and explicit nbfix pairs reduce to this, so
/// the kernel never branches on the source combination rule.
struct LJPairEntry {
    Real C12 = 0.0;  ///< au: Hartree * Bohr^12
    Real C6  = 0.0;  ///< au: Hartree * Bohr^6
};

/// Symmetric per-type-pair LJ tables stored as a flat upper triangle.
struct LJTypeTable {
    int                      n_types = 0;
    std::vector<LJPairEntry> pairs;    ///< n_types*(n_types+1)/2 entries
    std::vector<LJPairEntry> pairs14;  ///< same shape; UNSCALED 1-4 LJ base

    /// Flat index of the unordered type pair (ti, tj).
    int pair_index(int ti, int tj) const {
        if (ti > tj) { std::swap(ti, tj); }
        return ti * n_types - (ti * (ti - 1)) / 2 + (tj - ti);
    }
    const LJPairEntry& pair(int ti, int tj) const { return pairs[pair_index(ti, tj)]; }
    const LJPairEntry& pair14(int ti, int tj) const { return pairs14[pair_index(ti, tj)]; }
};

/// Harmonic bond: U = 0.5 * k * (r - r0)^2.
struct BondTerm {
    int  i  = 0;
    int  j  = 0;
    Real k  = 0.0;  ///< au: Hartree / Bohr^2
    Real r0 = 0.0;  ///< au: Bohr
};

/// Harmonic angle about vertex j: U = 0.5 * k_theta * (theta - theta0)^2,
/// plus an optional Urey-Bradley 1-3 spring (k_ub == 0 disables it).
struct AngleTerm {
    int  i       = 0;
    int  j       = 0;
    int  k       = 0;
    Real k_theta = 0.0;  ///< au: Hartree / rad^2
    Real theta0  = 0.0;  ///< rad
    Real k_ub    = 0.0;  ///< au: Hartree / Bohr^2 (0 => no UB)
    Real r_ub0   = 0.0;  ///< au: Bohr
};

/// Dihedral functional form selector. Propers and impropers share this struct;
/// `kind` selects which parameter arrays are active.
enum class DihedralKind {
    Periodic,           ///< proper Fourier:  sum_n k_n (1 + cos(n*phi - delta_n))
    RyckaertBellemans,  ///< proper RB:        sum_{n=0..5} C_n * cos(psi)^n, psi = phi - pi
    HarmonicImproper,   ///< improper:         0.5 * k_harm * (xi - xi0)^2
    PeriodicImproper    ///< improper:         sum_n k_n (1 + cos(n*phi - delta_n))
};

/// One dihedral (proper or improper). For Periodic/PeriodicImproper the three
/// parallel arrays hold one entry per Fourier term; each AMBER record
/// becomes a separate term.
struct DihedralTerm {
    int          i    = 0;
    int          j    = 0;
    int          k    = 0;
    int          l    = 0;
    DihedralKind kind = DihedralKind::Periodic;

    // Periodic / PeriodicImproper:
    std::vector<Real> k_n;      ///< amplitudes, au: Hartree
    std::vector<Real> delta_n;  ///< phases, rad
    std::vector<int>  n_n;      ///< periodicities (>= 1)

    // RyckaertBellemans:
    std::vector<Real> rb_C;  ///< C0..C5, au: Hartree

    // HarmonicImproper:
    Real k_harm = 0.0;  ///< au: Hartree / rad^2
    Real xi0    = 0.0;  ///< rad
};

/// Explicit scaled 1-4 pair. Scales are stored as MULTIPLIERS (GROMACS
/// convention): AMBER's SCEE/SCNB divisors (1.2, 2.0) are inverted at read time
/// to (1/1.2, 1/2.0).
struct Pair14 {
    int  i    = 0;
    int  j    = 0;
    Real scee = 1.0;  ///< Coulomb 1-4 multiplier
    Real scnb = 1.0;  ///< LJ 1-4 multiplier
};

/// Complete system description consumed by GeneralFFModel.
struct Topology {
    int              Natom = 0;
    int              nmol  = 0;
    std::vector<int> mol_list;  ///< atoms per molecule, [nmol]; sum == Natom

    std::vector<AtomRecord>   atoms;  ///< [Natom]
    LJTypeTable               lj;
    std::vector<BondTerm>     bonds;
    std::vector<AngleTerm>    angles;
    std::vector<DihedralTerm> dihedrals;  ///< propers and impropers

    /// Per-atom symmetric exclusion sets (including scaled 1-4 pairs). Membership is
    /// stored both ways so `exclusions[i].count(j)` is an O(1) query; the
    /// subtraction pass guards on `j > i` to touch each pair once.
    std::vector<std::unordered_set<int>> exclusions;  ///< [Natom]

    std::vector<Pair14> pairs14;  ///< explicit scaled 1-4 pairs

    /// Initial cell from the coordinate file. Column vectors a, b, c in au
    /// (row-major: box_tensor[d*3 + axis]), lattice vectors in columns.
    Real              box_tensor[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
    bool              has_box       = false;
    std::vector<Real> coords;  ///< initial coordinates, [Natom*3] au (Bohr)
};

}  // namespace psiqmd::pimd::generalff
