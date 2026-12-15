#include "topology_builder.h"

#include <algorithm>
#include <climits>
#include <numeric>
#include <set>
#include <vector>

#include "core/math/Matrix3.h"

namespace psiqmd::pimd::generalff {

namespace {

/// Report the first topology inconsistency to the file reader.
bool fail(std::string* err, const std::string& msg) {
    if (err != nullptr) { *err = msg; }
    return false;
}

bool in_range(int idx, int n) { return idx >= 0 && idx < n; }

}  // namespace

bool validate_topology(const Topology& topo, std::string* err) {
    const int natom = topo.Natom;
    if (natom <= 0 || natom > INT_MAX / 4) { return fail(err, "invalid atom count"); }

    if (static_cast<int>(topo.atoms.size()) != natom) { return fail(err, "atoms.size() != Natom"); }

    if (topo.nmol <= 0 || static_cast<int>(topo.mol_list.size()) != topo.nmol) {
        return fail(err, "mol_list size != nmol");
    }

    const auto mol_atom_sum = std::accumulate(topo.mol_list.begin(), topo.mol_list.end(), 0LL);
    if (mol_atom_sum != natom) {
        return fail(err,
                    "sum(mol_list) != Natom (" + std::to_string(mol_atom_sum) + " vs " + std::to_string(natom) + ")");
    }

    std::vector<int> actual_mol_counts(static_cast<std::size_t>(topo.nmol), 0);
    for (int i = 0; i < natom; ++i) {
        const auto& atom = topo.atoms[i];
        if (!in_range(atom.mol_id, topo.nmol)) {
            return fail(err, "atom " + std::to_string(i) + " mol_id out of range");
        }
        if (!(std::isfinite(atom.mass) && atom.mass > 0.0)) {
            return fail(err, "atom " + std::to_string(i) + " mass must be finite and positive");
        }
        if (atom.name.empty() || !std::isfinite(atom.charge)) {
            return fail(err, "missing atom name or invalid charge");
        }
        ++actual_mol_counts[atom.mol_id];
    }
    for (int mi = 0; mi < topo.nmol; ++mi) {
        if (topo.mol_list[mi] <= 0) {
            return fail(err, "molecule " + std::to_string(mi) + " must contain at least one atom");
        }
        if (actual_mol_counts[mi] != topo.mol_list[mi]) {
            return fail(err, "mol_list[" + std::to_string(mi) + "] != actual atom count (" +
                                 std::to_string(topo.mol_list[mi]) + " vs " + std::to_string(actual_mol_counts[mi]) +
                                 ")");
        }
    }

    // LJ table shape and per-atom type indices.
    const int n_types = topo.lj.n_types;
    if (n_types <= 0 || n_types > INT_MAX / n_types) { return fail(err, "invalid LJ type count"); }
    const auto n_pairs = static_cast<std::size_t>(n_types) * (n_types + 1) / 2;
    for (const auto* table : {&topo.lj.pairs, &topo.lj.pairs14}) {
        for (const auto& pair : *table) {
            if (!std::isfinite(pair.C12) || !std::isfinite(pair.C6)) { return fail(err, "nonfinite LJ parameter"); }
        }
    }
    if (topo.lj.pairs.size() != n_pairs) { return fail(err, "lj.pairs size mismatch"); }
    if (topo.lj.pairs14.size() != n_pairs) { return fail(err, "lj.pairs14 size mismatch"); }
    for (int i = 0; i < natom; ++i) {
        if (!in_range(topo.atoms[i].lj_type, n_types)) {
            return fail(err, "atom " + std::to_string(i) + " lj_type out of range");
        }
    }

    // Bonded-term index bounds.
    for (const auto& b : topo.bonds) {
        if (b.i == b.j || !in_range(b.i, natom) || !in_range(b.j, natom)) {
            return fail(err, "bond atom index out of range");
        }
        if (!(std::isfinite(b.k) && b.k >= 0.0)) {
            return fail(err, "bond force constant must be finite and nonnegative");
        }
        if (!(std::isfinite(b.r0) && b.r0 > 0.0)) {
            return fail(err, "bond equilibrium length must be finite and positive");
        }
        if (topo.atoms[b.i].mol_id != topo.atoms[b.j].mol_id) { return fail(err, "bond crosses molecule boundary"); }
    }
    for (const auto& a : topo.angles) {
        if (a.i == a.j || a.j == a.k || a.i == a.k || !in_range(a.i, natom) || !in_range(a.j, natom) ||
            !in_range(a.k, natom)) {
            return fail(err, "angle atom index out of range");
        }
        if (!(std::isfinite(a.k_theta) && a.k_theta >= 0.0)) {
            return fail(err, "angle force constant must be finite and nonnegative");
        }
        constexpr Real pi = 3.1415926535897932384626433832795;
        if (!(std::isfinite(a.theta0) && a.theta0 >= 0.0 && a.theta0 <= pi)) {
            return fail(err, "angle equilibrium value must be finite and in [0, pi]");
        }
        if (!(std::isfinite(a.k_ub) && a.k_ub >= 0.0)) {
            return fail(err, "Urey-Bradley force constant must be finite and nonnegative");
        }
        if (!(std::isfinite(a.r_ub0) && a.r_ub0 >= 0.0) || (a.k_ub > 0.0 && !(a.r_ub0 > 0.0))) {
            return fail(err, "Urey-Bradley equilibrium length must be finite and positive when enabled");
        }
        const int mol_id = topo.atoms[a.i].mol_id;
        if (mol_id != topo.atoms[a.j].mol_id || mol_id != topo.atoms[a.k].mol_id) {
            return fail(err, "angle crosses molecule boundary");
        }
    }
    for (const auto& d : topo.dihedrals) {
        if (!in_range(d.i, natom) || !in_range(d.j, natom) || !in_range(d.k, natom) || !in_range(d.l, natom)) {
            return fail(err, "dihedral atom index out of range");
        }
        if (d.i == d.j || d.i == d.k || d.i == d.l || d.j == d.k || d.j == d.l || d.k == d.l) {
            return fail(err, "repeated dihedral atom index");
        }
        if (d.k_n.empty() || d.k_n.size() != d.n_n.size() || d.k_n.size() != d.delta_n.size()) {
            return fail(err, "missing dihedral coefficients");
        }
        for (std::size_t i = 0; i < d.k_n.size(); ++i) {
            if (d.n_n[i] < 1 || !std::isfinite(d.k_n[i]) || !std::isfinite(d.delta_n[i])) {
                return fail(err, "invalid dihedral parameters");
            }
        }
    }

    // The nonbonded kernels index exclusions in both directions.
    if (static_cast<int>(topo.exclusions.size()) != natom) { return fail(err, "exclusions size != Natom"); }

    for (int i = 0; i < natom; ++i) {
        for (int j : topo.exclusions[i]) {
            if (!in_range(j, natom) || i == j || !topo.exclusions[j].count(i)) {
                return fail(err, "invalid or asymmetric exclusion");
            }
        }
    }
    // Scaled 1-4 terms must be absent from the ordinary nonbonded sum.
    std::set<std::pair<int, int>> seen14;
    for (const auto& p : topo.pairs14) {
        if (!in_range(p.i, natom) || !in_range(p.j, natom)) { return fail(err, "1-4 pair atom index out of range"); }
        if (!topo.exclusions[p.i].count(p.j) || !seen14.emplace(std::minmax(p.i, p.j)).second) {
            return fail(err, "unexcluded or duplicate 1-4 pair");
        }
        if (!(p.scee > 0.0 && p.scee <= 1.0) || !(p.scnb > 0.0 && p.scnb <= 1.0)) {
            return fail(err, "1-4 pair scale factor outside (0, 1]");
        }
    }

    if (topo.has_box) {
        const Real volume = matrix3::determinant(matrix3::from_view(topo.box_tensor));
        if (!(volume > 0 && std::isfinite(volume))) { return fail(err, "cell requires positive finite volume"); }
    }
    for (Real x : topo.coords) {
        if (!std::isfinite(x)) { return fail(err, "nonfinite coordinates"); }
    }
    if (topo.coords.size() != static_cast<std::size_t>(natom) * 3) { return fail(err, "coords size != Natom*3"); }

    return true;
}

}  // namespace psiqmd::pimd::generalff
