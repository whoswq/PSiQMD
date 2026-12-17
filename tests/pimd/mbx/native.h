#pragma once

/**
 * @file native.h
 * @brief Native MBX results for checking the PSiQMD adapter in NRG real-site order.
 */

#include <string>
#include <vector>

/// Results of one BBlock evaluation with N real sites.
struct Reference {
    double              twobody_cutoff;  ///< Resolved two-body cutoff in Å.
    double              energy;          ///< Total energy in kcal/mol.
    std::vector<double> position;        ///< [N, 3] Cartesian positions in Å, component contiguous.
    std::vector<double> box;             ///< [3, 3] Row lattice vectors in Å, empty in vacuum.
    std::vector<double> gradient;        ///< [N, 3] Positive gradient in kcal/mol/Å, same order as position.
    std::vector<double> virial;          ///< [3, 3] Native MBX virial in kcal/mol, row-major.
};

Reference native_reference(const std::string& nrg, std::string json);
