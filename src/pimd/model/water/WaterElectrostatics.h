#pragma once

/**
 * @file WaterElectrostatics.h
 * @brief Water nonbonded interactions at independent O and charge sites.
 */

#include <map>
#include <memory>

#include "WaterInput.h"
#include "model/electrostatics/erfc_exp_table.h"
#include "model/electrostatics/ewald.h"
#include "model/electrostatics/pme.h"
#include "model/support/cluster_pair_kernel.h"

namespace psiqmd::pimd::water {

/// Rank-local real and reciprocal workspaces for a fixed number of molecules.
class Nonbonded {
   public:
    Nonbonded(const Parameters& p, ConstView cell, std::size_t molecules, input::Json& metadata);
    void reset();
    /// Add positive O/H/H derivatives and return the nonbonded energy except the homogeneous tail.
    Real evaluate(const Parameters& p, const PeriodicCell& cell, ConstView oxygen, ConstView sites, View gradient,
                  View virial, std::size_t cache_index = 0);

   private:
    Array charges_;   ///< [3N] fixed charge per site, e
    Array gradient_;  ///< [3N,3] scratch gradient on charge sites, hartree/bohr
    struct PairLists {
        cluster_rows::Workspace oxygen;
        cluster_rows::Workspace charge;
    };
    cluster_rows::Scratch                       pair_scratch_;
    std::map<std::size_t, PairLists>            pairs_;  ///< Real-space ordering per bead and evaluation purpose.
    ErfcExpTable                                table_;
    electrostatics::DirectExecution             execution_;
    electrostatics::DirectEwald                 direct_;
    std::unique_ptr<electrostatics::PmeBackend> pme_;
};
}  // namespace psiqmd::pimd::water
