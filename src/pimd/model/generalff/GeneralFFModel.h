// Single-configuration AMBER and GROMACS force field, with rank-local numerical workspaces.
#pragma once

#include <array>
#include <map>
#include <memory>
#include <optional>

#include "core/evaluation/AbstractModel.h"
#include "model/electrostatics/erfc_exp_table.h"
#include "model/electrostatics/ewald.h"
#include "model/electrostatics/pme.h"
#include "model/generalff/topology.h"
#include "model/support/neighbor_list.h"

namespace psiqmd::pimd {

// Bonded terms and scaled 1-4 pairs plus LJ and Coulomb interactions.
// A periodic call takes the current right-handed cell, independent of the
// reference cell. The virial is the affine energy derivative, in hartree.
class GeneralFFModel final : public AbstractModel {
   public:
    explicit GeneralFFModel(const input::Json& section);
    ModelCapabilities capabilities() const override {
        return {1,    topology_.has_box,
                true, false,
                true, topology_.has_box ? CellVariation::Triclinic : CellVariation::Fixed};
    }
    void validate_layout(const EvaluationLayout& layout) const override;
    void validate_system(const System& system) const override;
    void validate_cell(ConstView cell) const override;
    void reset_evaluation_cache() override { neighbors_.clear(); }
    /// Counts since the first use of this bead and purpose in the current trajectory.
    NeighborListStats neighbor_stats(std::size_t key) const {
        const auto it = neighbors_.find(key);
        return it == neighbors_.end() ? NeighborListStats{} : it->second.list.stats();
    }
    void evaluate(ConfigurationView configuration, ModelResult result) override;

    input::Json parameters() const override { return parameters_; }
    input::Json ensemble_parameters() const override;
    System      default_system() const override;
    Array       reference_position() const override { return topology_.coords; }
    Array       reference_cell() const override;

   private:
    std::optional<PeriodicCell>     checked_cell(ConstView cell) const;
    void                            prepare_pairs();
    generalff::Topology             topology_;
    std::vector<std::array<int, 2>> exclusion_pairs_;  // [excluded pairs,2] in evaluation order, i < j
    input::Json                     parameters_;
    Real                            r_cutoff_;     // Real-space cutoff in bohr
    Real                            nb_skin_;      // Verlet skin in bohr
    Real                            ewald_alpha_;  // Screening in inverse bohr
    int                             ewald_kmax_;   // Largest absolute index per reciprocal axis
    bool                            lj_dispersion_correction_;
    Real                            tail_coefficient_ = 0;  // Tail energy times volume, hartree bohr^3

    std::unique_ptr<electrostatics::PmeBackend> pme_;
    electrostatics::DirectEwald                 direct_ewald_;
    Array                                       gradient_scratch_;  // [3N] hartree/bohr for virial-only requests

    // Periodic tables depend only on the topology, screening and cutoff.
    ErfcExpTable erfc_table_;
    /// Four erfc Hermite coefficients per interval. Their derivative supplies
    /// the force. The symmetric LJ table is expanded for contiguous type rows.
    std::vector<Real>          erfc4_;    // [intervals, 4] dimensionless cubic coefficients
    std::vector<Real>          ljf_c12_;  // [types, types] hartree bohr^12, partner type contiguous
    std::vector<Real>          ljf_c6_;   // [types, types] hartree bohr^6, partner type contiguous
    int                        ljf_nt_ = 0;
    std::vector<unsigned char> lj_row_active_;  ///< Nonzero C6 or C12 for any partner.
    std::vector<Real>          charges_;        ///< Immutable reciprocal charges in site order.

    // Cluster-order positions and force accumulators change on every evaluation.
    std::vector<Real> cc_x_;   // [4 * clusters] bohr, lane contiguous
    std::vector<Real> cc_y_;   // [4 * clusters] bohr
    std::vector<Real> cc_z_;   // [4 * clusters] bohr
    std::vector<Real> cc_fx_;  // [4 * clusters] hartree/bohr
    std::vector<Real> cc_fy_;  // [4 * clusters] hartree/bohr
    std::vector<Real> cc_fz_;  // [4 * clusters] hartree/bohr

    struct CandidateTile {
        std::uint16_t mask;
        std::uint16_t j_cluster;
    };
    static constexpr int kCompactClusters = 1 << 16;

    // The permutation, reordered parameters and exclusion masks form one
    // generation. Retain full cluster IDs in the list above the compact limit.
    struct NeighborCache {
        NeighborList               list{NeighborList::ColumnLayout::CompactXYZ};
        Array                      charges;     ///< [4 * clusters] elementary charges in cluster order
        std::vector<int>           types;       ///< [4 * clusters] LJ type indices
        std::vector<std::size_t>   offsets;     ///< [clusters + 1] offsets in tiles
        std::vector<CandidateTile> candidates;  ///< [tiles] in center-cluster order
    };
    std::map<std::size_t, NeighborCache> neighbors_;         ///< Rank-local, keyed by global bead and purpose
    std::vector<int>                     cluster_position_;  ///< [N] inverse permutation scratch for the current build

    // A stamp avoids clearing all j masks for every i cluster.
    struct ExclusionMask {
        int           i_cluster = -1;
        std::uint16_t bits      = 0;
    };
    std::vector<ExclusionMask> excluded_;  // [clusters] scratch indexed by partner cluster

    /// Periodic LJ and screened Coulomb in atomic units. Recheck the cutoff
    /// against current positions even on steps that reuse the Verlet list.
    void accumulate_real_space_periodic(const NeighborCache& cache, const Real* R, const PeriodicCell& cell, Real ke,
                                        Real* dV, Real* vir, Real& energy);

    template <bool Derivatives, bool Adjacent, bool Triclinic = false>
    void evaluate_rows(const NeighborCache& cache, const PeriodicCell& cell, Real ke, Real* vir, Real& energy);

    /// Refresh the static data owned by this neighbor-list generation.
    void rebuild_cluster_exclusion_masks(NeighborCache& cache);
};

}  // namespace psiqmd::pimd
