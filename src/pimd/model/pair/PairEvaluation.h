#pragma once

/**
 * @file PairEvaluation.h
 * @brief Single-species, three-dimensional periodic pair models in atomic units.
 */

#include <map>
#include <string>

#include "LennardJones.h"
#include "core/evaluation/AbstractModel.h"
#include "core/math/Matrix3.h"
#include "model/support/PeriodicCell.h"
#include "model/support/cluster_pair_kernel.h"

namespace psiqmd::pimd::pair {

/// Resolve count and mass before the radial kernel computes its density-squared tail.
struct Parameters {
    void read_sites(const input::Json& section, Real default_mass);

    /// Validate fixed settings, build the reference cell and normalize the metadata.
    void prepare(const input::Json& section, Real default_skin);

    PeriodicCell geometry(ConstView h) const;
    void         validate_layout(const EvaluationLayout& layout) const;
    void         validate_system(const System& system) const;

    int         count;     ///< Particle count
    Real        mass;      ///< Mass of one site in electron masses
    Real        cutoff;    ///< Fixed radius in bohr, assigned by the radial kernel
    Real        skin;      ///< Neighbor buffer in bohr
    std::string symbol;    ///< Element label for atomic fluids
    Tail        tail{};    ///< Volume-scaled tail coefficients, zero for disabled terms
    Array       cell;      ///< Reference lattice [3,3] in bohr, vectors in columns
    input::Json metadata;  ///< Effective parameters after unit conversion
};

/// Rank-local permutation and coordinate/gradient buffers. Derivatives use the
/// same image and pair membership as the energy on each call.
class PairEvaluation {
   public:
    void reset() { workspaces_.clear(); }

    template <class Kernel>
    void evaluate(const Kernel& kernel, const Parameters& params, ConfigurationView configuration, ModelResult result);

   private:
    cluster_rows::Scratch                          pair_scratch_;
    std::map<std::size_t, cluster_rows::Workspace> workspaces_;
};

/// Each specialization binds the radial law at compile time and supplies its
/// own initial lattice. The trajectory always supplies the instantaneous cell.
template <class Kernel>
class PairModel final : public AbstractModel {
   public:
    explicit PairModel(const input::Json& section) : params_{}, kernel_(section, params_) {}

    ModelCapabilities capabilities() const override { return {1, true, true, false, true, CellVariation::Triclinic}; }
    void validate_layout(const EvaluationLayout& layout) const override { params_.validate_layout(layout); }
    void validate_system(const System& system) const override { params_.validate_system(system); }
    void validate_cell(ConstView cell) const override { params_.geometry(cell); }
    void reset_evaluation_cache() override { evaluation_.reset(); }
    void evaluate(ConfigurationView configuration, ModelResult result) override {
        evaluation_.evaluate(kernel_, params_, configuration, result);
    }

    Real        cutoff_pressure_coefficient() const override { return params_.tail.pressure; }
    input::Json parameters() const override { return params_.metadata; }
    System      default_system() const override {
        System system{3, Array(3 * params_.count, params_.mass), {}, {}};
        if (!params_.symbol.empty()) { system.atom_types.assign(params_.count, params_.symbol); }
        return system;
    }
    Array reference_position() const override {
        return Kernel::lattice(params_.count, matrix3::from_view(params_.cell));
    }
    Array reference_cell() const override { return params_.cell; }

   private:
    Parameters     params_;
    Kernel         kernel_;
    PairEvaluation evaluation_;
};

}  // namespace psiqmd::pimd::pair
