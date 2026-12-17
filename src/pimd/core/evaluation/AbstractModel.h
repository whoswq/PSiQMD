#pragma once

/**
 * @file AbstractModel.h
 * @brief Physical potentials evaluated on one configuration or a local batch in atomic units.
 */

#include <cstdint>
#include <stdexcept>

#include "core/io/input.h"
#include "core/state/System.h"

namespace psiqmd::pimd {

// Aggregate the requirements of the action and estimators before allocating storage.
struct Derivatives {
    bool gradient        = false;
    bool hessian         = false;
    bool virial          = false;
    bool cell_derivative = false;
};

// Keep sampling probes independent of propagation, including its force-gradient probes.
enum class CacheUse { shared, path, probe, measurement };

// Per-configuration shape and requested derivatives, fixed before distributing beads.
struct EvaluationLayout {
    std::size_t ndof;
    std::size_t dimension;
    bool        has_cell;
    Derivatives request;
    CacheUse    cache = CacheUse::shared;  ///< Isolate path and probe neighbor lists per global bead.
};

// Atomic units. D Cartesian coordinates, d spatial dimensions. Borrowed for one call.
struct ConfigurationView {
    ConstView   position;         // [D] bohr, particle then component
    ConstView   cell;             // [d,d] bohr, row-major with lattice vectors in columns, or empty
    std::size_t cache_index = 0;  ///< Zero for shared evaluations, otherwise stable within a trajectory.
    std::size_t bead        = 0;  ///< Global bead index, including the partition offset.
    CacheUse    use         = CacheUse::shared;  ///< Separate a propagation request from its probes.
};

/// B configurations with D coordinates each and a shared d-dimensional cell.
/// Caller-owned, mutually disjoint outputs. Empty views are unrequested.
struct ResultsView {
    View energy;           ///< [B] hartree
    View gradient;         ///< [B,D] positive dU/dR, hartree/bohr
    View hessian;          ///< [B,D,D] hartree/bohr^2
    View virial;           ///< [B,d,d] affine strain derivatives, hartree
    View cell_derivative;  ///< [B,d,d] explicit dU/dh at fixed R, hartree/bohr
};

// Overwrite energy and each nonempty, disjoint row-major output. Never retain views.
// If evaluation throws, the caller must discard all outputs of the request.
struct ModelResult {
    Real& energy;           // U, hartree
    View  gradient;         // [D] positive dU/dR, hartree/bohr
    View  hessian;          // [D,D] second Cartesian derivatives, hartree/bohr^2
    View  virial;           // [d,d] affine strain derivative, hartree
    View  cell_derivative;  // [d,d] explicit dU/dh at fixed R, hartree/bohr
};

// Largest supported family of cell changes, in order of increasing freedom.
// Isotropic scales a reference shape. Diagonal permits independent orthogonal edges.
enum class CellVariation { Fixed, Isotropic, Diagonal, Triclinic };

// Maximum Cartesian derivative order and independent optional outputs supported by this model.
struct ModelCapabilities {
    int           max_derivative_order = 0;
    bool          explicit_cell        = false;
    bool          virial               = false;
    bool          cell_derivative      = false;
    bool          independent_ranks    = true;
    CellVariation cell_variation       = CellVariation::Fixed;
};

// One rank owns each model. A solver chooses when to evaluate it and how to combine
// its results with other models. Implementations may reuse private scratch space.
class AbstractModel {
   public:
    virtual ~AbstractModel()                                                                = default;
    virtual ModelCapabilities capabilities() const                                          = 0;
    virtual void              evaluate(ConfigurationView configuration, ModelResult result) = 0;

    /// Zero selects single-configuration calls. Otherwise every local chunk, including
    /// a one-bead remainder, goes to evaluate_batch. Views expire on return.
    virtual std::size_t batch_size() const { return 0; }
    virtual void        evaluate_batch(ConstView position, ConstView cell, ResultsView result) {
        throw std::logic_error("model requested batch evaluation without a batch implementation");
    }

    // Fixed-shape models reject unsuitable requests before any trajectory begins.
    virtual void validate_layout(const EvaluationLayout& layout) const { (void) layout; }
    virtual void validate_system(const System& system) const { system.validate(); }

    // Check the proposed geometry without evaluating forces or modifying model caches.
    // A model admitting cell changes must also implement this check.
    virtual void validate_cell(ConstView cell) const {
        if (!cell.empty()) { throw std::invalid_argument("model does not support variable cells"); }
    }

    // Discard ordering or other cached geometry inherited from an unrelated configuration.
    virtual void reset_evaluation_cache() {}
    /// Start a fresh set of rank-local workspaces. May be called for several requests of the same model.
    virtual void begin_trajectory(Step) { reset_evaluation_cache(); }

    /// Extra isotropic mechanical pressure times V_force * V_piston, in hartree bohr^3.
    /// Constant for fixed composition and cutoff. Never part of the affine energy derivative.
    virtual Real cutoff_pressure_coefficient() const { return 0; }

    // Normalized metadata for output. Empty defaults indicate a model without
    // a built-in system or reference geometry.
    virtual input::Json parameters() const { return input::Json::object(); }
    /// Include any external force-field parameters needed to compare independent sampling windows.
    virtual input::Json ensemble_parameters() const { return parameters(); }
    virtual System      default_system() const { return {}; }
    virtual Array       reference_position() const { return {}; }
    /// A reference start can supply either one configuration or a full [beads,D] path.
    virtual Array initial_positions(std::uint64_t, std::size_t) const { return reference_position(); }
    // Initial [d,d] cell in bohr, row-major with lattice vectors in columns.
    // Each evaluation takes its current cell explicitly through ConfigurationView.
    virtual Array reference_cell() const { return {}; }
};

}  // namespace psiqmd::pimd
