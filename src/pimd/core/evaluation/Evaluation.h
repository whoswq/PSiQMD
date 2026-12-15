#pragma once

/**
 * @file Evaluation.h
 * @brief Bind real-space beads and requested physical derivatives to a rank-local model.
 */

#include <optional>

#include "core/evaluation/AbstractModel.h"

namespace psiqmd::pimd {

// B beads, D coordinates, d spatial dimensions. Same units as ModelResult.
// Callers own all buffers. Unrequested views must be empty. Never alias inputs or other outputs.
struct ResultsView {
    View energy;           // [B]
    View gradient;         // [B,D]
    View hessian;          // [B,D,D]
    View virial;           // [B,d,d]
    View cell_derivative;  // [B,d,d]
};

// Checked element counts for a partition or a whole path. The cell is shared across beads.
struct EvaluationSizes {
    EvaluationSizes(const EvaluationLayout& layout, std::size_t beads);

    std::size_t position;
    std::size_t cell;
    std::size_t energy;
    std::size_t gradient;
    std::size_t hessian;
    std::size_t virial;
    std::size_t cell_derivative;
};

// Allocate only requested fields. A zero-bead partition has no result storage.
struct EvaluationBuffers {
    explicit EvaluationBuffers(const EvaluationSizes& sizes);
    EvaluationBuffers(const EvaluationLayout& layout, std::size_t beads)
        : EvaluationBuffers(EvaluationSizes(layout, beads)) {}
    ResultsView view() & { return {energy, gradient, hessian, virial, cell_derivative}; }

    Array energy;           // [B] hartree
    Array gradient;         // [B,D] hartree/bohr
    Array hessian;          // [B,D,D] hartree/bohr^2
    Array virial;           // [B,d,d] hartree
    Array cell_derivative;  // [B,d,d] hartree/bohr
};

// Validate dimensions and support at setup. Distributed backends need independent rank instances.
void validate_potential(AbstractModel& model, const EvaluationLayout& layout, bool distributed = false);

/// One fixed model request. The owner keeps the model alive across trajectories.
/// A binding borrows disjoint arrays until unbind or replacement. Never resize them while bound.
class Evaluation {
   public:
    Evaluation(AbstractModel& model, const EvaluationLayout& layout, std::size_t beads = 1, bool distributed = false);
    Evaluation(const Evaluation&)            = delete;
    Evaluation& operator=(const Evaluation&) = delete;

    const EvaluationSizes& sizes() const { return sizes_; }
    void                   bind(ConstView position, ConstView cell, ResultsView output);
    void                   unbind() { bound_.reset(); }
    void                   validate_cell() const;
    /// Overwrite the bound outputs. MD checks dynamic values at the scheduled boundaries.
    void evaluate() const;

    /// Check an independent request without disturbing the trajectory binding.
    void evaluate(ConstView position, ConstView cell, ResultsView output) const;

   private:
    friend class Simulation;
    friend class AbstractSolver;
    struct Arrays {
        ConstView   position;
        ConstView   cell;
        ResultsView output;
    };

    // Only multi-rank groups attach a distribution. Keep MPI out of local MD.
    struct Distribution {
        virtual void dispatch(const Arrays& arrays) = 0;
    };

    void        evaluate_beads(const Arrays& arrays, std::size_t first = 0) const;
    static void check_results(ResultsView results);
    void        run(const Arrays& arrays, bool checked) const;
    void        begin_request() const;

    AbstractModel&         model_;
    const EvaluationLayout layout_;
    const EvaluationSizes  sizes_;
    const EvaluationSizes  width_;  ///< Elements of each field for one bead
    std::optional<Arrays>  bound_;

    Distribution* distribution_ = nullptr;  ///< Borrowed during Simulation::run_trajectories
    bool*         failed_       = nullptr;  ///< Shared by all requests of the active solver
};

}  // namespace psiqmd::pimd
