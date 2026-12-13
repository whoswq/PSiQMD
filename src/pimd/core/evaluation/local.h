// A fixed request shared by serial and distributed evaluation of independent beads.
#pragma once

#include "model/potential.h"

namespace psiqmd::pimd {

// Aggregate the requirements of the action and estimators before allocating storage.
struct Derivatives {
    bool gradient        = false;
    bool hessian         = false;
    bool virial          = false;
    bool cell_derivative = false;
};

struct EvaluationLayout {
    std::size_t ndof;
    std::size_t dimension;
    bool        has_cell;
    Derivatives request;
};

// B beads, D coordinates, d spatial dimensions. Same units as PotentialResult.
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
void validate_potential(const Potential& potential, const EvaluationLayout& layout, bool distributed = false);

// Shared boundary for local and leader requests. Validate shape before touching any result.
void validate_buffers(const EvaluationSizes& sizes, ConstView position, ConstView cell, ResultsView results);

// A rank-local binding. One shared cell for all B configurations. B may be zero on a worker.
// Physics-specific geometry checks belong to the model at the point of evaluation.
class LocalEvaluator {
   public:
    // Set distributed whenever more than one rank participates, including separate trajectory groups.
    LocalEvaluator(Potential potential, const EvaluationLayout& layout, std::size_t beads, bool distributed = false);
    const EvaluationSizes& sizes() const { return sizes_; }
    void                   evaluate(ConstView position, ConstView cell, ResultsView results) const;

   private:
    // The group leader validates the complete request before scattering into owned buffers.
    friend class EvaluationService;
    void evaluate_validated(ConstView position, ConstView cell, ResultsView results) const;

    Potential       potential_;
    EvaluationSizes sizes_;

    // Elements per bead. Unrequested outputs have zero width.
    std::size_t ndof_;
    std::size_t gradient_width_;
    std::size_t hessian_width_;
    std::size_t virial_width_;
    std::size_t derivative_width_;
};

}  // namespace psiqmd::pimd
