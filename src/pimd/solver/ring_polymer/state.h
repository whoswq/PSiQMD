// Ring-polymer phase space and staged gradients. The method owns the representation.
#pragma once

#include "core/state/force_frame.h"

namespace psiqmd::pimd {
// The method fixes the representation, normalization and sampling masses at setup.
// These are the propagated variables, with coordinate index contiguous in each row.
struct RingPolymerState {
    RingPolymerState(std::size_t beads, std::size_t ndof) : q(phase_size(beads, ndof)), p(q.size()) {}
    Array q;  // [B,D] bead, staging or normal-mode coordinates in atomic units
    Array p;  // [B,D] conjugate momenta in the same representation
};

// Path coordinates for estimators, retained across action and bias corrections.
struct PhysicalFrame : PhysicalResults {
    PhysicalFrame(std::size_t beads, std::size_t ndof) : PhysicalResults(beads, ndof), position(gradient.size()) {}
    Array position;  // [B,D] Cartesian bead positions in bohr, D contiguous
};

// Call invalidate before changing q, or invalidate_evaluation before changing the cell.
// A method needing a split-stage force preserves that frame separately. Work buffers
// for auxiliary evaluations belong to the caller and must not alias this frame.
class ForceFrame {
   public:
    ForceFrame(std::size_t beads, std::size_t ndof)
        : physical_(beads, ndof), sampling_(physical_.position.size()), integration_(physical_.position.size()) {}

    void invalidate() { stage_ = Stage::empty; }
    void invalidate_evaluation() {
        if (stage_ >= Stage::position) { stage_ = Stage::position; }
    }

    // Callbacks must overwrite every destination and may borrow their arguments only for the call.
    // Invalidate downstream fields before invoking user code so an exception leaves them unreadable.
    template <class Transform>
    void update_position(Transform&& transform) {
        invalidate();
        transform(View(physical_.position));
        stage_ = Stage::position;
    }

    template <class Evaluate>
    void evaluate(Evaluate&& evaluate_physical) {
        require(Stage::position);
        invalidate_evaluation();
        evaluate_physical(ConstView(physical_.position), View(physical_.energy), View(physical_.gradient));
        stage_ = Stage::physical;
    }

    template <class Correct>
    void update_sampling(Correct&& correct) {
        require(Stage::physical);
        stage_ = Stage::physical;
        correct(physical(), View(sampling_));
        stage_ = Stage::sampling;
    }

    template <class Project>
    void update_integration(Project&& project) {
        require(Stage::sampling);
        stage_ = Stage::sampling;
        project(sampling_gradient(), View(integration_));
        stage_ = Stage::integration;
    }

    const PhysicalFrame& physical() const& {
        require(Stage::physical);
        return physical_;
    }
    ConstView sampling_gradient() const& {
        require(Stage::sampling);
        return sampling_;
    }
    ConstView integration_gradient() const& {
        require(Stage::integration);
        return integration_;
    }
    const PhysicalFrame& physical() const&&             = delete;
    ConstView            sampling_gradient() const&&    = delete;
    ConstView            integration_gradient() const&& = delete;

   private:
    enum class Stage { empty, position, physical, sampling, integration };
    void require(Stage stage) const {
        if (stage_ < stage) { throw std::logic_error("force frame requires an explicit refresh"); }
    }

    Stage         stage_ = Stage::empty;
    PhysicalFrame physical_;
    Array         sampling_;     // [B,D] corrected real-space gradient in hartree/bohr
    Array         integration_;  // [B,D] positive gradient in propagation coordinates, atomic units
};

}  // namespace psiqmd::pimd
