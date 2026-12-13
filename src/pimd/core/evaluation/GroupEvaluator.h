// Each rank registers the same ordered model requests. Names are resolved before propagation.
#pragma once

#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "core/evaluation/LocalEvaluator.h"
#include "core/parallel/MpiRuntime.h"

namespace psiqmd::pimd {

class ModelPartition;

// Route each named model to one rank-local evaluator per group member.
// Only the leader issues requests. Workers serve the same indices until the trajectory ends.
class GroupEvaluator {
   public:
    GroupEvaluator();
    ~GroupEvaluator();
    // Borrow a live rank-local model through all trajectory batches. Returns its command index.
    int add_model(std::string name, AbstractModel& model, EvaluationLayout layout);
    int model_index(const std::string& name) const;
    // Only the group leader calls evaluate. Each request overwrites its own output views.
    void evaluate(int index, ConstView position, ConstView cell, ResultsView output);
    // Fixed storage is checked once. Discard this binding before resizing or replacing the arrays.
    std::function<void()> bind(int index, ConstView position, ConstView cell, ResultsView output);

   private:
    friend class TrajectoryExecutor;

    // One entry per model. The vector index is the MPI command sent by the leader.
    struct Request {
        std::string                     name;
        AbstractModel&                  model;
        EvaluationLayout                layout;
        std::unique_ptr<ModelPartition> partition;
    };

    std::vector<Request> requests_;

    MPI_Comm comm_        = MPI_COMM_NULL;
    bool     distributed_ = false;
    bool     failed_      = false;

    // Collective setup precedes all batches. The worker loop runs on the bead communicator only.
    bool prepare(const TrajectoryGroups& groups, int beads);
    bool serve_requests();
    void stop_workers();
    void check_storage(int index, ConstView position, ConstView cell, ResultsView output);
    void evaluate_bound(int index, ConstView position, ConstView cell, ResultsView output);
};

}  // namespace psiqmd::pimd
