#include "core/evaluation/group.h"

#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <stdexcept>

namespace psiqmd::pimd {
namespace {

int mpi_count(std::size_t count) {
    if (count > std::numeric_limits<int>::max()) { throw std::overflow_error("evaluation field exceeds MPI int"); }
    return static_cast<int>(count);
}

// A mismatched request would change collective order or buffer lengths. Compare
// before any rank allocates work or enters the service loop.
bool same_request(MPI_Comm comm, int beads, const EvaluationLayout& layout) {
    const auto&                        request = layout.request;
    const std::array<std::uint64_t, 8> local{static_cast<std::uint64_t>(beads),
                                             layout.ndof,
                                             layout.dimension,
                                             layout.has_cell,
                                             request.gradient,
                                             request.hessian,
                                             request.virial,
                                             request.cell_derivative};
    auto                               leader = local;
    MPI_Bcast(leader.data(), leader.size(), MPI_UINT64_T, 0, comm);
    return local == leader;
}

int group_size(MPI_Comm comm) {
    int size;
    MPI_Comm_size(comm, &size);
    return size;
}

}  // namespace

// One instance per rank, reused between trajectories. Only the callback on the
// leader ever borrows whole-path arrays. Zero-bead ranks keep the same protocol.
class EvaluationService {
   public:
    EvaluationService(const TrajectoryGroups& groups, int beads, EvaluationLayout layout, const Potential& potential)
        : comm_(groups.bead_comm()),
          rank_(groups.bead_rank()),
          ranks_(group_size(comm_)),
          layout_(layout),
          scalar_(beads, ranks_),
          local_(potential, layout, scalar_.counts[rank_], ranks_ > 1 || groups.groups() > 1) {
        if (ranks_ > 1) {
            if (groups.is_leader()) { path_sizes_.emplace(layout, beads); }
            coordinates_.emplace(beads, ranks_, mpi_count(layout.ndof));
            if (layout.request.hessian) {
                hessian_.emplace(beads, ranks_, mpi_count(checked_product(layout.ndof, layout.ndof)));
            }
            if (layout.has_cell || layout.request.virial) {
                const int tensor = mpi_count(checked_product(layout.dimension, layout.dimension));
                if (layout.request.virial || layout.request.cell_derivative) { tensor_.emplace(beads, ranks_, tensor); }
                if (layout.has_cell) { cell_.resize(tensor); }
            }
            position_.resize(coordinates_->counts[rank_]);
            results_.emplace(local_.sizes());
        }
    }

    bool run(int trajectory, const RunLeader& run_leader) {
        if (rank_ != 0) {
            while (command(false)) {
                if (!evaluate_partition({}, {}, {})) { failed_ = true; }
            }
            return !failed_;
        }

        // A leader may fail before the first request, between requests, or after
        // a coordinated evaluation error. Workers always receive a final stop.
        auto       run_one = [&] { run_leader(trajectory, EvaluateBeads(*this)); };
        const bool ok      = detail::attempt("trajectory leader", run_one);
        if (ranks_ > 1) { command(false); }
        return ok && !failed_;
    }

   private:
    friend class EvaluateBeads;
    void check_storage(ConstView position, ConstView cell, ResultsView output) {
        if (failed_) { throw std::logic_error("cannot reuse a failed evaluator"); }
        failed_ = true;
        validate_storage(ranks_ == 1 ? local_.sizes() : *path_sizes_, position, cell, output);
        failed_ = false;
    }

    void evaluate(ConstView position, ConstView cell, ResultsView output) {
        if (failed_) { throw std::logic_error("cannot reuse a failed evaluator"); }
        // Once a request starts, even a locally caught exception must fail the batch.
        failed_ = true;
        validate_inputs(position, cell);
        if (ranks_ == 1) {
            local_.evaluate_validated(position, cell, output);
        } else {
            command(true);
            if (!evaluate_partition(position, cell, output)) {
                throw std::runtime_error("bead evaluation failed in trajectory group");
            }
        }
        failed_ = false;
    }

    bool command(bool evaluate) const {
        int request = evaluate;
        MPI_Bcast(&request, 1, MPI_INT, 0, comm_);
        return request != 0;
    }

    void gather(ConstView local, View destination, const BeadPartition& partition) const {
        MPI_Gatherv(local.data(), partition.counts[rank_], MPI_DOUBLE, destination.data(), partition.counts.data(),
                    partition.offsets.data(), MPI_DOUBLE, 0, comm_);
    }

    // No throwing work between dispatch and the group status reduction except
    // inside on_each_rank. Never gather a partial result from a failed request.
    bool evaluate_partition(ConstView position, ConstView cell, ResultsView output) {
        if (layout_.has_cell) {
            if (!rank_) { std::copy(cell.begin(), cell.end(), cell_.begin()); }
            MPI_Bcast(cell_.data(), static_cast<int>(cell_.size()), MPI_DOUBLE, 0, comm_);
        }
        MPI_Scatterv(position.data(), coordinates_->counts.data(), coordinates_->offsets.data(), MPI_DOUBLE,
                     position_.data(), coordinates_->counts[rank_], MPI_DOUBLE, 0, comm_);
        // The leader checked the inputs. These disjoint buffers have fixed partition sizes.
        const bool ok = on_each_rank(comm_, "local bead evaluation",
                                     [&] { local_.evaluate_validated(position_, cell_, results_->view()); });
        if (!ok) { return false; }
        gather(results_->energy, output.energy, scalar_);
        if (layout_.request.gradient) { gather(results_->gradient, output.gradient, *coordinates_); }
        if (hessian_) { gather(results_->hessian, output.hessian, *hessian_); }
        if (layout_.request.virial) { gather(results_->virial, output.virial, *tensor_); }
        if (layout_.request.cell_derivative) { gather(results_->cell_derivative, output.cell_derivative, *tensor_); }
        return true;
    }

    MPI_Comm         comm_;
    int              rank_;
    int              ranks_;
    EvaluationLayout layout_;
    bool             failed_ = false;

    // Counts and offsets in doubles for fields with different per-bead widths.
    BeadPartition                scalar_;       // energies
    std::optional<BeadPartition> coordinates_;  // positions and gradients
    std::optional<BeadPartition> hessian_;
    std::optional<BeadPartition> tensor_;  // strain and explicit cell derivatives

    LocalEvaluator                 local_;
    std::optional<EvaluationSizes> path_sizes_;  // whole path on a multi-rank group's leader only

    // No extra copies for a one-rank group.
    Array                            position_;  // [local beads,D] bohr
    Array                            cell_;      // [d,d] bohr, shared by all beads
    std::optional<EvaluationBuffers> results_;
};

void EvaluateBeads::operator()(ConstView position, ConstView cell, ResultsView results) const {
    service_.check_storage(position, cell, results);
    service_.evaluate(position, cell, results);
}

std::function<void()> EvaluateBeads::bind(ConstView position, ConstView cell, ResultsView results) const {
    service_.check_storage(position, cell, results);
    return [&service = service_, position, cell, results] { service.evaluate(position, cell, results); };
}

bool run_trajectories(const TrajectoryGroups& groups, int beads, const EvaluationLayout& layout,
                      const Potential& potential, const RunLeader& run_leader) {
    const bool                       matched = same_request(groups.bead_comm(), beads, layout);
    std::optional<EvaluationService> service;
    const bool                       ready = on_each_rank(MPI_COMM_WORLD, "evaluation setup", [&] {
        if (!matched) { throw std::invalid_argument("different bead requests within trajectory group"); }
        if (groups.is_leader() && !run_leader) { throw std::invalid_argument("missing trajectory leader operation"); }
        service.emplace(groups, beads, layout, potential);
    });
    if (!ready) { return false; }

    for (int batch = 0; batch < groups.batches(); ++batch) {
        const auto trajectory = groups.trajectory(batch);
        const bool ok         = !trajectory || service->run(*trajectory, run_leader);
        if (!all_succeeded(MPI_COMM_WORLD, ok)) { return false; }
    }
    return true;
}

}  // namespace psiqmd::pimd
