#include "core/evaluation/GroupEvaluator.h"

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

// One instance per rank, reused between trajectories. Only the
// leader borrows whole-path arrays. Zero-bead ranks keep the same protocol.
class ModelPartition {
   public:
    ModelPartition(const TrajectoryGroups& groups, int beads, EvaluationLayout layout, AbstractModel& potential)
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

    const EvaluationSizes& sizes() const { return path_sizes_ ? *path_sizes_ : local_.sizes(); }
    void                   evaluate_local(ConstView position, ConstView cell, ResultsView output) {
        local_.evaluate_validated(position, cell, output);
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

   private:
    MPI_Comm         comm_;
    int              rank_;
    int              ranks_;
    EvaluationLayout layout_;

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

GroupEvaluator::GroupEvaluator()  = default;
GroupEvaluator::~GroupEvaluator() = default;

int GroupEvaluator::add_model(std::string name, AbstractModel& model, EvaluationLayout layout) {
    if (comm_ != MPI_COMM_NULL || name.empty()) { throw std::invalid_argument("invalid or late model registration"); }
    for (const auto& entry : requests_) {
        if (entry.name == name) { throw std::invalid_argument("duplicate model name " + name); }
    }
    const int index = mpi_count(requests_.size() + 1) - 1;
    validate_potential(model, layout);
    requests_.push_back({std::move(name), model, layout, {}});
    return index;
}

int GroupEvaluator::model_index(const std::string& name) const {
    for (std::size_t i = 0; i < requests_.size(); ++i) {
        if (requests_[i].name == name) { return static_cast<int>(i); }
    }
    throw std::invalid_argument("unknown model name " + name);
}

bool GroupEvaluator::prepare(const TrajectoryGroups& groups, int beads) {
    comm_        = groups.bead_comm();
    distributed_ = group_size(comm_) > 1;
    int count    = static_cast<int>(requests_.size());
    MPI_Bcast(&count, 1, MPI_INT, 0, comm_);
    if (!on_each_rank(MPI_COMM_WORLD, "model count", [&] {
            if (count != static_cast<int>(requests_.size())) {
                throw std::invalid_argument("different model counts within trajectory group");
            }
        })) {
        return false;
    }
    // Compare the actual names and fixed layouts before using indices as MPI commands.
    bool matched = true;
    for (auto& request : requests_) {
        std::uint64_t length = request.name.size();
        MPI_Bcast(&length, 1, MPI_UINT64_T, 0, comm_);
        matched &= length == request.name.size();
        std::array<char, 256> chunk{};
        for (std::size_t offset = 0; offset < length; offset += chunk.size()) {
            const int n = std::min<std::size_t>(chunk.size(), length - offset);
            if (groups.is_leader()) { request.name.copy(chunk.data(), n, offset); }
            MPI_Bcast(chunk.data(), n, MPI_CHAR, 0, comm_);
            if (matched) { matched = request.name.compare(offset, n, chunk.data(), n) == 0; }
        }
        matched &= same_request(comm_, beads, request.layout);
    }
    return on_each_rank(MPI_COMM_WORLD, "evaluation setup", [&] {
        if (!matched) { throw std::invalid_argument("different model names or bead requests within trajectory group"); }
        for (auto& request : requests_) {
            request.partition = std::make_unique<ModelPartition>(groups, beads, request.layout, request.model);
        }
    });
}

void GroupEvaluator::check_storage(int index, ConstView position, ConstView cell, ResultsView output) {
    if (failed_) { throw std::logic_error("cannot reuse a failed evaluator"); }
    failed_               = true;
    const auto& partition = requests_.at(index).partition;
    if (!partition) { throw std::logic_error("unprepared model"); }
    validate_storage(partition->sizes(), position, cell, output);
    failed_ = false;
}

void GroupEvaluator::evaluate(int index, ConstView position, ConstView cell, ResultsView output) {
    check_storage(index, position, cell, output);
    evaluate_bound(index, position, cell, output);
}

std::function<void()> GroupEvaluator::bind(int index, ConstView position, ConstView cell, ResultsView output) {
    check_storage(index, position, cell, output);
    return [this, index, position, cell, output] { evaluate_bound(index, position, cell, output); };
}

void GroupEvaluator::evaluate_bound(int index, ConstView position, ConstView cell, ResultsView output) {
    if (failed_) { throw std::logic_error("cannot reuse a failed evaluator"); }
    failed_ = true;
    validate_inputs(position, cell);
    auto& partition = *requests_[index].partition;
    if (distributed_) {
        MPI_Bcast(&index, 1, MPI_INT, 0, comm_);
        if (!partition.evaluate_partition(position, cell, output)) {
            throw std::runtime_error("bead evaluation failed");
        }
    } else {
        partition.evaluate_local(position, cell, output);
    }
    failed_ = false;
}

bool GroupEvaluator::serve_requests() {
    int index;
    while (true) {
        MPI_Bcast(&index, 1, MPI_INT, 0, comm_);
        if (index < 0) { return !failed_; }
        if (!requests_[index].partition->evaluate_partition({}, {}, {})) { failed_ = true; }
    }
}

void GroupEvaluator::stop_workers() {
    int stop = -1;
    if (distributed_) { MPI_Bcast(&stop, 1, MPI_INT, 0, comm_); }
}
}  // namespace psiqmd::pimd
