#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <stdexcept>

#include "core/types/NumericalFailure.h"
#include "cpprun/Simulation.h"

namespace psiqmd::pimd {

namespace {

int mpi_count(std::size_t count) {
    if (count > std::numeric_limits<int>::max()) { throw std::overflow_error("evaluation field exceeds MPI int"); }
    return static_cast<int>(count);
}

// A mismatched request would change collective order or buffer lengths. Compare
// before any rank allocates work or enters the service loop.
bool same_request(MPI_Comm comm, std::size_t beads, const EvaluationLayout& layout) {
    const auto&                        request = layout.request;
    const std::array<std::uint64_t, 9> local{static_cast<std::uint64_t>(beads),
                                             layout.ndof,
                                             layout.dimension,
                                             layout.has_cell,
                                             request.gradient,
                                             request.hessian,
                                             request.virial,
                                             request.cell_derivative,
                                             static_cast<std::uint64_t>(layout.cache)};
    auto                               leader = local;
    MPI_Bcast(leader.data(), leader.size(), MPI_UINT64_T, 0, comm);
    return local == leader;
}

// Compare the full name without allocating memory between collectives.
bool same_name(MPI_Comm comm, bool leader, const std::string& name) {
    std::uint64_t length = name.size();
    MPI_Bcast(&length, 1, MPI_UINT64_T, 0, comm);
    bool                  matched = length == name.size();
    std::array<char, 256> chunk{};
    for (std::size_t offset = 0; offset < length; offset += chunk.size()) {
        const int n = std::min<std::size_t>(chunk.size(), length - offset);
        if (leader) { name.copy(chunk.data(), n, offset); }
        MPI_Bcast(chunk.data(), n, MPI_CHAR, 0, comm);
        if (matched) { matched = name.compare(offset, n, chunk.data(), n) == 0; }
    }
    return matched;
}
}  // namespace

/// Per-request work arrays for one multi-rank group. All counts are in doubles.
/// Only the leader supplies global arrays. Workers with zero beads still participate.
struct Simulation::BeadWork final : Evaluation::Distribution {
    BeadWork(const TrajectoryGroups& groups, int ranks, int index, Evaluation& request)
        : evaluation(request),
          comm(groups.bead_comm()),
          rank(groups.bead_rank()),
          command(index),
          beads(mpi_count(request.sizes_.energy), ranks),
          coordinates(mpi_count(request.sizes_.energy), ranks, mpi_count(request.layout_.ndof)),
          position(coordinates.counts[rank]),
          cell(request.sizes_.cell),
          results(request.layout_, beads.counts[rank]) {
        const int count = mpi_count(request.sizes_.energy);
        if (request.width_.hessian) { hessian.emplace(count, ranks, mpi_count(request.width_.hessian)); }
        if (request.width_.virial || request.width_.cell_derivative) {
            tensor.emplace(count, ranks, mpi_count(std::max(request.width_.virial, request.width_.cell_derivative)));
        }
    }

    void dispatch(const Evaluation::Arrays& arrays) override {
        MPI_Bcast(&command, 1, MPI_INT, 0, comm);
        const auto status = compute(arrays);
        if (status == numerical) { throw NumericalFailure("nonfinite bead evaluation"); }
        if (status == fatal) { throw std::runtime_error("bead evaluation failed"); }
    }

    // Nonnegative commands evaluate a request, -1 ends the trajectory, -2-index resets its cache.
    void reset_cache() override {
        int reset = -2 - command;
        MPI_Bcast(&reset, 1, MPI_INT, 0, comm);
        if (!reset_local_cache()) { throw std::runtime_error("bead cache reset failed"); }
    }

    bool reset_local_cache() {
        return on_each_rank(comm, "reset evaluation cache", [&] { evaluation.model_.reset_evaluation_cache(); });
    }

    void gather(ConstView local, View destination, const BeadPartition& partition) const {
        MPI_Gatherv(local.data(), partition.counts[rank], MPI_DOUBLE, destination.data(), partition.counts.data(),
                    partition.offsets.data(), MPI_DOUBLE, 0, comm);
    }

    enum Status : int { success, numerical, fatal };

    Status compute(const Evaluation::Arrays& arrays) {
        if (!cell.empty()) {
            if (!rank) { std::copy(arrays.cell.begin(), arrays.cell.end(), cell.begin()); }
            MPI_Bcast(cell.data(), static_cast<int>(cell.size()), MPI_DOUBLE, 0, comm);
        }
        MPI_Scatterv(arrays.position.data(), coordinates.counts.data(), coordinates.offsets.data(), MPI_DOUBLE,
                     position.data(), coordinates.counts[rank], MPI_DOUBLE, 0, comm);
        // Never gather partial results. Every rank reaches the same status reduction.
        int  local    = success;
        auto evaluate = [&] {
            try {
                evaluation.evaluate_beads({position, cell, results.view()}, beads.offsets[rank]);
                Evaluation::check_results(results.view());
            } catch (const NumericalFailure& error) {
                detail::report_error("local bead evaluation", error.what());
                local = numerical;
            } catch (const InvalidNumericalState& error) {
                detail::report_error("local bead evaluation", error.what());
                local = numerical;
            }
        };
        if (!detail::attempt("local bead evaluation", evaluate)) { local = fatal; }
        int status;
        MPI_Allreduce(&local, &status, 1, MPI_INT, MPI_MAX, comm);
        if (status != success) { return static_cast<Status>(status); }

        const auto& request = evaluation.layout_.request;
        const auto& out     = arrays.output;
        gather(results.energy, out.energy, beads);
        if (request.gradient) { gather(results.gradient, out.gradient, coordinates); }
        if (hessian) { gather(results.hessian, out.hessian, *hessian); }
        if (request.virial) { gather(results.virial, out.virial, *tensor); }
        if (request.cell_derivative) { gather(results.cell_derivative, out.cell_derivative, *tensor); }
        return success;
    }

    Evaluation&                  evaluation;
    MPI_Comm                     comm;
    int                          rank;
    int                          command;
    BeadPartition                beads;
    BeadPartition                coordinates;
    std::optional<BeadPartition> hessian;
    std::optional<BeadPartition> tensor;

    Array             position;  ///< [local beads,D] bohr
    Array             cell;      ///< [d,d] bohr, shared by all beads
    EvaluationBuffers results;
};

bool Simulation::prepare_evaluations(const TrajectoryGroups& groups, int ranks, AbstractSolver& solver,
                                     std::vector<BeadWork>& work) {
    const auto comm         = groups.bead_comm();
    solver.requests_frozen_ = true;
    auto&         requests  = solver.requests_;
    std::uint64_t count     = requests.size();
    MPI_Bcast(&count, 1, MPI_UINT64_T, 0, comm);
    if (!on_each_rank(MPI_COMM_WORLD, "model count", [&] {
            if (count != requests.size()) {
                throw std::invalid_argument("different model counts within trajectory group");
            }
            mpi_count(count);
        })) {
        return false;
    }

    bool matched = true;
    for (const auto& [name, evaluation] : requests) {
        matched &= same_name(comm, groups.is_leader(), name);
        matched &= same_request(comm, evaluation.sizes_.energy, evaluation.layout_);
    }
    return on_each_rank(MPI_COMM_WORLD, "evaluation setup", [&] {
        if (!matched) { throw std::invalid_argument("different model names or bead requests within trajectory group"); }
        if (ranks > 1) { work.reserve(count); }
        for (auto& request : requests) {
            auto& evaluation = request.evaluation;
            if ((ranks > 1 || groups.groups() > 1) && !evaluation.model_.capabilities().independent_ranks) {
                throw std::invalid_argument("potential cannot evaluate independently on multiple ranks");
            }
            const auto& sizes = evaluation.sizes_;
            if (!sizes.energy) { throw std::invalid_argument("a trajectory needs at least one bead"); }
            if (ranks > 1) {
                // Reject unrepresentable counts before allocating any local field.
                mpi_count(sizes.position);
                mpi_count(sizes.cell);
                mpi_count(sizes.hessian);
                mpi_count(sizes.virial);
                mpi_count(sizes.cell_derivative);
                work.emplace_back(groups, ranks, static_cast<int>(work.size()), evaluation);
            }
        }
    });
}

bool Simulation::run_trajectories(const TrajectoryGroups& groups, AbstractSolver& solver) {
    const auto comm = groups.bead_comm();
    int        ranks;
    MPI_Comm_size(comm, &ranks);
    std::vector<BeadWork> work;
    if (!prepare_evaluations(groups, ranks, solver, work)) { return false; }

    auto& requests = solver.requests_;
    for (std::size_t i = 0; i < requests.size(); ++i) {
        auto& evaluation   = requests[i].evaluation;
        evaluation.failed_ = &solver.evaluation_failed_;
        if (ranks > 1) { evaluation.distribution_ = &work[i]; }
    }

    bool success = true;
    for (int batch = 0; batch < groups.batches(); ++batch) {
        bool ok = true;
        if (const auto id = groups.trajectory(batch)) {
            if (ranks > 1) {
                ok = on_each_rank(comm, "reset model caches", [&] {
                    for (auto& request : requests) { request.evaluation.model_.begin_trajectory(*id); }
                });
            }
            if (ok && groups.is_leader()) {
                try {
                    solver.run_trajectory(*id);
                    ok = !solver.evaluation_failed_;
                } catch (const std::exception& error) {
                    int rank;
                    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
                    std::fprintf(stderr, "WORLD rank %d trajectory %d step %llu failed: %s\n", rank, *id,
                                 static_cast<unsigned long long>(solver.current_step()), error.what());
                    ok = false;
                } catch (...) {
                    detail::report_error("trajectory leader", "unknown error");
                    ok = false;
                }
                if (ranks > 1) {
                    int stop = -1;
                    MPI_Bcast(&stop, 1, MPI_INT, 0, comm);
                }
            } else if (ok) {
                // On failure stay in the command loop until the leader releases the group.
                while (true) {
                    int index;
                    MPI_Bcast(&index, 1, MPI_INT, 0, comm);
                    if (index == -1) { break; }
                    if (index < -1) {
                        if (!work[-2 - index].reset_local_cache()) { ok = false; }
                    } else if (work[index].compute({}) == BeadWork::fatal) {
                        ok = false;
                    }
                }
            }
            for (auto& request : requests) { request.evaluation.unbind(); }
        }
        // Idle groups must also learn of a failed batch before starting new work.
        if (!all_succeeded(MPI_COMM_WORLD, ok)) {
            success = false;
            break;
        }
    }
    for (auto& request : requests) {
        request.evaluation.failed_       = nullptr;
        request.evaluation.distribution_ = nullptr;
    }
    return success;
}
}  // namespace psiqmd::pimd
