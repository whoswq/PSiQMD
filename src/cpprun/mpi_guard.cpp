#include "mpi_guard.h"

#include <algorithm>
#include <iostream>
#include <random>

#include "defined_gflags.h"
#include "psnd/RuleSet.h"

namespace PROJECT_NS {

MPI_Guard::MPI_Guard(std::size_t begin, std::size_t total) : total(total) {
    MPI_Init(nullptr, nullptr);
    int size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    isroot = (rank == 0);

    const auto per_rank = total / size;
    const auto extra = total % size;
    const auto index = static_cast<std::size_t>(rank);
    istart = begin + index * per_rank + std::min(index, extra);
    iend = istart + per_rank + (index < extra);
    worker_count = static_cast<int>(std::min<std::size_t>(total, size));
    // Record buffers are allocated lazily by the first trajectory on each rank.
    MPI_Comm_split(MPI_COMM_WORLD, istart < iend ? 0 : MPI_UNDEFINED, rank, &workers);
}

MPI_Guard::~MPI_Guard() {
    if (workers != MPI_COMM_NULL) MPI_Comm_free(&workers);
    MPI_Finalize();
}

bool MPI_Guard::prepareOutput(Param& param) const {
    // Preserve the existing checkpoint seed convention for :continue without an explicit seed.
    const bool generate_seed = !param.has_key("seed") &&
                               param.get_string({"load", "solver.load"}, LOC(), "").find(":continue") == std::string::npos;
    int seed = 0;
    int success = 1;
    if (isroot) {
        try {
            if (generate_seed) {
                std::random_device entropy;
                seed = std::uniform_int_distribution<int>{}(entropy);
                param.set_int("seed", seed);
            }
            write_run_input(param);
        } catch (const std::exception& e) {
            std::cerr << e.what() << '\n';
            success = 0;
        }
    }
    MPI_Bcast(&success, 1, MPI_INT, 0, MPI_COMM_WORLD);
    if (success && generate_seed) {
        MPI_Bcast(&seed, 1, MPI_INT, 0, MPI_COMM_WORLD);
        if (!isroot) param.set_int("seed", seed);
    }
    return success != 0;
}

namespace {
template <typename T>
void reduce_record(const T* local, T* result, int count, MPI_Datatype type, RuleEvaluatorPolicy::_type mode,
                   double weight, int rank, int last_rank, MPI_Comm workers) {
    if (mode == RuleEvaluatorPolicy::average) {
        std::transform(local, local + count, result, [weight](T value) { return value * weight; });
        MPI_Reduce(rank == 0 ? MPI_IN_PLACE : result, rank == 0 ? result : nullptr, count, type, MPI_SUM, 0, workers);
    } else if (mode == RuleEvaluatorPolicy::sum) {
        MPI_Reduce(local, result, count, type, MPI_SUM, 0, workers);
    } else {
        // copy keeps the last trajectory. Other non-accumulating rules keep the first.
        const int source = mode == RuleEvaluatorPolicy::copy ? last_rank : 0;
        if (rank == source) std::copy_n(local, count, result);
        MPI_Bcast(result, count, type, source, workers);
    }
}
}  // namespace

void MPI_Guard::reduceResults() const {
    const double weight = static_cast<double>(iend - istart) / total;
    for (const auto& group : RuleSet::getRuleSets()) {
        // All rules writing to one file have the same collection mode.
        const auto mode = group->getRules().front()->mode;
        const auto collected = group->getCollect().data();
        const auto reduced = group->getReduced().data();
        for (std::size_t i = 0; i < collected.size(); ++i) {
            const auto& [name, local, type, count, frames] = collected[i];
            auto* result = std::get<1>(reduced[i]);
            if (type == psnd_real_type) {
                reduce_record(static_cast<const psnd_real*>(local), static_cast<psnd_real*>(result), count, MPI_DOUBLE,
                              mode, weight, rank, worker_count - 1, workers);
            } else if (type == psnd_complex_type) {
                reduce_record(static_cast<const psnd_complex*>(local), static_cast<psnd_complex*>(result), count,
                              MPI_CXX_DOUBLE_COMPLEX, mode, weight, rank, worker_count - 1, workers);
            }
        }
    }
}

}  // namespace PROJECT_NS
