#ifndef MPI_UTILS_H
#define MPI_UTILS_H

#include <cstddef>
#include <mpi.h>

#include "psnd/Types.h"

namespace PROJECT_NS {

class MPI_Guard final {
   public:
    MPI_Guard(std::size_t begin, std::size_t total);
    ~MPI_Guard();
    MPI_Guard(const MPI_Guard&) = delete;
    MPI_Guard& operator=(const MPI_Guard&) = delete;

    bool prepareOutput(Param& param) const;
    void reduceResults() const;

    int rank;
    bool isroot;
    std::size_t istart;
    std::size_t iend;
    MPI_Comm workers = MPI_COMM_NULL;

   private:
    std::size_t total;
    int worker_count;
};

}  // namespace PROJECT_NS

#endif  // MPI_UTILS_H
