// Hand-computed MPI counts and element displacements, independent of the splitter.
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

#include "core/parallel/MpiRuntime.h"

namespace {
using psiqmd::pimd::BeadPartition;
using psiqmd::pimd::checked_group_count;

void check(int beads, int components, const std::vector<int>& counts, const std::vector<int>& offsets) {
    const BeadPartition partition(beads, counts.size(), components);
    if (partition.counts != counts || partition.offsets != offsets) {
        throw std::runtime_error("incorrect bead counts or displacements");
    }
    int next = 0;
    for (std::size_t i = 0; i < counts.size(); ++i) {
        const auto [first, last] = partition.range(i);
        if (first != next || last - first != counts[i]) {
            throw std::runtime_error("gap, overlap or incorrect local range");
        }
        next = last;
    }
    if (next != beads * components) { throw std::runtime_error("incorrect end of the bead buffer"); }
}

template <class Exception, class Operation>
void reject(Operation operation) {
    try {
        operation();
    } catch (const Exception&) { return; }
    throw std::runtime_error("invalid partition accepted");
}
}  // namespace

int main() {
    try {
        if (checked_group_count(4, 2, 2) != 2) { throw std::runtime_error("incorrect group count at minimum ntraj"); }
        reject<std::invalid_argument>([] { checked_group_count(0, 1, 1); });
        reject<std::invalid_argument>([] { checked_group_count(4, 0, 1); });
        reject<std::invalid_argument>([] { checked_group_count(4, 3, 1); });
        reject<std::invalid_argument>([] { checked_group_count(4, 2, 1); });

        check(7, 1, {3, 2, 2}, {0, 3, 5});
        check(7, 3, {9, 6, 6}, {0, 9, 15});
        check(3, 1, {1, 1, 1, 0}, {0, 1, 2, 3});
        check(3, 3, {3, 3, 3, 0}, {0, 3, 6, 9});
        check(2, 5, {5, 5, 0, 0}, {0, 5, 10, 10});
        reject<std::invalid_argument>([] { BeadPartition(0, 2); });
        reject<std::invalid_argument>([] { BeadPartition(1, -1); });
        reject<std::invalid_argument>([] { BeadPartition(1, 2, 0); });
        reject<std::overflow_error>([] { BeadPartition(std::numeric_limits<int>::max(), 2, 2); });
        reject<std::out_of_range>([] { BeadPartition(7, 3).range(-1); });
        reject<std::out_of_range>([] { BeadPartition(7, 3).range(3); });
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
