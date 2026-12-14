// Expand masked half-list tiles into contiguous rows of cluster-order neighbors.
#pragma once
#include <array>
#include <cmath>
#include <cstdint>

#include "neighbor_list.h"

namespace psiqmd::pimd::cluster_rows {
constexpr int kWidth = NeighborList::kClusterSize;
static_assert(kWidth == 4, "A tile contains four rows of four bits");

struct RowSelection {
    int offsets[kWidth]{};
    int count = 0;
};

constexpr auto make_row_selections() {
    std::array<RowSelection, 1u << kWidth> rows{};
    for (unsigned mask = 0; mask < rows.size(); ++mask) {
        for (int bit = 0; bit < kWidth; ++bit) {
            if (mask & (1u << bit)) { rows[mask].offsets[rows[mask].count++] = bit; }
        }
    }
    return rows;
}
inline constexpr auto kRows = make_row_selections();

// The caller reserves four slots. Only the returned prefix belongs to this row.
inline int append_neighbors(int* dst, int j_cluster, std::uint32_t mask, int i) {
    const auto& row  = kRows[(mask >> (kWidth * i)) & (kRows.size() - 1)];
    const int   base = j_cluster * kWidth;
    for (int j = 0; j < kWidth; ++j) { dst[j] = base + row.offsets[j]; }
    return row.count;
}

// Adjacent requires the current list's span check, including on skin reuse.
template <bool Adjacent>
inline Real minimum_image(Real delta, Real length) {
    if constexpr (Adjacent) { return std::abs(delta) > 0.5 * length ? delta - std::copysign(length, delta) : delta; }
    return forcefield::geometry::wrap_orthorhombic_delta(delta, length);
}
}  // namespace psiqmd::pimd::cluster_rows
