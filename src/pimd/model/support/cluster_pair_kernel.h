#pragma once

/**
 * @file cluster_pair_kernel.h
 * @brief Cluster half-list traversal for central pair and water site interactions.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

#include "cluster_pair_rows.h"

namespace psiqmd::pimd::cluster_rows {
using Axes = std::array<Array, 3>;

// One bounded segment of a half-list row, in cluster order. Expand real
// neighbor lanes only. The displacement must be current even on list reuse.
struct alignas(64) Row {
    static constexpr int tiles = 64;
    static constexpr int size  = tiles * kWidth;
    Real                 dx[size];  // Minimum image r_i - r_j, bohr
    Real                 dy[size];
    Real                 dz[size];
    Real                 r2[size];  // Squared distance, bohr^2

    template <bool Adjacent, bool Triclinic, class Index>
    void prepare(int i, int count, const Index* j, const Axes& positions, const PeriodicCell& box) {
        const Real x = positions[0][i];
        const Real y = positions[1][i];
        const Real z = positions[2][i];
        if constexpr (Triclinic) {
            // The exact closest-image search can fail, so keep it outside SIMD.
            for (int k = 0; k < count; ++k) {
                const int  site = j[k];
                const auto d =
                    box.displacement({x - positions[0][site], y - positions[1][site], z - positions[2][site]});
                r2[k] = vector3::squared_norm(d);
                dx[k] = d[0];
                dy[k] = d[1];
                dz[k] = d[2];
            }
        } else {
            const auto& h = box.matrix();
#pragma omp simd
            for (int k = 0; k < count; ++k) {
                const int site = j[k];
                dx[k]          = minimum_image<Adjacent>(x - positions[0][site], h[0]);
                dy[k]          = minimum_image<Adjacent>(y - positions[1][site], h[4]);
                dz[k]          = minimum_image<Adjacent>(z - positions[2][site], h[8]);
                r2[k]          = dx[k] * dx[k] + dy[k] * dy[k] + dz[k] * dz[k];
            }
        }
    }

    // Distinct j sites in one row permit SIMD updates. Process the rows
    // serially because different centers can share neighbors.
    template <bool Derivatives, bool Virial, class Kernel, class Index>
    Real reduce(const Kernel& kernel, int i, int count, const Index* j, const int* sites, Real cutoff2, Axes& gradient,
                View virial) {
        int  invalid          = 0;
        Real total            = 0;
        Real* __restrict__ gx = gradient[0].data();
        Real* __restrict__ gy = gradient[1].data();
        Real* __restrict__ gz = gradient[2].data();
        Real sx               = 0;
        Real sy               = 0;
        Real sz               = 0;
        Real xx               = 0;
        Real xy               = 0;
        Real xz               = 0;
        Real yy               = 0;
        Real yz               = 0;
        Real zz               = 0;
#pragma omp simd reduction(| : invalid) reduction(+ : total, sx, sy, sz, xx, xy, xz, yy, yz, zz)
        for (int k = 0; k < count; ++k) {
            const Real square = r2[k];
            const bool keep   = square > 0 && square < cutoff2;
            if constexpr (Kernel::skip_coincident) {
                invalid |= !(square > 0 || (dx[k] == 0 && dy[k] == 0 && dz[k] == 0));
            } else {
                invalid |= !(square > 0);
            }
            // Give excluded lanes a positive argument and mask both outputs.
            const auto value = kernel(keep ? square : cutoff2, sites[i], sites[j[k]]);
            total += keep ? value.energy : 0;
            if constexpr (Derivatives) {
                const Real f = keep ? value.gradient_over_r : 0;
                const Real x = f * dx[k];
                const Real y = f * dy[k];
                const Real z = f * dz[k];
                sx += x;
                sy += y;
                sz += z;
                gx[j[k]] -= x;
                gy[j[k]] -= y;
                gz[j[k]] -= z;
                if constexpr (Virial) {
                    xx += x * dx[k];
                    xy += x * dy[k];
                    xz += x * dz[k];
                    yy += y * dy[k];
                    yz += y * dz[k];
                    zz += z * dz[k];
                }
            }
        }
        if (invalid) { throw std::domain_error("overlapping or invalid periodic pair"); }
        if constexpr (Derivatives) {
            gx[i] += sx;
            gy[i] += sy;
            gz[i] += sz;
            if constexpr (Virial) {
                virial[0] += xx;
                virial[1] += xy;
                virial[2] += xz;
                virial[4] += yy;
                virial[5] += yz;
                virial[8] += zz;
            }
        }
        return total;
    }
};

// Emit each row in the same order whether consumed immediately or cached.
template <class Visit>
void expand(const NeighborList& list, Visit visit) {
    const auto& tiles = list.cluster_pairs;
    int         indices[Row::size];
    for (std::size_t begin = 0; begin < tiles.size();) {
        const int   ic  = tiles[begin].i_cluster;
        std::size_t end = begin + 1;
        while (end < tiles.size() && end - begin < Row::tiles && tiles[end].i_cluster == ic) { ++end; }
        for (int lane = 0; lane < kWidth; ++lane) {
            int count = 0;
            for (auto k = begin; k < end; ++k) {
                count += cluster_rows::append_neighbors(indices + count, tiles[k].j_cluster, tiles[k].lane_mask, lane);
            }
            if (count) { visit(ic * kWidth + lane, count, indices); }
        }
        begin = end;
    }
}

// Compact only the optional expanded rows. Larger lists still use full-width
// indices in expand() and never truncate a site or a padded cluster lane.
using CachedIndex = std::uint16_t;
using CachedRows  = std::vector<CachedIndex>;
inline bool cacheable(std::size_t clusters, std::size_t tiles) {
    constexpr std::size_t max_lane = std::numeric_limits<CachedIndex>::max();
    static_assert(Row::size <= max_lane);
    constexpr std::size_t entries = kWidth * (kWidth + 2);
    return clusters <= (max_lane + 1) / kWidth && tiles <= 2 * 1024 * 1024 / sizeof(CachedIndex) / entries;
}

inline void cache_rows(const NeighborList& list, CachedRows& rows) {
    const std::size_t tiles    = list.cluster_pairs.size();
    const std::size_t clusters = list.n_cluster();
    if (!cacheable(clusters, tiles)) { return; }
    // Each center cluster starts one segment, then another per Row::tiles
    // tiles at most. Each nonempty lane in a segment needs two header entries.
    const auto segments = std::min(tiles, clusters + tiles / Row::tiles);
    rows.reserve(kWidth * (kWidth * tiles + 2 * segments));
    expand(list, [&](int i, int count, const int* indices) {
        rows.push_back(static_cast<CachedIndex>(i));
        rows.push_back(static_cast<CachedIndex>(count));
        rows.insert(rows.end(), indices, indices + count);
    });
}

template <bool Derivatives, bool Virial, bool Adjacent, bool Triclinic, class Kernel>
Real accumulate(const Kernel& kernel, const PeriodicCell& box, const NeighborList& list, const CachedRows& rows,
                const Axes& positions, Axes& gradient, View virial) {
    const Real cutoff2 = list.cutoff() * list.cutoff();
    Row        row;
    Real       total = 0;
    auto       visit = [&](int i, int count, const auto* indices) {
        row.prepare<Adjacent, Triclinic>(i, count, indices, positions, box);
        total +=
            row.reduce<Derivatives, Virial>(kernel, i, count, indices, list.cluster_site(), cutoff2, gradient, virial);
    };
    if (rows.empty()) {
        expand(list, visit);
    } else {
        for (std::size_t offset = 0; offset < rows.size();) {
            const int count = rows[offset + 1];
            visit(rows[offset], count, rows.data() + offset + 2);
            offset += count + 2;
        }
    }
    return total;
}

template <bool Derivatives, bool Virial, class Kernel>
Real traverse(const Kernel& kernel, const PeriodicCell& box, const NeighborList& list, const CachedRows& rows,
              const Axes& positions, Axes& gradient, View virial) {
    if (!box.orthorhombic()) {
        return accumulate<Derivatives, Virial, false, true>(kernel, box, list, rows, positions, gradient, virial);
    }
    if (list.adjacent_images_only()) {
        return accumulate<Derivatives, Virial, true, false>(kernel, box, list, rows, positions, gradient, virial);
    }
    return accumulate<Derivatives, Virial, false, false>(kernel, box, list, rows, positions, gradient, virial);
}


// Sequential evaluations on one model share scratch, including oxygen and
// charge-site passes. Each pass gathers the current coordinates anew.
struct Scratch {
    Axes position;  ///< [axis, cluster lane] in bohr
    Axes gradient;  ///< [axis, cluster lane] in hartree/bohr
};

/// Per-list state. Only indices and rebuild references survive a move. The radial law
/// receives squared distance and the original indices of both real sites.
class Workspace {
   public:
    void reset() {
        list_.invalidate();
        rows_.clear();
    }

    /// Overwrite site gradients at stride 3, or add oxygen gradients at
    /// stride 9 to the bonded terms. Add the symmetric affine derivative.
    template <int Stride = 3, class Kernel>
    Real evaluate(const Kernel& kernel, const PeriodicCell& box, Real cutoff, Real skin, ConstView positions,
                  View gradient, View derivative, Scratch& scratch) {
        static_assert(Stride == 3 || Stride == 9, "expected site triples or water oxygen stride");
        Matrix3 tensor{};
        View    virial = derivative.empty() ? View{} : View(tensor);
        if (list_.update_if_needed(positions, box, cutoff, skin, false, true)) {
            rows_.clear();
        } else if (rows_.empty() && box.orthorhombic()) {
            cache_rows(list_, rows_);
        }
        list_.gather_cluster_xyz_stride3(positions.data(), scratch.position[0], scratch.position[1],
                                         scratch.position[2]);
        Real energy = 0;
        if (gradient.empty() && virial.empty()) {
            energy += traverse<false, false>(kernel, box, list_, rows_, scratch.position, scratch.gradient, virial);
        } else {
            const int lanes = list_.n_cluster() * kWidth;
            for (auto& axis : scratch.gradient) { axis.assign(lanes, 0); }
            if (virial.empty()) {
                energy += traverse<true, false>(kernel, box, list_, rows_, scratch.position, scratch.gradient, virial);
            } else {
                energy += traverse<true, true>(kernel, box, list_, rows_, scratch.position, scratch.gradient, virial);
            }

            if (!gradient.empty()) {
                const int* sites = list_.cluster_site();
                for (int lane = 0; lane < lanes; ++lane) {
                    const int site = sites[lane];
                    if (site < 0) { continue; }
                    for (int d = 0; d < 3; ++d) {
                        const Real value = scratch.gradient[d][lane];
                        if (!std::isfinite(value)) { throw std::domain_error("nonfinite pair gradient"); }
                        if constexpr (Stride == 3) {
                            gradient[3 * site + d] = value;
                        } else {
                            gradient[Stride * site + d] += value;
                        }
                    }
                }
            }

            if (!virial.empty()) {
                tensor[3] = tensor[1];
                tensor[6] = tensor[2];
                tensor[7] = tensor[5];
                for (int i = 0; i < 9; ++i) { derivative[i] += tensor[i]; }
            }
        }
        return energy;
    }

   private:
    NeighborList list_{NeighborList::ColumnLayout::CompactXYZ};
    CachedRows   rows_;  ///< Reused segments [center, count, neighbor lanes...] in cluster order
};
}  // namespace psiqmd::pimd::cluster_rows
