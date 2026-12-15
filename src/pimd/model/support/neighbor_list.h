// Cluster neighbor lists, spatial search and Verlet cache policies for periodic force fields.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include "core/math/PeriodicCell.h"
#include "core/math/Vector3.h"
#include "orthorhombic.h"

namespace psiqmd::pimd {

// Check representability before a full-box traversal computes pair differences.
// This validates input arithmetic; it does not alter coordinates or accept a
// partial pair result when an input difference cannot be represented.
template <class CoordGetter>
bool coordinates_have_finite_differences(int n_site, const CoordGetter& coord, const Vector3* inverse_lengths = nullptr,
                                         Vector3* spans = nullptr) {
    if (spans) { *spans = {}; }
    if (n_site == 0) { return true; }
    for (int d = 0; d < 3; ++d) {
        Real low  = coord(0, d);
        Real high = low;
        for (int i = 0; i < n_site; ++i) {
            const Real value = coord(i, d);
            if (!std::isfinite(value)) { return false; }
            low  = std::min(low, value);
            high = std::max(high, value);
        }
        const Real span = high - low;
        if (!std::isfinite(span)) { return false; }
        if (spans) { (*spans)[d] = span; }
        // Positive inverse lengths make the extrema sufficient for all scaled coordinates.
        if (inverse_lengths) {
            const Real inverse = (*inverse_lengths)[d];
            if (!std::isfinite(low * inverse) || !std::isfinite(high * inverse)) { return false; }
        }
    }
    return true;
}

// Cumulative update counts and diagnostics of the most recent build.
struct NeighborListStats {
    std::uint64_t rebuild_count      = 0;
    std::uint64_t check_count        = 0;
    std::size_t   cluster_pair_count = 0;
    // Per-build broad-phase diagnostics (real site pairs before radius filter).
    std::size_t candidate_pair_count = 0;
    std::size_t spatial_cell_count   = 0;
    std::size_t grid_cell_lookups    = 0;
};

// A half-list tile. Each bit selects an unordered pair of real sites.
struct NeighborClusterPair {
    int i_cluster = 0;
    int j_cluster = 0;
    // Bit (ilane * kClusterSize + jlane) is set when cluster-order atoms
    // i_cluster*kClusterSize+ilane and j_cluster*kClusterSize+jlane are within
    // (cutoff + skin). For the diagonal pair (i_cluster == j_cluster) only the
    // strict upper triangle (ilane < jlane) is set, so each unordered pair is
    // stored once and self-interactions are excluded.
    std::uint32_t lane_mask = 0u;
};

// Periodic Verlet half-list. Each cluster has four lanes. Recompute
// physical distances and apply the cutoff on each use of the padded tiles.
// Cluster order and all borrowed views expire when update_if_needed rebuilds.
class NeighborList {
   public:
    static constexpr int kClusterSize = 4;

    // Column occupancy controls only the spatial permutation, never the pair radius.
    enum class ColumnLayout { OneClusterPerColumn, CompactXYZ };
    NeighborList() = default;
    explicit NeighborList(ColumnLayout layout) : column_layout_(layout) {}

    // Cluster-order cluster-pair list (i_cluster <= j_cluster).
    std::vector<NeighborClusterPair> cluster_pairs;

    const NeighborListStats& stats() const { return stats_; }
    bool                     valid() const { return valid_; }
    // Discard the generation while retaining workspace for the next build.
    void invalidate() { valid_ = false; }
    int  n_site() const { return n_site_; }
    Real cutoff() const { return cutoff_; }
    Real skin() const { return skin_; }

    // Cluster-order layout for dense NxM tile kernels.
    int n_cluster() const { return n_cluster_; }
    // length n_cluster()*kClusterSize; original site index per cluster-order
    // position, or -1 for padding lanes.
    const int* cluster_site() const { return cluster_to_site_.data(); }
    // Gather current stride-3 positions into double buffers [n_cluster*kClusterSize].
    // Every cluster begins with a real site. Reuse it for masked padding lanes.
    void gather_cluster_xyz_stride3(const Real* src, std::vector<Real>& x, std::vector<Real>& y,
                                    std::vector<Real>& z) const {
        const int n_lane = n_cluster_ * kClusterSize;
        x.resize(n_lane);
        y.resize(n_lane);
        z.resize(n_lane);
        for (int pos = 0; pos < n_lane; ++pos) {
            const int site = site_or_padding_source(pos);
            x[pos]         = src[3 * site];
            y[pos]         = src[3 * site + 1];
            z[pos]         = src[3 * site + 2];
        }
    }

    // Positions [N,3] in bohr, site then xyz. A change of cell rebuilds
    // unless the caller allows bounded deformation within the same grid type.
    // Request a new order after any motion for history-independent sums.
    bool update_if_needed(ConstView positions, const PeriodicCell& cell, Real cutoff, Real skin,
                          bool reorder_after_motion = false, bool allow_box_change = false);

    // Return true on a new generation. Invalid input leaves the previous list intact.
    template <typename CoordGetter>
    bool update_if_needed(int n_site, const CoordGetter& coord, const Vector3& lengths, const Vector3& inverse,
                          Real cutoff, Real skin) {
        return update_orthorhombic(n_site, coord, lengths, inverse, cutoff, skin, false);
    }

    bool adjacent_images_only() const { return valid_ && adjacent_images_only_; }

   private:
    template <typename CoordGetter>
    bool update_orthorhombic(int n_site, const CoordGetter& coord, const Vector3& lengths, const Vector3& inverse,
                             Real cutoff, Real skin, bool allow_box_change) {
        if (n_site < 0 || n_site > std::numeric_limits<int>::max() / kClusterSize || !(cutoff > 0) || !(skin >= 0) ||
            !std::isfinite((cutoff + skin) * (cutoff + skin))) {
            throw std::invalid_argument("invalid neighbor-list size or radius");
        }
        for (int d = 0; d < 3; ++d) {
            if (!(lengths[d] > 0) || !(inverse[d] > 0) || !std::isfinite(lengths[d]) || !std::isfinite(inverse[d])) {
                throw std::invalid_argument("invalid orthorhombic neighbor-list box lengths");
            }
        }
        Vector3 spans;
        if (!coordinates_have_finite_differences(n_site, coord, &inverse, &spans)) {
            throw std::invalid_argument("nonfinite neighbor-list coordinate difference");
        }

        adjacent_images_only_ =
            spans[0] < 1.5 * lengths[0] && spans[1] < 1.5 * lengths[1] && spans[2] < 1.5 * lengths[2];
        const Real current_error = coordinate_subtraction_error(spans);

        ++stats_.check_count;
        if (valid_ && !triclinic_ && n_site_ == n_site && cutoff_ == cutoff && skin_ == skin &&
            (allow_box_change || lengths == box_lengths_) &&
            !needs_orthorhombic_rebuild(n_site, coord, lengths, current_error)) {
            return false;
        }
        subtraction_error_ = current_error;
        build_spans_       = spans;
        build(n_site, coord, lengths, inverse, cutoff, skin);
        ++stats_.rebuild_count;
        return true;
    }

    // Account for pair subtraction and squared-distance tests at both times.
    // Only the representable gap between the two radii is available for motion.
    bool exhausts_skin(Real motion, Real current_error) const {
        Real used = round_up(motion + round_up(subtraction_error_ + current_error));
        used      = round_up(used + distance_roundoff(cutoff_));
        used      = round_up(used + distance_roundoff(cutoff_ + skin_));
        // Round down even if DAZ clears a subnormal operand.
        const Real down      = -std::numeric_limits<Real>::infinity();
        const Real available = std::nextafter(
            std::nextafter((cutoff_ + skin_) - cutoff_, down) - 3 * std::numeric_limits<Real>::min(), down);
        return used > available;
    }

    // Let A map the build box to the current one and e_i = r_i - A r_i^build.
    // For every periodic image the distance is at least s times its build
    // distance minus 2 max |e_i|, with s the smallest diagonal stretch.
    // Test this second bound only when counting the full dilation as motion
    // would rebuild. Unwrapped residuals may trigger an early, safe rebuild.
    template <typename CoordGetter>
    bool affine_reuse(int n_site, const CoordGetter& coord, const Vector3& lengths, Real current_error) const {
        Vector3 scale;
        Real    contraction = 0;
        for (int d = 0; d < 3; ++d) {
            scale[d] = lengths[d] / box_lengths_[d];
            if (!(scale[d] > 0 && std::isfinite(scale[d]))) { return false; }
            contraction = std::max(contraction, 1 - scale[d]);
        }
        const Real radius = cutoff_ + skin_;
        const Real loss = contraction * radius;
        if (loss >= skin_) { return false; }

        Real maximum2 = 0;
        Real magnitude = radius;
        for (int i = 0; i < n_site; ++i) {
            Real residual2 = 0;
            for (int d = 0; d < 3; ++d) {
                const Real projected = scale[d] * last_pos_[3 * i + d];
                const Real residual = coord(i, d) - projected;
                magnitude = std::max(magnitude, std::abs(projected));
                residual2 += residual * residual;
            }
            maximum2 = std::max(maximum2, residual2);
        }
        // Cover rounding of the scale, multiplication and residual at both
        // endpoints, including large offsets of the coordinate origin.
        const Real motion = loss + 2 * std::sqrt(maximum2);
        const Real error = distance_roundoff(magnitude) + distance_roundoff(motion);
        return std::isfinite(motion) && !exhausts_skin(round_up(motion + error), current_error);
    }

    template <typename CoordGetter>
    bool needs_orthorhombic_rebuild(int n_site, const CoordGetter& coord, const Vector3& box_lengths,
                                    Real current_error) {
        // First change the box at the build positions, then move sites in
        // the new box. If the new nearest image shifts by at most one cell
        // per axis, the first operation shortens a pair by at most ||dL||.
        Real box_delta2 = 0;
        for (int d = 0; d < 3; ++d) {
            const Real delta = box_lengths[d] - box_lengths_[d];
            if (delta != 0 && build_spans_[d] >= 1.5 * box_lengths[d]) { return true; }
            box_delta2 += delta * delta;
        }
        const Real box_delta = std::sqrt(box_delta2);
        Real max_raw_dr2 = 0.0;
        for (int isite = 0; isite < n_site; ++isite) {
            const int  off     = 3 * isite;
            const Real dx      = coord(isite, 0) - last_pos_[static_cast<std::size_t>(off)];
            const Real dy      = coord(isite, 1) - last_pos_[static_cast<std::size_t>(off + 1)];
            const Real dz      = coord(isite, 2) - last_pos_[static_cast<std::size_t>(off + 2)];
            const Real raw_dr2 = dx * dx + dy * dy + dz * dz;
            max_raw_dr2        = std::max(max_raw_dr2, raw_dr2);
        }
        // Bound temporal subtraction before folding, even for a complete box
        // crossing that rounds to zero after folding. The margin affects reuse only.
        const Real raw_motion = 2.0 * std::sqrt(max_raw_dr2) + box_delta;
        const Real margin     = distance_roundoff(raw_motion);
        if (!exhausts_skin(round_up(raw_motion + margin), current_error)) { return false; }

        if (box_lengths != box_lengths_ && affine_reuse(n_site, coord, box_lengths, current_error)) {
            return false;
        }

        // A zero buffer permits reuse only of an identical frame and cell.
        // A squared displacement alone cannot distinguish it from underflow.
        if (max_raw_dr2 == 0.0 && box_lengths == box_lengths_) {
            for (int i = 0; i < n_site; ++i) {
                const Vector3 now{coord(i, 0), coord(i, 1), coord(i, 2)};
                if (std::memcmp(now.data(), last_pos_.data() + 3 * i, now.size() * sizeof(Real)) != 0) { return true; }
            }
            return false;
        }

        Real max_wrapped_dr2 = 0.0;
        for (int isite = 0; isite < n_site; ++isite) {
            const int  off = 3 * isite;
            const Real dx  = forcefield::geometry::wrap_orthorhombic_delta(
                coord(isite, 0) - last_pos_[static_cast<std::size_t>(off)], box_lengths[0]);
            const Real dy = forcefield::geometry::wrap_orthorhombic_delta(
                coord(isite, 1) - last_pos_[static_cast<std::size_t>(off + 1)], box_lengths[1]);
            const Real dz = forcefield::geometry::wrap_orthorhombic_delta(
                coord(isite, 2) - last_pos_[static_cast<std::size_t>(off + 2)], box_lengths[2]);
            const Real wrapped_dr2 = dx * dx + dy * dy + dz * dz;
            max_wrapped_dr2        = std::max(max_wrapped_dr2, wrapped_dr2);
        }
        const Real motion = 2.0 * std::sqrt(max_wrapped_dr2) + box_delta;
        return exhausts_skin(round_up(motion + margin), current_error);
    }

    template <typename CoordGetter>
    void begin_build(int n_site, const CoordGetter& coord, Real cutoff, Real skin) {
        valid_                      = false;
        stats_.cluster_pair_count   = 0;
        stats_.candidate_pair_count = 0;
        stats_.spatial_cell_count   = 0;
        stats_.grid_cell_lookups    = 0;
        cluster_pairs.clear();
        cluster_to_site_.clear();
        cluster_x_.clear();
        cluster_y_.clear();
        cluster_z_.clear();
        cluster_sizes_.clear();
        cluster_center_.clear();
        cluster_half_extent_.clear();
        last_pos_.resize(static_cast<std::size_t>(3 * n_site));
        store_last_pos(n_site, coord);
        n_site_    = n_site;
        n_cluster_ = 0;
        cutoff_    = cutoff;
        skin_      = skin;
    }

    template <typename CoordGetter>
    void build(int n_site, const CoordGetter& coord, const Vector3& box_lengths, const Vector3& box_inv_lengths,
               Real cutoff, Real skin) {
        begin_build(n_site, coord, cutoff, skin);
        triclinic_            = false;
        const Real cutoff_nb  = cutoff + skin;
        const Real cutoff_nb2 = cutoff_nb * cutoff_nb;
        box_lengths_          = box_lengths;
        if (n_site > 0) {
            build_orthorhombic_sorted(n_site, coord, box_lengths, box_inv_lengths, cutoff_nb, cutoff_nb2);
        }
        valid_                    = true;
        stats_.cluster_pair_count = cluster_pairs.size();
    }

    bool          needs_triclinic_rebuild(ConstView positions, const PeriodicCell& cell, const Vector3& spans,
                                          Real current_error) const;
    void          build_triclinic_grid(const PeriodicCell& cell);
    std::uint32_t triclinic_lane_mask(int ic, int jc, const PeriodicCell& cell, Real radius2);

    template <typename CoordGetter>
    void store_last_pos(const int n_site, const CoordGetter& coord) {
        for (int isite = 0; isite < n_site; ++isite) {
            const std::size_t off = static_cast<std::size_t>(3 * isite);
            last_pos_[off]        = coord(isite, 0);
            last_pos_[off + 1u]   = coord(isite, 1);
            last_pos_[off + 2u]   = coord(isite, 2);
        }
    }

    // ---- orthorhombic spatial-sorted build ---------------------------------

    template <typename CoordGetter>
    void build_orthorhombic_sorted(const int n_site, const CoordGetter& coord, const Vector3& box_lengths,
                                   const Vector3& box_inv_lengths, const Real cutoff_nb, const Real cutoff_nb2) {
        const Real lx = box_lengths[0];
        const Real ly = box_lengths[1];
        const Real lz = box_lengths[2];

        // 1. Wrap coordinates into [0, L).
        wx_.resize(static_cast<std::size_t>(n_site));
        wy_.resize(static_cast<std::size_t>(n_site));
        wz_.resize(static_cast<std::size_t>(n_site));
        bool wrapped = false;
        for (int i = 0; i < n_site; ++i) {
            const std::size_t ui = static_cast<std::size_t>(i);
            wx_[ui]              = forcefield::geometry::wrap_orthorhombic_coordinate(coord(i, 0), lx);
            wy_[ui]              = forcefield::geometry::wrap_orthorhombic_coordinate(coord(i, 1), ly);
            wz_[ui]              = forcefield::geometry::wrap_orthorhombic_coordinate(coord(i, 2), lz);
            wrapped              = wrapped || wx_[ui] != last_pos_[3 * i] || wy_[ui] != last_pos_[3 * i + 1] ||
                                   wz_[ui] != last_pos_[3 * i + 2];
        }

        // 2. CompactXYZ targets a cluster width (volume * kClusterSize / N)^(1/3)
        // in each direction. Multiple clusters per column keep z spans short.
        long n_col_target = std::max<long>(1, (static_cast<long>(n_site) + kClusterSize - 1) / kClusterSize);
        if (column_layout_ == ColumnLayout::CompactXYZ) {
            const Real count   = static_cast<Real>(n_col_target);
            const Real columns = std::cbrt((count * lx / lz) * (count * ly / lz));
            n_col_target       = std::lround(std::min(count, std::max(1.0, columns)));
        }
        // Clamp before integer conversion (extremely elongated cells included).
        const Real ideal_nx   = std::sqrt(static_cast<Real>(n_col_target) * (lx / ly));
        int        nx_col     = ideal_nx >= std::max(1, n_site) ? std::max(1, n_site)
                                                                : std::max(1, static_cast<int>(std::lround(ideal_nx)));
        nx_col                = std::min(nx_col, std::max(1, n_site));
        int ny_col            = std::max(1, static_cast<int>((n_col_target + nx_col - 1) / nx_col));
        ny_col                = std::min(ny_col, std::max(1, n_site));
        const int  ncol       = nx_col * ny_col;
        const Real inv_colw_x = static_cast<Real>(nx_col) * box_inv_lengths[0];
        const Real inv_colw_y = static_cast<Real>(ny_col) * box_inv_lengths[1];
        if (!std::isfinite(inv_colw_x) || !std::isfinite(inv_colw_y)) {
            throw std::overflow_error("NeighborList inverse cell width overflow");
        }

        col_id_.resize(static_cast<std::size_t>(n_site));
        col_start_.assign(static_cast<std::size_t>(ncol) + 1u, 0);
        for (int i = 0; i < n_site; ++i) {
            const std::size_t ui  = static_cast<std::size_t>(i);
            const int         cx  = std::max(0, std::min(nx_col - 1, static_cast<int>(wx_[ui] * inv_colw_x)));
            const int         cy  = std::max(0, std::min(ny_col - 1, static_cast<int>(wy_[ui] * inv_colw_y)));
            const int         col = cy * nx_col + cx;
            col_id_[ui]           = col;
            ++col_start_[static_cast<std::size_t>(col) + 1u];
        }
        for (int c = 0; c < ncol; ++c) {
            col_start_[static_cast<std::size_t>(c) + 1u] += col_start_[static_cast<std::size_t>(c)];
        }
        col_fill_ = col_start_;
        col_atoms_.resize(static_cast<std::size_t>(n_site));
        for (int i = 0; i < n_site; ++i) {
            const int col = col_id_[static_cast<std::size_t>(i)];
            col_atoms_[static_cast<std::size_t>(col_fill_[static_cast<std::size_t>(col)]++)] = i;
        }
        // Sort each column by z (tie-break by original index for determinism).
        for (int c = 0; c < ncol; ++c) {
            const int begin = col_start_[static_cast<std::size_t>(c)];
            const int end   = col_start_[static_cast<std::size_t>(c) + 1u];
            std::sort(col_atoms_.begin() + begin, col_atoms_.begin() + end, [this](const int a, const int b) {
                const Real za = wz_[static_cast<std::size_t>(a)];
                const Real zb = wz_[static_cast<std::size_t>(b)];
                if (za != zb) { return za < zb; }
                return a < b;
            });
        }

        // 3. Slice each column into clusters of kClusterSize (per-column, so a
        //    cluster never straddles a column boundary -> compact in x/y).
        cluster_to_site_.reserve(static_cast<std::size_t>(n_site) + kClusterSize);
        for (int c = 0; c < ncol; ++c) {
            const int begin = col_start_[static_cast<std::size_t>(c)];
            const int end   = col_start_[static_cast<std::size_t>(c) + 1u];
            for (int k = begin; k < end; k += kClusterSize) {
                cluster_sizes_.push_back(static_cast<unsigned char>(std::min(kClusterSize, end - k)));
                for (int lane = 0; lane < kClusterSize; ++lane) {
                    const int idx = k + lane;
                    cluster_to_site_.push_back(idx < end ? col_atoms_[static_cast<std::size_t>(idx)] : -1);
                }
            }
        }
        n_cluster_ = static_cast<int>(cluster_to_site_.size()) / kClusterSize;
        if (n_cluster_ <= 0) {
            stats_.cluster_pair_count = 0u;
            return;
        }

        // 4. Bound clusters using wrapped coordinates. The final lane test
        // must subtract the raw positions first, just like the force kernel.
        gather_cluster_xyz_stride3(last_pos_.data(), cluster_x_, cluster_y_, cluster_z_);
        cluster_center_.resize(n_cluster_);
        cluster_half_extent_.resize(n_cluster_);
        for (int c = 0; c < n_cluster_; ++c) {
            const int base  = c * kClusterSize;
            const int first = cluster_to_site_[base];
            Vector3   lo    = {wx_[first], wy_[first], wz_[first]};
            auto      hi    = lo;
            for (int lane = 1; lane < kClusterSize; ++lane) {
                const int site = cluster_to_site_[base + lane];
                if (site < 0) { break; }
                lo[0] = std::min(lo[0], wx_[site]);
                lo[1] = std::min(lo[1], wy_[site]);
                lo[2] = std::min(lo[2], wz_[site]);
                hi[0] = std::max(hi[0], wx_[site]);
                hi[1] = std::max(hi[1], wy_[site]);
                hi[2] = std::max(hi[2], wz_[site]);
            }
            for (int d = 0; d < 3; ++d) {
                cluster_center_[c][d]      = 0.5 * (lo[d] + hi[d]);
                cluster_half_extent_[c][d] = 0.5 * (hi[d] - lo[d]);
            }
        }

        // Expand only the broad phase for subtraction, coordinate wrapping,
        // center/extent arithmetic and binning. Keep the strict radius for lanes.
        const Real cell_error    = 32 * std::numeric_limits<Real>::epsilon() * (lx + ly + lz);
        const Real search_cutoff = round_up(cutoff_nb + distance_roundoff(cutoff_nb) + cell_error + subtraction_error_);
        if (adjacent_images_only_) {
            build_cluster_pairs<true>(box_lengths, box_inv_lengths, cutoff_nb, cutoff_nb2, search_cutoff);
        } else {
            build_cluster_pairs<false>(box_lengths, box_inv_lengths, cutoff_nb, cutoff_nb2, search_cutoff);
        }

        // The public build-time views expose wrapped coordinates, including padding.
        if (wrapped) {
            for (int pos = 0; pos < n_cluster_ * kClusterSize; ++pos) {
                const int site  = site_or_padding_source(pos);
                cluster_x_[pos] = wx_[site];
                cluster_y_[pos] = wy_[site];
                cluster_z_[pos] = wz_[site];
            }
        }
    }

    template <bool SingleImage>
    void build_cluster_pairs(const Vector3& box_lengths, const Vector3& box_inv_lengths, const Real cutoff_nb,
                             const Real cutoff_nb2, const Real search_cutoff) {
        const Real lx             = box_lengths[0];
        const Real ly             = box_lengths[1];
        const Real lz             = box_lengths[2];
        const Real search_cutoff2 = search_cutoff * search_cutoff;

        // Check each dimension before converting to int, then check the product.
        const auto cell_count = [cutoff_nb](Real length) {
            const Real count = std::max(1.0, std::floor(length / cutoff_nb));
            if (!std::isfinite(count) || count > std::numeric_limits<int>::max()) {
                throw std::runtime_error("NeighborList search-cell count overflow");
            }
            return static_cast<int>(count);
        };
        const int nsx = cell_count(lx), nsy = cell_count(ly), nsz = cell_count(lz);
        if (nsx > std::numeric_limits<int>::max() / std::max(1, nsy) ||
            nsx * nsy > std::numeric_limits<int>::max() / std::max(1, nsz)) {
            throw std::runtime_error("NeighborList search-cell count overflow");
        }
        const int  ncell  = nsx * nsy * nsz;
        const Real inv_sx = static_cast<Real>(nsx) * box_inv_lengths[0];
        const Real inv_sy = static_cast<Real>(nsy) * box_inv_lengths[1];
        const Real inv_sz = static_cast<Real>(nsz) * box_inv_lengths[2];
        if (!std::isfinite(inv_sx) || !std::isfinite(inv_sy) || !std::isfinite(inv_sz)) {
            throw std::overflow_error("NeighborList inverse cell width overflow");
        }

        // Bin clusters into search cells by their bounding-box center.
        scell_head_.assign(static_cast<std::size_t>(ncell), -1);
        scell_next_.assign(static_cast<std::size_t>(n_cluster_), -1);
        cell_of_cluster_.assign(static_cast<std::size_t>(n_cluster_), 0);
        auto& cell_of_cluster = cell_of_cluster_;
        Real  max_he_x        = 0.0;
        Real  max_he_y        = 0.0;
        Real  max_he_z        = 0.0;
        for (int c = n_cluster_ - 1; c >= 0; --c) {
            const auto& center = cluster_center_[c];
            const auto& extent = cluster_half_extent_[c];
            max_he_x           = std::max(max_he_x, extent[0]);
            max_he_y           = std::max(max_he_y, extent[1]);
            max_he_z           = std::max(max_he_z, extent[2]);
            const int ix       = std::max(0, std::min(nsx - 1, static_cast<int>(center[0] * inv_sx)));
            const int iy       = std::max(0, std::min(nsy - 1, static_cast<int>(center[1] * inv_sy)));
            const int iz       = std::max(0, std::min(nsz - 1, static_cast<int>(center[2] * inv_sz)));
            const int cell     = (iz * nsy + iy) * nsx + ix;
            cell_of_cluster[static_cast<std::size_t>(c)] = cell;
            scell_next_[static_cast<std::size_t>(c)]     = scell_head_[static_cast<std::size_t>(cell)];
            scell_head_[static_cast<std::size_t>(cell)]  = c;
        }

        // Search radius (in cells) so the candidate window covers any cluster
        // whose atoms can be within cutoff_nb, accounting for cluster extent.
        const Real cellw_x = lx / static_cast<Real>(nsx);
        const Real cellw_y = ly / static_cast<Real>(nsy);
        const Real cellw_z = lz / static_cast<Real>(nsz);
        // A tiny box can make the radius exceed int even with a one-cell grid.
        // Bound the floating-point count before converting it to an index.
        const auto search_radius = [](Real reach, Real width, int cells) {
            return static_cast<int>(std::min(static_cast<Real>(cells), std::max(1.0, std::ceil(reach / width))));
        };
        const int rx = search_radius(search_cutoff + 2.0 * max_he_x, cellw_x, nsx);
        const int ry = search_radius(search_cutoff + 2.0 * max_he_y, cellw_y, nsy);
        const int rz = search_radius(search_cutoff + 2.0 * max_he_z, cellw_z, nsz);

        cluster_pairs.reserve(static_cast<std::size_t>(n_cluster_) * 8u);
        // Consecutive offsets repeat after one period. Traverse just the
        // first period on each axis so even a one-cell grid visits every bin once.
        const auto unique_cells = [](int radius, int cells) { return radius >= cells / 2 ? cells : 2 * radius + 1; };
        const int  nx = unique_cells(rx, nsx), ny = unique_cells(ry, nsy), nz = unique_cells(rz, nsz);
        const auto next            = [](int i, int n) { return i + 1 == n ? 0 : i + 1; };
        auto&      candidate_cells = candidate_cells_;
        candidate_cells.reserve(nx * ny * nz);

        for (int ic = 0; ic < n_cluster_; ++ic) {
            // Self (diagonal) cluster pair: strict upper triangle, no self-pairs.
            const std::uint32_t self_mask = compute_lane_mask<SingleImage>(ic, ic, true, lx, ly, lz, cutoff_nb2);
            if (self_mask != 0u) { cluster_pairs.push_back({ic, ic, self_mask}); }

            const int cell = cell_of_cluster[static_cast<std::size_t>(ic)];
            // Bins were filled in descending cluster order. Removing the
            // current head leaves only j > i in every bin for the half-list.
            scell_head_[cell] = scell_next_[ic];
            const int iz      = cell / (nsx * nsy);
            const int rem     = cell - iz * nsx * nsy;
            const int iy      = rem / nsx;
            const int ix      = rem - iy * nsx;

            const int start_x = positive_mod(ix - rx, nsx);
            const int start_y = positive_mod(iy - ry, nsy);
            const int start_z = positive_mod(iz - rz, nsz);
            candidate_cells.clear();
            for (int dz = 0, z = start_z; dz < nz; ++dz, z = next(z, nsz)) {
                for (int dy = 0, y = start_y; dy < ny; ++dy, y = next(y, nsy)) {
                    for (int dx = 0, x = start_x; dx < nx; ++dx, x = next(x, nsx)) {
                        candidate_cells.push_back((z * nsy + y) * nsx + x);
                    }
                }
            }

            for (const int ncell_idx : candidate_cells) {
                for (int jc = scell_head_[static_cast<std::size_t>(ncell_idx)]; jc != -1;
                     jc     = scell_next_[static_cast<std::size_t>(jc)]) {
                    if (!bounding_boxes_within(ic, jc, lx, ly, lz, search_cutoff2)) { continue; }
                    const std::uint32_t mask = compute_lane_mask<SingleImage>(ic, jc, false, lx, ly, lz, cutoff_nb2);
                    if (mask != 0u) { cluster_pairs.push_back({ic, jc, mask}); }
                }
            }
        }
    }

    // Absolute nearest component. For |delta| < 1.5 L the only candidates
    // are the original displacement and the adjacent image. This bound always
    // holds for wrapped cluster centers. Raw site differences may span more.
    template <bool SingleImage>
    static Real axis_distance(Real delta, Real length) {
        if constexpr (SingleImage) {
            const Real a = std::abs(delta);
            return std::min(a, std::abs(length - a));
        }
        return std::abs(forcefield::geometry::wrap_orthorhombic_delta(delta, length));
    }

    bool bounding_boxes_within(const int ic, const int jc, const Real lx, const Real ly, const Real lz,
                               const Real cutoff_nb2) const {
        const auto& a  = cluster_center_[ic];
        const auto& b  = cluster_center_[jc];
        const auto& u  = cluster_half_extent_[ic];
        const auto& v  = cluster_half_extent_[jc];
        const Real  gx = std::max(0.0, axis_distance<true>(a[0] - b[0], lx) - u[0] - v[0]);
        const Real  gy = std::max(0.0, axis_distance<true>(a[1] - b[1], ly) - u[1] - v[1]);
        const Real  gz = std::max(0.0, axis_distance<true>(a[2] - b[2], lz) - u[2] - v[2]);
        return gx * gx + gy * gy + gz * gz < cutoff_nb2;
    }

    // Pack only real j lanes. Each row compares four raw coordinate differences
    // in double precision before applying the half-list and padding masks.
    template <bool SingleImage>
    std::uint32_t compute_lane_mask(const int ic, const int jc, const bool diagonal, const Real lx, const Real ly,
                                    const Real lz, const Real cutoff_nb2) {
        const int      i_base = ic * kClusterSize;
        const int      j_base = jc * kClusterSize;
        const Real*    cx     = cluster_x_.data();
        const Real*    cy     = cluster_y_.data();
        const Real*    cz     = cluster_z_.data();
        const int      ni     = cluster_sizes_[ic];
        const int      nj     = cluster_sizes_[jc];
        const unsigned real   = (1u << nj) - 1u;
        stats_.candidate_pair_count += diagonal ? (ni * (ni - 1)) / 2 : ni * nj;
        std::uint32_t mask = 0u;
        for (int i = 0; i < ni; ++i) {
            const Real xi  = cx[i_base + i];
            const Real yi  = cy[i_base + i];
            const Real zi  = cz[i_base + i];
            unsigned   row = 0;
#pragma omp simd reduction(| : row)
            for (int j = 0; j < kClusterSize; ++j) {
                const Real dx = axis_distance<SingleImage>(xi - cx[j_base + j], lx);
                const Real dy = axis_distance<SingleImage>(yi - cy[j_base + j], ly);
                const Real dz = axis_distance<SingleImage>(zi - cz[j_base + j], lz);
                const Real r2 = dx * dx + dy * dy + dz * dz;
                row |= r2 < cutoff_nb2 ? (1u << j) : 0u;
            }
            if (diagonal) { row &= ~((1u << (i + 1)) - 1u); }
            mask |= (row & real) << (i * kClusterSize);
        }
        return mask;
    }

    static Real round_up(Real value) { return std::nextafter(value, std::numeric_limits<Real>::infinity()); }
    static Real distance_roundoff(Real radius) {
        // Relative bound covers rounded residuals and the squared-norm test.
        // The absolute term also covers underflow/flush-to-zero of norm squares.
        return round_up(round_up(16 * std::numeric_limits<Real>::epsilon() * radius) + std::ldexp(1.0, -509));
    }
    // Reuse extrema from input validation instead of rescanning the coordinates.
    static Real coordinate_subtraction_error(const Vector3& spans) {
        Real error = 0;
        for (Real span : spans) {
            const Real axis =
                round_up(round_up(std::numeric_limits<Real>::epsilon() * span) + 3 * std::numeric_limits<Real>::min());
            error = round_up(error + axis);
        }
        return error;
    }

    // ---- geometry helpers --------------------------------------------------

    int site_or_padding_source(int pos) const {
        const int site = cluster_to_site_[pos];
        return site >= 0 ? site : cluster_to_site_[pos - pos % kClusterSize];
    }

    static int positive_mod(const int value, const int modulus) {
        const int result = value % modulus;
        return result < 0 ? result + modulus : result;
    }

    // Geometry and site order at the last build. N sites occupy C four-lane clusters.
    bool                       adjacent_images_only_ = false;
    ColumnLayout               column_layout_        = ColumnLayout::OneClusterPerColumn;
    std::vector<unsigned char> cluster_sizes_;    // [C] real lanes in each cluster
    std::vector<Real>          last_pos_;         // [N,3] bohr, original order, xyz contiguous
    std::vector<int>           cluster_to_site_;  // [4*C] site index or -1 for padding

    // Reusable scratch for binning and sorting.
    std::vector<Real> wx_;         // [N] wrapped x in bohr
    std::vector<Real> wy_;         // [N] wrapped y in bohr
    std::vector<Real> wz_;         // [N] wrapped z in bohr
    std::vector<int>  col_id_;     // [N] column index per site
    std::vector<int>  col_start_;  // [columns + 1] offsets in sites
    std::vector<int>  col_fill_;   // [columns + 1] counting-sort cursor
    std::vector<int>  col_atoms_;  // [N] site indices in column order

    // Occupied bins of the reduced fractional grid. Each contains one or
    // more consecutive four-lane clusters, with padding only at its end.
    struct BinRange {
        PeriodicCell::Bin index;  // [3] periodic integer bin coordinates
        int               begin;  // first cluster in the bin
        int               end;    // one past the last cluster
    };
    std::vector<std::pair<PeriodicCell::Bin, int>> bin_sites_;         // [N] bin and original site ID
    std::vector<BinRange>                          bins_;              // [occupied bins] sorted by bin coordinates
    Matrix3                                        triclinic_cell_{};  // [3,3] cell at the last triclinic build, bohr
    bool                                           triclinic_ = false;

    // Bounding boxes and search grid for the current build.
    std::vector<Real>    cluster_x_;            // [4*C] x in bohr, lane contiguous
    std::vector<Real>    cluster_y_;            // [4*C] y in bohr
    std::vector<Real>    cluster_z_;            // [4*C] z in bohr
    std::vector<Vector3> cluster_center_;       // [C,3] centers in bohr
    std::vector<Vector3> cluster_half_extent_;  // [C,3] half-widths in bohr
    std::vector<int>     cell_of_cluster_;      // [C] grid cell index
    std::vector<int>     candidate_cells_;      // distinct cells searched for one cluster
    std::vector<int>     scell_head_;           // search-grid cell heads (clusters)
    std::vector<int>     scell_next_;           // search-grid linked list (clusters)
    Vector3              box_lengths_{};
    Vector3              build_spans_{};  // Raw coordinate spans at the last build, bohr
    Real                 cutoff_            = 0.0;
    Real                 skin_              = 0.0;
    int                  n_site_            = 0;
    int                  n_cluster_         = 0;
    bool                 valid_             = false;
    Real                 subtraction_error_ = 0.0;

    NeighborListStats stats_;
};

}  // namespace psiqmd::pimd
