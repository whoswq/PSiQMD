#include "neighbor_list.h"

namespace psiqmd::pimd {

bool NeighborList::update_if_needed(ConstView positions, const PeriodicCell& cell, Real cutoff, Real skin,
                                    bool reorder_after_motion, bool allow_box_change) {
    if (positions.size() % 3 || positions.size() / 3 > std::numeric_limits<int>::max() / kClusterSize) {
        throw std::invalid_argument("invalid periodic neighbor-list coordinate count");
    }
    const int   n     = static_cast<int>(positions.size() / 3);
    const auto  coord = [positions](int i, int d) { return positions[3 * i + d]; };
    const auto& h     = cell.matrix();
    if (reorder_after_motion && valid_ && n == n_site_ && n != 0 &&
        std::memcmp(positions.data(), last_pos_.data(), positions.size_bytes()) != 0) {
        valid_ = false;
    }
    if (cell.orthorhombic()) {
        return update_orthorhombic(n, coord, {h[0], h[4], h[8]}, {1 / h[0], 1 / h[4], 1 / h[8]}, cutoff, skin,
                                   allow_box_change);
    }
    if (!(cutoff > 0 && skin >= 0 && std::isfinite((cutoff + skin) * (cutoff + skin)))) {
        throw std::invalid_argument("invalid triclinic neighbor-list radius");
    }
    Vector3 spans{};
    if (!coordinates_have_finite_differences(n, coord, nullptr, &spans)) {
        throw std::invalid_argument("nonfinite triclinic coordinate difference");
    }
    const Real current_error = coordinate_subtraction_error(spans);

    ++stats_.check_count;
    if (valid_ && triclinic_ && n_site_ == n && cutoff_ == cutoff && skin_ == skin &&
        (allow_box_change || triclinic_cell_ == h) && !needs_triclinic_rebuild(positions, cell, spans, current_error)) {
        return false;
    }

    begin_build(n, coord, cutoff, skin);
    triclinic_            = true;
    triclinic_cell_       = h;
    build_spans_          = spans;
    adjacent_images_only_ = false;
    subtraction_error_    = current_error;
    if (n != 0) { build_triclinic_grid(cell); }
    stats_.cluster_pair_count = cluster_pairs.size();
    ++stats_.rebuild_count;
    valid_ = true;
    return true;
}

bool NeighborList::needs_triclinic_rebuild(ConstView positions, const PeriodicCell& cell, const Vector3& spans,
                                           Real current_error) const {
    const auto& h          = cell.matrix();
    Real        box_motion = 0;
    if (h != triclinic_cell_) {
        // For any current pair within cutoff, h n = x_i - x_j - d. Bound the
        // same image n at the last build, even if its nearest image differed.
        if (skin_ == 0) { return true; }
        Real span = 0;
        for (int i = 0; i < 3; ++i) { span = std::max({span, spans[i], build_spans_[i]}); }
        Real change = 0;
        Real size   = 0;
        for (int i = 0; i < 9; ++i) {
            change += std::abs(h[i] - triclinic_cell_[i]);
            size += std::abs(h[i]) + std::abs(triclinic_cell_[i]);
        }
        const Real inverse = cell.inverse_norm_bound();
        // Cover cancellation in both image residuals and inflate the index
        // bound for rounding in the current residual. Rebuild if ill-conditioned.
        const Real margin = 256 * std::numeric_limits<Real>::epsilon() * (1 + size * inverse);
        if (!(margin < .5)) { return true; }
        const Real extent = (span + cutoff_ + skin_) / (1 - margin);
        box_motion        = round_up((change * inverse + margin) * extent);
        if (!(box_motion < skin_)) { return true; }
    } else if (positions.empty() || std::memcmp(positions.data(), last_pos_.data(), positions.size_bytes()) == 0) {
        return false;
    }
    // Both endpoints can move in addition to the image translation.
    Real maximum = 0;
    for (int i = 0; i < n_site_; ++i) {
        Real motion = 0;
        for (int d = 0; d < 3; ++d) {
            motion = round_up(motion + std::abs(positions[3 * i + d] - last_pos_[3 * i + d]));
        }
        maximum = std::max(maximum, motion);
    }
    return exhausts_skin(round_up(box_motion + 2 * (maximum + distance_roundoff(maximum))), current_error);
}

void NeighborList::build_triclinic_grid(const PeriodicCell& cell) {
    // A common origin avoids large absolute coordinates. Include the two
    // origin subtractions and pair subtraction in the broad-phase margin.
    const Real radius = cutoff_ + skin_;
    const Real search = round_up(radius + distance_roundoff(radius) + 3 * subtraction_error_);
    const auto shape  = cell.grid_shape(search, n_site_);
    bin_sites_.resize(n_site_);
    for (int i = 0; i < n_site_; ++i) {
        Vector3 x{};
        for (int d = 0; d < 3; ++d) { x[d] = last_pos_[3 * i + d] - last_pos_[d]; }
        bin_sites_[i] = {cell.grid_cell(x, shape), i};
    }

    // Only occupied bins need storage. Sort by integer index and then by
    // original site ID for deterministic cluster and interaction ordering.
    std::sort(bin_sites_.begin(), bin_sites_.end());
    bins_.clear();
    for (int begin = 0; begin < n_site_;) {
        const auto& index = bin_sites_[begin].first;
        int         end   = begin + 1;
        while (end < n_site_ && bin_sites_[end].first == index) { ++end; }
        const int first = n_cluster_;
        for (int pos = begin; pos < end; pos += kClusterSize) {
            for (int lane = 0; lane < kClusterSize; ++lane) {
                cluster_to_site_.push_back(pos + lane < end ? bin_sites_[pos + lane].second : -1);
            }
            ++n_cluster_;
        }
        bins_.push_back({index, first, n_cluster_});
        begin = end;
    }
    stats_.spatial_cell_count = bins_.size();

    // A one- or two-bin periodic axis has fewer than three distinct
    // neighbors. Visit each exactly once and keep only the half list.
    const auto before = [](const BinRange& bin, const PeriodicCell::Bin& key) { return bin.index < key; };
    for (const auto& bin : bins_) {
        candidate_cells_.clear();
        for (int x = 0; x < std::min(3, shape[0]); ++x) {
            for (int y = 0; y < std::min(3, shape[1]); ++y) {
                for (int z = 0; z < std::min(3, shape[2]); ++z) {
                    const PeriodicCell::Bin index{positive_mod(bin.index[0] + x - 1, shape[0]),
                                                  positive_mod(bin.index[1] + y - 1, shape[1]),
                                                  positive_mod(bin.index[2] + z - 1, shape[2])};
                    if (index < bin.index) { continue; }
                    ++stats_.grid_cell_lookups;
                    const auto other = std::lower_bound(bins_.begin(), bins_.end(), index, before);
                    if (other != bins_.end() && other->index == index) {
                        candidate_cells_.push_back(static_cast<int>(other - bins_.begin()));
                    }
                }
            }
        }
        // GeneralFF's exclusion masks and row offsets require a contiguous
        // run of tiles for each i cluster across all neighboring bins.
        for (int ic = bin.begin; ic < bin.end; ++ic) {
            for (int j : candidate_cells_) {
                for (int jc = std::max(ic, bins_[j].begin); jc < bins_[j].end; ++jc) {
                    const auto mask = triclinic_lane_mask(ic, jc, cell, radius * radius);
                    if (mask) { cluster_pairs.push_back({ic, jc, mask}); }
                }
            }
        }
    }
}

std::uint32_t NeighborList::triclinic_lane_mask(int ic, int jc, const PeriodicCell& cell, Real radius2) {
    std::uint32_t mask = 0;
    for (int i = 0; i < kClusterSize; ++i) {
        const int a = cluster_to_site_[kClusterSize * ic + i];
        if (a < 0) { break; }
        for (int j = ic == jc ? i + 1 : 0; j < kClusterSize; ++j) {
            const int b = cluster_to_site_[kClusterSize * jc + j];
            if (b < 0) { break; }
            ++stats_.candidate_pair_count;
            Vector3 raw{};
            for (int d = 0; d < 3; ++d) { raw[d] = last_pos_[3 * a + d] - last_pos_[3 * b + d]; }
            const auto dr = cell.displacement(raw);
            if (vector3::squared_norm(dr) < radius2) { mask |= 1u << (i * kClusterSize + j); }
        }
    }
    return mask;
}

}  // namespace psiqmd::pimd
