#include "LennardJonesGemd.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "LennardJonesModel.h"
#include "model/support/cluster_pair_rows.h"

namespace psiqmd::pimd {

LennardJonesGemd::LennardJonesGemd(const GemdParameters& params) : params_(params), tail_coefficient_(0) {
    for (Real value : {params.epsilon, params.sigma, params.soft_cutoff, params.r_cutoff, params.ghost_cutoff,
                       params.xi_barrier_height, params.xi_barrier_steepness, params.xi_wall_k}) {
        if (!(value >= 0 && std::isfinite(value))) { throw std::invalid_argument("invalid GEMD parameter"); }
    }
    if (!(params.epsilon > 0 && params.sigma > 0 && params.soft_cutoff > 0 && params.soft_cutoff < params.r_cutoff &&
          params.ghost_cutoff <= params.r_cutoff && std::isfinite(params.r_cutoff * params.r_cutoff) &&
          std::isfinite(params.sigma * params.sigma) && params.sigma * params.sigma > 0)) {
        throw std::invalid_argument("invalid GEMD well depth, length or cutoff");
    }
    if (params.tail_correction) {
        tail_coefficient_ = pair::switched_tail(1, params.epsilon, params.sigma, params.soft_cutoff, params.r_cutoff);
        if (!std::isfinite(tail_coefficient_)) { throw std::invalid_argument("nonfinite GEMD tail"); }
    }
}

const GemdResult& LennardJonesGemd::evaluate(ConstView position, ConstView xi, const Matrix3& box1,
                                             const Matrix3& box2) {
    if (xi.empty() || position.size() != checked_product(xi.size(), 3)) {
        throw std::invalid_argument("GEMD requires one Xi per Cartesian triple");
    }
    if (xi.size() > std::numeric_limits<int>::max() / NeighborList::kClusterSize) {
        throw std::invalid_argument("GEMD particle count exceeds neighbor index range");
    }
    const PeriodicCell first(box1);
    const PeriodicCell second(box2);
    if (std::min(first.shortest_vector(), second.shortest_vector()) <= 2 * params_.r_cutoff) {
        throw std::invalid_argument("each GEMD shortest lattice vector must exceed twice r_cutoff");
    }

    result_.energy = 0;
    result_.gradient.assign(position.size(), 0);
    result_.xi_gradient.assign(xi.size(), 0);
    result_.virial = {};

    const Real height = params_.xi_barrier_height;
    const Real slope  = params_.xi_barrier_steepness;
    for (std::size_t i = 0; i < xi.size(); ++i) {
        const Real x = xi[i];
        if (!std::isfinite(x)) { throw std::invalid_argument("nonfinite GEMD Xi"); }
        if (x < 0 || x > 1) {
            const Real delta = x < 0 ? x : x - 1;
            result_.energy += .5 * params_.xi_wall_k * delta * delta;
            result_.xi_gradient[i] = params_.xi_wall_k * delta;
        } else if (height > 0 && slope > 0) {
            const Real l = std::tanh(slope * x);
            const Real r = std::tanh(slope * (1 - x));
            result_.energy += height * (l + r - 1);
            result_.xi_gradient[i] = height * slope * (r * r - l * l);
        }
    }
    accumulate(0, position, xi, first);
    accumulate(1, position, xi, second);
    if (!std::isfinite(result_.energy)) { throw std::domain_error("nonfinite GEMD energy"); }
    for (ConstView field : {ConstView(result_.gradient), ConstView(result_.xi_gradient), ConstView(result_.virial[0]),
                            ConstView(result_.virial[1])}) {
        for (Real value : field) {
            if (!std::isfinite(value)) { throw std::domain_error("nonfinite GEMD derivative"); }
        }
    }
    return result_;
}

void LennardJonesGemd::accumulate(int index, ConstView position, ConstView xi, const PeriodicCell& box) {
    const Real sign   = index == 0 ? 1 : -1;
    const auto weight = [xi, index](int i) { return index == 0 ? xi[i] : 1 - xi[i]; };
    const Real cutoff = params_.r_cutoff;
    const Real start  = params_.soft_cutoff;
    // Match the original finite floor when a disabled ghost cutoff meets r=0.
    const Real ghost = std::max(1.e-12, params_.ghost_cutoff);
    auto&      list  = lists_[index];
    list.update_if_needed(position, box, cutoff, 0.05 * cutoff, false, true);
    const bool adjacent = box.orthorhombic() && list.adjacent_images_only();
    auto&      virial = result_.virial[index];
    const int* site   = list.cluster_site();

    // Traverse both lists separately. A pair with zero weight can still carry
    // an Xi derivative at a transfer endpoint.
    for (const auto& tile : list.cluster_pairs) {
        for (int row = 0; row < cluster_rows::kWidth; ++row) {
            int       neighbors[cluster_rows::kWidth];
            const int count = cluster_rows::append_neighbors(neighbors, tile.j_cluster, tile.lane_mask, row);
            const int i     = site[tile.i_cluster * cluster_rows::kWidth + row];
            for (int k = 0; k < count; ++k) {
                const int j = site[neighbors[k]];
                Vector3   d{};
                for (int a = 0; a < 3; ++a) { d[a] = position[3 * i + a] - position[3 * j + a]; }
                if (adjacent) {
                    for (int a = 0; a < 3; ++a) {
                        d[a] = cluster_rows::minimum_image<true>(d[a], box.matrix()[4 * a]);
                    }
                } else {
                    d = box.displacement(d);
                }
                const Real square = vector3::squared_norm(d);
                if (square >= cutoff * cutoff) { continue; }
                const Real effective = std::max(square, ghost * ghost);
                const auto pair = pair::switched_lj(effective, params_.epsilon, params_.sigma * params_.sigma, start,
                                                    start * start, cutoff - start);
                const Real wij  = weight(i) * weight(j);
                result_.energy += wij * pair.energy;
                result_.xi_gradient[i] += sign * weight(j) * pair.energy;
                result_.xi_gradient[j] += sign * weight(i) * pair.energy;
                if (square < ghost * ghost) { continue; }
                for (int a = 0; a < 3; ++a) {
                    const Real g = wij * pair.gradient_over_r * d[a];
                    result_.gradient[3 * i + a] += g;
                    result_.gradient[3 * j + a] -= g;
                    for (int b = 0; b < 3; ++b) { virial[3 * a + b] += g * d[b]; }
                }
            }
        }
    }

    if (tail_coefficient_ != 0) {
        Real n = 0;
        for (int i = 0; i < list.n_site(); ++i) { n += weight(i); }
        const Real per_site = tail_coefficient_ * n / box.volume();
        const Real energy   = per_site * n;
        result_.energy += energy;
        for (Real& value : result_.xi_gradient) { value += sign * 2 * per_site; }
        for (int d : {0, 4, 8}) { virial[d] -= energy; }
    }
}

}  // namespace psiqmd::pimd
