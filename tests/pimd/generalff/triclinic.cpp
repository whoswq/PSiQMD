// Independent finite lattice sums for nearest images, the cutoff bound
// and the four-lane half list in a sequence of changing cells.
#include <algorithm>
#include <cmath>
#include <limits>
#include <random>
#include <set>

#include "../check.h"
#include "core/math/PeriodicCell.h"
#include "model/support/neighbor_list.h"

namespace {
using namespace psiqmd::pimd;

Real square(const Vector3& x) { return x[0] * x[0] + x[1] * x[1] + x[2] * x[2]; }

// All tests below have known, bounded shifts. Search the original lattice
// directly, including both signs of every index and without basis reduction.
Vector3 enumerate(const Matrix3& h, const Vector3& raw, int extent, bool shortest = false) {
    Real    best = std::numeric_limits<Real>::infinity();
    Vector3 result{};
    for (int i = -extent; i <= extent; ++i) {
        for (int j = -extent; j <= extent; ++j) {
            for (int k = -extent; k <= extent; ++k) {
                if (shortest && i == 0 && j == 0 && k == 0) { continue; }
                Vector3 d{};
                for (int a = 0; a < 3; ++a) { d[a] = raw[a] - (h[3 * a] * i + h[3 * a + 1] * j + h[3 * a + 2] * k); }
                if (square(d) < best) {
                    best   = square(d);
                    result = d;
                }
            }
        }
    }
    return result;
}

void check_images() {
    // An unreduced upper cell, a fully rotated cell and a shear with a short
    // a-b combination. For |raw|_infinity <= 7 each nearest index is in [-8,8].
    const Matrix3 cells[] = {
        {4, 3.8,  -2.1, 0,   3.9, 1.3,  0,  0, 5   },
        {1, -4,   1,    3.5, 1.5, 1,    -1, 0, 4.25},
        {6, 5.75, .5,   0,   2.5, -.25, 0,  0, 3.5 }
    };
    std::mt19937                         random(4819);
    std::uniform_real_distribution<Real> sample(-7, 7);
    for (const auto& h : cells) {
        PeriodicCell cell(h);
        const auto   shortest = enumerate(h, {}, 8, true);
        check(std::abs(cell.shortest_vector() - std::sqrt(square(shortest))) < 1e-13, "shortest lattice vector");
        for (int trial = 0; trial < 256; ++trial) {
            const Vector3 raw{sample(random), sample(random), sample(random)};
            const auto    expected = enumerate(h, raw, 8);
            const auto    actual   = cell.displacement(raw);
            for (int d = 0; d < 3; ++d) { check(std::abs(actual[d] - expected[d]) < 1e-12, "triclinic nearest image"); }
        }
    }

    // Both fractional components are 0.49, yet subtracting b is shorter.
    const Matrix3 h{4, 3, 0, 0, 2, 0, 0, 0, 5};
    const auto    folded = PeriodicCell(h).displacement({3.43, .98, 0});
    check(std::abs(folded[0] - .43) < 1e-14 && std::abs(folded[1] + 1.02) < 1e-14, "fractional rounding trap");

    // The nearest index can be many input cells from a rounded guess.
    const PeriodicCell extreme({7, 126.25, 1, 0, 6, .1, 0, 0, 8});
    check(std::abs(extreme.shortest_vector() - std::hypot(.25, 6.)) < 1e-13, "large shear shortest vector");
    const auto shifted = extreme.displacement({7 * 51 - 126.25 * 5 + .125, -30.5, .25});
    check(shifted == Vector3{.125, -.5, .25}, "multiple images in unreduced cell");

    // At equal distances resolve the shift in the input basis.
    const PeriodicCell tie({6, 2, 0, 0, 8, 0, 0, 0, 9});
    check(tie.displacement({-3, 0, 0}) == Vector3{3, 0, 0}, "triclinic image tie");
    reject("positive finite volume", [] { PeriodicCell invalid({1, 2, 3, 0, 0, 1, 0, 0, 1}); });
    reject("positive finite volume", [] { PeriodicCell invalid({-1, 0, 0, 0, 1, 0, 0, 0, 1}); });
    reject("nonfinite", [&] { tie.displacement({0, std::numeric_limits<Real>::quiet_NaN(), 0}); });
}

void compare_pairs(const NeighborList& list, const Array& x, const Matrix3& h, bool reused = false) {
    std::set<std::pair<int, int>> pairs;
    int                           last  = -1;
    const int*                    order = list.cluster_site();
    for (const auto& tile : list.cluster_pairs) {
        check(tile.i_cluster >= last && tile.j_cluster >= tile.i_cluster, "neighbor order");
        last = tile.i_cluster;
        for (int lane = 0; lane < 16; ++lane) {
            if (!(tile.lane_mask & (1u << lane))) { continue; }
            const int a = order[4 * tile.i_cluster + lane / 4];
            const int b = order[4 * tile.j_cluster + lane % 4];
            check(a >= 0 && b >= 0 && a != b, "invalid neighbor lane");
            check(pairs.insert(std::minmax(a, b)).second, "duplicate neighbor pair");
        }
    }

    // Reused tiles must contain every active pair. Extra buffered pairs are harmless.
    const Real radius = list.cutoff() + (reused ? 0 : list.skin());
    for (int i = 0; i < list.n_site(); ++i) {
        for (int j = i + 1; j < list.n_site(); ++j) {
            Vector3 d{};
            for (int k = 0; k < 3; ++k) { d[k] = x[3 * i + k] - x[3 * j + k]; }
            const bool expected = square(enumerate(h, d, 3)) < radius * radius;
            if (expected || !reused) { check((pairs.count({i, j}) == 1) == expected, "missed or spurious pair"); }
        }
    }
}

void check_grid() {
    constexpr int                        n = 113;
    const Matrix3                        original{21, 4, -1, 1, 18, 2, 0, -1, 20};
    std::mt19937                         random(78473);
    std::uniform_real_distribution<Real> sample(0, 1);
    Array                                x(3 * n);
    for (int i = 0; i < n; ++i) {
        const Real fractional[] = {sample(random), sample(random), sample(random)};
        for (int k = 0; k < 3; ++k) {
            for (int a = 0; a < 3; ++a) { x[3 * i + k] += original[3 * k + a] * fractional[a]; }
        }
    }
    // Span a periodic face. A later shear moves the pair out of range.
    for (int k = 0; k < 3; ++k) { x[3 + k] = x[k] + original[3 * k + 1] + .04; }

    const PeriodicCell cell(original);
    NeighborList       list;
    check(list.update_if_needed(x, cell, 2, .3), "first triclinic build");
    check(list.stats().spatial_cell_count <= n && list.stats().grid_cell_lookups <= 27 * n &&
              list.stats().candidate_pair_count < n * (n - 1) / 2,
          "sparse triclinic grid");
    compare_pairs(list, x, original);
    x[0] += .05;
    check(!list.update_if_needed(x, cell, 2, .3), "triclinic skin reuse");
    check(list.update_if_needed(x, cell, 2, .3, true), "triclinic current-position ordering");
    check(!list.update_if_needed(x, cell, 2, .3, true), "reuse identical coordinates");
    x[0] += .3;
    check(list.update_if_needed(x, cell, 2, .3), "triclinic skin exhausted");
    compare_pairs(list, x, original);

    auto sheared = original;
    sheared[1]   = 7;
    check(list.update_if_needed(x, PeriodicCell(sheared), 2, .3), "changed cell without site motion");
    compare_pairs(list, x, sheared);

    // One- and two-bin axes must visit adjacent cells only once.
    check(list.update_if_needed(x, cell, 7.9, .3), "small grid");
    compare_pairs(list, x, original);

    const Matrix3 diagonal{21, 0, 0, 0, 18, 0, 0, 0, 20};
    check(list.update_if_needed(x, PeriodicCell(diagonal), 2, .3), "return to orthorhombic path");
    compare_pairs(list, x, diagonal);
    check(list.update_if_needed(x, cell, 2, .3), "return to triclinic path");
    compare_pairs(list, x, original);

    auto deformed = original;
    for (int step = 0; step < 4; ++step) {
        deformed[1] += .003;
        deformed[6] -= .002;
        x[3] += .004;
        check(!list.update_if_needed(x, PeriodicCell(deformed), 2, .3, false, true), "small triclinic change");
        compare_pairs(list, x, deformed, true);
    }
    check(list.update_if_needed(x, PeriodicCell(deformed), 2, .3), "fixed-cell reuse policy");
}

void check_deformation() {
    // Neither motion nor shear alone can close the initial gap of .55.
    // Distances to image (0,1,0) are 2.55, 2.15, then 1.95.
    NeighborList list;
    Matrix3      h{10, 1, 0, 0, 10, 0, 0, 0, 10};
    Array        x{0, 0, 0, 3.55, 10, 0};
    const auto update = [&](Real skin) { return list.update_if_needed(x, PeriodicCell(h), 2, skin, false, true); };
    check(update(.5) && list.cluster_pairs.empty(), "pair outside build radius");
    x[0] += .125;
    x[3] -= .125;
    h[1] += .15;
    check(!update(.5), "small combined displacement and shear");
    h[1] += .20;
    check(update(.5) && !list.cluster_pairs.empty(), "accumulated motion and shear missed a pair");
    check(update(0) && !update(0), "identical zero-skin triclinic frame");
    h[1] += .0001;
    check(update(0), "zero-skin shear with fixed coordinates");

    // Image (-18,1,0) moves by .54 when only h00 changes by .03.
    h = {7, 126.25, 1, 0, 6, .1, 0, 0, 8};
    x = {0, 0, 0, 2.65, 6, 0};
    check(update(.3) && list.cluster_pairs.empty(), "unreduced cell at distance 2.4");
    h[0] = 6.97;
    check(update(.3) && !list.cluster_pairs.empty(), "multiple-image contraction missed a pair at 1.86");
}

}  // namespace

int main() {
    check_images();
    check_grid();
    check_deformation();
}
