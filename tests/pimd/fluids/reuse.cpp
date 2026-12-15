// Orthorhombic Verlet reuse under simultaneous box and particle motion.
#include "../check.h"
#include "model/support/cluster_pair_kernel.h"

namespace {
using namespace psiqmd::pimd;

PeriodicCell box(Real length) { return PeriodicCell({length, 0, 0, 0, 11, 0, 0, 0, 12}); }

bool update(NeighborList& list, const Array& x, Real length, Real skin = .5) {
    return list.update_if_needed(x, box(length), 2, skin, false, true);
}

void contraction_and_motion() {
    // Pair distance across the boundary goes from 2.55 (outside the
    // buffered list) to 1.95. Neither motion alone consumes the skin.
    NeighborList list;
    Array        x{0, 0, 0, 7.45, 0, 0};
    check(update(list, x, 10) && list.cluster_pairs.empty(), "initial separation");
    x[0] = -.125;
    x[3] += .125;
    check(!update(list, x, 9.85), "small displacement and box change");
    check(update(list, x, 9.65) && list.cluster_pairs.size() == 1, "cumulative approach missed a pair");

    x[0] += 9.6;
    check(!update(list, x, 9.6), "periodic translation in the current box");
    list.invalidate();
    check(update(list, x, 9.6), "explicit cache reset");
    check(list.update_if_needed(x, box(9.59), 2, .5), "fixed-box policy must still rebuild");
}

void dilation() {
    NeighborList list;
    Array        x{1., 0, 0, 8.4, 0, 0};
    check(update(list, x, 10) && list.cluster_pairs.empty(), "dilation reference");
    // The box shrinks by more than the skin. The pair loses only 8% of
    // its separation, so a purely affine change can reuse the empty list.
    x = {.92, 0, 0, 7.728, 0, 0};
    check(!update(list, x, 9.2), "unnecessary rebuild for affine contraction");
    // Additional relative motion crosses the cutoff and must rebuild.
    x[3] += .42;
    check(update(list, x, 9.2) && list.cluster_pairs.size() == 1, "missed nonaffine motion");
    x = {.7, 0, 0, 5.88, 0, 0};
    check(update(list, x, 7.), "exhausted affine skin");
}

void multiple_images() {
    // The nearest image is three periods away. Shortening the box by
    // 0.24 decreases the distance from 2.6 to 1.88, not by 0.24.
    for (int shift : {0, 2}) {
        NeighborList list;
        Array        x{0, 0, 0, 27.4, 0, 0};
        check(update(list, x, 10) && list.cluster_pairs.empty(), "initial multi-cell distance");
        x[3] -= shift * 9.76;
        check(update(list, x, 9.76) && list.cluster_pairs.size() == 1, "multi-cell contraction missed a pair");
        check(list.adjacent_images_only() == (shift == 2), "image bound must follow current positions");
    }
}

void compact_rows() {
    using namespace cluster_rows;
    check(cacheable(65536 / kWidth, 1) && !cacheable(65536 / kWidth + 1, 1), "lane index overflow");
    check(!cacheable(1, 50000), "expanded row budget");
    // A dense list with more than one segment per center and a partial final cluster.
    NeighborList list;
    Array        x(3 * (Row::size + 7), 0);
    for (std::size_t i = 0; i < x.size(); i += 3) { x[i] = .001 * i; }
    check(update(list, x, 10.), "initial dense list");
    CachedRows rows;
    cache_rows(list, rows);
    std::size_t offset = 0;
    expand(list, [&](int center, int count, const int* indices) {
        check(offset + 2 + count <= rows.size(), "missing cached row");
        check(rows[offset] == center && rows[offset + 1] == count, "cached row header");
        check(std::equal(indices, indices + count, rows.data() + offset + 2), "cached neighbor ordering");
        offset += 2 + count;
    });
    check(offset == rows.size() && offset > 0, "cached row size");
}

void fixed_positions() {
    NeighborList list;
    const Array  x{0, 0, 0, 7.9, 0, 0};
    check(update(list, x, 10, 0) && list.cluster_pairs.empty(), "initial zero-skin distance");
    check(!update(list, x, 10, 0), "identical zero-skin frame");
    check(update(list, x, 9.8, 0) && list.cluster_pairs.size() == 1, "zero-skin cell contraction");

    // A skew cell must never enter the orthorhombic reuse path.
    const PeriodicCell tilted({9.8, .001, 0, 0, 11, 0, 0, 0, 12});
    check(list.update_if_needed(x, tilted, 2, 0, false, true), "first shear");
    check(update(list, x, 9.8, 0), "return to orthorhombic cell");
}
}  // namespace

int main() {
    contraction_and_motion();
    dilation();
    multiple_images();
    fixed_positions();
    compact_rows();
}
