#include "model/generalff/GeneralFFModel.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "bonded_kernels.h"
#include "core/math/Vector3.h"
#include "core/math/constants.h"
#include "model/electrostatics/Grid.h"
#include "model/electrostatics/coulomb_pair.h"
#include "model/support/cluster_pair_rows.h"
#include "nonbonded_kernels.h"
#include "readers/amber_reader.h"
#include "readers/gromacs_reader.h"

namespace psiqmd::pimd {
namespace {
using input::Json;
constexpr Real coulomb = 1.0;  // Hartree atomic units

std::string input_path(const Json& section, const char* key) {
    auto path = input::name(section.at(key), key);
    if (path.find('\0') != std::string::npos) { throw std::invalid_argument(std::string("NUL in ") + key); }
    return path;
}

generalff::Topology read_topology(const Json& section) {
    const auto format = section.value("input_format", "amber");
    if (format == "amber" && !section.contains("input_top") && !section.contains("input_gro")) {
        return generalff::read_amber(input_path(section, "input_prmtop"), input_path(section, "input_inpcrd"));
    }
    if (format == "gromacs" && !section.contains("input_prmtop") && !section.contains("input_inpcrd")) {
        return generalff::read_gromacs(input_path(section, "input_top"), input_path(section, "input_gro"));
    }
    throw std::invalid_argument("generalff input_format must match amber or gromacs file keys");
}

int nonnegative(const Json& section, const char* key, int fallback) {
    if (!section.contains(key)) { return fallback; }
    const auto& entry = section.at(key);
    if (!entry.is_number_integer() || entry < 0) {
        throw std::invalid_argument(std::string(key) + " must be a nonnegative integer");
    }
    const auto value = entry.get<std::uint64_t>();
    if (value > std::numeric_limits<int>::max()) { throw std::invalid_argument(std::string(key) + " exceeds int"); }
    return static_cast<int>(value);
}

}  // namespace

GeneralFFModel::GeneralFFModel(const Json& section) {
    input::fields(
        section, "model",
        {"type", "input_format", "input_prmtop", "input_inpcrd", "input_top", "input_gro", "vacuum", "r_cutoff",
         "neighbor_skin", "dispersion_correction", "electrostatics_backend", "ewald_alpha", "ewald_kmax",
         "helpme_spline_order", "helpme_grid_a", "helpme_grid_b", "helpme_grid_c", "helpme_threads"});
    topology_ = read_topology(section);
    // Retain the original fixed-cell summation order. Only the metadata
    // copy is sorted, since pair membership defines the exclusion set.
    for (int i = 0; i < topology_.Natom; ++i) {
        for (int j : topology_.exclusions[i]) {
            if (i < j) { exclusion_pairs_.push_back({i, j}); }
        }
    }
    if (section.value("vacuum", false)) {
        topology_.has_box = false;
    } else if (section.contains("vacuum") && !topology_.has_box) {
        throw std::invalid_argument("vacuum=false requires a cell");
    }
    r_cutoff_ =
        input::quantity(section.value("r_cutoff", Json("10 angstrom")), "model.r_cutoff", units::Quantity::length);
    const auto skin           = section.value("neighbor_skin", Json("2 angstrom"));
    nb_skin_                  = skin == 0 ? 0 : input::quantity(skin, "model.neighbor_skin", units::Quantity::length);
    ewald_kmax_               = nonnegative(section, "ewald_kmax", 8);
    lj_dispersion_correction_ = section.value("dispersion_correction", true);
    const Real alpha          = input::number(section.value("ewald_alpha", Json(0)), "model.ewald_alpha");
    ewald_alpha_              = alpha == 0 ? 3.12341 / r_cutoff_ : alpha * units::au_2_ang;
    if (!(ewald_alpha_ > 0 && std::isfinite(ewald_alpha_ * ewald_alpha_) && std::isfinite(r_cutoff_ + nb_skin_))) {
        throw std::invalid_argument("invalid generalff screening or cutoff");
    }

    const auto backend = section.value("electrostatics_backend", "ewald");
    if (backend != "ewald" && backend != "pme") {
        throw std::invalid_argument("unsupported electrostatics_backend " + backend);
    }
    const auto cell = reference_cell();
    validate_cell(cell);
    parameters_ = section;
    parameters_.erase("ewald_alpha");
    parameters_["input_format"]           = section.value("input_format", "amber");
    parameters_["vacuum"]                 = !topology_.has_box;
    parameters_["electrostatics_backend"] = backend;
    parameters_["r_cutoff"]               = r_cutoff_;
    parameters_["neighbor_skin"]          = nb_skin_;
    parameters_["ewald_alpha_per_bohr"]   = ewald_alpha_;
    parameters_["ewald_kmax"]             = ewald_kmax_;
    parameters_["dispersion_correction"]  = lj_dispersion_correction_;
    if (backend == "pme") {
        if (cell.empty()) { throw std::invalid_argument("PME requires a periodic cell"); }
        const int order   = nonnegative(section, "helpme_spline_order", 5);
        const int threads = nonnegative(section, "helpme_threads", 1);
        if (order < 3 || order > std::numeric_limits<int>::max() / 2 ||
            ewald_kmax_ > (std::numeric_limits<int>::max() - 1 - order) / 2) {
            throw std::invalid_argument("PME requires helpme_spline_order >= 3 and a representable reciprocal range");
        }
        std::array<int, 3>    grid;
        constexpr const char* keys[] = {"helpme_grid_a", "helpme_grid_b", "helpme_grid_c"};
        for (int d = 0; d < 3; ++d) {
            const Real edge = std::hypot(cell[d], cell[3 + d], cell[6 + d]);
            grid[d]         = electrostatics::grid_size(nonnegative(section, keys[d], 0), edge, ewald_kmax_, order);
            parameters_[keys[d]] = grid[d];
        }
        parameters_["helpme_threads"]      = threads;
        parameters_["helpme_spline_order"] = order;
        const electrostatics::PmeConfig config{ewald_alpha_, coulomb, order, grid, ewald_kmax_, threads};
        pme_ = std::make_unique<electrostatics::PmeBackend>(config);
    } else if (topology_.has_box) {
        electrostatics::DirectEwald::mode_count(ewald_kmax_);
    }
    if (topology_.has_box) { prepare_pairs(); }
}

// A path string can refer to different topology contents in different runs.
// Record the effective force terms in atomic units only for multi-window analysis.
Json GeneralFFModel::ensemble_parameters() const {
    auto  data       = parameters_;
    auto& terms      = data["topology"];
    auto  exclusions = exclusion_pairs_;
    std::sort(exclusions.begin(), exclusions.end());
    terms["exclusions"] = exclusions;
    for (const auto& a : topology_.atoms) { terms["atoms"].push_back({a.lj_type, a.charge, a.mol_id}); }
    for (const auto& pair : topology_.lj.pairs) { terms["lj"].push_back({pair.C12, pair.C6}); }
    for (const auto& pair : topology_.lj.pairs14) { terms["lj14"].push_back({pair.C12, pair.C6}); }
    for (const auto& p : topology_.pairs14) { terms["pairs14"].push_back({p.i, p.j, p.scee, p.scnb}); }
    for (const auto& b : topology_.bonds) { terms["bonds"].push_back({b.i, b.j, b.k, b.r0}); }
    for (const auto& a : topology_.angles) {
        terms["angles"].push_back({a.i, a.j, a.k, a.k_theta, a.theta0, a.k_ub, a.r_ub0});
    }
    for (const auto& t : topology_.dihedrals) {
        terms["torsions"].push_back(
            {t.i, t.j, t.k, t.l, static_cast<int>(t.kind), t.k_n, t.delta_n, t.n_n, t.rb_C, t.k_harm, t.xi0});
    }
    return data;
}

Array GeneralFFModel::reference_cell() const {
    if (!topology_.has_box) { return {}; }
    return Array(topology_.box_tensor, topology_.box_tensor + 9);
}

System GeneralFFModel::default_system() const {
    System result{};
    result.dimension = 3;
    for (const auto& atom : topology_.atoms) {
        result.physical_mass.insert(result.physical_mass.end(), 3, atom.mass);
        result.atom_types.push_back(atom.name);
        result.atomic_numbers.push_back(atom.atomic_number);
    }
    for (const auto& bond : topology_.bonds) {
        result.bonds.push_back({static_cast<std::size_t>(bond.i), static_cast<std::size_t>(bond.j)});
    }
    return result;
}

void GeneralFFModel::validate_system(const System& system) const {
    system.validate();
    const auto expected = default_system();
    if (system.dimension != 3 || system.atom_types != expected.atom_types || system.bonds != expected.bonds) {
        throw std::invalid_argument("generalff requires the topology's atom order and bonds");
    }
}

void GeneralFFModel::validate_layout(const EvaluationLayout& layout) const {
    if (layout.dimension != 3 || layout.ndof != topology_.coords.size() || layout.has_cell != topology_.has_box) {
        throw std::invalid_argument("generalff layout must match the Cartesian topology and boundary conditions");
    }
}

void GeneralFFModel::validate_cell(ConstView cell) const { checked_cell(cell); }

std::optional<PeriodicCell> GeneralFFModel::checked_cell(ConstView cell) const {
    if (!topology_.has_box && cell.empty()) { return std::nullopt; }
    if (!topology_.has_box || cell.size() != 9) { throw std::invalid_argument("generalff cell mismatch"); }
    PeriodicCell geometry(matrix3::from_view(cell));
    if (geometry.shortest_vector() <= 2 * r_cutoff_) {
        throw std::invalid_argument("generalff shortest lattice vector must exceed twice r_cutoff");
    }
    return geometry;
}

void GeneralFFModel::prepare_pairs() {
    charges_.resize(topology_.Natom);
    for (int i = 0; i < topology_.Natom; ++i) { charges_[i] = topology_.atoms[i].charge; }
    erfc_table_.build(ewald_alpha_, r_cutoff_);
    // Keep the four erfc coefficients contiguous for SIMD gathers.
    // Differentiating that polynomial also supplies the screening force,
    // so the kernel can omit the four exp coefficients in each interval.
    const Real* src = erfc_table_.coeff();  // shared 8-coeff layout
    const int   n   = erfc_table_.n();
    erfc4_.resize(static_cast<std::size_t>(n) * 4u);
    for (int i = 0; i < n; ++i) {
        for (int c = 0; c < 4; ++c) {
            erfc4_[static_cast<std::size_t>(i) * 4u + c] = src[static_cast<std::size_t>(i) * 8u + c];
        }
    }
    // Full n_types x n_types LJ table for O(1) flat lookups in the hot kernel.
    ljf_nt_ = topology_.lj.n_types;
    lj_row_active_.assign(ljf_nt_, 0);
    ljf_c12_.assign(static_cast<std::size_t>(ljf_nt_) * ljf_nt_, 0.0);
    ljf_c6_.assign(static_cast<std::size_t>(ljf_nt_) * ljf_nt_, 0.0);
    for (int a = 0; a < ljf_nt_; ++a) {
        for (int b = 0; b < ljf_nt_; ++b) {
            const generalff::LJPairEntry& lj = topology_.lj.pair(a, b);
            // Cross-type overrides can be nonzero even for a zero diagonal.
            if (lj.C12 != 0 || lj.C6 != 0) { lj_row_active_[a] = 1; }
            ljf_c12_[static_cast<std::size_t>(a) * ljf_nt_ + b] = lj.C12;
            ljf_c6_[static_cast<std::size_t>(a) * ljf_nt_ + b]  = lj.C6;
        }
    }
    const Real rc  = r_cutoff_;
    const Real rc3 = rc * rc * rc;
    const Real rc9 = rc3 * rc3 * rc3;

    const int              ntypes = topology_.lj.n_types;
    std::vector<long long> count(static_cast<std::size_t>(ntypes), 0);
    for (const auto& a : topology_.atoms) { ++count[static_cast<std::size_t>(a.lj_type)]; }

    // E_tail = (2pi/V) sum_{a,b} N_a N_b
    //          [C12_ab/(9 rc^9) - C6_ab/(3 rc^3)].
    // The public virial contract is the derivative of the reported energy.
    // At fixed absolute cutoff, dE_tail/d epsilon_aa = -E_tail, hence the
    // conventional W=-D accumulated before the adapter sign flip receives
    // +E_tail on each diagonal.
    Real sumE = 0.0;
    for (int ta = 0; ta < ntypes; ++ta) {
        for (int tb = 0; tb < ntypes; ++tb) {
            const generalff::LJPairEntry& lj = topology_.lj.pair(ta, tb);
            const Real                    nn = static_cast<Real>(count[ta]) * static_cast<Real>(count[tb]);
            sumE += nn * (lj.C12 / (9.0 * rc9) - lj.C6 / (3.0 * rc3));
        }
    }

    tail_coefficient_ = 2 * units::pi * sumE;
}

namespace {
constexpr int kWidth = NeighborList::kClusterSize;
static_assert(kWidth * kWidth == 16, "A GeneralFF tile occupies one 16-bit mask");

using cluster_rows::minimum_image;

// Keep one bounded segment of an i row in L1. At four sites per tile this
// workspace is 12 KiB, independent of the box and the length of the row.
struct alignas(64) RealSpaceBlock {
    static constexpr int kTiles = 64;
    static constexpr int kSize  = kTiles * kWidth;
    int                  neighbors[kSize];
    int                  lane[kSize];
    Real                 dx[kSize];  // Pair displacements in bohr, indexed by original lane
    Real                 dy[kSize];
    Real                 dz[kSize];
    Real                 r2[kSize];           // Squared distances in bohr^2, indexed by active pair
    Real                 force_scale[kSize];  // Force divided by displacement, hartree/bohr^2

    // Compact the distances and j indices in place. The saved lane refers
    // to the original displacement, so no second image calculation is needed.
    template <bool Derivatives, bool Adjacent, bool Triclinic>
    int select(int count, int pi, const Real* x, const Real* y, const Real* z, const PeriodicCell& cell, Real cutoff2) {
        const Real xi        = x[pi];
        const Real yi        = y[pi];
        const Real zi        = z[pi];
        const auto distance2 = [&](int k) {
            const int pj = neighbors[k];
            Vector3   d{xi - x[pj], yi - y[pj], zi - z[pj]};
            if constexpr (Triclinic) {
                d = cell.displacement(d);
            } else {
                const auto& h = cell.matrix();
                d[0]          = minimum_image<Adjacent>(d[0], h[0]);
                d[1]          = minimum_image<Adjacent>(d[1], h[4]);
                d[2]          = minimum_image<Adjacent>(d[2], h[8]);
            }
            if constexpr (Derivatives) {
                dx[k] = d[0];
                dy[k] = d[1];
                dz[k] = d[2];
            }
            return vector3::squared_norm(d);
        };
        // Short rows have too little work to amortize a separate SIMD pass.
        int active = 0;
        if (Triclinic || count < 2 * kWidth) {
            for (int k = 0; k < count; ++k) {
                const Real raw = distance2(k);
                if (raw < cutoff2) {
                    if constexpr (Derivatives) { lane[active] = k; }
                    neighbors[active] = neighbors[k];
                    r2[active++]      = raw;
                }
            }
            return active;
        }
#pragma omp simd
        for (int k = 0; k < count; ++k) { r2[k] = distance2(k); }
        // active <= k, so writes cannot overwrite an unread candidate.
        for (int k = 0; k < count; ++k) {
            const Real raw = r2[k];
            if constexpr (Derivatives) { lane[active] = k; }
            neighbors[active] = neighbors[k];
            r2[active]        = raw;
            active += raw < cutoff2;
        }
        return active;
    }
};

// The screening function and its derivative use the same Hermite polynomial.
// Separate radial evaluation from force scatter so the SIMD loop carries just
// one reduction and can overlap the independent LJ and interpolation work.
template <bool Derivatives, bool HasLJ>
Real evaluate_radial(RealSpaceBlock& block, int count, Real qi, const Real* q, const int* types, const Real* c12,
                     const Real* c6, const Real* table, Real inv_h, int last_interval) {
    Real energy = 0.0;
#pragma omp simd reduction(+ : energy)
    for (int k = 0; k < count; ++k) {
        const int  pj         = block.neighbors[k];
        const Real r          = std::sqrt(block.r2[k]);
        const Real inv_r      = Real(1) / r;
        const Real inv2       = inv_r * inv_r;
        Real       repulsion  = 0;
        Real       attraction = 0;
        if constexpr (HasLJ) {
            const Real inv6 = inv2 * inv2 * inv2;
            repulsion       = c12[types[pj]] * (inv6 * inv6);
            attraction      = c6[types[pj]] * inv6;
        }

        const Real  u       = r * inv_h;
        const int   index   = std::min(static_cast<int>(u), last_interval);
        const Real  t       = u - static_cast<Real>(index);
        const Real* c       = table + 4 * index;
        const Real  erfc_ar = ((c[3] * t + c[2]) * t + c[1]) * t + c[0];
        const Real  dpoly   = (Real(3) * c[3] * t + Real(2) * c[2]) * t + c[1];
        const Real  qq      = qi * q[pj];
        const auto  coulomb = electrostatics::screened_samples(inv_r, qq, erfc_ar, inv_h * dpoly);
        energy += repulsion - attraction + coulomb.energy;
        if constexpr (Derivatives) {
            const Real lj_grad   = (Real(6) * attraction - Real(12) * repulsion) * inv2;
            block.force_scale[k] = -(lj_grad + coulomb.gradient_over_r);
        }
    }
    return energy;
}
}  // namespace

void GeneralFFModel::rebuild_cluster_exclusion_masks(NeighborCache& cache) {
    const int* sites    = cache.list.cluster_site();
    const int  clusters = cache.list.n_cluster();
    const int  lanes    = clusters * kWidth;
    cluster_position_.resize(topology_.Natom);
    cache.charges.resize(lanes);
    cache.types.resize(lanes);
    for (int pos = 0; pos < lanes; ++pos) {
        const int site = sites[pos];
        if (site < 0) { continue; }
        cluster_position_[site] = pos;
        cache.charges[pos]      = charges_[site];
        cache.types[pos]        = topology_.atoms[site].lj_type;
    }

    const auto& tiles = cache.list.cluster_pairs;
    excluded_.assign(clusters, {});
    const bool compact = clusters <= kCompactClusters;
    cache.candidates.resize(tiles.size());
    cache.offsets.resize(clusters + 1);
    std::size_t p = 0;
    for (int ic = 0; ic < clusters; ++ic) {
        cache.offsets[ic] = p;
        if (p == tiles.size() || tiles[p].i_cluster != ic) { continue; }

        // Visit each exclusion once for the entire group of j clusters.
        for (int i = 0; i < kWidth; ++i) {
            const int site = sites[ic * kWidth + i];
            if (site < 0) { continue; }
            for (int other : topology_.exclusions[site]) {
                const int pos      = cluster_position_[other];
                auto&     excluded = excluded_[pos / kWidth];
                if (excluded.i_cluster != ic) { excluded = {ic, 0}; }
                excluded.bits |= static_cast<std::uint16_t>(1u << (i * kWidth + pos % kWidth));
            }
        }
        do {
            const auto&    tile     = tiles[p];
            const auto&    excluded = excluded_[tile.j_cluster];
            const unsigned bits     = excluded.i_cluster == ic ? excluded.bits : 0u;
            cache.candidates[p]     = {static_cast<std::uint16_t>(tile.lane_mask & ~bits),
                                       static_cast<std::uint16_t>(compact ? tile.j_cluster : 0)};
            ++p;
        } while (p < tiles.size() && tiles[p].i_cluster == ic);
    }
    if (p != tiles.size()) { throw std::logic_error("GeneralFF requires tiles ordered by center cluster"); }
    cache.offsets[clusters] = p;
}

void GeneralFFModel::accumulate_real_space_periodic(const NeighborCache& cache, const Real* R, const PeriodicCell& cell,
                                                    Real ke, Real* dV, Real* vir, Real& energy) {
    cache.list.gather_cluster_xyz_stride3(R, cc_x_, cc_y_, cc_z_);
    const bool adjacent = cache.list.adjacent_images_only();
    if (!dV && !vir) {
        if (!cell.orthorhombic()) {
            evaluate_rows<false, false, true>(cache, cell, ke, nullptr, energy);
        } else if (adjacent) {
            evaluate_rows<false, true>(cache, cell, ke, nullptr, energy);
        } else {
            evaluate_rows<false, false>(cache, cell, ke, nullptr, energy);
        }
        return;
    }

    const int lanes = cache.list.n_cluster() * kWidth;
    cc_fx_.assign(lanes, 0.0);
    cc_fy_.assign(lanes, 0.0);
    cc_fz_.assign(lanes, 0.0);
    if (!cell.orthorhombic()) {
        evaluate_rows<true, false, true>(cache, cell, ke, vir, energy);
    } else if (adjacent) {
        evaluate_rows<true, true>(cache, cell, ke, vir, energy);
    } else {
        evaluate_rows<true, false>(cache, cell, ke, vir, energy);
    }

    // Convert cluster forces to gradients in the caller's site order.
    if (dV) {
        const int* sites = cache.list.cluster_site();
        for (int pos = 0; pos < lanes; ++pos) {
            const int site = sites[pos];
            if (site < 0) { continue; }
            dV[3 * site] -= cc_fx_[pos];
            dV[3 * site + 1] -= cc_fy_[pos];
            dV[3 * site + 2] -= cc_fz_[pos];
        }
    }
}

template <bool Derivatives, bool Adjacent, bool Triclinic>
void GeneralFFModel::evaluate_rows(const NeighborCache& cache, const PeriodicCell& cell, Real ke, Real* vir,
                                   Real& energy) {
    RealSpaceBlock block;
    const int      clusters      = cache.list.n_cluster();
    const bool     compact       = clusters <= kCompactClusters;
    const auto&    tiles         = cache.list.cluster_pairs;
    const Real     rc2           = r_cutoff_ * r_cutoff_;
    const Real     inv_h         = erfc_table_.inv_h();
    const int      last_interval = erfc_table_.n() - 1;
    const Real*    table         = erfc4_.data();
    const Real*    q             = cache.charges.data();
    const int*     types         = cache.types.data();
    Real* __restrict sx          = cc_fx_.data();
    Real* __restrict sy          = cc_fy_.data();
    Real* __restrict sz          = cc_fz_.data();
    Real total                   = 0.0;
    Real xx                      = 0.0;
    Real xy                      = 0.0;
    Real xz                      = 0.0;
    Real yy                      = 0.0;
    Real yz                      = 0.0;
    Real zz                      = 0.0;
    for (int ic = 0; ic < clusters; ++ic) {
        const auto stop = cache.offsets[ic + 1];
        for (auto begin = cache.offsets[ic]; begin < stop;) {
            const auto end = std::min(begin + RealSpaceBlock::kTiles, stop);
            for (int i = 0; i < kWidth; ++i) {
                int count = 0;
                for (auto p = begin; p < end; ++p) {
                    // Four free slots per tile cover the full-width LUT write.
                    const auto& tile = cache.candidates[p];
                    const int   jc   = compact ? tile.j_cluster : tiles[p].j_cluster;
                    count += cluster_rows::append_neighbors(block.neighbors + count, jc, tile.mask, i);
                }
                if (!count) {
                    continue;  // Padding or fully excluded.
                }
                const int pi     = ic * kWidth + i;
                const int active = block.select<Derivatives, Adjacent, Triclinic>(count, pi, cc_x_.data(), cc_y_.data(),
                                                                                  cc_z_.data(), cell, rc2);
                if (!active) { continue; }

                const int  type = types[pi];
                const Real qi   = ke * q[pi];
                if (lj_row_active_[type]) {
                    const auto offset = static_cast<std::size_t>(type) * ljf_nt_;
                    total += evaluate_radial<Derivatives, true>(block, active, qi, q, types, ljf_c12_.data() + offset,
                                                                ljf_c6_.data() + offset, table, inv_h, last_interval);
                } else {
                    total += evaluate_radial<Derivatives, false>(block, active, qi, q, types, nullptr, nullptr, table,
                                                                 inv_h, last_interval);
                }

                if constexpr (Derivatives) {
                    // Stable selection preserves unique j sites within a row.
                    // Rows remain serial because distinct i sites can share j.
                    Real tx  = 0.0;
                    Real ty  = 0.0;
                    Real tz  = 0.0;
                    Real vxx = 0.0;
                    Real vxy = 0.0;
                    Real vxz = 0.0;
                    Real vyy = 0.0;
                    Real vyz = 0.0;
                    Real vzz = 0.0;
#pragma omp simd reduction(+ : tx, ty, tz, vxx, vxy, vxz, vyy, vyz, vzz)
                    for (int k = 0; k < active; ++k) {
                        const int  pj   = block.neighbors[k];
                        const int  lane = block.lane[k];
                        const Real dx   = block.dx[lane];
                        const Real dy   = block.dy[lane];
                        const Real dz   = block.dz[lane];
                        const Real f    = block.force_scale[k];
                        const Real fx   = f * dx;
                        const Real fy   = f * dy;
                        const Real fz   = f * dz;
                        tx += fx;
                        ty += fy;
                        tz += fz;
                        sx[pj] -= fx;
                        sy[pj] -= fy;
                        sz[pj] -= fz;
                        vxx += dx * fx;
                        vxy += dx * fy;
                        vxz += dx * fz;
                        vyy += dy * fy;
                        vyz += dy * fz;
                        vzz += dz * fz;
                    }
                    sx[pi] += tx;
                    sy[pi] += ty;
                    sz[pi] += tz;
                    xx += vxx;
                    xy += vxy;
                    xz += vxz;
                    yy += vyy;
                    yz += vyz;
                    zz += vzz;
                }
            }
            begin = end;
        }
    }
    energy += total;
    // Only this central-force contribution is symmetric. Add it to the
    // existing bonded virial without symmetrizing the rest of the tensor.
    if (vir) {
        vir[0] += xx;
        vir[1] += xy;
        vir[2] += xz;
        vir[3] += xy;
        vir[4] += yy;
        vir[5] += yz;
        vir[6] += xz;
        vir[7] += yz;
        vir[8] += zz;
    }
}

void GeneralFFModel::evaluate(ConfigurationView configuration, ModelResult result) {
    validate_layout({configuration.position.size(), 3, !configuration.cell.empty(), {}});
    const auto geometry = checked_cell(configuration.cell);
    if (!result.hessian.empty() || !result.cell_derivative.empty() ||
        (!result.gradient.empty() && result.gradient.size() != configuration.position.size()) ||
        (!result.virial.empty() && result.virial.size() != 9)) {
        throw std::invalid_argument("generalff supports only energy, Cartesian gradient and affine virial");
    }
    const auto* R    = configuration.position.data();
    auto*       virp = result.virial.empty() ? nullptr : result.virial.data();
    auto*       dVp  = result.gradient.empty() ? nullptr : result.gradient.data();
    // Bonded terms accumulate their virial during gradient scattering.
    if (virp && !dVp) {
        gradient_scratch_.resize(configuration.position.size());
        dVp = gradient_scratch_.data();
    }
    if (dVp) { std::fill_n(dVp, configuration.position.size(), 0.0); }
    if (virp) { std::fill_n(virp, 9, 0.0); }
    // Bonded, excluded and scaled pairs all use the same instantaneous
    // lattice, even where the Verlet cutoff does not apply.
    const auto delta = [R, &geometry](int a, int b) {
        Vector3 d{};
        for (int k = 0; k < 3; ++k) { d[k] = R[3 * a + k] - R[3 * b + k]; }
        return geometry ? geometry->displacement(d) : d;
    };

    Real energy = 0.0;
    for (const auto& t : topology_.bonds) { generalff::bonded::accumulate_bond(t, energy, dVp, virp, delta); }
    for (const auto& t : topology_.angles) { generalff::bonded::accumulate_angle(t, energy, dVp, virp, delta); }
    for (const auto& t : topology_.dihedrals) { generalff::bonded::accumulate_dihedral(t, energy, dVp, virp, delta); }

    namespace nb      = generalff::nonbonded;
    const Real  ke    = coulomb;
    const auto& atoms = topology_.atoms;

    if (!geometry) {
        // Vacuum uses all pairs with unscreened Coulomb interactions.
        for (int i = 0; i < topology_.Natom; ++i) {
            for (int j = i + 1; j < topology_.Natom; ++j) {
                const auto d   = delta(i, j);
                const Real r2  = vector3::squared_norm(d);
                const Real r   = std::sqrt(r2);
                const Real qq  = ke * atoms[i].charge * atoms[j].charge;
                Real       E   = 0.0;
                Real       dor = 0.0;
                if (topology_.exclusions[i].count(j) > 0) {
                    electrostatics::coulomb_term(r, qq, 0.0, electrostatics::Coulomb::ExcludedCorrection, E, dor);
                } else {
                    const auto& lj = topology_.lj.pair(atoms[i].lj_type, atoms[j].lj_type);
                    nb::lj_term(r2, lj.C12, lj.C6, E, dor);
                    electrostatics::coulomb_term(r, qq, 0.0, electrostatics::Coulomb::Full, E, dor);
                }
                energy += E;
                nb::scatter_pair(i, j, d, dor, dVp, virp);
            }
        }
    } else {
        // Classical virial evaluations retain their history-independent order.
        // A path owns one list per bead and purpose, reset at each trajectory.
        const Real alpha = ewald_alpha_;
        const bool path  = configuration.cache_index != 0;
        auto&      cache = neighbors_[configuration.cache_index];
        if (cache.list.update_if_needed(configuration.position, *geometry, r_cutoff_, nb_skin_, !path && virp, path)) {
            try {
                rebuild_cluster_exclusion_masks(cache);
            } catch (...) {
                cache.list.invalidate();
                throw;
            }
        }
        accumulate_real_space_periodic(cache, R, *geometry, ke, dVp, virp, energy);

        // Exclusion correction (-erf q_i q_j / r), independent of the cutoff so
        // the reciprocal-space contribution of every excluded pair is cancelled.
        for (const auto& [i, j] : exclusion_pairs_) {
            const auto d   = delta(i, j);
            const Real r   = vector3::norm(d);
            const Real qq  = ke * atoms[i].charge * atoms[j].charge;
            Real       E   = 0.0;
            Real       dor = 0.0;
            electrostatics::coulomb_term(r, qq, alpha, electrostatics::Coulomb::ExcludedCorrection, E, dor);
            energy += E;
            nb::scatter_pair(i, j, d, dor, dVp, virp);
        }

        // Reciprocal-space + self energy: direct Ewald or helPME.
        namespace es             = electrostatics;
        const auto&         cell = geometry->matrix();
        const es::SitesView sites{R, charges_.data(), charges_.size()};
        const auto&         reciprocal =
            pme_ ? pme_->evaluate(sites, cell) : direct_ewald_.evaluate(sites, cell, {alpha, ewald_kmax_, ke});
        energy += reciprocal.energy();
        if (dVp) {
            for (int i = 0; i < 3 * topology_.Natom; ++i) { dVp[i] += reciprocal.gradient[i]; }
        }
        if (virp) {
            for (int i = 0; i < 9; ++i) { virp[i] += reciprocal.virial[i]; }
        }

        // At fixed cutoff U_tail is proportional to 1/V. Its contribution
        // to the force virial is +U_tail on each diagonal before sign conversion.
        if (lj_dispersion_correction_) {
            const Real tail = tail_coefficient_ / geometry->volume();
            energy += tail;
            if (virp) {
                for (int axis = 0; axis < 3; ++axis) { virp[4 * axis] += tail; }
            }
        }
    }
    // Scaled 1-4 pairs are identical for vacuum and periodic: scnb*LJ + scee/r.
    // In the periodic path the exclusion loop has already cancelled their
    // reciprocal-space contribution, leaving exactly the scee/r real-space term.
    for (const auto& p : topology_.pairs14) {
        const auto  d      = delta(p.i, p.j);
        const Real  r2     = vector3::squared_norm(d);
        const Real  r      = std::sqrt(r2);
        const auto& lj     = topology_.lj.pair14(atoms[p.i].lj_type, atoms[p.j].lj_type);
        const Real  qq     = ke * atoms[p.i].charge * atoms[p.j].charge;
        Real        E_lj   = 0.0;
        Real        dor_lj = 0.0;
        Real        E_c    = 0.0;
        Real        dor_c  = 0.0;
        nb::lj_term(r2, lj.C12, lj.C6, E_lj, dor_lj);
        electrostatics::coulomb_term(r, qq, 0.0, electrostatics::Coulomb::Full, E_c, dor_c);
        energy += p.scnb * E_lj + p.scee * E_c;
        nb::scatter_pair(p.i, p.j, d, p.scnb * dor_lj + p.scee * dor_c, dVp, virp);
    }

    // Convert W = sum r (x) F to the positive affine derivative -W once.
    for (auto& component : result.virial) { component = -component; }
    if (!std::isfinite(energy)) { throw std::domain_error("nonfinite GeneralFF energy"); }
    result.energy = energy;
}

}  // namespace psiqmd::pimd
