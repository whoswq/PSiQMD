#include "PaceModel.h"

#include <ace-evaluator/ace_recursive.h>
#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <sstream>
#include <stdexcept>

#include "core/io/snapshot.h"
#include "core/math/PeriodicCell.h"
#include "core/math/constants.h"
#include "core/math/element.h"
#include "model/support/cluster_pair_rows.h"

namespace psiqmd::pimd {
namespace {

InitialConfiguration read_xyz(const input::Json& section, System& system) {
    const auto    path = input::name(section.at("input_xyz"), "model.input_xyz");
    std::ifstream file(path);
    std::string   line;
    std::string   extra;
    std::getline(file, line);
    std::istringstream header(line);
    int                count = 0;
    if (!(header >> count) || count < 1 || count > std::numeric_limits<int>::max() / 4 || header >> extra) {
        throw std::invalid_argument("expected atom count in PACE input_xyz " + path);
    }
    if (section.contains("rdim") && input::count(section.at("rdim"), "model.rdim") != 3 * count) {
        throw std::invalid_argument("PACE rdim does not match input_xyz");
    }
    InitialConfiguration initial;
    std::getline(file, line);
    std::istringstream comment(line);
    std::string        token;
    while (comment >> token && token != "BOX=") {}
    if (comment) {
        initial.cell.resize(9);
        for (auto& x : initial.cell) {
            if (!(comment >> x)) { throw std::invalid_argument("PACE BOX= requires nine entries in angstrom"); }
            x /= units::au_2_ang;
        }
    } else if (section.contains("boxL")) {
        const auto length = input::quantity(section.at("boxL"), "model.boxL", units::Quantity::length);
        initial.cell      = {length, 0, 0, 0, length, 0, 0, 0, length};
    } else {
        throw std::invalid_argument("periodic PACE requires BOX= or model.boxL");
    }

    system.dimension = 3;
    for (int i = 0; i < count; ++i) {
        if (!std::getline(file, line)) { throw std::invalid_argument("incomplete PACE input_xyz " + path); }
        std::istringstream row(line);
        Vector3            position{};
        if (!(row >> token >> position[0] >> position[1] >> position[2]) || row >> extra) {
            throw std::invalid_argument("expected PACE element and xyz in " + path);
        }
        const auto& atom = element(token);
        system.atom_types.emplace_back(atom.symbol);
        system.physical_mass.insert(system.physical_mass.end(), 3, atom.average_mass_amu / units::au_2_amu);
        for (auto x : position) { initial.position.push_back(x / units::au_2_ang); }
    }
    if (file >> extra) { throw std::invalid_argument("PACE input_xyz must contain one frame"); }
    initial.validate(system);
    return initial;
}

/// Optional fitted water term with one nearest oxygen image per hydrogen.
struct InnerOffset {
    Real core;           ///< Energy plateau, hartree.
    Real inner;          ///< End of plateau, Å.
    Real outer;          ///< End of quintic switch, Å.
    int  hydrogen = -1;  ///< libpace element index.
    int  oxygen   = -1;
};

std::string resolve_basis(const std::string& file, std::optional<InnerOffset>& offset, input::Json& ensemble) {
    std::filesystem::path basis(file);
    if (basis.extension() == ".json") {
        const auto config = input::read_json(read_snapshot(file));
        input::fields(config, "PACE", {"ace_file", "gate", "core_eV", "inner_A", "outer_A", "energy_offset_eV_water"});
        if (config.at("gate") != "per H nearest O") { throw std::invalid_argument("unknown PACE inner gate"); }
        const Real core  = input::number(config.at("core_eV"), "core_eV") / units::au_2_ev;
        const Real inner = input::number(config.at("inner_A"), "inner_A");
        const Real outer = input::number(config.at("outer_A"), "outer_A");
        if (!(inner >= 0 && outer > inner)) { throw std::invalid_argument("invalid PACE inner gate radii"); }
        offset.emplace(InnerOffset{core, inner, outer});
        ensemble["inner_offset"] = {
            {"gate",    config.at("gate")   },
            {"core_eV", config.at("core_eV")},
            {"inner_A", inner               },
            {"outer_A", outer               }
        };
        // The exported basis already includes energy_offset_eV_water in E0.
        basis = basis.parent_path() / input::name(config.at("ace_file"), "ace_file");
    }
    if (basis.extension() != ".yace" && basis.extension() != ".ace") {
        throw std::invalid_argument("PACE potential_file requires an .ace or .yace basis");
    }
    ensemble["potential_parameters"] = read_snapshot(basis.string());
    return basis.string();
}

/// The lattice and its inverse stay in atomic units until a local displacement is exported.
struct Geometry {
    PeriodicCell cell;
    Matrix3      inverse;
    Vector3      reach{};  ///< Cutoff in reciprocal-plane spacings.
    bool         single_image = true;

    Geometry(ConstView box, Real cutoff) : cell(matrix3::from_view(box)), inverse(matrix3::inverse(cell.matrix())) {
        Real bounds = 1;
        for (int i = 0; i < 3; ++i) {
            reach[i]     = cutoff * vector3::norm(vector3::load(inverse.data() + 3 * i));
            single_image = single_image && reach[i] < 0.5;
            bounds *= 2 * std::ceil(reach[i]) + 1;
        }
        if (!(bounds < std::numeric_limits<int>::max())) {
            throw std::invalid_argument("PACE periodic image bounds exceed integer range");
        }
    }
};

/// Expand unordered Verlet tiles into both center directions at each rebuild.
struct CandidateList {
    NeighborList                  list;
    std::vector<std::vector<int>> atoms;  ///< [center][candidate] in original XYZ order.
    bool                          single_image = true;

    void update(const Geometry& geometry, ConstView positions, Real cutoff, Real skin) {
        if (single_image != geometry.single_image) { list.invalidate(); }
        if (!list.update_if_needed(positions, geometry.cell, cutoff, skin, false, true)) { return; }
        single_image = geometry.single_image;
        atoms.resize(list.n_site());
        for (int i = 0; i < list.n_site(); ++i) {
            atoms[i].clear();
            if (!single_image) { atoms[i].push_back(i); }
        }
        const auto* sites = list.cluster_site();
        for (const auto& tile : list.cluster_pairs) {
            for (int lane = 0; lane < cluster_rows::kWidth; ++lane) {
                int        indices[cluster_rows::kWidth];
                const auto n = cluster_rows::append_neighbors(indices, tile.j_cluster, tile.lane_mask, lane);
                const int  i = sites[tile.i_cluster * cluster_rows::kWidth + lane];
                for (int k = 0; k < n; ++k) {
                    const auto j = sites[indices[k]];
                    atoms[i].push_back(j);
                    atoms[j].push_back(i);
                }
            }
        }
        // Stable neighbor order across rebuilds, probes and atom crossings.
        for (auto& row : atoms) { std::sort(row.begin(), row.end()); }
    }
};

/// Index zero is the center. Each neighbor image maps back to its real atom.
struct Environment {
    std::vector<Vector3>      positions;  ///< [1+images,3] from center in Å.
    std::vector<int>          owner;      ///< [images] original XYZ indices.
    std::vector<int>          neighbors;  ///< Local indices 1 through image count.
    std::vector<SPECIES_TYPE> types;      ///< [1+images] libpace type by local index.
    std::vector<Real*>        rows;       ///< Borrows positions until the next build.

    void append(int atom, Vector3 dr, Real cutoff, int type) {
        const Real r2 = vector3::squared_norm(dr);
        if (!std::isfinite(r2)) { throw std::invalid_argument("invalid PACE image distance"); }
        if (r2 >= cutoff * cutoff) { return; }
        if (r2 <= 0 || owner.size() >= std::numeric_limits<int>::max() - 1) {
            throw std::invalid_argument("overlapping PACE atoms or too many periodic images");
        }
        for (auto& x : dr) { x *= units::au_2_ang; }
        positions.push_back(dr);
        types.push_back(type);
        owner.push_back(atom);
    }

    void build(int center, const std::vector<int>& candidates, const std::vector<Vector3>& fractional,
               const std::vector<int>& species, const Geometry& geometry, Real cutoff) {
        positions.assign(1, Vector3{});
        types.assign(1, species[center]);
        owner.clear();
        const auto& h = geometry.cell.matrix();
        for (const int j : candidates) {
            Vector3 delta{};
            for (int k = 0; k < 3; ++k) {
                const auto value = fractional[j][k] - fractional[center][k];
                delta[k]         = value - std::round(value);
            }
            if (geometry.single_image) {
                append(j, matrix3::transform(h, delta), cutoff, species[j]);
                continue;
            }
            // Short cells can have several images of one neighbor, including nonzero self-images.
            int lo[3];
            int hi[3];
            for (int k = 0; k < 3; ++k) {
                lo[k] = static_cast<int>(std::ceil(-geometry.reach[k] - delta[k]));
                hi[k] = static_cast<int>(std::floor(geometry.reach[k] - delta[k]));
            }
            for (int a = lo[0]; a <= hi[0]; ++a) {
                for (int b = lo[1]; b <= hi[1]; ++b) {
                    for (int c = lo[2]; c <= hi[2]; ++c) {
                        if (j == center && a == 0 && b == 0 && c == 0) { continue; }
                        const auto dr = matrix3::transform(h, {delta[0] + a, delta[1] + b, delta[2] + c});
                        append(j, dr, cutoff, species[j]);
                    }
                }
            }
        }
        neighbors.resize(owner.size());
        std::iota(neighbors.begin(), neighbors.end(), 1);
        rows.clear();
        for (auto& value : positions) { rows.push_back(value.data()); }
    }
};

/// libpace's radial and angular caches are mutable. Give each worker its own basis.
struct CenterWorker {
    ACECTildeBasisSet     basis;
    ACERecursiveEvaluator evaluator;
    Environment           environment;
    Array                 gradient;  ///< [atoms,3] hartree/bohr, worker contribution.
    Matrix3               virial{};  ///< Affine strain derivative, hartree.
    Real                  energy = 0;
    std::exception_ptr    failure;

    CenterWorker(const std::string& file, std::size_t ndof) : basis(file), gradient(ndof) {
        evaluator.set_basis(basis, 1);
    }

    void reset(bool need_gradient, bool need_virial) {
        failure                       = nullptr;
        energy                        = 0;
        evaluator.compute_energy_only = !need_gradient && !need_virial;
        if (need_gradient) { std::fill(gradient.begin(), gradient.end(), 0); }
        if (need_virial) { virial.fill(0); }
    }

    // g = dE_center / d(r_neighbor - r_center) in hartree/Å.
    void accumulate(int center, std::size_t image, const Vector3& g, bool need_gradient, bool need_virial) {
        const int   neighbor = environment.owner[image];
        const auto& dr       = environment.positions[image + 1];
        for (int a = 0; a < 3; ++a) {
            if (need_gradient && neighbor != center) {
                gradient[3 * center + a] -= g[a] * units::au_2_ang;
                gradient[3 * neighbor + a] += g[a] * units::au_2_ang;
            }
            if (need_virial) {
                for (int b = 0; b < 3; ++b) { virial[3 * a + b] += g[a] * dr[b]; }
            }
        }
    }

    void add_offset(const InnerOffset& offset, int center, bool need_gradient, bool need_virial) {
        const auto& env = environment;
        if (env.types.front() != offset.hydrogen) { return; }
        std::size_t nearest = env.owner.size();
        Real        r2      = offset.outer * offset.outer;
        for (std::size_t k = 0; k < env.owner.size(); ++k) {
            if (env.types[k + 1] != offset.oxygen) { continue; }
            const auto d2 = vector3::squared_norm(env.positions[k + 1]);
            if (d2 < r2) {
                nearest = k;
                r2      = d2;
            }
        }
        if (nearest == env.owner.size()) { return; }
        const Real r     = std::sqrt(r2);
        const Real width = offset.outer - offset.inner;
        const Real t     = std::max(0., (r - offset.inner) / width);
        energy += offset.core * (1 - t * t * t * (10 - 15 * t + 6 * t * t));
        if (!t || !(need_gradient || need_virial)) { return; }
        auto       g      = env.positions[nearest + 1];
        const Real factor = -30 * offset.core * t * t * (1 - t) * (1 - t) / (r * width);
        for (auto& component : g) { component *= factor; }
        accumulate(center, nearest, g, need_gradient, need_virial);
    }

    void evaluate(int center, const std::optional<InnerOffset>& offset, bool need_gradient, bool need_virial) {
        auto& env = environment;
        if (offset) { add_offset(*offset, center, need_gradient, need_virial); }
        evaluator.resize_neighbours_cache(env.owner.size());
        evaluator.compute_atom(0, env.rows.data(), env.types.data(), env.neighbors.size(), env.neighbors.data());
        energy += evaluator.e_atom / units::au_2_ev;
        if (evaluator.compute_energy_only) { return; }
        for (std::size_t k = 0; k < env.owner.size(); ++k) {
            Vector3 g{};
            for (int a = 0; a < 3; ++a) { g[a] = evaluator.neighbours_forces(k, a) / units::au_2_ev; }
            accumulate(center, k, g, need_gradient, need_virial);
        }
    }
};
}  // namespace

struct PaceModel::Backend {
    std::vector<std::unique_ptr<CenterWorker>> workers;
    std::vector<int>                           species;     ///< [atoms] XYZ order, libpace species indices.
    std::vector<Vector3>                       fractional;  ///< Current wrapped fractional coordinates.
    std::map<std::size_t, CandidateList>       lists;       ///< By global bead and evaluation purpose.
    std::optional<InnerOffset>                 offset;
    Real                                       cutoff;  ///< bohr.
    Real                                       skin;    ///< bohr.

    Backend(const std::string& file, const System& system, Real buffer, input::Json& ensemble) : skin(buffer) {
        const auto basis_path = resolve_basis(file, offset, ensemble);
        const int  atoms      = static_cast<int>(system.atom_types.size());
        // Without an explicit rank-local thread budget avoid oversubscribing MPI jobs.
        const int threads = omp_in_parallel() || !std::getenv("OMP_NUM_THREADS")
                                ? 1
                                : std::min({atoms, omp_get_max_threads(), omp_get_num_procs(), omp_get_thread_limit()});
        for (int t = 0; t < threads; ++t) {
            workers.push_back(std::make_unique<CenterWorker>(basis_path, system.ndof()));
        }
        const auto& basis = workers.front()->basis;
        cutoff            = basis.cutoffmax / units::au_2_ang;
        if (!(cutoff > 0 && std::isfinite(cutoff))) { throw std::invalid_argument("invalid PACE cutoff"); }
        std::map<std::string, int> types;
        for (int i = 0; i < basis.nelements; ++i) {
            const auto& name = element(basis.elements_name[i]).symbol;
            if (!types.emplace(name, i).second) { throw std::invalid_argument("duplicate PACE species"); }
        }
        if (offset) {
            if (!types.count("H") || !types.count("O") || offset->outer > basis.cutoffmax) {
                throw std::invalid_argument("PACE inner gate requires H and O and outer_A within the cutoff");
            }
            offset->hydrogen = types.at("H");
            offset->oxygen   = types.at("O");
        }
        for (const auto& name : system.atom_types) {
            if (!types.count(name)) { throw std::invalid_argument("missing PACE species " + name); }
            species.push_back(types.at(name));
        }
        fractional.resize(atoms);
    }

    void evaluate(ConfigurationView configuration, ModelResult result) {
        const Geometry geometry(configuration.cell, cutoff);
        const int      atoms = static_cast<int>(species.size());
        for (int i = 0; i < atoms; ++i) {
            auto& x = fractional[i];
            x       = matrix3::transform(geometry.inverse, vector3::load(configuration.position.data() + 3 * i));
            for (auto& s : x) {
                if (!std::isfinite(s)) { throw std::invalid_argument("nonfinite PACE coordinate"); }
                s -= std::round(s);
            }
        }
        auto& candidates = lists[configuration.cache_index];
        candidates.update(geometry, configuration.position, cutoff, skin);

        const bool need_gradient = !result.gradient.empty();
        const bool need_virial   = !result.virial.empty();
        const int requested = omp_in_parallel() ? 1 : std::min(static_cast<int>(workers.size()), omp_get_max_threads());
        int       active    = 1;
#pragma omp parallel if (requested > 1) num_threads(requested)
        {
            const int tid = omp_get_thread_num();
            if (tid == 0) { active = omp_get_num_threads(); }
            auto& worker = *workers[tid];
            worker.reset(need_gradient, need_virial);
#pragma omp for schedule(static)
            for (int i = 0; i < atoms; ++i) {
                if (worker.failure) { continue; }
                try {
                    worker.environment.build(i, candidates.atoms[i], fractional, species, geometry, cutoff);
                    worker.evaluate(i, offset, need_gradient, need_virial);
                } catch (...) {
                    // No backend exception may escape an OpenMP region.
                    worker.failure = std::current_exception();
                }
            }
        }
        for (int t = 0; t < active; ++t) {
            if (workers[t]->failure) { std::rethrow_exception(workers[t]->failure); }
        }
        Real energy = 0;
        std::fill(result.gradient.begin(), result.gradient.end(), 0);
        std::fill(result.virial.begin(), result.virial.end(), 0);
        for (int t = 0; t < active; ++t) {
            const auto& worker = *workers[t];
            energy += worker.energy;
            for (std::size_t k = 0; k < result.gradient.size(); ++k) { result.gradient[k] += worker.gradient[k]; }
            for (std::size_t k = 0; k < result.virial.size(); ++k) { result.virial[k] += worker.virial[k]; }
        }
        if (!std::isfinite(energy)) { throw std::domain_error("nonfinite PACE energy"); }
        for (auto field : {result.gradient, result.virial}) {
            for (auto value : field) {
                if (!std::isfinite(value)) { throw std::domain_error("nonfinite PACE derivative"); }
            }
        }
        result.energy = energy;
    }
};

PaceModel::PaceModel(const input::Json& section) {
    input::fields(section, "model", {"type", "input_xyz", "rdim", "boxL", "neighbor_skin", "potential_file"});
    if (section.at("type") != "pace" && section.at("type") != "water_pace") {
        throw std::invalid_argument("expected model.type pace or water_pace");
    }
    initial_          = read_xyz(section, system_);
    const auto file   = input::name(section.at("potential_file"), "model.potential_file");
    const auto buffer = section.value("neighbor_skin", input::Json(1 / units::au_2_ang));
    const Real skin   = buffer == 0 ? 0 : input::quantity(buffer, "model.neighbor_skin", units::Quantity::length);
    parameters_       = {
        {"type",           section.at("type")     },
        {"input_xyz",      section.at("input_xyz")},
        {"potential_file", file                   },
        {"neighbor_skin",  skin                   },
        {"cell",           initial_.cell          }
    };
    ensemble_ = {
        {"type", section.at("type")},
        {"cell", initial_.cell     }
    };
    try {
        backend_ = std::make_unique<Backend>(file, system_, skin, ensemble_);
        if (ensemble_.contains("inner_offset")) { parameters_["inner_offset"] = ensemble_.at("inner_offset"); }
    } catch (const std::exception& error) {
        throw std::invalid_argument("PACE potential_file " + file + ": " + error.what());
    }
    validate_cell(initial_.cell);
}

PaceModel::~PaceModel() = default;

void PaceModel::validate_layout(const EvaluationLayout& layout) const {
    if (layout.ndof != system_.ndof() || layout.dimension != 3 || !layout.has_cell) {
        throw std::invalid_argument("PACE requires a periodic 3D layout matching input_xyz");
    }
}

void PaceModel::validate_system(const System& system) const {
    system.validate();
    if (system.dimension != 3 || system.atom_types != system_.atom_types || !system.bonds.empty()) {
        throw std::invalid_argument("PACE requires XYZ atom order without fixed bonds");
    }
}

void PaceModel::validate_cell(ConstView cell) const { Geometry(cell, backend_->cutoff); }

void PaceModel::reset_evaluation_cache() { backend_->lists.clear(); }

void PaceModel::evaluate(ConfigurationView configuration, ModelResult result) {
    validate_layout({configuration.position.size(), 3, !configuration.cell.empty(), {}});
    if ((!result.gradient.empty() && result.gradient.size() != system_.ndof()) ||
        (!result.virial.empty() && result.virial.size() != 9) || !result.cell_derivative.empty() ||
        !result.hessian.empty()) {
        throw std::invalid_argument("PACE supports only energy, Cartesian gradient and affine virial");
    }
    backend_->evaluate(configuration, result);
}

}  // namespace psiqmd::pimd
