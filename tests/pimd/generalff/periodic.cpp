// Factory and single-configuration regression for the periodic 8 x chain5 system.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <vector>

#include "../check.h"
#include "core/evaluation/Evaluation.h"
#include "core/math/constants.h"
#include "model/ModelFactory.h"
#include "model/generalff/GeneralFFModel.h"

namespace {
using namespace psiqmd::pimd;
using input::Json;
namespace fs = std::filesystem;

Json read(const std::string& path) {
    std::ifstream stream(path);
    check(stream.good(), "missing GeneralFF reference");
    return Json::parse(stream);
}

void close_value(Real actual, Real expected, Real tolerance, const char* label) {
    if (!(std::abs(actual - expected) <= tolerance)) {
        std::cerr << std::setprecision(17) << label << " got " << actual << " expected " << expected << " tolerance "
                  << tolerance << '\n';
        throw std::runtime_error(label);
    }
}

void compare(ConstView actual, ConstView expected, Real tolerance, const char* label) {
    check(actual.size() == expected.size(), "GeneralFF array size");
    for (std::size_t i = 0; i < actual.size(); ++i) { close_value(actual[i], expected[i], tolerance, label); }
}

void check_chain_isotopes(const AbstractModel& model) {
    const auto original = model.default_system();
    check(original.atomic_numbers == std::vector<int>(40, 6), "chain atomic numbers");
    std::vector<std::string> labels(40, "12C");
    labels.back() = "13C";
    Json section  = {
        {"reader",   "generalff"},
        {"isotopes", labels     }
    };
    const auto system = read_model_system(section, model);
    check(
        system.atom_types == original.atom_types && system.atom_types.front() == "C0" && system.bonds == original.bonds,
        "isotopes changed chain identity");
    for (std::size_t i = 0; i < system.ndof(); ++i) {
        const Real mass = i / 3 == 39 ? 13.00335483507 : 12.0;
        close_value(system.physical_mass[i] * units::au_2_amu, mass, 1e-12, "chain isotope mass");
    }
    section["isotopes"][0] = "2H";
    reject("does not match", [&] { read_model_system(section, model); });
    check(model.default_system().physical_mass == original.physical_mass, "isotopes changed topology masses");
}

void check_optional_amber_numbers(Json section, const System& original, const fs::path& root) {
    std::ifstream input(section.at("input_prmtop").get<std::string>());
    std::ofstream output(root / "partial.prmtop");
    std::string   line;
    bool          skip = false;
    while (std::getline(input, line)) {
        if (line.rfind("%FLAG ", 0) == 0) { skip = line == "%FLAG ATOMIC_NUMBER"; }
        if (!skip) { output << line << '\n'; }
    }
    output.close();
    section["input_prmtop"] = (root / "partial.prmtop").string();
    const auto partial      = create_model(section);
    Json       reader       = {
        {"reader", "generalff"}
    };
    const auto native = read_model_system(reader, *partial);
    check(native.atomic_numbers == std::vector<int>(40, 0), "optional AMBER atomic numbers");
    check(native.physical_mass == original.physical_mass, "missing numbers changed AMBER masses");
    reader["isotopes"] = std::vector<std::string>(40, "12C");
    reject("missing topology atomic number", [&] { read_model_system(reader, *partial); });
}

void check_ion_isotopes(Json section, const std::string& directory, const fs::path& root) {
    section["input_gro"] = directory + "/ions6.gro";
    section["input_top"] = directory + "/ions6.top";
    const auto ions      = create_model(section);
    std::ofstream(root / "isotopes") << "23Na 35Cl\n23Na 37Cl\n23Na 35Cl\n";
    const Json reader = {
        {"reader",       "generalff"                 },
        {"isotope_file", (root / "isotopes").string()}
    };
    const auto system = read_model_system(reader, *ions);
    check(system.atom_types == std::vector<std::string>{"P", "M", "P", "M", "P", "M"}, "ion site names");
    close_value(system.physical_mass[9] * units::au_2_amu, 36.965902602, 1e-12, "chlorine isotope mass");

    // A bonded type can accompany or replace the optional atomic number.
    std::ofstream(root / "partial.top") << R"([ defaults ]
1 2
[ atomtypes ]
P Na 11 22.99 0.5 A 0.3 0
M Cl 35.45 -0.5 A 0.3 0
X 22.99 0.5 A 0.3 0
[ moleculetype ]
MOL 0
[ atoms ]
1 P 1 MOL P 1
2 M 1 MOL M 2
3 X 1 MOL P 3
4 M 1 MOL M 4
5 P 1 MOL P 5
6 M 1 MOL M 6
[ molecules ]
MOL 1
)";
    section["input_top"] = (root / "partial.top").string();
    const auto partial   = create_model(section);
    const auto native    = read_model_system(
        {
            {"reader", "generalff"}
    },
        *partial);
    check(native.atomic_numbers == std::vector<int>{11, 0, 0, 0, 11, 0}, "optional GROMACS atomic numbers");
    check(native.physical_mass == ions->default_system().physical_mass, "missing numbers changed topology masses");
    reject("missing topology atomic number", [&] { read_model_system(reader, *partial); });
}

struct Result {
    Real  energy = 0;
    Array gradient;
    Array virial;
};

Result evaluate(AbstractModel& model, ConstView position, ConstView cell, bool gradient = true, bool virial = true,
                std::size_t key = 0) {
    Result result{0, Array(gradient ? position.size() : 0), Array(virial ? 9 : 0)};
    model.evaluate({position, cell, key}, {result.energy, result.gradient, {}, result.virial, {}});
    return result;
}

void check_bead_lists(Json section) {
    GeneralFFModel model(section);
    GeneralFFModel fresh(section);
    auto           cell   = model.reference_cell();
    auto           x      = model.reference_position();
    const auto     verify = [&](std::size_t key, const Array& y, std::size_t builds) {
        const auto actual = evaluate(model, y, cell, true, true, key);
        fresh.reset_evaluation_cache();
        const auto expected = evaluate(fresh, y, cell);
        close_value(actual.energy, expected.energy, 1e-11, "bead energy");
        compare(actual.gradient, expected.gradient, 1e-11, "bead gradient");
        compare(actual.virial, expected.virial, 1e-11, "bead virial");
        check(model.neighbor_stats(key).rebuild_count == builds, "unexpected bead rebuild");
    };

    // Interleave two beads with different cluster permutations and two probe purposes.
    auto y = x;
    std::rotate(y.begin(), y.begin() + 15, y.end());
    // Exchange CT and CM so the sorted charges, LJ types and exclusion masks differ.
    std::swap_ranges(y.begin(), y.begin() + 3, y.begin() + 3);
    verify(1, x, 1);
    verify(4, y, 1);
    verify(2, y, 1);
    verify(3, y, 1);
    x[2] += .01;
    y[7] -= .01;
    cell[0] *= .9999;
    verify(1, x, 1);
    verify(4, y, 1);
    verify(2, y, 1);
    verify(3, y, 1);
    for (std::size_t i = 0; i < x.size(); i += 3) { x[i] += 3; }
    verify(1, x, 2);
    verify(4, y, 1);
    cell[1] += .01;
    verify(4, y, 2);
    // The first shear changed grid type. Subsequent deformations reuse
    // the triclinic list, including its reordered charges and exclusions.
    for (int step = 0; step < 5; ++step) {
        cell[1] += .01;
        cell[4] -= .02;
        y[7] += .001;
        verify(4, y, 2);
    }
    cell[1] = 0;
    verify(4, y, 3);
    model.reset_evaluation_cache();
    for (auto key : {1, 2, 3, 4}) { check(model.neighbor_stats(key).check_count == 0, "trajectory cache reset"); }
    verify(4, y, 1);

    section["neighbor_skin"] = 0;
    GeneralFFModel exact(section);
    evaluate(exact, x, cell, true, false, 1);
    x[0] += .001;
    evaluate(exact, x, cell, true, false, 1);
    check(exact.neighbor_stats(1).rebuild_count == 2, "zero skin reused after motion");
}

void check_frozen(Json section, const Json& reference) {
    // Keep the physical cutoff and perturbation fixed when converting the
    // archived opendf atomic units to CODATA 2022.
    constexpr Real length = 0.52917721042605914 / 0.529177210544;
    constexpr Real energy = 2625.499640082658 / 2625.499639479163;
    section["r_cutoff"]   = 15.117809 * length;
    auto model            = create_model(section);
    auto position         = model->reference_position();
    for (std::size_t i = 0; i < position.size(); ++i) { position[i] += length * 0.012 * std::sin(0.71 * (i + 1)); }
    const auto cell   = model->reference_cell();
    const auto result = evaluate(*model, position, cell);
    const auto frozen = [&](const char* key, ConstView actual, Real scale) {
        const auto expected = reference.at(key).get<Array>();
        check(expected.size() == actual.size(), "frozen shape");
        for (std::size_t i = 0; i < actual.size(); ++i) {
            close_value(actual[i], expected[i] * scale, 1e-12 * (1 + std::abs(expected[i])), key);
        }
    };
    frozen("position", position, length);
    frozen("box", cell, length);
    frozen("gradient", result.gradient, energy / length);
    frozen("virial", result.virial, energy);
    close_value(result.energy, reference.at("energy").get<Real>() * energy, 1e-12, "frozen energy");
}

void check_derivatives(AbstractModel& model, const Array& x, const Array& cell, const Result& full, bool all_strains) {
    Real gradient_error = 0;
    Real virial_error   = 0;
    // Differentiate with fixed absolute cutoff. Scale both R and h for the virial.
    for (Real h : {1e-5, 5e-6}) {
        for (std::size_t i = 0; i < x.size(); ++i) {
            auto y = x;
            y[i] += h;
            const Real plus      = evaluate(model, y, cell, false, false).energy;
            y[i]                 = x[i] - h;
            const Real minus     = evaluate(model, y, cell, false, false).energy;
            const Real numerical = (plus - minus) / (2 * h);
            close_value(numerical, full.gradient[i], 1e-7, "Cartesian derivative");
            gradient_error = std::max(gradient_error, std::abs(numerical - full.gradient[i]));
        }
        for (int component = 0; component < 9; component += all_strains ? 1 : 4) {
            const int  i        = component / 3;
            const int  j        = component % 3;
            const auto strained = [&](Real strain) {
                // Apply I + strain e_i e_j^T to both coordinates and lattice columns.
                auto y   = x;
                auto box = cell;
                for (int a = 0; a < 3; ++a) { box[3 * i + a] += strain * cell[3 * j + a]; }
                for (std::size_t a = 0; a < x.size(); a += 3) { y[a + i] += strain * x[a + j]; }
                return evaluate(model, y, box, false, false).energy;
            };
            const Real numerical = (strained(h) - strained(-h)) / (2 * h);
            close_value(numerical, full.virial[component], 1e-5, "affine derivative");
            virial_error = std::max(virial_error, std::abs(numerical - full.virial[component]));
        }
    }
    if (all_strains) {
        std::cout << model.parameters().at("electrostatics_backend") << " triclinic maximum central difference errors "
                  << gradient_error << " (gradient) " << virial_error << " (virial)\n";
    }
}

void check_outputs(AbstractModel& model) {
    const auto cell = model.reference_cell();
    const auto x    = model.reference_position();
    const auto full = evaluate(model, x, cell);
    const auto only = evaluate(model, x, cell, false, true);
    compare(only.virial, full.virial, 1e-13, "virial without gradient");
    const auto gradient = evaluate(model, x, cell, true, false);
    compare(gradient.gradient, full.gradient, 1e-13, "gradient without virial");
    close_value(evaluate(model, x, cell, false, false).energy, full.energy, 1e-13, "energy only");
    const EvaluationLayout hessian{
        x.size(), 3, true, {false, true}
    };
    const EvaluationLayout cell_derivative{
        x.size(), 3, true, {false, false, false, true}
    };
    reject("Hessian", [&] { validate_potential(model, hessian, false); });
    reject("cell_derivative", [&] { validate_potential(model, cell_derivative, false); });
    reject("layout", [&] { validate_potential(model, {x.size(), 3, false, {}}, false); });
    auto invalid = cell;
    invalid[0]   = -cell[0];
    reject("positive finite volume", [&] { evaluate(model, x, invalid); });
    invalid[0] = 16 / units::au_2_ang;
    reject("r_cutoff", [&] { evaluate(model, x, invalid); });

    // A short combination (b - 4 a) violates the bound despite long input columns.
    invalid    = cell;
    invalid[1] = 4 * cell[0];
    invalid[4] = 16 / units::au_2_ang;
    reject("r_cutoff", [&] { model.validate_cell(invalid); });
    invalid[4] = std::nextafter(invalid[4], cell[4]);
    model.validate_cell(invalid);

    check_derivatives(model, x, cell, full, false);

    auto shifted = x;
    for (std::size_t i = 0; i < 15; i += 3) { shifted[i] += 3 * cell[0]; }
    const auto translated = evaluate(model, shifted, cell);
    compare(translated.gradient, full.gradient, 1e-11, "multiple image shift");
    compare(translated.virial, full.virial, 1e-11, "multiple image virial");
    check(model.reference_cell() == cell, "cell probe changed reference");
}

void check_openmm(Json section, const Json& reference) {
    section["ewald_alpha"] = reference.at("ewald_alpha_per_angstrom");
    section["ewald_kmax"]  = 14;
    // Independent units of the archived OpenMM energies and physical forces.
    constexpr Real hartree_kj = 2625.499639479163;
    constexpr Real bohr_nm    = 0.0529177210544;
    for (bool tail : {false, true}) {
        section["dispersion_correction"] = tail;
        auto       model                 = create_model(section);
        const auto result                = evaluate(*model, model->reference_position(), model->reference_cell());
        const auto key                   = tail ? "total_energy_dispersion_kJ_per_mol" : "total_energy_kJ_per_mol";
        close_value(result.energy, reference.at(key).get<Real>() / hartree_kj, 1e-6, "OpenMM energy");
        const auto& force = reference.at("forces_kJ_per_mol_per_nm");
        for (std::size_t i = 0; i < result.gradient.size(); ++i) {
            close_value(-result.gradient[i], force.at(i / 3).at(i % 3).get<Real>() * bohr_nm / hartree_kj, 1e-6,
                        "OpenMM force");
        }
    }
}

// At fixed cutoff and converged reciprocal range the split can vary without
// changing the neutral chain's total, including exclusions and scaled 1-4 pairs.
void check_ewald_split(Json section) {
    section["dispersion_correction"] = false;
    section["ewald_kmax"]            = 20;
    section["ewald_alpha"]           = .50;  // inverse angstrom
    auto       first                 = create_model(section);
    const auto x                     = first->reference_position();
    const auto cell                  = first->reference_cell();
    const auto reference             = evaluate(*first, x, cell);
    section["ewald_alpha"]           = .62;
    auto       second                = create_model(section);
    const auto actual                = evaluate(*second, x, cell);
    close_value(actual.energy, reference.energy, 1e-7, "Ewald split energy");
    compare(actual.gradient, reference.gradient, 1e-8, "Ewald split gradient");
    compare(actual.virial, reference.virial, 1e-6, "Ewald split affine derivative");
}

void check_pme(Json section) {
    section["ewald_kmax"]             = 12;
    section["dispersion_correction"]  = false;
    auto direct                       = create_model(section);
    section["electrostatics_backend"] = "pme";
    for (auto key : {"helpme_grid_a", "helpme_grid_b", "helpme_grid_c"}) { section[key] = 36; }
#if PSIPIMD_ENABLE_HELPME
    const auto x        = direct->reference_position();
    auto       mesh     = create_model(section);
    const auto resolved = mesh->parameters();
    check(resolved.at("helpme_grid_b") == 36 && resolved.at("helpme_threads") == 1, "resolved PME parameters");
    // A mesh of 2*kmax+1 points would silently switch helPME to a full FFT.
    auto small             = section;
    small["helpme_grid_a"] = 25;
    check(create_model(small)->parameters().at("helpme_grid_a") == 26, "compressed mesh size");
    small["helpme_spline_order"] = 2;
    reject("helpme_spline_order", [&] { create_model(small); });

    // helPME subtracts float(1e-6) before wrapping. Just below that point
    // the wrapped fraction can round to one and must map to grid index zero.
    const auto cell = direct->reference_cell();
    auto       edge = x;
    for (int axis = 0; axis < 3; ++axis) { edge[axis] = cell[4 * axis] * (static_cast<Real>(1e-6f) - 1e-17); }
    const auto boundary = evaluate(*mesh, edge, cell);
    for (int axis = 0; axis < 3; ++axis) { edge[axis] += cell[4 * axis]; }
    const auto shifted = evaluate(*mesh, edge, cell);
    close_value(boundary.energy, shifted.energy, 1e-11, "PME grid boundary energy");
    compare(boundary.gradient, shifted.gradient, 1e-11, "PME grid boundary gradient");
    compare(boundary.virial, shifted.virial, 1e-11, "PME grid boundary virial");

    for (Real scale : {1.0, 1.12, 0.95, 1.0}) {
        auto box = direct->reference_cell();
        box[4] *= scale;
        const auto expected = evaluate(*direct, x, box);
        const auto actual   = evaluate(*mesh, x, box);
        close_value(actual.energy, expected.energy, 2e-4, "PME energy");
        compare(actual.gradient, expected.gradient, 2e-4, "PME gradient");
        compare(actual.virial, expected.virial, 2e-4, "PME virial");
    }
#else
    reject<std::runtime_error>("PSIPIMD_ENABLE_HELPME", [&] { create_model(section); });
#endif
}

// This proper rotation sends x and y off the first two laboratory axes.
// Evaluate covariance in Cartesian space independently of the model's QR.
constexpr Real rotation[9] = {.36, -.8, .48, .48, .6, .64, -.8, 0, .6};

Array rotate_positions(const Array& x) {
    Array y(x.size());
    for (std::size_t a = 0; a < x.size(); a += 3) {
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) { y[a + i] += rotation[3 * i + j] * x[a + j]; }
        }
    }
    return y;
}

Array rotate_matrix(const Array& h, bool both_indices) {
    Array result(9);
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            for (int a = 0; a < 3; ++a) {
                for (int b = 0; b < 3; ++b) {
                    result[3 * i + j] +=
                        rotation[3 * i + a] * h[3 * a + b] * (both_indices ? rotation[3 * j + b] : (b == j));
                }
            }
        }
    }
    return result;
}

void check_rotations(AbstractModel& model, const Array& x, const Array& h) {
    const auto initial = evaluate(model, x, h);
    const auto y       = rotate_positions(x);
    const auto cell    = rotate_matrix(h, false);
    const auto rotated = evaluate(model, y, cell);
    close_value(rotated.energy, initial.energy, 1e-11, "rotation energy");
    compare(rotated.gradient, rotate_positions(initial.gradient), 1e-11, "rotation gradient");
    compare(rotated.virial, rotate_matrix(initial.virial, true), 1e-11, "rotation virial");
    check_derivatives(model, y, cell, rotated, true);

    // Shift individual atoms independently so bonded, 1-4, excluded and
    // nonbonded interactions all span images in the rotated lattice.
    auto wrapped = y;
    for (int i = 0; i < static_cast<int>(y.size()) / 3; ++i) {
        for (int k = 0; k < 3; ++k) { wrapped[3 * i + k] += (i % 5 - 2) * cell[3 * k + i % 3]; }
    }
    const auto shifted = evaluate(model, wrapped, cell);
    close_value(shifted.energy, rotated.energy, 1e-11, "triclinic periodic energy");
    compare(shifted.gradient, rotated.gradient, 1e-11, "triclinic periodic gradient");
    compare(shifted.virial, rotated.virial, 1e-11, "triclinic periodic virial");
    compare(evaluate(model, wrapped, cell, false, true).virial, shifted.virial, 1e-13, "tilted virial only");
    compare(evaluate(model, wrapped, cell, true, false).gradient, shifted.gradient, 1e-13, "tilted gradient only");
}

void check_replay_order(AbstractModel& model, Array x, const Array& cell) {
    // A different trajectory may leave a reusable, but differently ordered,
    // list in this model. Move the chains closer to populate nonbonded rows.
    for (auto& value : x) { value *= .66; }
    auto other = x;
    for (std::size_t i = 0; i < x.size(); ++i) { other[i] += .55 * std::sin(i + 1.); }
    evaluate(model, other, cell);
    const auto replay  = evaluate(model, x, cell);
    auto       changed = cell;
    changed[0] += .125;
    evaluate(model, x, changed);
    const auto fresh = evaluate(model, x, cell);
    check(replay.energy == fresh.energy && replay.gradient == fresh.gradient && replay.virial == fresh.virial,
          "same-cell replay depends on previous trajectory");

    // Freezing the same lattice for a new NVT trajectory requests no
    // virial. Its first force must still start from its own list.
    evaluate(model, other, cell);
    model.reset_evaluation_cache();
    const auto frozen = evaluate(model, x, cell, true, false);
    check(frozen.energy == fresh.energy && frozen.gradient == fresh.gradient,
          "frozen-cell initial force depends on previous trajectory");
}

void check_triclinic(Json section) {
    const Array h{37.8, 7.8, -6.1, 0, 41.6, 5.2, 0, 0, 39.9};
    section["ewald_kmax"] = 10;
    auto direct           = create_model(section);
    check(direct->capabilities().cell_variation == CellVariation::Triclinic, "GeneralFF cell capability");
    const auto x = direct->reference_position();
    check_replay_order(*direct, x, direct->reference_cell());
    check_replay_order(*direct, x, h);
    check_rotations(*direct, x, h);
#if PSIPIMD_ENABLE_HELPME
    section["electrostatics_backend"] = "pme";
    auto tilted                       = rotate_matrix(h, false);
    auto changed                      = tilted;
    changed[1] += 1.25;
    changed[5] -= 2.75;
    const auto y        = rotate_positions(x);
    Real       previous = std::numeric_limits<Real>::infinity();
    // Unequal mesh lengths expose reciprocal row/column scaling errors.
    for (int grid : {36, 48, 64}) {
        section["helpme_grid_a"]       = grid;
        section["helpme_grid_b"]       = grid + 4;
        section["helpme_grid_c"]       = grid + 8;
        section["helpme_spline_order"] = grid == 36 ? 5 : (grid == 48 ? 7 : 8);
        auto mesh                      = create_model(section);
        if (grid == 36) { check_rotations(*mesh, x, h); }
        Real       maximum = 0;
        const auto record  = [&maximum](Real difference) {
            check(std::isfinite(difference), "nonfinite triclinic mesh difference");
            maximum = std::max(maximum, std::abs(difference));
        };
        for (const auto* cell : {&tilted, &changed, &tilted}) {
            const auto reference = evaluate(*direct, y, *cell);
            const auto actual    = evaluate(*mesh, y, *cell);
            record(actual.energy - reference.energy);
            for (std::size_t i = 0; i < x.size(); ++i) { record(actual.gradient[i] - reference.gradient[i]); }
            for (int i = 0; i < 9; ++i) { record(actual.virial[i] - reference.virial[i]); }
        }
        std::cout << "tilted PME grid " << grid << " maximum absolute error " << maximum << '\n';
        check(maximum < 2e-4 && maximum < previous, "triclinic mesh convergence");
        previous = maximum;
    }
#endif
}
}  // namespace

int main(int argc, char** argv) {
    check(argc == 2, "expected data directory");
    const std::string base    = std::string(argv[1]) + "/periodic_chain5";
    Json              section = {
        {"type",         "generalff"     },
        {"input_prmtop", base + ".prmtop"},
        {"input_inpcrd", base + ".inpcrd"},
        {"r_cutoff",     "8 angstrom"    },
        {"ewald_alpha",  0.45            },
        {"ewald_kmax",   8               }
    };
    auto too_many_modes          = section;
    too_many_modes["ewald_kmax"] = std::numeric_limits<int>::max();
    reject("ewald_kmax", [&] { create_model(too_many_modes); });
    auto       model  = create_model(section);
    const Json reader = {
        {"reader", "generalff"}
    };
    const auto system = read_model_system(reader, *model);
    check(system.ndof() == 120 && system.bonds.size() == 32 && system.atom_types.size() == 40, "AMBER system");
    check_chain_isotopes(*model);
    check_frozen(section, read(std::string(argv[1]) + "/frozen.json"));
    check_bead_lists(section);
    check_outputs(*model);
    check_openmm(section, read(base + ".ref.json"));
    check_ewald_split(section);
    check_pme(section);
    check_triclinic(section);
    const auto root = fs::temp_directory_path() /
                      ("pimd-isotopes-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    check(fs::create_directory(root), "temporary isotope directory");
    check_optional_amber_numbers(section, system, root);
    section.erase("input_prmtop");
    section.erase("input_inpcrd");
    section["input_format"] = "gromacs";
    section["input_top"]    = base + ".top";
    section["input_gro"]    = base + ".gro";
    auto other              = create_model(section);
    other->validate_system(system);
    check_chain_isotopes(*other);
    check_ion_isotopes(section, argv[1], root);
    fs::remove_all(root);
    const auto amber   = evaluate(*model, model->reference_position(), model->reference_cell());
    const auto gromacs = evaluate(*other, model->reference_position(), other->reference_cell());
    close_value(amber.energy, gromacs.energy, 1e-5, "cross-format energy");
    compare(amber.gradient, gromacs.gradient, 1e-5, "cross-format gradient");
}
