// Factory and single-configuration regression for the periodic 8 x chain5 system.
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>

#include "../check.h"
#include "core/evaluation/LocalEvaluator.h"
#include "core/math/constants.h"
#include "model/ModelFactory.h"

namespace {
using namespace psiqmd::pimd;
using input::Json;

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

struct Result {
    Real  energy = 0;
    Array gradient;
    Array virial;
};

Result evaluate(AbstractModel& model, ConstView position, ConstView cell, bool gradient = true, bool virial = true) {
    Result result{0, Array(gradient ? position.size() : 0), Array(virial ? 9 : 0)};
    model.evaluate({position, cell}, {result.energy, result.gradient, {}, result.virial, {}});
    return result;
}

void check_frozen(Json section, const Json& reference) {
    // Keep the physical cutoff and perturbation fixed when converting the
    // archived opendf atomic units to CODATA 2022.
    constexpr Real length = 0.52917721042605914 / 0.529177210544;
    constexpr Real energy = 2625.499640082658 / 2625.499639479163;
    section["r_cutoff"] = 15.117809 * length;
    auto model          = create_model(section);
    auto position       = model->reference_position();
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
    invalid[1]   = 0.2;
    reject("orthorhombic", [&] { evaluate(model, x, invalid); });
    invalid[1] = 0;
    invalid[0] = 16 / units::au_2_ang;
    reject("r_cutoff", [&] { evaluate(model, x, invalid); });

    // Differentiate with fixed absolute cutoff. Scale both R and h for the virial.
    for (Real h : {1e-5, 5e-6}) {
        for (std::size_t i = 0; i < x.size(); ++i) {
            auto y = x;
            y[i] += h;
            const Real plus  = evaluate(model, y, cell, false, false).energy;
            y[i]             = x[i] - h;
            const Real minus = evaluate(model, y, cell, false, false).energy;
            close_value((plus - minus) / (2 * h), full.gradient[i], 1e-7, "Cartesian derivative");
        }
        for (int axis = 0; axis < 3; ++axis) {
            const auto strained = [&](Real strain) {
                auto y   = x;
                auto box = cell;
                box[4 * axis] *= 1 + strain;
                for (std::size_t i = axis; i < x.size(); i += 3) { y[i] *= 1 + strain; }
                return evaluate(model, y, box, false, false).energy;
            };
            close_value((strained(h) - strained(-h)) / (2 * h), full.virial[4 * axis], 1e-5, "affine derivative");
        }
    }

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

void check_pme(Json section) {
    section["ewald_kmax"]             = 12;
    section["dispersion_correction"]  = false;
    auto direct                       = create_model(section);
    section["electrostatics_backend"] = "pme";
    for (auto key : {"helpme_grid_a", "helpme_grid_b", "helpme_grid_c"}) { section[key] = 36; }
#if PSIPIMD_ENABLE_HELPME
    const auto x    = direct->reference_position();
    auto       mesh = create_model(section);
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
    check_frozen(section, read(std::string(argv[1]) + "/frozen.json"));
    check_outputs(*model);
    check_openmm(section, read(base + ".ref.json"));
    check_pme(section);
    section.erase("input_prmtop");
    section.erase("input_inpcrd");
    section["input_format"] = "gromacs";
    section["input_top"]    = base + ".top";
    section["input_gro"]    = base + ".gro";
    auto other              = create_model(section);
    other->validate_system(system);
    const auto amber   = evaluate(*model, model->reference_position(), model->reference_cell());
    const auto gromacs = evaluate(*other, model->reference_position(), other->reference_cell());
    close_value(amber.energy, gromacs.energy, 1e-5, "cross-format energy");
    compare(amber.gradient, gromacs.gradient, 1e-5, "cross-format gradient");
}
