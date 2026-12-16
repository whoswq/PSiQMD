#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <string>

#include "../check.h"
#include "core/math/constants.h"
#include "model/ModelFactory.h"
#include "model/pace/PaceModel.h"

namespace {
using namespace psiqmd::pimd;
using units::au_2_ang;
using units::au_2_ev;

void near(Real actual, Real expected, const char* what, Real tolerance = 1.e-11) {
    if (!(std::abs(actual - expected) <= tolerance)) {
        std::cerr << what << " actual " << actual << " expected " << expected << " error " << actual - expected << '\n';
        throw std::runtime_error(what);
    }
}

struct Point {
    Real  energy = 0;
    Array gradient;
    Array virial;
};

input::Json section(const std::string& file, bool water = true) {
    return {
        {"type",           water ? "water_pace" : "pace"                     },
        {"input_xyz",      water ? PACE_DATA "water.xyz" : PACE_DATA "cu.xyz"},
        {"potential_file", file                                              }
    };
}

Point evaluate(AbstractModel& model, ConstView x, ConstView h, std::size_t cache = 0) {
    Point result{0, Array(x.size()), Array(9)};
    model.evaluate({x, h, cache}, {result.energy, result.gradient, {}, result.virial, {}});
    return result;
}

Real energy(AbstractModel& model, ConstView x, ConstView h) {
    Real value;
    model.evaluate({x, h}, {value, {}, {}, {}, {}});
    return value;
}

void derivatives(AbstractModel& model, const Array& x, const Array& h) {
    const auto point = evaluate(model, x, h);
    Array      virial(9);
    Real       value;
    model.evaluate({x, h}, {value, {}, {}, virial, {}});
    near(value, point.energy, "virial-only energy");
    for (int k = 0; k < 9; ++k) { near(virial[k], point.virial[k], "virial-only derivative"); }
    for (const Real step : {1.e-5, 5.e-6}) {
        auto plus  = x;
        auto minus = x;
        for (std::size_t k = 0; k < x.size(); ++k) {
            plus[k] += step;
            minus[k] -= step;
            near((energy(model, plus, h) - energy(model, minus, h)) / (2 * step), point.gradient[k],
                 "coordinate derivative", 2.e-6);
            plus[k] = minus[k] = x[k];
        }
        for (int a = 0; a < 3; ++a) {
            for (int b = 0; b < 3; ++b) {
                auto deformed = [&](Real dx) {
                    auto position = x;
                    auto cell     = h;
                    for (std::size_t i = 0; i < x.size(); i += 3) { position[i + a] += dx * x[i + b]; }
                    for (int j = 0; j < 3; ++j) { cell[3 * a + j] += dx * h[3 * b + j]; }
                    return energy(model, position, cell);
                };
                near((deformed(step) - deformed(-step)) / (2 * step), point.virial[3 * a + b], "affine derivative",
                     2.e-6);
            }
        }
    }
    auto translated = x;
    for (int a = 0; a < 3; ++a) { translated[a] -= h[3 * a + 1]; }
    near(energy(model, translated, h), point.energy, "lattice translation");
}

void basic() {
    const auto input = section(PACE_DATA "probe.yace");
    auto       model = create_model(input);
    check(model->ensemble_parameters().at("type") == "water_pace", "water_pace umbrella model type");
    const auto system = read_model_system(
        {
            {"reader", "water_pace"}
    },
        *model);
    check(system.atom_types[0] == "H" && system.physical_mass[3] > 15 * system.physical_mass[0], "XYZ order");
    const auto x = model->reference_position();
    auto       h = model->reference_cell();
    derivatives(*model, x, h);
    auto inner = create_model(section(PACE_DATA "probe.json"));
    auto q     = x;
    // The one displaced H has r=0.5 Å. Its gate is a constant on the inner plateau.
    q[0]                  = q[3] + 0.5 / au_2_ang;
    const auto correction = [&](const Array& positions) {
        return (energy(*inner, positions, h) - energy(*model, positions, h)) * au_2_ev;
    };
    const auto original = correction(q);
    q[0]                = q[3] + 1.0 / au_2_ang;
    near(original - correction(q), 0.4, "quintic midpoint");
    q[0] = q[3] + 1.3 / au_2_ang;
    near(original - correction(q), 0.8, "quintic outer radius");
    derivatives(*inner, x, h);
    const auto point      = evaluate(*model, x, h);
    auto       fallback   = input;
    fallback["input_xyz"] = PACE_DATA "no_box.xyz";
    fallback["type"]      = "pace";
    reject("BOX=", [&] { create_model(fallback); });
    fallback["rdim"] = 6u;
    fallback["boxL"] = "9 angstrom";
    auto cubic       = create_model(fallback);
    near(cubic->reference_cell().at(4), 9 / au_2_ang, "cubic box fallback");
    check(cubic->parameters().at("type") == "pace", "PACE factory type");
    check(cubic->ensemble_parameters().at("type") == "pace", "PACE umbrella model type");
    fallback["rdim"] = 5u;
    reject("rdim", [&] { create_model(fallback); });
    auto overlap = x;
    std::copy_n(overlap.begin(), 3, overlap.begin() + 3);
    Real sentinel = -1;
    reject("overlapping", [&] { model->evaluate({overlap, h}, {sentinel, {}, {}, {}, {}}); });
    check(sentinel == -1, "failed PACE energy published");
    reject("volume", [&] { model->validate_cell(Array(9, 0)); });
    reject("layout", [&] { energy(*model, x, {}); });
    reject("potential_file", [&] { create_model(section(PACE_DATA "nonfinite_core.json")); });
    reject("species", [&] { create_model(section(PACE_DATA "probe.yace", false)); });
    auto nan = x;
    nan[1]   = std::numeric_limits<Real>::infinity();
    reject("nonfinite", [&] { energy(*model, nan, h); });
    near(energy(*model, x, h), point.energy, "overlap recovery");
    // Switch to a cell with self-images and back across the single-image boundary.
    for (Real side : {8., 6.01, 5.99, 2.8, 5.2, 7.}) {
        h                 = {side / au_2_ang, 0, 0, 0, side / au_2_ang, 0, 0, 0, side / au_2_ang};
        const auto cached = evaluate(*model, x, h, 3);
        model->reset_evaluation_cache();
        const auto fresh = evaluate(*model, x, h, 3);
        near(cached.energy, fresh.energy, "image list after deformation");
        for (int k = 0; k < 9; ++k) { near(cached.virial[k], fresh.virial[k], "image virial after deformation"); }
        if (side == 2.8) { derivatives(*model, x, h); }
    }
}

void copper_images(AbstractModel& model, Array x, Array h) {
    // Compare a warm candidate list against a fresh generation at each cell.
    auto compare = [&] {
        const auto warm = evaluate(model, x, h);
        model.reset_evaluation_cache();
        const auto fresh = evaluate(model, x, h);
        near(warm.energy, fresh.energy, "Cu energy after cell change");
        for (int k = 0; k < 9; ++k) {
            near(warm.gradient[k], fresh.gradient[k], "Cu gradient after cell change");
            near(warm.virial[k], fresh.virial[k], "Cu virial after cell change");
        }
    };
    x[3] = x[0] + 7.45 / au_2_ang;
    compare();
    x[3] -= 0.1 / au_2_ang;
    compare();
    x[6] -= h[0];
    compare();
    // The 7.4 Å cutoff changes the number of candidate images at 14.8 Å.
    for (const Real length : {15.8, 15.1, 14.7, 14.9}) {
        const auto scale = length / (h[0] * au_2_ang);
        for (int i = 0; i < 3; ++i) { x[3 * i] *= scale; }
        h[0] = length / au_2_ang;
        h[4] += 0.02 / au_2_ang;
        compare();
    }
    // A fixed, distant Cartesian coordinate changes its nearest image under dilation.
    h[0] = 20.0 / au_2_ang;
    x[3] = x[0] + (150 * 20.0 + 9.0) / au_2_ang;
    compare();
    h[0] = 20.04 / au_2_ang;
    compare();
    h[0] = 7.0 / au_2_ang;
    h[1] = 0.25 / au_2_ang;
    compare();
}

// LAMMPS 22 Jul 2025 Update 4, units metal, pair_style pace, run 0.
// Archived in opendf 5cb1cca7, unitests/test_interfaces/test_pace.cpp.
void lammps(const std::string& potential, bool water) {
    const Array water_forces{0.85227979065468,    0.0202315868410736,  -0.00192563949734499, -0.630233071284042,
                             -0.778730491397104,  0.0118366129834776,  -0.193390187692275,   0.736756190345047,
                             -0.0459691155319695, -0.591015129266095,  -0.697930955164739,   -0.013783785774044,
                             0.80751676160915,    -0.0250730529610635, 0.0566400422139703,   -0.245158164021419,
                             0.744746722336785,   -0.0067981143940894};
    const Array water_pressure{11374.7881081605,  -5800.20825367039, -455.773992944072,
                               -5800.20825367039, 11750.7804660201,  1251.22599861086,
                               -455.773992944072, 1251.22599861086,  -7483.78038402038};
    const Array cu_forces{0.5175437411728856, 0.6549606614877505,    0.1034148412875404,
                          -1.01389470970848,  -0.009722012842964076, -0.001535054659416217,
                          0.4963509685355945, -0.6452386486447863,   -0.1018797866281242};
    const Array cu_pressure{-1302.534275781625, 368.8866038393381,  58.24525323778941,
                            368.8866038393381,  -479.5394969545468, -75.71676267703376,
                            58.24525323778941,  -75.71676267703376, -11.95527831742638};

    auto        model    = create_model(section(potential, water));
    const auto  x        = model->reference_position();
    const auto  h        = model->reference_cell();
    const auto  point    = evaluate(*model, x, h);
    const auto& forces   = water ? water_forces : cu_forces;
    const auto& pressure = water ? water_pressure : cu_pressure;
    const Real  volume   = water ? 110.16 : 4096;
    const Real  expected = water ? -28.698241302053 : -3.80016652740545;
    near(point.energy * au_2_ev, expected, "LAMMPS energy (eV)", 1.e-10);
    Real force_error  = 0;
    Real strain_error = 0;
    for (std::size_t i = 0; i < forces.size(); ++i) {
        const auto force = -point.gradient[i] * au_2_ev / au_2_ang;
        near(force, forces[i], "LAMMPS force (eV/angstrom)", 1.e-9);
        force_error = std::max(force_error, std::abs(force - forces[i]));
    }
    for (int i = 0; i < 9; ++i) {
        const auto strain = -pressure[i] * volume / 1602176.5;
        near(point.virial[i] * au_2_ev, strain, "LAMMPS affine strain (eV)", 1.e-9);
        strain_error = std::max(strain_error, std::abs(point.virial[i] * au_2_ev - strain));
    }
    std::cout << "LAMMPS max differences energy (eV) " << std::abs(point.energy * au_2_ev - expected)
              << " force (eV/angstrom) " << force_error << " affine (eV) " << strain_error << '\n';
    derivatives(*model, x, h);
    if (!water) { copper_images(*model, x, h); }
}
}  // namespace

int main(int argc, char** argv) {
    if (argc == 1) {
        basic();
        return 0;
    }
    const bool  water = std::string(argv[1]) == "water";
    const auto  key   = water ? "PSIQMD_PACE_WATER_MODEL" : "PSIQMD_PACE_CU_MODEL";
    const auto* path  = std::getenv(key);
    if (!path || !*path) {
        std::cout << "Set " << key << " to " << (water ? "H2O_pot.yace" : "Cu-PBE-core-rep.ace") << '\n';
        return 77;
    }
    lammps(path, water);
}
