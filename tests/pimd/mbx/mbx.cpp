#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

#include "../check.h"
#include "core/math/constants.h"
#include "core/math/element.h"
#include "model/ModelFactory.h"
#include "native.h"

namespace {
using namespace psiqmd::pimd;

void near(Real actual, Real expected, const char* what, Real tolerance = 1.e-10) {
    if (!(std::abs(actual - expected) <= tolerance)) {
        std::cerr << what << " actual " << actual << " expected " << expected << '\n';
        throw std::runtime_error(what);
    }
}

input::Json model_input(const char* nrg, const char* json = "mbx.json") {
    return {
        {"type",      "mbx"                       },
        {"input_nrg", std::string(MBX_DATA) + nrg },
        {"input_mbx", std::string(MBX_DATA) + json}
    };
}

Real energy(AbstractModel& model, ConstView x, ConstView h) {
    Real value;
    model.evaluate({x, h}, {value, {}, {}, {}, {}});
    return value;
}

void compare(const char* nrg, const char* json) {
    const auto  section   = model_input(nrg, json);
    const auto  reference = native_reference(section.at("input_nrg"), section.at("input_mbx"));
    const auto  model     = create_model(section);
    const auto  ensemble  = model->ensemble_parameters();
    const auto& config    = ensemble.at("configuration");
    check(config.at("twobody_cutoff") == reference.twobody_cutoff, "MBX resolved two-body cutoff");
    check(config == model->parameters().at("configuration"), "MBX model and ensemble settings disagree");
    const auto system = read_model_system(
        {
            {"reader", "mbx"}
    },
        *model);
    const auto x = model->reference_position();
    const auto h = model->reference_cell();
    check(system.ndof() == reference.position.size() && !model->capabilities().cell_derivative,
          "real-site count and outputs");
    check(h.size() == reference.box.size() && model->capabilities().explicit_cell == !h.empty(), "MBX periodicity");
    Real  value;
    Array g(x.size());
    Array w(h.size());
    model->evaluate({x, h}, {value, g, {}, w, {}});
    near(value, reference.energy / units::au_2_kcal_per_mol, "MBX energy", 1.e-11);
    near(energy(*model, x, h), value, "energy-only call");
    for (std::size_t i = 0; i < x.size(); ++i) {
        near(x[i], reference.position[i] / units::au_2_ang, "MBX position");
        near(g[i], reference.gradient[i] * units::au_2_ang / units::au_2_kcal_per_mol, "MBX positive gradient");
    }
    for (std::size_t i = 0; i < h.size(); ++i) {
        near(h[i], reference.box[3 * (i % 3) + i / 3] / units::au_2_ang, "MBX lattice");
        near(w[i], -reference.virial[i] / units::au_2_kcal_per_mol, "MBX affine derivative");
    }
    if (std::string(nrg) == "mixed.nrg") {
        const auto groups = input::Json::array({
            {0},
            {1, 2}
        });
        check(ensemble.at("molecules") == groups, "NRG methane and water monomer groups");
    }
    if (h.empty()) {
        reject("MBX", [&] { energy(*model, x, Array(9, 1)); });
        reject("MBX", [&] {
            Array unsupported(9);
            model->evaluate({x, h}, {value, g, {}, unsupported, {}});
        });
        near(energy(*model, x, h), value, "vacuum recovery");
        return;
    }
    Array only(9);
    model->evaluate({x, h}, {value, {}, {}, only, {}});
    for (int k = 0; k < 9; ++k) { near(only[k], w[k], "virial-only call"); }

    auto shifted = x;
    for (int a = 0; a < 3; ++a) { shifted[3 + a] += h[3 * a + 1]; }
    near(energy(*model, shifted, h), value, "split monomer");
    // Rotate the lattice and positions by 90 degrees around z.
    const int p[3]    = {1, 0, 2};
    const int sign[3] = {-1, 1, 1};
    Array     rotated(x.size());
    Array     box(9);
    for (std::size_t i = 0; i < x.size(); ++i) { rotated[i] = sign[i % 3] * x[i - i % 3 + p[i % 3]]; }
    for (int k = 0; k < 9; ++k) { box[k] = sign[k / 3] * h[3 * p[k / 3] + k % 3]; }
    Array rotated_gradient(x.size());
    Array rotated_virial(9);
    model->evaluate({rotated, box}, {value, rotated_gradient, {}, rotated_virial, {}});
    near(value, reference.energy / units::au_2_kcal_per_mol, "rotation energy");
    for (std::size_t i = 0; i < x.size(); ++i) {
        near(rotated_gradient[i], sign[i % 3] * g[i - i % 3 + p[i % 3]], "rotation gradient");
    }
    for (int k = 0; k < 9; ++k) {
        near(rotated_virial[k], sign[k / 3] * sign[k % 3] * w[3 * p[k / 3] + p[k % 3]], "rotation virial");
    }
    auto invalid = h;
    invalid[0]   = -1;
    reject("volume", [&] { energy(*model, x, invalid); });
    auto nan = x;
    nan[0]   = std::numeric_limits<Real>::quiet_NaN();
    reject<std::domain_error>("nonfinite", [&] { energy(*model, nan, h); });
    near(energy(*model, x, h), value, "geometry restored after error");
}

void derivatives() {
    auto       model = create_model(model_input("mbx_two_water.nrg"));
    const auto x     = model->reference_position();
    const auto h     = model->reference_cell();
    Real       value;
    Array      g(x.size());
    Array      w(9);
    model->evaluate({x, h}, {value, g, {}, w, {}});
    Real shear_error = 0;
    for (const Real step : {2.e-5, 1.e-5}) {
        auto plus  = x;
        auto minus = x;
        for (int k : {0, 4, 13}) {
            plus[k] += step;
            minus[k] -= step;
            near((energy(*model, plus, h) - energy(*model, minus, h)) / (2 * step), g[k], "coordinate difference",
                 5.e-5);
            plus[k] = minus[k] = x[k];
        }
        for (int a = 0; a < 3; ++a) {
            for (int b = 0; b < 3; ++b) {
                auto deformed = [&](Real dx) {
                    auto position = x;
                    auto cell     = h;
                    for (std::size_t i = 0; i < x.size(); i += 3) { position[i + a] += dx * x[i + b]; }
                    for (int j = 0; j < 3; ++j) { cell[3 * a + j] += dx * h[3 * b + j]; }
                    return energy(*model, position, cell);
                };
                const Real fd = (deformed(step) - deformed(-step)) / (2 * step);
                near(fd, w[3 * a + b], "MBX affine difference", 5.e-4);
                if (a != b) { shear_error = std::max(shear_error, std::abs(fd - w[3 * a + b])); }
            }
        }
    }
    std::cout << "MBX maximum shear difference (hartree) " << shear_error << '\n';
}

void input_checks() {
    auto       section = model_input("numbered_water.nrg", "vacuum.json");
    auto       model   = create_model(section);
    const auto masses  = model->default_system().physical_mass;
    near(masses.at(3) * units::au_2_amu, 1.007825032, "MBX numbered hydrogen mass", 1.e-6);
    near(masses.at(6) * units::au_2_amu, 2.01410178, "MBX numbered deuterium mass", 1.e-6);
    const input::Json file{
        {"reader",       "mbx"                  },
        {"isotope_file", MBX_DATA "isotopes.txt"}
    };
    const auto system = read_model_system(file, *model);
    near(system.physical_mass.at(0), resolve_isotope("18O").mass_amu / units::au_2_amu, "isotopic oxygen");
    near(system.physical_mass.at(8), resolve_isotope("2H").mass_amu / units::au_2_amu, "isotopic hydrogen");
    const auto  definition = model->ensemble_parameters();
    const auto& runs       = definition.at("monomer_runs");
    check(runs.size() == 1 && runs.front().at("count") == 1 &&
              runs.front().at("species").at(1) == input::Json::array({"O1", "h1", "D2"}),
          "MBX ensemble must retain numbered NRG sites in input order");
    const auto labels = read_model_system(
        {
            {"reader",   "mbx"              },
            {"isotopes", {"18O", "2H", "2H"}}
    },
        *model);
    check(system.physical_mass == labels.physical_mass && system.atom_types == labels.atom_types,
          "MBX isotope file and array disagree");
    check(model->default_system().physical_mass == masses && !model->parameters().contains("isotope_file"),
          "isotope input changed the MBX model");
    section["isotope_file"] = MBX_DATA "isotopes.txt";
    reject("model.isotope_file", [&] { create_model(section); });
    section.erase("isotope_file");
    section["input_nrg"] = MBX_DATA "mbx_three_water.nrg";
    model                = create_model(section);
    reject("system.isotope_file", [&] { read_model_system(file, *model); });
    reject("input_mbx", [&] { create_model(model_input("mixed.nrg", "missing.json")); });
    reject("input_mbx", [&] { create_model(model_input("mixed.nrg", "mixed.nrg")); });
    auto defaults = create_model(model_input("mixed.nrg", "defaults.json"));
    check(defaults->reference_cell().empty(), "empty MBX configuration must be vacuum");
    section             = model_input("mixed.nrg", "defaults.json");
    auto batch          = model_input("mbx_two_water.nrg");
    batch["batch_size"] = 0u;
    check(create_model(batch)->batch_size() == 0, "explicit scalar MBX");
    batch["batch_size"] = 4u;
    reject("periodic CUDA", [&] { create_model(batch); });
    batch["batch_size"] = 33u;
    reject("batch_size", [&] { create_model(batch); });
    batch["batch_size"] = 2.5;
    reject("batch_size", [&] { create_model(batch); });
    auto wrong    = section;
    wrong["rdim"] = 1u;
    reject("rdim", [&] { create_model(wrong); });
    section["reference_parm"] = {
        {"type", "pace"}
    };
    reject("reference_parm", [&] { create_model(section); });
}
}  // namespace

int main() {
    compare("mixed.nrg", "vacuum.json");
    compare("mixed.nrg", "mbx.json");
    compare("mbx_two_water.nrg", "mbx.json");
    derivatives();
    input_checks();
}
