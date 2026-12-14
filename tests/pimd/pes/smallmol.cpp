// opendf d26e2b6e test_smallmol_output_contract and test_forcefield_migration.
// The six original baseline records in historical.json are in Fortran storage
// order. opendf.json is a separate snapshot of all three requests evaluated by
// the unmodified Fortran kernels at those exact positions (ifx -O3 -fp-model precise).
#include <fstream>
#include <nlohmann/json.hpp>

#include "core/evaluation/Evaluation.h"
#include "reference.h"

extern "C" {
extern int pimd_pes_error;
void       h2opot_ccall(double*, double*, double*, double*, int*);
void       h2o2_pot_cart_ccall(double*, double*, double*, double*, int*);
void       nh3_pot_cart_ccall(double*, double*, double*, double*, int*);
void       ch2o_pot_cart_ccall(double*, double*, double*, double*, int*);
void       ch4_pot_cart_ccall(double*, double*, double*, double*, int*);
void       h5o2_pot_cart_ccall(double*, double*, double*, double*, int*);
void       pes_hcho_pot_cart_b_dv(double*, double*, double*, double*);
}

namespace {
using Json = nlohmann::json;
using Raw  = void (*)(double*, double*, double*, double*, int*);
struct Model {
    MolecularSpecies species;
    const char*      name;
    Raw              raw;
    bool             position_first;
};

constexpr Model models[] = {
    {MolecularSpecies::h2o,  "h2o",  h2opot_ccall,        false},
    {MolecularSpecies::h2o2, "h2o2", h2o2_pot_cart_ccall, true },
    {MolecularSpecies::nh3,  "nh3",  nh3_pot_cart_ccall,  false},
    {MolecularSpecies::ch2o, "ch2o", ch2o_pot_cart_ccall, true },
    {MolecularSpecies::ch4,  "ch4",  ch4_pot_cart_ccall,  false},
    {MolecularSpecies::h5o2, "h5o2", h5o2_pot_cart_ccall, true }
};
constexpr Real sentinel = 12345.25;

void check_raw(Model model, Array x, int order) {
    const auto input = x;
    const auto n     = x.size();
    auto       call  = [&](Array& g, Array& h) {
        Real v = sentinel;
        if (model.position_first) {
            model.raw(x.data(), &v, g.data(), h.data(), &order);
        } else {
            model.raw(&v, g.data(), h.data(), x.data(), &order);
        }
        check(input == x, "raw PES changed input");
        check(std::isfinite(v) && v != sentinel, "raw energy");
        return v;
    };
    Array      g(n, sentinel), h(n * n, sentinel);
    const auto reference = call(g, h);
    Array      short_g(order >= 1 ? n : 1, sentinel), short_h(order == 2 ? n * n : 1, sentinel);
    check(call(short_g, short_h) == reference, "raw minimal energy");
    check(
        std::equal(short_g.begin(), short_g.end(), g.begin()) && std::equal(short_h.begin(), short_h.end(), h.begin()),
        "raw minimal derivatives");
    for (Real x : g) { check(std::isfinite(x) && (x == sentinel) == (order == 0), "raw gradient sentinel"); }
    for (Real x : h) { check(std::isfinite(x) && (x == sentinel) == (order < 2), "raw Hessian sentinel"); }
}

Real tolerance(Real reference) { return 1.e-12 * (1. + std::abs(reference)); }

// Compare each value with the external baseline. Count historical discrepancies
// separately, retaining the original tolerance and H2O2 unit correction.
void compare(const char* field, ConstView values, const Json& frozen, const Json& historical, Real scale = 1.) {
    const auto expected = frozen.at(field).get<Array>();
    const auto old      = historical.at(field).get<Array>();
    check(values.size() == expected.size() && old.size() == values.size(), "reference size");
    std::size_t differences = 0;
    for (std::size_t i = 0; i < values.size(); ++i) {
        near(values[i], expected[i], tolerance(expected[i]), field);
        if (std::abs(values[i] - scale * old[i]) > tolerance(scale * old[i])) {
            check(std::abs(expected[i] - scale * old[i]) > tolerance(scale * old[i]), "new historical mismatch");
            ++differences;
        }
    }
    std::cout << " " << field << " " << differences;
}

// Exchanging identical hydrogens (and the two oxygens for HOOH) and
// translating the molecule must commute with both Cartesian derivatives.
void check_symmetry(MolecularSpecies species, AbstractModel& pes, const Array& x, Real energy, ConstView g,
                    ConstView h) {
    const auto               n = x.size();
    std::vector<std::size_t> atoms(n / 3);
    std::iota(atoms.begin(), atoms.end(), 0);
    if (species == MolecularSpecies::h2o2) {
        std::reverse(atoms.begin(), atoms.end());
    } else if (species == MolecularSpecies::h2o) {
        std::swap(atoms.front(), atoms.back());
    } else if (species == MolecularSpecies::nh3) {
        std::rotate(atoms.begin() + 1, atoms.begin() + 2, atoms.end());
    } else {
        std::iter_swap(atoms.end() - 1, atoms.end() - 2);
    }
    const auto                index = [&](std::size_t i) { return 3 * atoms[i / 3] + i % 3; };
    const std::array<Real, 3> shift{0.37, -0.19, 0.28};
    Array                     y(n), gy(n), hy(n * n);
    for (std::size_t i = 0; i < n; ++i) { y[i] = x[index(i)] + shift[i % 3]; }
    Real v = sentinel;
    pes.evaluate({y, {}}, {v, gy, hy, {}, {}});
    near(v, energy, 5.e-11, "rigid energy");
    for (std::size_t i = 0; i < n; ++i) {
        near(gy[i], g[index(i)], 2.e-11, "rigid gradient");
        for (std::size_t j = 0; j < n; ++j) {
            near(hy[i * n + j], h[index(i) * n + index(j)], 2.e-10, "rigid Hessian");
            near(h[i * n + j], h[j * n + i], 2.e-10, "Hessian symmetry");
        }
    }

    if (species == MolecularSpecies::nh3) {
        // The original NH3 fit preserves cyclic H permutations but differs
        // under an odd exchange. Pin the defect measured independently with
        // the original opendf gfortran kernels, pending a scientific correction.
        atoms = {0, 1, 3, 2};
        for (std::size_t i = 0; i < n; ++i) { y[i] = x[index(i)]; }
        pes.evaluate({y, {}}, {v, gy, hy, {}, {}});
        Real dg = 0, dh = 0;
        for (std::size_t i = 0; i < n; ++i) {
            dg = std::max(dg, std::abs(gy[i] - g[index(i)]));
            for (std::size_t j = 0; j < n; ++j) {
                dh = std::max(dh, std::abs(hy[i * n + j] - h[index(i) * n + index(j)]));
            }
        }
        near(v - energy, 2.3567730748799524e-6, 1.e-12, "NH3 odd permutation energy discrepancy");
        near(dg, 7.09509565902617e-4, 1.e-12, "NH3 odd permutation gradient discrepancy");
        near(dh, 2.8420556103603972e-2, 1.e-12, "NH3 odd permutation Hessian discrepancy");
    }
}

void check_model(Model model, const Json& old, const Json& frozen) {
    const auto         system = molecular_system(model.species);
    SmallMoleculeModel pes(model.species);
    pes.validate_system(system);
    const auto x           = old.at("position").get<Array>();
    const auto n           = x.size();
    const auto equilibrium = reference_position(model.species);
    check(n == system.ndof() && n == equilibrium.size(), "system size");
    check(pes.capabilities().max_derivative_order == 2, "missing second derivatives");
    // Only the H2O2 reference geometry comes from angstrom coordinates.
    // Compare it in the archive's bohr before adding the archived displacement.
    const Real to_archive = model.species == MolecularSpecies::h2o2 ? 0.529177210544 / 0.52917721042605914 : 1;
    for (std::size_t i = 0; i < n; ++i) {
        near(equilibrium[i] * to_archive + 0.012 * std::sin(0.71 * (i + 1)), x[i], tolerance(x[i]), "position");
    }
    for (int order : {0, 1, 2}) {
        check_raw(model, x, order);
        const auto& oracle   = frozen.at(order);
        auto        position = x;
        Array       g(n, sentinel), h(n * n, sentinel);
        Real        v = sentinel;
        pes.evaluate({position, {}}, {v, order >= 1 ? View(g) : View{}, order == 2 ? View(h) : View{}, {}, {}});
        check(position == x, "adapter changed position");
        const Real expected = oracle.at("energy");
        near(v, expected, tolerance(expected), "energy");
        if (order == 0) { check(g == Array(n, sentinel), "gradient sentinel"); }
        if (order < 2) { check(h == Array(n * n, sentinel), "Hessian sentinel"); }
        if (order == 1) {
            const auto expected_gradient = oracle.at("gradient").get<Array>();
            for (std::size_t i = 0; i < n; ++i) {
                near(g[i], expected_gradient.at(i), tolerance(expected_gradient.at(i)), "gradient");
            }
        }
        if (order == 2) {
            check_symmetry(model.species, pes, x, v, g, h);
            const Real historical = old.at("energy");
            if (std::abs(v - historical) > tolerance(historical)) {
                check(std::abs(expected - historical) > tolerance(historical), "new historical energy mismatch");
            }
            std::cout << model.name << " historical differences at archived coordinates: energy "
                      << (std::abs(v - historical) > tolerance(historical));
            compare("gradient", g, oracle, old);
            Array column_major(n * n);
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = 0; j < n; ++j) { column_major[i + n * j] = h[i * n + j]; }
            }
            compare("hessian", column_major, oracle, old, model.species == MolecularSpecies::h2o2 ? 0.5291772109 : 1.);
            std::cout << '\n';

            const EvaluationLayout layout{
                n, 3, false, {false, true}
            };
            EvaluationBuffers output(layout, 1);
            Evaluation(pes, layout, 1).evaluate(x, {}, output.view());
            check(output.energy[0] == v && output.gradient.empty() && output.hessian == h, "Hessian-only request");
            // Reuse this model for dynamics after an explicit second-derivative request.
            const EvaluationLayout md_layout{n, 3, false, {true}};
            Evaluation             md(pes, md_layout);
            EvaluationBuffers      force(md.sizes());
            check(force.hessian.capacity() == 0, "MD allocated Hessian storage");
            md.bind(x, {}, force.view());
            md.evaluate();
            const Real expected_energy = frozen.at(1).at("energy");
            near(force.energy[0], expected_energy, tolerance(expected_energy), "energy after Hessian request");
            const auto expected_gradient = frozen.at(1).at("gradient").get<Array>();
            for (std::size_t i = 0; i < n; ++i) {
                near(force.gradient[i], expected_gradient[i], tolerance(expected_gradient[i]), "MD gradient");
            }
            if (model.species == MolecularSpecies::ch2o) {
                // Also exercise the legacy 12-direction entry against an
                // asymmetric geometry before switching to the H5O2 AD stack.
                Array collinear{1, 0, 0, 0, 0, 0, 0, 1, 0, -1, 0, 0};
                pes_hcho_pot_cart_b_dv(collinear.data(), &v, g.data(), h.data());
                check(pimd_pes_error != 0, "CH2O second collinear angle");
                pimd_pes_error = 0;
                pes_hcho_pot_cart_b_dv(position.data(), &v, g.data(), h.data());
                check(std::isfinite(v) && std::all_of(h.begin(), h.end(), [](Real y) { return std::isfinite(y); }),
                      "CH2O AD");
            }
        }
    }
    auto wrong      = system;
    wrong.dimension = 1;
    wrong.atom_types.clear();
    reject("three-dimensional", [&] { pes.validate_system(wrong); });
    wrong               = system;
    wrong.atom_types[0] = "X";
    reject("order", [&] { pes.validate_system(wrong); });
    reject("dimensions", [&] { Evaluation(pes, {n + 3, 3, false, {true}}, 1); });
    reject("dimensions", [&] { Evaluation(pes, {n, 1, false, {}}, 1); });
    Real  energy = sentinel;
    Array short_gradient(n - 1);
    reject("shape", [&] { pes.evaluate({x, {}}, {energy, short_gradient, {}, {}, {}}); });
    check(energy == sentinel, "invalid direct request reached the model");
    reject("cell", [&] { validate_potential(pes, {n, 3, true, {}}); });
    reject("virial", [&] {
        validate_potential(pes, {
                                    n, 3, false, {false, false, true}
        });
    });

    const EvaluationLayout layout{n, 3, false, {true}};
    Evaluation             local(pes, layout, 1);
    EvaluationBuffers      output(layout, 1);
    reject<std::domain_error>("coincident", [&] { local.evaluate(Array(n), {}, output.view()); });
    auto bad = x;
    bad[0]   = std::numeric_limits<Real>::infinity();
    reject<std::domain_error>("nonfinite", [&] { local.evaluate(bad, {}, output.view()); });
    if (model.species == MolecularSpecies::ch2o || model.species == MolecularSpecies::ch4 ||
        model.species == MolecularSpecies::nh3) {
        bad.assign(n, 0.);
        for (std::size_t i = 3; i < n; i += 3) { bad[i] = i; }
        if (model.species == MolecularSpecies::nh3) { bad[3] = 1.e-19; }
        reject<std::domain_error>("internal coordinates", [&] { local.evaluate(bad, {}, output.view()); });
        // A failed Fortran call must not poison the next trajectory.
        local.evaluate(x, {}, output.view());
    }
}
}  // namespace

int main(int argc, char** argv) {
    check(argc == 3, "expected historical and pre-migration JSON paths");
    const auto old    = Json::parse(std::ifstream(argv[1]));
    const auto frozen = Json::parse(std::ifstream(argv[2]));
    for (const auto& model : models) {
        try {
            check_model(model, old.at(model.name), frozen.at(model.name));
        } catch (const std::exception& e) {
            std::cerr << model.name << " " << e.what() << '\n';
            return 1;
        }
    }
}
