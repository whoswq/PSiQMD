// Independent energies, analytic limits and derivatives for the structured model factory.
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>

#include "../check.h"
#include "core/math/constants.h"
#include "model/ModelFactory.h"

namespace {
using namespace psiqmd::pimd;
using input::Json;

void near(Real actual, Real expected, Real tolerance = 1e-12) {
    check(std::abs(actual - expected) <= tolerance * (1 + std::abs(expected)), "analytic reference mismatch");
}

struct Value {
    Real  energy;
    Array gradient;
    Array hessian;
};

Value evaluate(AbstractModel& model, const Array& q) {
    Value value{0, Array(q.size(), 23), Array(q.size() * q.size(), 23)};
    model.evaluate({q, {}}, {value.energy, value.gradient, value.hessian, {}, {}});
    return value;
}

void derivatives(AbstractModel& model, const Array& q) {
    const auto value = evaluate(model, q);
    Real       energy;
    Array      hessian(q.size() * q.size(), 42);
    model.evaluate({q, {}}, {energy, {}, {}, {}, {}});
    near(energy, value.energy);
    model.evaluate({q, {}}, {energy, {}, hessian, {}, {}});
    check(value.hessian == hessian, "Hessian-only evaluation");
    for (Real h : {1e-5, 5e-6}) {
        for (std::size_t i = 0; i < q.size(); ++i) {
            auto x = q;
            x[i] += h;
            const auto plus = evaluate(model, x);
            x[i] -= 2 * h;
            const auto minus = evaluate(model, x);
            near(value.gradient[i], (plus.energy - minus.energy) / (2 * h), 2e-9);
            for (std::size_t j = 0; j < q.size(); ++j) {
                near(value.hessian[i * q.size() + j], (plus.gradient[j] - minus.gradient[j]) / (2 * h), 2e-8);
            }
        }
    }
}

void polynomial() {
    const auto harmonic = create_model({
        {"type", "md1d"}
    });
    near(evaluate(*harmonic, {2}).energy, 2);
    // At x=-2: x²=4, x³=-8 and x⁴=16.
    for (const auto& item : std::array<std::pair<const char*, Real>, 4>{
             {{"#ho", 2}, {"#quartic", 4}, {"#doublewell", 2}, {"#asymmetric_anharmonic", 1.36}}
    }) {
        const auto model = create_model({
            {"type",   "md1d"    },
            {"ffflag", item.first}
        });
        near(evaluate(*model, {-2}).energy, item.second);
        derivatives(*model, {0.37});
    }
    for (const auto* unsupported : {"#morse", "#none"}) {
        reject("ffflag", [&] {
            create_model({
                {"type",   "md1d"     },
                {"ffflag", unsupported}
            });
        });
    }
}

void cosine() {
    const auto model  = create_model({
        {"type",       "cosine"},
        {"mass",       2.0     },
        {"omega",      3.0     },
        {"box_length", 8.0     }
    });
    const auto system = read_model_system(
        {
            {"reader", "cosine"}
    },
        *model);
    near(system.physical_mass.at(0), 2);
    near(model->reference_cell().at(0), 8);
    const auto energy = [&](Real x, Real l) {
        Real u;
        model->evaluate({Array{x}, Array{l}}, {u, {}, {}, {}, {}});
        return u;
    };
    Real  u;
    Array g(1), v(1), dl(1);
    model->evaluate({Array{10}, Array{8}}, {u, g, {}, v, dl});
    near(energy(2, 8), u);
    near(u, 288 / (units::pi * units::pi));
    near(g[0], 72 / units::pi);
    near(v[0], 2 * u);
    for (Real h : {1e-5, 5e-6}) {
        near(g[0], (energy(10 + h, 8) - energy(10 - h, 8)) / (2 * h), 2e-9);
        near(dl[0], (energy(10, 8 + h) - energy(10, 8 - h)) / (2 * h), 2e-9);
        near(v[0], (energy(10 * (1 + h), 8 * (1 + h)) - energy(10 * (1 - h), 8 * (1 - h))) / (2 * h), 2e-9);
    }
    reject("derivative", [&] { model->evaluate({Array{1}, Array{8}}, {u, {}, g, {}, {}}); });
    reject("cell", [&] { energy(1, 0); });
    reject("omega", [] {
        create_model({
            {"type",  "cosine"},
            {"omega", -1      }
        });
    });
}

void bridge() {
    const auto     fixed  = create_model({
        {"type", "oho"}
    });
    const auto     mobile = create_model({
        {"type",    "oho"          },
        {"variant", "#mobile_oo_2d"}
    });
    const auto     three  = create_model({
        {"type",    "oho"                       },
        {"variant", "#three_site_collinear_3dof"}
    });
    constexpr Real ang    = units::au_2_ang;
    constexpr Real mp     = units::proton_mass / units::electron_mass;
    constexpr Real mh     = 2.3;
    constexpr Real mo     = 15.879368922;
    const auto     mass   = read_model_system(
        {
            {"reader", "oho"}
    },
        *mobile);
    check(mass.dimension == 2, "mobile OHO internal dimension");
    near(mass.physical_mass.at(0), mp * mo * mh / (2 * (2 * mo + mh)));
    near(mass.physical_mass.at(1), mp * mo / 2);
    near(fixed->default_system().physical_mass.at(0), mp * mh);
    // Reference minima and barrier from opendf test_oho_forcefield in physical units.
    near(fixed->reference_position().at(0) * ang, 0.193148, 1e-6);
    near(evaluate(*fixed, {0}).energy * units::au_2_ev, 0.197643, 1e-6);
    near(mobile->reference_position().at(0) * ang, 0.519879038, 2e-8);
    near(mobile->reference_position().at(1) * ang, 2.576340066, 2e-8);
    const auto q = three->reference_position();
    near(mo * (q[0] + q[2]) + mh * q[1], 0);
    for (const auto* ptr : {&fixed, &mobile, &three}) {
        const auto v = evaluate(**ptr, (*ptr)->reference_position());
        near(v.energy, 0);
        for (Real g : v.gradient) { near(g, 0); }
    }

    // Compare two evaluations of the same bridge translated by a free center of mass.
    const Array site{0.2, 2.9, 5.1};
    const Array internal{0.5, 4.9};
    const auto  v = evaluate(*three, site);
    near(v.energy, evaluate(*mobile, internal).energy);
    near(v.energy, evaluate(*mobile, {-0.5, 4.9}).energy);
    near(v.energy, evaluate(*three, {1.2, 3.9, 6.1}).energy);
    near(v.gradient[0] + v.gradient[1] + v.gradient[2], 0);
    for (int i = 0; i < 9; i += 3) { near(v.hessian[i] + v.hessian[i + 1] + v.hessian[i + 2], 0); }
    derivatives(*three, site);
    derivatives(*mobile, internal);
    derivatives(*fixed, {0.2});
    const auto short_oo = create_model({
        {"type",              "oho"},
        {"oxygen_distance_a", 2.0  }
    });
    near(short_oo->reference_position().at(0), 0);
    reject<std::domain_error>("bridge", [&] { evaluate(*fixed, {3}); });
    reject<std::domain_error>("bridge", [&] { evaluate(*mobile, {4, 4}); });
    reject<std::domain_error>("bridge", [&] { evaluate(*three, {1, 0, 2}); });
    reject("mass_mp", [] {
        create_model({
            {"type",    "oho"          },
            {"variant", "#mobile_oo_2d"},
            {"mass_mp", 2              }
        });
    });
    reject("variant", [] {
        create_model({
            {"type",    "oho"    },
            {"variant", "unknown"}
        });
    });
}
}  // namespace

int main() {
    polynomial();
    cosine();
    bridge();
}
