// Scalar CV contracts. Atom ordering and test geometries follow opendf 5cb1cca7,
// unitests/test_solvers/test_md/test_scalar_collective_variable.cpp.
#include <array>
#include <cmath>
#include <limits>

#include "../check.h"
#include "core/math/constants.h"
#include "solver/cv/ScalarCollectiveVariable.h"

namespace {
using namespace psiqmd::pimd;
using namespace psiqmd::pimd::cv;
using input::Json;

void close(Real actual, Real expected, const char* name, Real tolerance = 1e-12) {
    check(std::abs(actual - expected) <= tolerance * (1 + std::abs(expected)), name);
}

const Json distance = {
    {"type",  "distance"},
    {"atoms", {0, 1}    }
};
const Json difference = {
    {"type",  "distance_difference"},
    {"atoms", {0, 1, 2}            }
};
const Json angle = {
    {"type",  "angle"  },
    {"atoms", {0, 1, 2}}
};
const Json dihedral = {
    {"type",  "dihedral"  },
    {"atoms", {0, 1, 2, 3}}
};
const Json plane = {
    {"type",  "signed_plane_distance"},
    {"atoms", {0, 1, 2, 3}           }
};
const Json component = {
    {"type",             "coordinate_component"},
    {"coordinate_index", 0                     }
};
const Json combination = Json::parse(R"({
    "type":"linear_combination","offset":"-0.1 bohr",
    "terms":[
        {"coefficient":1,"coordinate":{"type":"distance","atoms":[0,2]}},
        {"coefficient":-1,"coordinate":{"type":"distance","atoms":[1,2]}}
    ]
})");

auto make(const Json& node, bool periodic = false) { return make_coordinate(node, "cartesian_atoms", 3, 12, periodic); }

Array jacobian(const Workspace& work) {
    Array                g(12);
    std::array<bool, 12> seen{};
    for (const auto& term : work.entries()) {
        check(!seen.at(term.index), "merged contributions");
        seen[term.index] = true;
        g[term.index]    = term.derivative;
    }
    return g;
}

void derivatives(const Array& position, const Array& cell, const Json& node) {
    const auto            cv = make(node, !cell.empty());
    Workspace             work(cv->capacity());
    const GeometryContext geometry(cell);
    cv->evaluate(position, geometry, work);
    const auto g      = jacobian(work);
    const Real affine = work.affine();
    const auto delta  = [&](Real x, Real y) { return cv->period() == 0 ? x - y : std::remainder(x - y, cv->period()); };
    for (Real e : {1e-5, 1e-6}) {
        for (std::size_t i = 0; i < g.size(); ++i) {
            auto x = position;
            x[i] += e;
            cv->evaluate(x, geometry, work);
            const Real plus = work.value();
            x[i]            = position[i] - e;
            cv->evaluate(x, geometry, work);
            close(delta(plus, work.value()) / (2 * e), g[i], "Jacobian", 5e-9);
        }
        auto dilated = [&](Real strain) {
            auto x = position;
            auto h = cell;
            for (auto& v : x) { v *= std::exp(strain); }
            for (auto& v : h) { v *= std::exp(strain); }
            cv->evaluate(x, GeometryContext(h), work);
            return work.value();
        };
        close(delta(dilated(e), dilated(-e)) / (2 * e), affine, "affine derivative", 5e-9);
    }
}

void geometric_cases() {
    const std::array<Json, 7> definitions = {difference, component, distance, angle, dihedral, combination, plane};
    const Array               x           = {.2, .1, -.3, 1, -.4, .2, 1.8, .7, -.1, 2.4, 1.1, 1.2};
    const Array               h           = {4, 3.7, .2, 0, 1.1, .4, 0, 0, 3.2};
    Array                     moved       = {.45, .2, 1.1, .25, .35, .45, 1.35, .55, .35, .10, 1.4, .70};
    const auto                initial     = moved;
    for (int d = 0; d < 3; ++d) {
        moved[d] += h[3 * d];
        moved[6 + d] -= h[3 * d + 1];
        moved[9 + d] += h[3 * d + 2];
    }
    for (int i = 0; i < 7; ++i) {
        const auto& node = definitions[i];
        check(make(node)->type_id() == i, "stable type ID");
        derivatives(x, {}, node);
        if (node == component) { continue; }
        derivatives(moved, h, node);
        auto                  cv = make(node, true);
        Workspace             work(cv->capacity());
        const GeometryContext geometry(h);
        cv->evaluate(initial, geometry, work);
        const auto g      = jacobian(work);
        const Real before = work.value();
        cv->evaluate(moved, geometry, work);
        close(work.value(), before, "translation");
        const auto translated = jacobian(work);
        for (int k = 0; k < 12; ++k) { close(translated[k], g[k], "translated Jacobian"); }
    }
}

void reference_values() {
    const Array           x = {0, 0, 2, 0, 0, 0, 1, 0, 0, 0, 1, 0};
    const GeometryContext geometry({});
    Workspace             work(12);
    const auto            value = [&](const Json& node) {
        make(node)->evaluate(x, geometry, work);
        return work.value();
    };
    close(value(plane), 2, "plane orientation");
    Json inverted     = plane;
    inverted["atoms"] = {0, 1, 3, 2};
    close(value(inverted), -2, "permuted orientation");
    close(value(dihedral), -units::half_pi, "dihedral sign");
    close(make(dihedral)->period(), units::two_pi, "period");
    close(value(angle), units::half_pi, "right angle");
    close(value(difference), std::sqrt(5.) - 1, "distance order");
    const auto g = jacobian(work);
    close(value(combination), std::sqrt(5.) - 1.1, "composition");
    close(work.affine(), std::sqrt(5.) - 1, "unscaled offset");
    const auto summed = jacobian(work);
    for (int i = 0; i < 12; ++i) { close(g[i], summed[i], "composition derivative"); }
    const auto definition = make(combination)->definition();
    check(definition.at("terms").at(1).at("coordinate").at("implementation_version") == 1, "child version");
    const auto generalized = make_coordinate(component, "generalized_coordinates", 1, 3, false);
    generalized->evaluate(Array{-2, 1, 3}, geometry, work);
    close(work.value(), -2, "signed component");
    check(!generalized->supports_affine(), "generalized affine derivative");
}

void nested_cases() {
    // Three collinear generalized coordinates, xi = 2 H - O1 - O2.
    const Json oho = Json::parse(R"({
        "type":"linear_combination",
        "terms":[
            {"coefficient":2,"coordinate":{"type":"coordinate_component","coordinate_index":1}},
            {"coefficient":-1,"coordinate":{"type":"linear_combination","terms":[
                {"coefficient":1,"coordinate":{"type":"coordinate_component","coordinate_index":0}},
                {"coefficient":1,"coordinate":{"type":"coordinate_component","coordinate_index":2}}
            ]}}
        ]
    })");
    const auto cv  = make_coordinate(oho, "generalized_coordinates", 1, 3, false);
    check(!cv->supports_affine(), "propagate affine capability");
    Workspace             work(cv->capacity());
    const GeometryContext vacuum({});
    cv->evaluate(Array{-2, 0.25, 2}, vacuum, work);
    close(work.value(), 0.5, "OHO coordinate");
    const auto g = jacobian(work);
    check(g[0] == -1 && g[1] == 2 && g[2] == -1, "OHO derivative");

    auto canceled                      = combination;
    canceled["terms"][1]["coordinate"] = canceled["terms"][0]["coordinate"];
    Workspace large(12);
    make(canceled)->evaluate(Array{0, 0, 2, 0, 0, 0, 1, 0, 0, 0, 1, 0}, vacuum, large);
    check(large.entries().empty(), "drop canceled components");
    close(large.value(), -0.1, "constant result");

    // Central differences must take the shortest signed displacement across +/- pi.
    derivatives({0, 1, 0, 0, 0, 0, 1, 0, 0, 1, -1, 0}, {}, dihedral);
}

void image_checks() {
    const Matrix3      h = {4, 3.75, .25, 0, 1, .5, 0, 0, 3};
    const PeriodicCell cell(h);
    // Both 0 and the translation (-1,1,0) give the shortest distance.
    const Vector3 tie = {-.125, .5, 0};
    const auto    raw = cell.displacement(tie);
    check(raw == Vector3{.125, -.5, 0}, "legacy force-field tie");
    reject<std::domain_error>("ambiguous", [&] { cell.unique_displacement(tie); });
    auto near = tie;
    near[1] += 1e-13;
    reject<std::domain_error>("ambiguous", [&] { cell.unique_displacement(near); });
    near[1] += 1e-6;
    close(cell.unique_displacement(near)[1], near[1] - 1, "resolved image");
    // Large integral translates can exceed the force-field grid precision.
    close(cell.unique_displacement({4e8 + 0.25, 0, 0})[0], .25, "large shift");
    const Array           box = {10, 0, 0, 0, 10, 0, 0, 0, 10};
    const GeometryContext ortho(box);
    reject<std::domain_error>("ambiguous", [&] { ortho.displacement({0, 0, 0}, {5, 0, 0}); });
    Array     equal = {0, 0, 0, 2, 0, 0, 1, 0, 0, 0, 0, 0};
    Workspace work(12);
    make(difference, true)->evaluate(equal, ortho, work);
    close(work.value(), 0, "equidistant site");
    equal[6] = 5;
    reject<std::domain_error>("ambiguous", [&] { make(difference, true)->evaluate(equal, ortho, work); });
}

void units_and_validation() {
    close(quantity("-2 angstrom", "length", false), -2 / units::au_2_ang, "length conversion");
    close(quantity("10 kcal/mol/angstrom^2", "length", true),
          10 * units::au_2_ang * units::au_2_ang / units::au_2_kcal_per_mol, "spring conversion");
    close(quantity("0.05 hartree/bohr^2", "length", true), 0.05, "atomic spring");
    close(quantity("-90 deg", "angle", false), -units::half_pi, "angle conversion");
    close(quantity("1 hartree/deg^2", "angle", true), std::pow(180 / units::pi, 2), "angle spring");
    close(quantity("1 hartree", "angle", true), 1, "radian spring");
    close(quantity(0, "dimensionless", true), 0, "zero spring");
    reject("nonnegative", [] { quantity(-1, "length", true); });
    reject("squared length", [] { quantity("1 eV", "length", true); });
    reject("incompatible", [] { quantity("1 angstrom", "angle", false); });
    reject("unknown CV", [] {
        make({
            {"type", "undefined"}
        });
    });
    reject("distinct", [] {
        make({
            {"type",  "angle"  },
            {"atoms", {0, 0, 1}}
        });
    });
    reject("index", [] {
        make({
            {"type",  "distance"},
            {"atoms", {1, 4}    }
        });
    });
    reject("index", [] {
        make({
            {"type",  "distance"},
            {"atoms", {0.1, 1}  }
        });
    });
    reject("periodic", [] { make(component, true); });
    reject("singular", [] { GeometryContext geometry(Array{1, 0, 0, 0, 1, 0, 0, 0, 1e-13}); });
    reject("incompatible", [] { make_coordinate(distance, "cartesian_atoms", 1, 4, false); });
    reject("sine_epsilon", [] {
        Json invalid            = angle;
        invalid["sine_epsilon"] = 1;
        make(invalid);
    });
    reject("cartesian", [] { make_coordinate(angle, "generalized_coordinates", 1, 3, false); });
    auto invalid                      = combination;
    invalid["terms"][1]["coordinate"] = dihedral;
    reject("periodic child", [&] { make(invalid); });
    invalid["terms"][1]["coordinate"] = angle;
    reject("value kinds", [&] { make(invalid); });
    const GeometryContext vacuum({});
    Array                 x = {0, 0, 0, 1, 0, 0, 2, 0, 0, 3, 0, 0};
    Workspace             work(12);
    for (const auto& node : {angle, dihedral, plane}) {
        reject<std::domain_error>("collinear", [&] { make(node)->evaluate(x, vacuum, work); });
    }
    x[3] = 0;
    reject<std::domain_error>("singular", [&] { make(distance)->evaluate(x, vacuum, work); });
    x[3] = std::numeric_limits<Real>::quiet_NaN();
    reject<std::domain_error>("singular", [&] { make(distance)->evaluate(x, vacuum, work); });
}
}  // namespace

int main() {
    geometric_cases();
    reference_values();
    nested_cases();
    image_checks();
    units_and_validation();
}
