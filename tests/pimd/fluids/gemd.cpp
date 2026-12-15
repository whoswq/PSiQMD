// Legacy single-point comparison plus independent perturbations for the two-cell LJ kernel.
#include <cmath>
#include <fstream>
#include <limits>
#include <nlohmann/json.hpp>

#include "../check.h"
#include "model/pair/LennardJonesGemd.h"

namespace {
using namespace psiqmd::pimd;

void near(Real value, Real reference, const char* label, Real tolerance = 1.e-12) {
    check(std::abs(value - reference) <= tolerance * (1 + std::abs(reference)), label);
}

void check_derivatives(LennardJonesGemd& model, Array r, Array xi, Matrix3 a, Matrix3 b, bool transfer = true) {
    const auto result = model.evaluate(r, xi, a, b);
    for (Real h : {1.e-5, 5.e-6}) {
        auto difference = [&](Real& value) {
            const Real original = value;
            value               = original + h;
            const Real plus     = model.evaluate(r, xi, a, b).energy;
            value               = original - h;
            const Real minus    = model.evaluate(r, xi, a, b).energy;
            value               = original;
            return (plus - minus) / (2 * h);
        };
        for (std::size_t i = 0; i < r.size(); ++i) {
            near(difference(r[i]), result.gradient[i], "GEMD Cartesian derivative", 1.e-7);
        }
        if (transfer) {
            for (std::size_t i = 0; i < xi.size(); ++i) {
                near(difference(xi[i]), result.xi_gradient[i], "GEMD transfer derivative", 1.e-7);
            }
        }

        // A common left strain acts on both boxes and the shared positions.
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                const auto strained = [&](Real delta) {
                    auto first    = a;
                    auto second   = b;
                    auto position = r;
                    for (int k = 0; k < 3; ++k) {
                        first[3 * i + k] += delta * a[3 * j + k];
                        second[3 * i + k] += delta * b[3 * j + k];
                    }
                    for (std::size_t k = 0; k < r.size(); k += 3) { position[k + i] += delta * r[k + j]; }
                    return model.evaluate(position, xi, first, second).energy;
                };
                const auto derivative = (strained(h) - strained(-h)) / (2 * h);
                near(derivative, result.virial[0][3 * i + j] + result.virial[1][3 * i + j], "GEMD affine derivative",
                     1.e-6);
            }
        }
    }
}
}  // namespace

int main() {
    using namespace psiqmd::pimd;
    std::ifstream    file(FLUID_DATA "/gemd.json");
    const auto       data     = nlohmann::json::parse(file);
    const auto&      input    = data.at("input");
    const auto&      expected = data.at("expected");
    const auto&      p        = input.at("parm");
    const auto       r        = input.at("position").get<Array>();
    const auto       xi       = input.at("xi").get<Array>();
    const auto       first    = input.at("box1").get<Matrix3>();
    const auto       second   = input.at("box2").get<Matrix3>();
    GemdParameters   params{p.at("epsilon"),
                            p.at("sigma"),
                            p.at("soft_cutoff"),
                            p.at("r_cutoff"),
                            p.at("ghost_cutoff"),
                            p.at("xi_barrier_height"),
                            p.at("xi_barrier_steepness"),
                            p.at("xi_wall_k"),
                            p.at("tail_correction")};
    LennardJonesGemd model(params);
    const auto       result = model.evaluate(r, xi, first, second);
    near(result.energy, expected.at("energy"), "GEMD baseline energy");
    const auto& gradient = expected.at("gradient");
    for (std::size_t i = 0; i < r.size(); ++i) { near(result.gradient[i], gradient.at(i), "GEMD baseline gradient"); }
    for (std::size_t i = 0; i < xi.size(); ++i) {
        near(result.xi_gradient[i], gradient.at(r.size() + i), "GEMD baseline Xi");
    }
    for (int i = 0; i < 9; ++i) {
        near(result.virial[0][i], expected.at("virial_box1").at(i), "GEMD box 1");
        near(result.virial[1][i], expected.at("virial_box2").at(i), "GEMD box 2");
    }

    check_derivatives(model, r, xi, first, second);
    // Isolate each cell with endpoint weights. The barrier changes branch
    // at the two endpoints, so do not straddle them with a central Xi probe.
    check_derivatives(model, r, {1, 1}, first, second, false);
    check_derivatives(model, r, {0, 0}, first, second, false);
    Matrix3 tilted = first;
    tilted[1]      = 1.25;
    check_derivatives(model, {0, 0, 0, 1, 8, .3, 2.5, 2, 1}, {-.2, .4, 1.1}, tilted, second);

    params.tail_correction   = false;
    params.xi_barrier_height = 0;
    LennardJonesGemd bare(params);
    // The pair lies inside box 1's cutoff only. Its Xi derivative survives
    // even at vanishing Cartesian weight.
    const Array wrapped{0, 0, 0, 8, 0, 0};
    const auto  endpoint = bare.evaluate(wrapped, Array{1, 0}, first, second);
    near(endpoint.energy, 0, "GEMD endpoint energy");
    check(endpoint.xi_gradient[1] < 0 && endpoint.xi_gradient[0] == 0, "GEMD endpoint transfer");
    check_derivatives(bare, wrapped, xi, first, second);
    const auto ghost = bare.evaluate(Array{0, 0, 0, .1, 0, 0}, xi, first, second);
    check(ghost.energy > 0 && ghost.gradient == Array(6, 0), "GEMD constant ghost continuation");

    reject("one Xi", [&] { model.evaluate(r, Array{1}, first, second); });
    reject("nonfinite GEMD Xi",
           [&] { model.evaluate(r, Array{0, std::numeric_limits<Real>::infinity()}, first, second); });
    auto small = first;
    small[0]   = 5;
    reject("shortest lattice", [&] { model.evaluate(r, xi, first, small); });
    near(model.evaluate(r, xi, first, second).energy, result.energy, "GEMD recovery");
    params.soft_cutoff = params.r_cutoff;
    reject("cutoff", [&] { LennardJonesGemd invalid(params); });
}
