// Interface tests only. Distinct numeric tags expose layout, optional-output and binding errors.
#include <limits>
#include <memory>

#include "check.h"
#include "core/evaluation/local.h"

namespace {
using namespace psiqmd::pimd;

struct EnergyOnly {
    PotentialCapabilities capabilities() const { return {}; }

    void evaluate(ConfigurationView input, PotentialResult result) {
        check(input.position.size() == 4 && input.cell.empty(), "expected a single isolated configuration");
        check(result.gradient.empty() && result.hessian.empty() && result.virial.empty() &&
                  result.cell_derivative.empty(),
              "unrequested field passed to model");
        result.energy = input.position[3];
    }
};

// Move-only model. Number the calls to ensure that all beads use the same live object.
struct Tagger {
    std::unique_ptr<int> calls = std::make_unique<int>(0);

    PotentialCapabilities capabilities() const { return {2, true, true, true}; }

    static void tag(View output, Real start) {
        for (std::size_t i = 0; i < output.size(); ++i) { output[i] = start + i; }
    }

    void evaluate(ConfigurationView input, PotentialResult result) {
        check(input.position.size() == 4, "position stride");
        if (!input.cell.empty()) { check(input.cell.size() == 4 && input.cell[3] == 7, "shared cell"); }
        result.energy = 100 * ++(*calls) + input.position[0];
        tag(result.gradient, result.energy + 10);
        tag(result.hessian, result.energy + 20);
        tag(result.virial, result.energy + 40);
        tag(result.cell_derivative, result.energy + 50);
    }
};

const EvaluationLayout full{
    4, 2, true, {true, true, true, true}
};
const EvaluationLayout isolated{4, 2, false, {}};
const Array            positions{1, 2, 3, 4, 5, 6, 7, 8};  // [2,4] two consecutive configurations
const Array            cell{6, 0, 0, 7};                   // [2,2] common cell

void check_bindings() {
    EvaluationBuffers results(isolated, 2);
    check(results.energy.size() == 2 && results.gradient.empty() && results.hessian.empty() && results.virial.empty() &&
              results.cell_derivative.empty(),
          "energy-only allocation");
    LocalEvaluator local(bind_potential(EnergyOnly{}), isolated, 2);
    local.evaluate(positions, {}, results.view());
    check(results.energy == Array{4, 8}, "energy-only binding");
    local = LocalEvaluator(bind_potential(Tagger{}), isolated, 2);
    local.evaluate(positions, {}, results.view());
    check(results.energy == Array{101, 205}, "replacement binding");

    // The caller can reuse full storage for an energy-only request without exposing other arrays.
    EvaluationBuffers all(full, 2);
    LocalEvaluator(bind_potential(Tagger{}), full, 2).evaluate(positions, cell, all.view());
    check(all.energy == Array{101, 205}, "per-bead energy");
    check(all.gradient == Array{111, 112, 113, 114, 215, 216, 217, 218}, "gradient order");
    check(all.hessian.size() == 32 && all.hessian[0] == 121 && all.hessian[15] == 136 && all.hessian[16] == 225 &&
              all.hessian[31] == 240,
          "Hessian order");
    check(all.virial == Array{141, 142, 143, 144, 245, 246, 247, 248}, "strain derivative order");
    check(all.cell_derivative == Array{151, 152, 153, 154, 255, 256, 257, 258}, "cell derivative order");
    const auto before = all;
    local.evaluate(positions, {}, {all.energy, {}, {}, {}, {}});
    check(all.energy == Array{301, 405} && all.gradient == before.gradient && all.hessian == before.hessian &&
              all.virial == before.virial && all.cell_derivative == before.cell_derivative,
          "unrequested output changed");

    const EvaluationLayout strain{
        4, 2, false, {false, false, true, false}
    };
    EvaluationBuffers strain_only(strain, 2);
    LocalEvaluator(bind_potential(Tagger{}), strain, 2).evaluate(positions, {}, strain_only.view());
    check(strain_only.virial == before.virial && strain_only.cell_derivative.empty(), "isolated strain");

    EvaluationBuffers empty(full, 0);
    auto              never = bind_potential(Tagger{});
    never.evaluate = [](ConfigurationView, PotentialResult) { throw std::runtime_error("called with zero beads"); };
    LocalEvaluator(never, full, 0).evaluate({}, cell, empty.view());
}

void check_setup() {
    const auto energy = bind_potential(EnergyOnly{});
    reject("function", [&] { LocalEvaluator({}, isolated, 2); });
    reject("gradient", [&] { LocalEvaluator(energy, full, 2); });
    reject("explicit cell", [&] { LocalEvaluator(energy, {4, 2, true, {}}, 2); });
    reject("ndof", [&] { LocalEvaluator(energy, {3, 2, false, {}}, 2); });
    reject("dimension", [&] { EvaluationBuffers({4, 0, false, {}}, 2); });
    auto missing_cell     = full;
    missing_cell.has_cell = false;
    reject("cell_derivative", [&] { EvaluationBuffers(missing_cell, 2); });
    auto limited         = bind_potential(Tagger{});
    limited.capabilities = {1, true, true, true};
    reject("Hessian", [&] { LocalEvaluator(limited, full, 2); });
    limited.capabilities = {2, true, false, true};
    reject("virial", [&] { LocalEvaluator(limited, full, 2); });
    limited.capabilities = {2, true, true, false};
    reject("cell_derivative", [&] { LocalEvaluator(limited, full, 2); });
    limited.capabilities = {2, true, true, true, false};
    LocalEvaluator(limited, full, 2);
    reject("ranks", [&] { LocalEvaluator(limited, full, 2, true); });
    const auto maximum = std::numeric_limits<std::size_t>::max();
    reject<std::overflow_error>("shape", [&] { LocalEvaluator(energy, isolated, maximum); });
    reject<std::overflow_error>("shape", [&] { EvaluationBuffers(full, maximum / 8); });
}

void check_requests() {
    int  calls     = 0;
    auto model     = bind_potential(Tagger{});
    model.evaluate = [&](ConfigurationView, PotentialResult) { ++calls; };
    const LocalEvaluator local(model, full, 2);
    EvaluationBuffers    buffers(full, 2);
    auto                 out = buffers.view();
    reject("position", [&] { local.evaluate(cell, cell, out); });
    reject("cell", [&] { local.evaluate(positions, {}, out); });
    reject("null", [&] { local.evaluate(ConstView(nullptr, positions.size()), cell, out); });
    out.energy = View(nullptr, buffers.energy.size());
    reject("null", [&] { local.evaluate(positions, cell, out); });
    out = buffers.view();
    out.gradient = buffers.virial;
    reject("overlap", [&] { local.evaluate(positions, cell, out); });
    out        = buffers.view();
    out.energy = out.gradient.subspan(1, 2);
    reject("overlap", [&] { local.evaluate(positions, cell, out); });
    out = buffers.view();
    reject("overlap", [&] { local.evaluate(buffers.gradient, cell, out); });
    reject("overlap", [&] { local.evaluate(positions, out.virial.subspan(3, 4), out); });
    out.hessian = {};
    reject("hessian", [&] { local.evaluate(positions, cell, out); });
    out = buffers.view();
    reject("gradient", [&] { LocalEvaluator(model, isolated, 2).evaluate(positions, {}, out); });
    auto invalid   = positions;
    invalid.back() = std::numeric_limits<Real>::infinity();
    reject<std::domain_error>("position", [&] { local.evaluate(invalid, cell, out); });
    invalid         = cell;
    invalid.front() = std::numeric_limits<Real>::quiet_NaN();
    reject<std::domain_error>("cell", [&] { local.evaluate(positions, invalid, out); });
    check(calls == 0, "invalid request reached the model");
    check(buffers.energy == Array{0, 0}, "wrote output before validating request");

    auto broken     = bind_potential(Tagger{});
    broken.evaluate = [](ConfigurationView, PotentialResult result) {
        result.gradient[0] = std::numeric_limits<Real>::quiet_NaN();
    };
    reject<std::domain_error>("gradient", [&] { LocalEvaluator(broken, full, 2).evaluate(positions, cell, out); });
    broken.evaluate = [](ConfigurationView, PotentialResult) { throw std::runtime_error("backend failure"); };
    reject<std::runtime_error>("backend failure",
                               [&] { LocalEvaluator(broken, full, 2).evaluate(positions, cell, out); });
}

}  // namespace

int main() {
    try {
        check_bindings();
        check_setup();
        check_requests();
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
