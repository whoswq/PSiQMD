// Interface tests only. Distinct numeric tags expose layout, optional-output and binding errors.
#include "core/evaluation/Evaluation.h"

#include <cmath>
#include <limits>
#include <memory>

#include "../check.h"

namespace {
using namespace psiqmd::pimd;

struct EnergyOnly final : AbstractModel {
    ModelCapabilities capabilities() const override { return {}; }

    void evaluate(ConfigurationView input, ModelResult result) override {
        check(input.position.size() == 4 && input.cell.empty(), "expected a single isolated configuration");
        check(result.gradient.empty() && result.hessian.empty() && result.virial.empty() &&
                  result.cell_derivative.empty(),
              "unrequested field passed to model");
        result.energy = input.position[3];
    }
};

// Move-only model. Number the calls to ensure that all beads use the same live object.
struct Tagger final : AbstractModel {
    std::unique_ptr<int> calls = std::make_unique<int>(0);

    ModelCapabilities support{2, true, true, true};
    ModelCapabilities capabilities() const override { return support; }
    bool              inject_failure = false;
    bool              inject_nan     = false;

    static void tag(View output, Real start) {
        for (std::size_t i = 0; i < output.size(); ++i) { output[i] = start + i; }
    }

    void evaluate(ConfigurationView input, ModelResult result) override {
        if (inject_failure) { throw std::runtime_error("backend failure"); }
        if (inject_nan) {
            result.gradient[0] = std::numeric_limits<Real>::quiet_NaN();
            return;
        }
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

struct BatchTagger final : AbstractModel {
    std::vector<std::size_t> counts;
    ModelCapabilities        capabilities() const override { return {2, true, true, true}; }
    std::size_t              batch_size() const override { return 3; }
    void evaluate(ConfigurationView, ModelResult) override { throw std::logic_error("unexpected scalar fallback"); }
    void evaluate_batch(ConstView x, ConstView box, ResultsView out) override {
        counts.push_back(out.energy.size());
        check(box.data() == cell.data() && box.size() == 4, "batch cell was offset");
        check(x.size() == 4 * out.energy.size(), "batch position width");
        const auto tag = [&](View field, std::size_t width) {
            check(field.size() == width * out.energy.size(), "batch output width");
            for (std::size_t i = 0; i < field.size(); ++i) { field[i] = x[4 * (i / width)] + i % width; }
        };
        tag(out.energy, 1);
        if (!out.gradient.empty()) {
            tag(out.gradient, 4);
            tag(out.hessian, 16);
            tag(out.virial, 4);
            tag(out.cell_derivative, 4);
        } else {
            check(out.hessian.empty() && out.virial.empty() && out.cell_derivative.empty(), "optional batch outputs");
        }
    }
};

void check_batches() {
    BatchTagger model;
    Array       x(28);
    for (std::size_t i = 0; i < 7; ++i) { x[4 * i] = 100 * i; }
    EvaluationBuffers buffers(full, 7);
    Evaluation(model, full, 7).evaluate(x, cell, buffers.view());
    for (std::size_t i = 0; i < 7; ++i) {
        check(buffers.energy[i] == 100 * i && buffers.gradient[4 * i + 1] == 100 * i + 1 &&
                  buffers.hessian[16 * i + 15] == 100 * i + 15 && buffers.virial[4 * i + 2] == 100 * i + 2 &&
                  buffers.cell_derivative[4 * i + 3] == 100 * i + 3,
              "batch ordering");
    }
    Evaluation(model, full, 0).evaluate({}, cell, {});
    Evaluation(model, {4, 2, true, {}}, 1).evaluate(ConstView(x).first(4), cell, {View(buffers.energy).first(1)});
    check(model.counts == std::vector<std::size_t>{3, 3, 1, 1}, "unexpected batch sizes");
}

void check_bindings() {
    EvaluationBuffers results(isolated, 2);
    check(results.energy.size() == 2 && results.gradient.empty() && results.hessian.empty() && results.virial.empty() &&
              results.cell_derivative.empty(),
          "energy-only allocation");
    EnergyOnly energy;
    Evaluation energy_only(energy, isolated, 2);
    energy_only.evaluate(positions, {}, results.view());
    check(results.energy == Array{4, 8}, "energy-only binding");
    Tagger     model;
    Evaluation local(model, isolated, 2);
    local.evaluate(positions, {}, results.view());
    check(results.energy == Array{101, 205}, "distinct model");

    // The caller can reuse full storage for an energy-only request without exposing other arrays.
    EvaluationBuffers all(full, 2);
    Tagger            all_model;
    Evaluation(all_model, full, 2).evaluate(positions, cell, all.view());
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
    Tagger            strain_model;
    Evaluation(strain_model, strain, 2).evaluate(positions, {}, strain_only.view());
    check(strain_only.virial == before.virial && strain_only.cell_derivative.empty(), "isolated strain");

    EvaluationBuffers empty(full, 0);
    Tagger            never;
    never.inject_failure = true;
    Evaluation(never, full, 0).evaluate({}, cell, empty.view());
}

void check_setup() {
    EnergyOnly energy;
    reject("gradient", [&] { Evaluation(energy, full, 2); });
    reject("explicit cell", [&] { Evaluation(energy, {4, 2, true, {}}, 2); });
    reject("ndof", [&] { Evaluation(energy, {3, 2, false, {}}, 2); });
    reject("dimension", [&] { EvaluationBuffers({4, 0, false, {}}, 2); });
    auto missing_cell     = full;
    missing_cell.has_cell = false;
    reject("cell_derivative", [&] { EvaluationBuffers(missing_cell, 2); });
    Tagger limited;
    limited.support = {1, true, true, true};
    reject("Hessian", [&] { Evaluation(limited, full, 2); });
    limited.support = {2, true, false, true};
    reject("virial", [&] { Evaluation(limited, full, 2); });
    limited.support = {2, true, true, false};
    reject("cell_derivative", [&] { Evaluation(limited, full, 2); });
    limited.support = {2, true, true, true, false};
    Evaluation(limited, full, 2);
    reject("ranks", [&] { Evaluation(limited, full, 2, true); });
    const auto maximum = std::numeric_limits<std::size_t>::max();
    reject<std::overflow_error>("shape", [&] { Evaluation(energy, isolated, maximum); });
    reject<std::overflow_error>("shape", [&] { EvaluationBuffers(full, maximum / 8); });
}

void check_fixed_storage() {
    Tagger            model;
    Evaluation        evaluation(model, full);
    EvaluationBuffers first(full, 1);
    EvaluationBuffers second(full, 1);
    Array             x{1, 2, 3, 4};
    reject("position", [&] { evaluation.bind({}, cell, first.view()); });
    evaluation.bind(x, cell, first.view());
    evaluation.evaluate();
    check(first.energy[0] == 101, "initial binding");
    x[0] = 7;
    evaluation.evaluate(x, cell, second.view());
    evaluation.evaluate();
    check(first.energy[0] == 307 && second.energy[0] == 207, "one-shot replaced binding");
    evaluation.unbind();
    evaluation.bind(x, cell, second.view());
    model.inject_nan = true;
    evaluation.evaluate();
    check(std::isnan(second.gradient[0]) && std::isfinite(first.gradient[0]),
          "bound MD result must reach scheduled checks");
    reject<std::domain_error>("gradient", [&] { evaluation.evaluate(x, cell, second.view()); });
}

void check_requests() {
    Tagger            model;
    const Evaluation  local(model, full, 2);
    EvaluationBuffers buffers(full, 2);
    auto              out = buffers.view();
    reject("position", [&] { local.evaluate(cell, cell, out); });
    reject("cell", [&] { local.evaluate(positions, {}, out); });
    reject("null", [&] { local.evaluate(ConstView(nullptr, positions.size()), cell, out); });
    out.energy = View(nullptr, buffers.energy.size());
    reject("null", [&] { local.evaluate(positions, cell, out); });
    out          = buffers.view();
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
    reject("gradient", [&] { Evaluation(model, isolated, 2).evaluate(positions, {}, out); });
    auto invalid   = positions;
    invalid.back() = std::numeric_limits<Real>::infinity();
    reject<std::domain_error>("position", [&] { local.evaluate(invalid, cell, out); });
    invalid         = cell;
    invalid.front() = std::numeric_limits<Real>::quiet_NaN();
    reject<std::domain_error>("cell", [&] { local.evaluate(positions, invalid, out); });
    check(*model.calls == 0, "invalid request reached the model");
    check(buffers.energy == Array{0, 0}, "wrote output before validating request");

    Tagger broken;
    broken.inject_nan = true;
    reject<std::domain_error>("gradient", [&] { Evaluation(broken, full, 2).evaluate(positions, cell, out); });
    broken.inject_failure = true;
    reject<std::runtime_error>("backend failure", [&] { Evaluation(broken, full, 2).evaluate(positions, cell, out); });
}

}  // namespace

int main() {
    try {
        check_bindings();
        check_batches();
        check_setup();
        check_fixed_storage();
        check_requests();
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
