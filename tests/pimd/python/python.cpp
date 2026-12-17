// Exercise the public model factory and the same local chunking used on each MPI rank.
#include <pybind11/embed.h>

#include <cmath>
#include <iostream>
#include <limits>
#include <string>

#include "../check.h"
#include "core/evaluation/Evaluation.h"
#include "model/ModelFactory.h"
#include "model/python/PythonModel.h"

namespace {
using namespace psiqmd::pimd;

input::Json parameters(bool periodic, bool batch) {
    input::Json result = {
        {"type",       periodic ? "NPTpyff" : "BOpyff"},
        {"pymod_file", CALLBACKS_DIR "/callbacks.py"  },
        {"rdim",       3u                             },
        {"scale",      0.5                            }
    };
    if (batch) {
        result["batch_mode"] = "#batch";
        result["batch_size"] = 2u;
    }
    return result;
}

void near(Real value, Real expected, const char* message, Real tolerance = 2.e-14) {
    check(std::abs(value - expected) <= tolerance * (1 + std::abs(expected)), message);
}

void check_initialization(const AbstractModel& model, bool periodic) {
    check(model.default_system().physical_mass == Array(3, 1), "physical masses");
    check(model.reference_position() == Array({0, 1, 2}), "negative stride");
    check(model.initial_positions(0, 3) == Array({0, 1, 2, 1, 2, 3, 2, 3, 4}), "cached bead zero");
    check(model.initial_positions(2, 1) == Array({23, 24, 25}), "trajectory index");
    reject<std::runtime_error>("preserve", [&] { model.initial_positions(4, 1); });
    if (periodic) {
        reject<std::runtime_error>("preserve", [&] { model.initial_positions(5, 1); });
    }
    reject<std::runtime_error>("numeric vector", [&] { model.initial_positions(6, 1); });
    reject<std::runtime_error>("nonfinite", [&] { model.initial_positions(7, 1); });
    reject<std::runtime_error>("positive", [&] { model.initial_positions(8, 1); });
    reject<std::runtime_error>("must return", [&] { model.initial_positions(9, 1); });
    check(model.reference_position() == Array({0, 1, 2}), "bad initialization changed reference");
}

void check_derivatives(AbstractModel& model, const Array& position, const Array& cell,
                       const EvaluationBuffers& result) {
    Evaluation        energy(model, {3, 3, !cell.empty(), {}});
    EvaluationBuffers buffer(energy.sizes());
    auto              value = [&](ConstView r, ConstView h) {
        energy.evaluate(r, h, buffer.view());
        return buffer.energy[0];
    };
    const Array x(position.begin(), position.begin() + 3);
    for (const auto step : {1.e-5, 5.e-6}) {
        for (std::size_t i = 0; i < x.size(); ++i) {
            auto r = x;
            r[i] += step;
            const auto plus = value(r, cell);
            r[i] -= 2 * step;
            near((plus - value(r, cell)) / (2 * step), result.gradient[i], "gradient finite difference", 2.e-9);
        }
        for (std::size_t k = 0; k < cell.size(); ++k) {
            auto h = cell;
            h[k] += step;
            const auto plus = value(x, h);
            h[k] -= 2 * step;
            near((plus - value(x, h)) / (2 * step), result.cell_derivative[k], "explicit cell derivative", 2.e-9);
            // Left-multiply both the position and the column lattice by I + t e_i e_j^T.
            const auto i      = k / 3;
            const auto j      = k % 3;
            auto       strain = [&](Real t) {
                auto r       = x;
                auto lattice = cell;
                r[i] += t * x[j];
                for (std::size_t a = 0; a < 3; ++a) { lattice[3 * i + a] += t * cell[3 * j + a]; }
                return value(r, lattice);
            };
            near((strain(step) - strain(-step)) / (2 * step), result.virial[k], "affine derivative", 2.e-9);
        }
    }
}

void check_model(bool periodic, bool batch) {
    auto options = parameters(periodic, batch);
    auto model   = create_model(options);
    check_initialization(*model, periodic);
    check(model->batch_size() == (batch ? 2u : 0u), "batch setting");
    check(model->ensemble_parameters().at("implementation").get<std::string>().find("ForceField_parm") !=
              std::string::npos,
          "callback source");
    check(model->capabilities().max_derivative_order == 1, "Hessian advertised");
    reject("Hessian", [&] {
        Evaluation h(*model, {
                                 3, 3, periodic, {true, true}
        });
    });
    auto cell = model->reference_cell();
    if (periodic) {
        check(cell == Array({7, 0, 0, 0, 7, 0, 0, 0, 7}), "cubic initial cell");
        cell[1] = 0.25;
        cell[2] = -0.5;
    } else {
        reject("virial", [&] {
            Evaluation v(*model, {
                                     3, 3, false, {true, false, true}
            });
        });
    }
    Evaluation        evaluation(*model,
                                 {
                                     3, 3, periodic, {true, false, periodic, periodic}
    },
                                 5);
    EvaluationBuffers result(evaluation.sizes());
    const Array       position{1, -2, 0.25, 4, 0, 3, -2, 1, 7, 0, -3, -6, 1.5, -1, 1};
    evaluation.evaluate(position, cell, result.view());
    for (std::size_t b = 0; b < 5; ++b) {
        Real energy = 0;
        for (const auto h : cell) { energy += 0.25 * h * h; }
        for (std::size_t i = 0; i < 3; ++i) {
            const auto k = 3 * b + i;
            const auto g = 0.5 * (i + 1) * position[k];
            energy += 0.5 * position[k] * g;
            near(result.gradient[k], g, "gradient");
        }
        near(result.energy[b], energy, "energy");
        if (!periodic) { continue; }
        for (std::size_t i = 0; i < 9; ++i) { near(result.cell_derivative[9 * b + i], 0.5 * cell[i], "cell layout"); }
    }
    check_derivatives(*model, position, cell, result);
    check(model->reference_cell() == (periodic ? Array({7, 0, 0, 0, 7, 0, 0, 0, 7}) : Array{}),
          "probe changed reference cell");

    Evaluation failed(*model, {3, 3, periodic, {true}});
    Real       energy = 42;
    Array      gradient(3, 19);
    auto       bad_call = [&](Real sentinel) {
        const Array x{sentinel, 0, 0};
        failed.evaluate(x, cell, {View(&energy, 1), gradient, {}, {}, {}});
    };
    reject<std::runtime_error>("body sentinel", [&] { bad_call(-100); });
    reject<std::runtime_error>("gradient", [&] { bad_call(-101); });
    reject<std::runtime_error>("read-only", [&] { bad_call(-102); });
    reject<std::runtime_error>("energy", [&] { bad_call(-103); });
    reject<std::runtime_error>("status 19", [&] { bad_call(-104); });
    check(energy == 42 && gradient == Array(3, 19), "partial result after exception");
}

void check_invalid() {
    auto options          = parameters(false, false);
    options["batch_size"] = 2u;
    reject("batch_size", [&] { create_model(options); });
    options["batch_mode"] = "#batch";
    options["batch_size"] = 0u;
    reject("batch_size", [&] { create_model(options); });
    options.erase("batch_size");
    options["rdim"] = 2u;
    reject("rdim", [&] { create_model(options); });
    options["rdim"] = 3u;
    const auto a    = create_model(options);
    check(a->batch_size() == std::numeric_limits<std::size_t>::max(), "unlimited local batch");
    options["scale"] = 2;
    const auto  b    = create_model(options);
    const Array x{1, 0, 0};
    for (const auto* instance : {&a, &b, &a}) {
        Real energy = -1;
        (*instance)->evaluate({x, {}}, {energy, {}, {}, {}, {}});
        near(energy, instance == &a ? 0.25 : 1, "independent Python module state");
    }
    options["setup_status"] = 18;
    reject<std::runtime_error>("ForceField_parm returned status 18", [&] { create_model(options); });
    options["pymod_file"] = CALLBACKS_DIR "/missing.py";
    reject<std::runtime_error>("missing.py", [&] { create_model(options); });
}

int check_torch(bool cuda) {
    auto options = parameters(false, true);
    options.erase("batch_size");
    options["pymod_file"] = EXAMPLE_DIR "/torch_harmonic.py";
    options["device"]     = cuda ? "cuda" : "cpu";
    options["stiffness"]  = 0.5;
    try {
        auto              model = create_model(options);
        const Array       x{1, 2, 3, 0, -4, 0};
        Evaluation        evaluation(*model, {3, 3, false, {true}}, 2);
        EvaluationBuffers result(evaluation.sizes());
        evaluation.evaluate(x, {}, result.view());
        check(result.energy == Array({3.5, 4}), "PyTorch energy");
        check(result.gradient == Array({0.5, 1, 1.5, 0, -2, 0}), "PyTorch gradient");
    } catch (const std::runtime_error& error) {
        const std::string message = error.what();
        if (message.find("No module named 'torch'") == std::string::npos &&
            (!cuda || message.find("CUDA requested but unavailable") == std::string::npos)) {
            throw;
        }
        std::cout << message << '\n';
        return 77;
    }
    return 0;
}
}  // namespace

int main(int argc, char** argv) {
    check(argc == 2, "one Python callback scenario required");
    const std::string scenario = argv[1];
    if (scenario == "invalid") {
        check_invalid();
    } else if (scenario == "legacy") {
        const auto session    = acquire_python_runtime();
        auto       options    = parameters(false, false);
        options["pymod_file"] = CALLBACKS_DIR "/legacy.py";
        reject<std::runtime_error>("remove the momentum argument", [&] { create_model(options); });
        check(create_model(parameters(false, false))->default_system().ndof() == 3, "failed constructor recovery");
        check(create_model(parameters(true, false))->default_system().ndof() == 3, "second model");
    } else if (scenario == "external") {
        pybind11::scoped_interpreter caller;
        reject<std::runtime_error>("already running", [&] { create_model(parameters(false, false)); });
        check(Py_IsInitialized(), "closed external interpreter");
    } else if (scenario == "torch" || scenario == "torch_cuda") {
        return check_torch(scenario == "torch_cuda");
    } else {
        check_model(scenario.find("periodic") == 0, scenario.find("batch") != std::string::npos);
    }
    check(!Py_IsInitialized(), "interpreter outlived its final owner");
}
