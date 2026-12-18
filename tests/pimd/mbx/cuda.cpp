// Compare both backends on identical CPU-generated MD frames in native MBX units.
#include <algorithm>
#include <cmath>
#include <iostream>
#include <optional>
#include <string>

#include "../check.h"
#include "core/math/constants.h"
#include "model/mbx/MbxModel.h"
#include "solver/md/MdNvtIntegrator.h"

namespace {
using namespace psiqmd::pimd;

struct Errors {
    std::size_t count    = 0;
    std::size_t fallback = 0;
    std::size_t failed   = 0;
    Real        maximum  = 0;

    void compare(ConstView cpu, ConstView gpu, Real scale, std::size_t width, int frame) {
        check(cpu.size() == gpu.size() && cpu.size() % width == 0, "output shape");
        for (std::size_t i = 0; i < cpu.size(); i += width) {
            Real diff = 0;
            Real a    = 0;
            Real b    = 0;
            for (std::size_t j = i; j < i + width; ++j) {
                diff = std::hypot(diff, (cpu[j] - gpu[j]) * scale);
                a    = std::hypot(a, cpu[j] * scale);
                b    = std::hypot(b, gpu[j] * scale);
            }
            check(std::isfinite(diff) && std::isfinite(a) && std::isfinite(b), "nonfinite MBX comparison");
            const Real norm = std::max(a, b);
            ++count;
            if (norm > 0) { maximum = std::max(maximum, diff / norm); }
            if (diff <= 1.e-9 * norm) { continue; }
            if (diff <= 1.e-12) {
                ++fallback;
            } else {
                if (++failed <= 5) {
                    std::cerr << "frame " << frame << " width " << width << " index " << i / width << " error " << diff
                              << " norm " << norm << '\n';
                }
            }
        }
    }

    void report(const char* name) const {
        std::cout << name << " count=" << count << " max_rel=" << maximum << " abs_fallback=" << fallback
                  << " failed=" << failed << '\n';
    }
};

input::Json section(const char* nrg, const char* path) {
    return {
        {"type",      "mbx"},
        {"input_nrg", nrg  },
        {"input_mbx", path }
    };
}

void cell_changes(MbxModel& cpu, MbxModel& gpu, const Array& cell) {
    auto x      = cpu.reference_position();
    auto larger = cell;
    larger[0] *= 1.001;
    auto skew = cell;
    skew[1]   = 0.05;
    Real   value;
    Real   expected;
    Errors errors;
    auto   compare = [&](const Array& box) {
        cpu.evaluate({x, box}, {expected, {}, {}, {}, {}});
        gpu.evaluate({x, box}, {value, {}, {}, {}, {}});
        errors.compare({&expected, 1}, {&value, 1}, units::au_2_kcal_per_mol, 1, -1);
    };
    compare(cell);
    x[3] += cell[0];  // Split the first water across the boundary at unchanged volume.
    compare(cell);
    x[3] -= cell[0];
    compare(larger);
    reject<std::runtime_error>("orthorhombic", [&] { gpu.evaluate({x, skew}, {value, {}, {}, {}, {}}); });
    compare(cell);
    errors.report("cell changes");
    check(!errors.failed, "periodic CUDA recovery");
}
}  // namespace

int main(int argc, char** argv) {
    check(argc == 4, "expected water.nrg cpu.json cuda.json");
    MbxModel cpu(section(argv[1], argv[2]));
    MbxModel gpu(section(argv[1], argv[3]));
    auto     a = cpu.parameters().at("configuration");
    auto     b = gpu.parameters().at("configuration");
    check(a.value("backend", "cpu") == "cpu" && b.at("backend") == "cuda", "expected CPU and CUDA");
    for (auto* settings : {&a, &b}) {
        settings->erase("backend");
        settings->erase("device");
    }
    check(a == b, "different CPU and GPU settings");

    const auto mass = cpu.default_system().physical_mass;
    const auto cell = cpu.reference_cell();
    check(mass.size() == 18432 && cell.size() == 9, "expected periodic 2048-water system");
    cell_changes(cpu, gpu, cell);
    const EvaluationLayout layout{
        mass.size(), 3, true, {true, false, true}
    };
    Evaluation        reference(cpu, layout);
    Evaluation        candidate(gpu, layout);
    EvaluationBuffers output(layout, 1);
    Array             virial(9);
    Errors            energy;
    Errors            gradient;
    Errors            tensor;
    int               frame       = 0;
    constexpr Real    temperature = 300 / units::au_2_K;
    for (const std::string method : {"velocity_verlet", "BAOAB", "OBABO"}) {
        std::optional<LangevinInput> bath;
        if (method != "velocity_verlet") { bath = LangevinInput{temperature, units::au_2_ps}; }
        const MdParameters params(mass, 0.25 * units::fs, method, bath);
        MdTrajectory       trajectory{RunState(2026, frame), MdState(mass.size())};
        auto&              state = trajectory.state;
        auto&              x     = state.particles.position;
        x                        = cpu.reference_position();
        sample_momenta(mass, temperature, state.particles.momentum, trajectory.run.rng);
        reference.bind(x, cell, {state.force.energy, state.force.gradient, {}, virial, {}});
        reference.evaluate();
        for (int step = 0; step <= 39; ++step) {
            if (step && bath) {
                integrate_nvt_step(params, trajectory, reference);
            } else if (step) {
                integrate_nve_step(params, state, reference);
            } else if (frame) {
                continue;
            }
            candidate.evaluate(x, cell, output.view());
            energy.compare(state.force.energy, output.energy, units::au_2_kcal_per_mol, 1, frame);
            gradient.compare(state.force.gradient, output.gradient, units::au_2_kcal_per_mol / units::au_2_ang, 3,
                             frame);
            tensor.compare(virial, output.virial, units::au_2_kcal_per_mol, 9, frame);
            ++frame;
        }
        reference.unbind();
    }
    energy.report("energy");
    gradient.report("gradient");
    tensor.report("virial");
    return energy.failed || gradient.failed || tensor.failed;
}
