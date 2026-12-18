// Exercise the PIMD force request with an uneven batch and a changing orthorhombic cell.
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>

#include "../check.h"
#include "core/evaluation/Evaluation.h"
#include "core/math/constants.h"
#include "model/mbx/MbxModel.h"

namespace {
using namespace psiqmd::pimd;

constexpr std::size_t beads = 5;
constexpr std::size_t ndof  = 256 * 3 * 3;

/// Compare one scalar, atomic gradient vector or whole affine tensor at a time in native MBX units.
struct Errors {
    std::size_t count    = 0;
    std::size_t fallback = 0;
    std::size_t failed   = 0;
    Real        maximum  = 0;

    void compare(const char* frame, ConstView cpu, ConstView gpu, Real scale, std::size_t width) {
        check(cpu.size() == gpu.size() && cpu.size() % width == 0, "batch result shape");
        for (std::size_t i = 0; i < cpu.size(); i += width) {
            Real diff = 0;
            Real a    = 0;
            Real b    = 0;
            for (std::size_t k = i; k < i + width; ++k) {
                diff = std::hypot(diff, (cpu[k] - gpu[k]) * scale);
                a    = std::hypot(a, cpu[k] * scale);
                b    = std::hypot(b, gpu[k] * scale);
            }
            const Real norm = std::max(a, b);
            check(std::isfinite(diff) && std::isfinite(norm), "nonfinite comparison");
            ++count;
            if (norm > 0) { maximum = std::max(maximum, diff / norm); }
            if (diff <= 1.e-9 * norm) { continue; }
            if (diff <= 1.e-12) {
                ++fallback;
            } else if (++failed <= 5) {
                std::cerr << frame << " width=" << width << " index=" << i / width << " error=" << diff
                          << " norm=" << norm << '\n';
            }
        }
    }

    void report(const char* name) const {
        std::cout << name << " count=" << count << " max_rel=" << maximum << " abs_fallback=" << fallback
                  << " failed=" << failed << '\n';
    }
};

// Under common dilation the potential contribution to P*V is -dU/d(log V) = -tr(W)/3.
// Use bead zero at the original geometry to avoid crossing a real-space cutoff.
void pressure_check(MbxModel& gpu, const Array& x, const Array& h, ConstView w) {
    Evaluation request(gpu, {ndof, 3, true, {}}, beads);
    auto       energy = [&](Real delta) {
        const Real factor   = std::exp(delta / 3);
        auto       position = x;
        auto       cell     = h;
        for (auto& r : position) { r *= factor; }
        for (auto& a : cell) { a *= factor; }
        Array values(beads);
        request.evaluate(position, cell, {values, {}, {}, {}, {}});
        return values.front();
    };
    const Real pv = -(w[0] + w[4] + w[8]) / 3;
    for (const Real step : {6.e-7, 3.e-7}) {
        const Real plus  = energy(step);
        const Real minus = energy(-step);
        const Real fd    = -(plus - minus) / (2 * step);
        std::cout << "log_volume_step=" << step << " potential_PV=" << pv << " fd=" << fd
                  << " difference_hartree=" << pv - fd << '\n';
        // Match the separate MBX affine finite-difference check, allowing for mesh discretization.
        check(std::abs(pv - fd) <= 5.e-4, "MBX batch affine pressure sign or normalization");
    }
}

void check_inputs(const MbxModel& cpu, const MbxModel& gpu) {
    auto a = cpu.parameters().at("configuration");
    auto b = gpu.parameters().at("configuration");
    check(a.value("backend", "cpu") == "cpu" && b.at("backend") == "cuda", "expected CPU and CUDA");
    for (auto* settings : {&a, &b}) {
        settings->erase("backend");
        settings->erase("device");
    }
    check(a == b && cpu.batch_size() == 0 && gpu.batch_size() == 4, "expected matching scalar CPU and batched CUDA");
    const auto h = cpu.reference_cell();
    check(cpu.reference_position().size() == ndof && h.size() == 9, "expected periodic 256-water system");
    check(a.at("grid_density_elec") == 2.5 && a.at("grid_density_disp") == 2.5, "expected common PME density 2.5");
    for (int k : {0, 4, 8}) {
        const Real grid = h[k] * units::au_2_ang * 2.5;
        check(int(grid) == 49 && int(grid * 1.001) == 49 && int(grid * 1.02) == 50, "expected PME grid transition");
    }
}
}  // namespace

int main(int argc, char** argv) {
    check(argc == 4, "expected water.nrg cpu.json cuda.json");
    const input::Json section = {
        {"type",      "mbx"  },
        {"input_nrg", argv[1]},
        {"input_mbx", argv[2]}
    };
    MbxModel cpu(section);
    auto     settings      = section;
    settings["input_mbx"]  = argv[3];
    settings["batch_size"] = 4u;
    MbxModel gpu(settings);
    check_inputs(cpu, gpu);

    const EvaluationLayout layout{
        ndof, 3, true, {true, false, true}
    };
    Evaluation        reference(cpu, layout, beads);
    Evaluation        candidate(gpu, layout, beads);
    EvaluationBuffers expected(layout, beads);
    EvaluationBuffers actual(layout, beads);
    Errors            energy;
    Errors            gradient;
    Errors            tensor;
    auto              compare = [&](const char* frame, ConstView position, ConstView cell) {
        reference.evaluate(position, cell, expected.view());
        candidate.evaluate(position, cell, actual.view());
        energy.compare(frame, expected.energy, actual.energy, units::au_2_kcal_per_mol, 1);
        gradient.compare(frame, expected.gradient, actual.gradient, units::au_2_kcal_per_mol / units::au_2_ang, 3);
        tensor.compare(frame, expected.virial, actual.virial, units::au_2_kcal_per_mol, 9);
    };

    const auto h      = cpu.reference_cell();
    const auto origin = cpu.reference_position();
    Array      x(beads * ndof);  // [bead, site, Cartesian component] in bohr
    for (std::size_t b = 0; b < beads; ++b) {
        for (std::size_t k = 0; k < ndof; ++k) { x[b * ndof + k] = origin[k] + b * 0.002 * std::sin(1.25 * k); }
    }
    compare("original", x, h);
    pressure_check(gpu, x, h, actual.virial);

    // A non-power-of-two chunk exercises compact FFT planning and a two-bead tail.
    settings["batch_size"] = 3u;
    MbxModel uneven(settings);
    Evaluation(uneven, layout, beads).evaluate(x, h, actual.view());
    energy.compare("3+2", expected.energy, actual.energy, units::au_2_kcal_per_mol, 1);
    gradient.compare("3+2", expected.gradient, actual.gradient, units::au_2_kcal_per_mol / units::au_2_ang, 3);
    tensor.compare("3+2", expected.virial, actual.virial, units::au_2_kcal_per_mol, 9);

    // Probe requests omit virials. A pressure-only evaluation may omit gradients.
    for (const Derivatives request : {
             Derivatives{true},
             Derivatives{false, false, true}
    }) {
        const EvaluationLayout subset{ndof, 3, true, request};
        Evaluation             probe(gpu, subset, beads);
        EvaluationBuffers      output(subset, beads);
        probe.evaluate(x, h, output.view());
        energy.compare("partial", expected.energy, output.energy, units::au_2_kcal_per_mol, 1);
        if (request.gradient) {
            gradient.compare("probe", expected.gradient, output.gradient, units::au_2_kcal_per_mol / units::au_2_ang,
                             3);
        }
        if (request.virial) { tensor.compare("pressure", expected.virial, output.virial, units::au_2_kcal_per_mol, 9); }
    }

    // Split different waters on the full batch and on the one-bead remainder.
    auto split = x;
    split[3] += h[0];
    split[4 * ndof + 17] -= h[8];
    compare("split waters", split, h);

    auto scaled = h;
    auto y      = x;
    for (auto& r : y) { r *= 1.001; }
    for (auto& a : scaled) { a *= 1.001; }
    compare("same mesh", y, scaled);

    auto diagonal = h;
    diagonal[4] *= 1.02;
    y = x;
    for (std::size_t k = 1; k < y.size(); k += 3) { y[k] *= 1.02; }
    compare("49x50x49", y, diagonal);

    diagonal = h;
    y        = x;
    for (auto& r : y) { r *= 1.02; }
    for (auto& a : diagonal) { a *= 1.02; }
    compare("50x50x50", y, diagonal);

    auto shear = h;
    shear[1]   = 0.05;
    reject<std::exception>("orthorhombic", [&] { candidate.evaluate(x, shear, actual.view()); });
    y.back() = std::numeric_limits<Real>::quiet_NaN();
    reject<std::domain_error>("nonfinite", [&] { candidate.evaluate(y, h, actual.view()); });
    compare("restored", x, h);

    energy.report("energy");
    gradient.report("gradient");
    tensor.report("virial");
    return energy.failed || gradient.failed || tensor.failed;
}
