// Exercise real MD binding, sampling and file publication for all 72 NPT choices.
#include <chrono>
#include <cmath>
#include <filesystem>
#include <limits>

#include "../check.h"
#include "core/io/hdf5_io.h"
#include "cpprun/Simulation.h"
#include "solver/md/MdSolver.h"
#include "solver/md/MdNptIntegrator.h"
#include "solver/md/io/MdInput.h"

namespace {
using namespace psiqmd::pimd;
namespace fs = std::filesystem;
using input::Json;

const System system_data{
    3, {1, 1, 1, 2, 2, 2},
     {"H", "He"},
     {}
};

// Smooth configuration probe with an explicit cell contribution. Reject either
// the second step's evaluation or the cell that follows it in OADBC.
struct Probe final : AbstractModel {
    ModelCapabilities support{1, true, true, false, true, CellVariation::Triclinic};
    int               calls      = 0;
    bool              fail_force = false;
    bool              fail_cell  = false;
    bool              nan_energy = false;
    Real              stiffness  = .4;

    ModelCapabilities capabilities() const override { return support; }
    Array             reference_cell() const override { return {4, 0, 0, 0, 5, 0, 0, 0, 6}; }
    void              validate_cell(ConstView h) const override {
        check(h.size() == 9, "missing cell for validation");
        if (fail_cell && calls == 3) { throw std::runtime_error("injected invalid cell"); }
    }
    void evaluate(ConfigurationView config, ModelResult result) override {
        ++calls;
        if (fail_force && calls == 3) { throw std::runtime_error("injected force failure"); }
        check(result.virial.size() == 9 && result.gradient.size() == 6 && result.hessian.empty(),
              "incorrect NPT request");
        const auto r  = config.position;
        const auto h  = config.cell;
        result.energy = 0;
        std::fill(result.virial.begin(), result.virial.end(), 0);
        for (int i = 0; i < 6; ++i) {
            result.gradient[i] = stiffness * r[i];
            result.energy += .5 * stiffness * r[i] * r[i];
            for (int j = 0; j < 3; ++j) { result.virial[3 * (i % 3) + j] += result.gradient[i] * r[3 * (i / 3) + j]; }
        }
        for (int i = 0; i < 9; ++i) {
            result.energy += .005 * h[i] * h[i];
            for (int j = 0; j < 3; ++j) { result.virial[3 * (i / 3) + j] += .01 * h[i] * h[3 * j + i % 3]; }
        }
        if (nan_energy && calls == 3) { result.energy = std::numeric_limits<Real>::quiet_NaN(); }
    }
};

Json settings(const std::string& method, const std::string& cell, const std::string& drive) {
    auto root                    = input::read_json(R"({
        "solver":{"method":"md","nbead":1,"action":"classical","representation":"cartesian","dt":0.05},
        "barostat":{"type":"flexible","pressure":0.02,"mass":9,
                    "thermostat":{"type":"langevin","gamma":0.6,"interval":3}},
        "thermostat":{"type":"langevin","temperature":0.7,"gamma":0.35,"interval":2},
        "initialization":{"position":[-0.5,0.7,0.1,1.35,-0.75,0.4],"momentum":"thermal"},
        "control":{"type":"time_evolution","nstep":12,"ntraj":1,"initial_sample":true,"sample_interval":1},
        "output":{"frame_fields":["position","momentum","gradient"]}
    })");
    root["solver"]["integrator"] = method;
    auto& barostat               = root["barostat"];
    barostat["pin_type"]         = drive;
    if (cell == "Iso") {
        barostat["type"] = "isotropic";
    } else if (cell == "Diag") {
        barostat["constraint"] = "Diag";
    } else {
        barostat["measure"] = cell;
    }
    return root;
}

void inputs() {
    auto example                      = settings("U_Middle", "MTK", "Ek");
    example["barostat"]["constraint"] = "Upper";
    const auto invalid                = [&](const char* path, Json value, const char* diagnostic) {
        auto root                      = example;
        root[Json::json_pointer(path)] = std::move(value);
        reject(diagnostic, [&] { read_md_parameters(root, system_data); });
    };
    invalid("/solver/nbead", 2u, "nbead 1");
    invalid("/solver/integrator", "BAOAB", "unsupported NPT");
    invalid("/solver/integrator", "OBABO", "unsupported NPT");
    invalid("/thermostat/type", "chain", "langevin");
    invalid("/thermostat/interval", 0u, "interval");
    invalid("/barostat/type", "isotropic", "without constraint");
    invalid("/barostat/constraint", "Symm", "Diag or Upper");
    invalid("/barostat/constraint", "Diag", "requires Upper");
    invalid("/barostat/measure", "unweighted", "MTK or QR");
    invalid("/barostat/pin_type", "scalar", "Ek or kT");
    invalid("/barostat/pressure", "1 kPa", "unsupported input unit");
    invalid("/barostat/pressure", std::numeric_limits<Real>::infinity(), "finite numbers");
    invalid("/barostat/mass", 0, "positive");
    invalid("/barostat/mass", Json::array({1, 2, 3}), "finite numbers");
    invalid("/barostat/thermostat/type", "nhc", "langevin");
    invalid("/barostat/thermostat/temperature", "10 K", "unsupported field");
    invalid("/barostat/thermostat/gamma", -1, "positive");
    invalid("/barostat/thermostat/interval", 0u, "interval");
    invalid("/barostat/thermostat/interval", 1.5, "unsigned integer");
    auto missing = example;
    missing.erase("thermostat");
    reject("NPT requires", [&] { read_md_parameters(missing, system_data); });
    auto system      = system_data;
    system.dimension = 2;
    reject("three spatial dimensions", [&] { read_md_parameters(example, system); });
    system.dimension = 3;
    system.physical_mass[1] *= 2;
    reject("scalar physical mass", [&] { read_md_parameters(example, system); });

    const auto ext_pressure = [&](const char* value) {
        auto root                    = example;
        root["barostat"]["pressure"] = value;
        return read_md_parameters(root, system_data).barostat->ext_pressure;
    };
    // CODATA 2022, one hartree per cubic bohr in pascal.
    constexpr Real bohr   = 5.29177210544e-11;
    constexpr Real pascal = bohr * bohr * bohr / 4.3597447222060e-18;
    check(ext_pressure("0 bar") == 0 && ext_pressure("-1 au") == -1, "signed pressure");
    for (const auto* load : {"101325 Pa", "1.01325 bar", "1 atm", "0.000101325 GPa"}) {
        check(std::abs(ext_pressure(load) / (101325 * pascal) - 1) < 2e-15, "pressure conversion");
    }
}

void run(const TrajectoryGroups& groups, const Json& root, Probe& model, const fs::path& directory, int calls,
         bool success = true) {
    check(fs::create_directory(directory), "NPT output directory");
    MdSolver solver(root, system_data, model, directory.string(), 1807);
    model.calls = 0;
    check(Simulation::run_trajectories(groups, solver) == success, "unexpected NPT run status");
    check(model.calls == calls, "sampling, restart or checkpoint changed force count");
    if (!success) { check(solver.current_step() == 2, "failed at wrong step"); }
}

// Read only the physical state of the file, independently of MdIO.
MdTrajectory from_arrays(const fs::path& directory, CellMode mode, bool restore_rng) {
    auto         file = h5::open_file_readonly(directory / "checkpoint_000000.h5");
    MdTrajectory result{RunState(1807, 0), MdState(6)};
    auto&        state  = result.state;
    auto&        piston = state.npt.emplace(mode).piston_momentum;
    state.cell.cell.resize(9);
    h5::read_dataset(file, "position", {6}, state.particles.position);
    h5::read_dataset(file, "momentum", {6}, state.particles.momentum);
    h5::read_dataset(file, "cell", {9}, state.cell.cell);
    h5::read_dataset(file, "piston_momentum", {piston.size()}, piston);
    if (restore_rng) {
        RandomWords words;
        h5::read_dataset(file, "rng_state", {words.size()}, words);
        result.run.rng = deserialize_engine(words);
    }
    return result;
}

void compare_runs(const TrajectoryGroups& groups, const fs::path& directory, const std::string& method,
                  const std::string& cell, const std::string& drive, Step cut) {
    const int count = method == "OCDAB" || method == "ODABC" ? 2 : 1;
    auto      root  = settings(method, cell, drive);
    Probe     model;
    check(fs::create_directory(directory), "NPT comparison directory");
    root["control"]["nstep"]              = cut;
    root["control"]["sample_interval"]    = 2u;
    root["output"]["checkpoint_interval"] = 3u;
    run(groups, root, model, directory / "first", 1 + cut * count);

    root.erase("initialization");
    root["control"]["nstep"]           = 7u;
    root["control"]["sample_interval"] = 0u;
    root["control"]["initial_sample"]  = false;
    root.erase("output");
    const auto params = read_md_parameters(root, system_data);
    for (bool restore : {false, true}) {
        root["restart"] = {
            {"file",        (directory / "first").string()},
            {"restore_rng", restore                       }
        };
        const auto out = directory / (restore ? "saved_rng" : "new_rng");
        run(groups, root, model, out, 1 + 7 * count);
        const auto actual = from_arrays(out, params.barostat->mode, true);

        // Reference a fresh seven-step run, including the first force and both due baths.
        // A cut after step four exercises the live piston following a final GROMACS bath.
        auto                   expected = from_arrays(directory / "first", params.barostat->mode, restore);
        auto&                  state    = expected.state;
        const EvaluationLayout layout{
            6, 3, true, {true, false, true}
        };
        Evaluation evaluation(model, layout);
        evaluation.bind(state.particles.position, state.cell.cell,
                        {state.force.energy, state.force.gradient, {}, state.npt->virial, {}});
        initialize_npt(params, state, evaluation);
        for (Step step = 1; step <= 7; ++step) {
            expected.run.next_step = step;
            integrate_npt_step(params, expected, evaluation);
        }
        check(actual.run.rng == expected.run.rng && actual.state.cell.cell == state.cell.cell &&
                  actual.state.particles.position == state.particles.position &&
                  actual.state.particles.momentum == state.particles.momentum &&
                  actual.state.npt->piston_momentum == state.npt->piston_momentum,
              "NPT restart differs from fresh dynamics with the same physical inputs");
    }
}

// A transient NaN in the energy does not affect propagation. The next force
// overwrites it unless a scheduled check, sample or checkpoint intervenes.
void scheduled_checks(const TrajectoryGroups& groups, const fs::path& directory) {
    auto  root                 = settings("OADBC", "MTK", "Ek");
    auto& control              = root["control"];
    control["nstep"]           = 3u;
    control["initial_sample"]  = false;
    control["sample_interval"] = 0u;
    control["check_interval"]  = 0u;
    root.erase("output");
    Probe model;
    model.nan_energy = true;
    run(groups, root, model, directory / "between-checks", 4);

    control["check_interval"] = 2u;
    run(groups, root, model, directory / "check", 3, false);
    control["check_interval"]  = 0u;
    control["sample_interval"] = 2u;
    run(groups, root, model, directory / "sample", 3, false);
    control["sample_interval"]            = 0u;
    root["output"]["checkpoint_interval"] = 2u;
    run(groups, root, model, directory / "save", 3, false);
    check(!fs::exists(directory / "save" / "checkpoint_000000.h5"), "saved an invalid state");
}

void failures(const TrajectoryGroups& groups, const fs::path& directory) {
    auto root                             = settings("OADBC", "MTK", "Ek");
    root["output"]["checkpoint_interval"] = 1u;
    for (bool force : {true, false}) {
        Probe model;
        model.fail_force = force;
        model.fail_cell  = !force;
        const auto out   = directory / (force ? "force" : "cell");
        run(groups, root, model, out, 3, false);
        auto file       = h5::open_file_readonly(out / "trajectory_000000.h5");
        auto checkpoint = h5::open_file_readonly(out / "checkpoint_000000.h5");
        check(h5::read_attribute<Step>(file, "valid_sample_count") == 2 &&
                  h5::read_attribute<Step>(file, "valid_frame_count") == 2 &&
                  h5::read_attribute<Step>(file, "last_sample_step") == 1 &&
                  h5::read_attribute<Step>(checkpoint, "step") == 1,
              "failed update published");
    }
    for (auto variation : {CellVariation::Fixed, CellVariation::Isotropic, CellVariation::Diagonal}) {
        Probe model;
        model.support.cell_variation = variation;
        reject("cell variation", [&] { MdSolver solver(root, system_data, model, directory.string(), 1); });
    }
    Probe missing;
    missing.support.virial = false;
    reject("virial", [&] { MdSolver solver(root, system_data, missing, directory.string(), 1); });
}
}  // namespace

int main(int argc, char** argv) {
    MpiSession session(argc, argv);
    check(session.size() == 1, "one process required for the NPT checkpoint unit test");
    TrajectoryGroups groups(session, 1, 1);
    const auto       root = fs::temp_directory_path() /
                            ("pimd-npt-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    check(fs::create_directory(root), "temporary output");
    try {
        inputs();
        for (const std::string method :
             {"OABCD", "OACDB", "OCDAB", "ODABC", "OADBC", "OABDC", "U_Middle", "GROMACS_vv", "GROMACS_vv_avek"}) {
            for (const std::string cell : {"Iso", "Diag", "MTK", "QR"}) {
                for (const std::string drive : {"Ek", "kT"}) {
                    const auto name = method + "-" + cell + "-" + drive;
                    compare_runs(groups, root / name, method, cell, drive, 5);
                    if (method == "GROMACS_vv" || method == "GROMACS_vv_avek") {
                        compare_runs(groups, root / (name + "-ou"), method, cell, drive, 4);
                    }
                }
            }
        }
        failures(groups, root);
        scheduled_checks(groups, root);
    } catch (const std::exception& error) {
        std::cerr << root << ' ' << error.what() << '\n';
        return 1;
    }
    fs::remove_all(root);
}
