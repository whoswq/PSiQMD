// Run actual NPT solvers with one failed bead and, under MPI, one empty worker.
#include <chrono>
#include <cmath>
#include <filesystem>
#include <limits>

#include "../check.h"
#include "core/io/hdf5_io.h"
#include "core/types/NumericalFailure.h"
#include "cpprun/Simulation.h"
#include "solver/SolverFactory.h"

namespace {
using namespace psiqmd::pimd;
using input::Json;
namespace fs              = std::filesystem;
constexpr auto samples    = "trajectory_000000.h5";
constexpr auto checkpoint = "checkpoint_000000.h5";
const System   particles{
    3, {1, 1, 1},
     {"H"},
     {}
};

enum class Fault { none, initial, force, probe, overflow, numerical, invalid_state, twice, later, backend };

/// A harmonic potential. The call counter belongs to the fault injector and survives cache resets.
struct Model final : AbstractModel {
    explicit Model(Fault fault, bool path) : fault(fault), target(path ? 1 : 0) {}
    Fault       fault;
    std::size_t target;
    int         calls   = 0;
    bool        cleared = false;

    void              begin_trajectory(Step) override { cleared = false; }
    void              reset_evaluation_cache() override { cleared = true; }
    ModelCapabilities capabilities() const override { return {1, true, true, false, true, CellVariation::Triclinic}; }
    Array             reference_cell() const override { return {4, 0, 0, 0, 4, 0, 0, 0, 4}; }
    void              validate_cell(ConstView cell) const override { check(cell.size() == 9, "missing cell"); }

    void evaluate(ConfigurationView c, ModelResult out) override {
        out.energy = 0;
        for (int i = 0; i < 3; ++i) {
            out.gradient[i] = c.position[i];
            out.energy += .5 * c.position[i] * c.position[i];
            if (!out.virial.empty()) {
                for (int j = 0; j < 3; ++j) { out.virial[3 * i + j] = c.position[i] * c.position[j]; }
            }
        }
        if (c.bead != target) { return; }
        const bool measuring = c.use == CacheUse::measurement;
        if (!measuring) { ++calls; }
        if (calls == 6 && !measuring) {
            if (fault == Fault::backend) { throw std::runtime_error("injected backend error"); }
            if (fault == Fault::numerical) { throw NumericalFailure("injected model failure"); }
            if (fault == Fault::invalid_state) { throw InvalidNumericalState("injected invalid state"); }
            // Large finite virial drives the second U_Middle momentum scale past exp(710).
            if (fault == Fault::overflow) { out.virial[0] = 1e10; }
        }
        // One primary request at initialization and one per step. The first failure is at step five.
        if ((fault == Fault::initial && calls == 1) || (fault == Fault::force && calls == 6) ||
            (fault == Fault::probe && measuring && calls == 6) ||
            (fault == Fault::twice && (calls == 6 || calls == 7)) ||
            (fault == Fault::later && (calls == 6 || calls == 10))) {
            out.energy = std::numeric_limits<Real>::quiet_NaN();
        }
    }
};

Json settings(bool path) {
    auto root = input::read_json(R"({
        "solver":{"method":"pimd","nbead":2,"integrator":"U_Middle","dt":0.05,"ppi_estimator_mode":"full"},
        "barostat":{"type":"isotropic","pressure":0.02,"mass":9,"thermostat":{"type":"langevin","gamma":0.6}},
        "thermostat":{"type":"langevin","temperature":0.7,"gamma":0.35},
        "initialization":{"position":[-0.5,0.7,0.1],"momentum":"thermal"},
        "control":{"type":"time_evolution","nstep":7,"ntraj":1,"initial_sample":true,"sample_interval":1,
                   "auto_recovery":true,"context_sstep":3,"max_context_history":1,"max_restart_count":2},
        "output":{"frame_fields":["position","momentum","gradient"],"frame_interval":2}
    })");
    if (path) {
        root["barostat"]["mode_type"] = "reduced";
    } else {
        root["solver"] = input::read_json(R"({"method":"md","nbead":1,"action":"classical",
                                      "representation":"cartesian","integrator":"U_Middle","dt":0.05})");
    }
    return root;
}

void run(const TrajectoryGroups& groups, const fs::path& dir, const Json& root, Fault fault, int expected_calls,
         bool success) {
    check(
        on_root(groups.bead_comm(), "create test directory", [&] { check(fs::create_directories(dir), "directory"); }),
        "setup");
    Model model(fault, root.at("solver").at("method") == "pimd");
    auto  solver = create_solver(root, particles, model, dir.string(), 116);
    check(Simulation::run_trajectories(groups, *solver) == success, "unexpected recovery status");
    if (success && fault != Fault::none) {
        check(all_succeeded(groups.bead_comm(), model.cleared), "missing cache reset on a participant");
    }
    int total;
    MPI_Allreduce(&model.calls, &total, 1, MPI_INT, MPI_SUM, groups.bead_comm());
    check(total == expected_calls, "unexpected force refresh, retry or failed step");
}

RandomWords stream(const fs::path& dir, Step step) {
    auto file = h5::open_file_readonly(dir / checkpoint);
    check(h5::read_attribute<Step>(file, "step") == step, "checkpoint step");
    RandomWords words;
    h5::read_dataset(file, "rng_state", {words.size()}, words);
    return words;
}

void prefix(const h5::File& file, Step end, Step retries) {
    check(h5::read_attribute<Step>(file, "recovery_count") == retries &&
              h5::read_attribute<Step>(file, "valid_sample_count") == end + 1 &&
              h5::read_attribute<Step>(file, "valid_frame_count") == end / 2 + 1 &&
              h5::read_attribute<Step>(file, "last_sample_step") == end &&
              h5::read_attribute<Step>(file, "last_frame_step") == end / 2 * 2,
          "incorrect valid prefix");
    const auto steps  = h5::open_scalar_series<Step>(file, "sample_step", 8);
    const auto frames = h5::open_scalar_series<Step>(file, "frame_step", 4);
    for (Step i = 0; i <= end; ++i) {
        check(h5::read_scalar(steps, i) == i, "sample grid");
        if (i % 2 == 0) { check(h5::read_scalar(frames, i / 2) == i, "frame grid"); }
    }
}

void verify(const fs::path& dir, bool path) {
    // Failure on step five consumes both piston draws and all particle draws.
    // Replaying from three thus uses the same stream length as nine clean steps.
    check(stream(dir / "force", 7) == stream(dir / "clean", 9), "failed attempts must retain consumed draws");
    auto file = h5::open_file_readonly(dir / "force" / samples);
    prefix(file, 7, 1);
    const auto clean  = h5::open_file_readonly(dir / "clean" / samples);
    const auto before = h5::open_scalar_series<Real>(clean, "volume", 10);
    const auto after  = h5::open_scalar_series<Real>(file, "volume", 8);
    for (Step i = 0; i <= 4; ++i) {
        check((h5::read_scalar(before, i) == h5::read_scalar(after, i)) == (i <= 3), "wrong NPT rollback boundary");
    }
    // Failing before the force gather or during PPI measurement on the same step
    // must leave the same restored state and next draws.
    if (path) {
        auto probe = h5::open_file_readonly(dir / "probe" / samples);
        prefix(probe, 7, 1);
        for (const auto* field : {"potential_energy", "volume", "pressure", "force_contraction", "hess_contraction"}) {
            Array a(8);
            Array b(8);
            h5::read_dataset(file, field, {8}, a);
            h5::read_dataset(probe, field, {8}, b);
            check(a == b, "PPI failure changed replay");
            for (Real x : a) { check(std::isfinite(x), "nonfinite replay"); }
        }
    }
    // The second failure occurs on the very first replayed step. The discarded
    // sample and frame at step four must already be outside the published prefix.
    prefix(h5::open_file_readonly(dir / "twice" / samples), 3, 1);
    // Passing a subsequent snapshot at step six must not renew the failure budget.
    prefix(h5::open_file_readonly(dir / "later" / samples), 6, 1);
    prefix(h5::open_file_readonly(dir / "backend" / samples), 4, 0);
    check(!fs::exists(dir / "twice" / checkpoint), "failed trajectory wrote final checkpoint");
    const auto zero = h5::open_file_readonly(dir / "zero" / samples);
    check(h5::read_attribute<Step>(zero, "valid_sample_count") == 7 &&
              h5::read_attribute<Step>(zero, "valid_frame_count") == 0 &&
              h5::read_attribute<Step>(zero, "recovery_count") == 1,
          "recovery before the first periodic snapshot");
}

void exercise(const TrajectoryGroups& groups, const fs::path& dir, bool path) {
    auto root = settings(path);
    for (const auto* key : {"context_sstep", "max_context_history", "max_restart_count", "auto_recovery"}) {
        auto invalid            = root;
        invalid["control"][key] = 0u;
        Model model(Fault::none, path);
        reject(key, [&] { create_solver(invalid, particles, model, dir.string(), 116); });
    }
    run(groups, dir / "force", root, Fault::force, 10, true);
    run(groups, dir / "overflow", root, Fault::overflow, 10, true);
    auto flexible                      = root;
    flexible["barostat"]["type"]       = "flexible";
    flexible["barostat"]["constraint"] = "Diag";
    if (path) { flexible["solver"]["ppi_estimator_mode"] = "off"; }
    run(groups, dir / "flexible", flexible, Fault::overflow, 10, true);
    run(groups, dir / "numerical", root, Fault::numerical, 10, true);
    run(groups, dir / "invalid_state", root, Fault::invalid_state, 10, true);
    if (path) { run(groups, dir / "probe", root, Fault::probe, 10, true); }
    run(groups, dir / "twice", root, Fault::twice, 7, false);
    run(groups, dir / "later", root, Fault::later, 10, false);
    run(groups, dir / "backend", root, Fault::backend, 6, false);
    run(groups, dir / "initial", root, Fault::initial, 1, false);
    auto zero                         = root;
    zero["control"]["initial_sample"] = false;
    zero["control"].erase("context_sstep");
    zero.erase("output");
    run(groups, dir / "zero", zero, Fault::force, 13, true);
    // The step-four disk checkpoint is newer than the step-three memory snapshot.
    auto disk                             = root;
    disk["output"]["checkpoint_interval"] = 4u;
    run(groups, dir / "disk", disk, Fault::force, 9, true);
    root["control"].erase("auto_recovery");
    run(groups, dir / "disabled", root, Fault::force, 6, false);
    root["control"]["nstep"] = 9u;
    run(groups, dir / "clean", root, Fault::none, 10, true);
    check(on_root(groups.bead_comm(), "verify rollback", [&] { verify(dir, path); }), "failed rollback checks");
}
}  // namespace

int main(int argc, char** argv) {
    using namespace psiqmd::pimd;
    MpiSession             session(argc, argv);
    const TrajectoryGroups groups(session, session.size(), 1);
    const auto root = fs::temp_directory_path() /
                      ("pimd-recovery-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    try {
        exercise(groups, root / "pimd", true);
        if (session.size() == 1) { exercise(groups, root / "md", false); }
        if (groups.is_leader()) { fs::remove_all(root); }
    } catch (const std::exception& e) {
        std::cerr << root << ' ' << e.what() << '\n';
        return 1;
    }
}
