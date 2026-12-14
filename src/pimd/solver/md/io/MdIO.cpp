#include "solver/md/io/MdIO.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <set>
#include <sstream>

#include "core/io/hdf5_io.h"
#include "core/math/constants.h"
#include "solver/md/MdSolver.h"

namespace psiqmd::pimd {

namespace fs = std::filesystem;
using input::Json;
namespace {
constexpr Step version = 3;
constexpr char units_label[] =
    "atomic units: time, position (bohr), canonical momentum, energy (hartree), positive gradient";
constexpr std::array<const char*, 3> energy_names{"potential_energy", "kinetic_energy", "total_energy"};
constexpr std::array<const char*, 3> frame_names{"position", "momentum", "gradient"};

fs::path file_path(const fs::path& directory, const char* kind, Step id) {
    std::ostringstream name;
    name << kind << '_' << std::setw(6) << std::setfill('0') << id << ".h5";
    return directory / name.str();
}

void write_header(h5::File& file, const char* kind, Step id, const std::string& definition) {
    h5::write_attribute(file, "format_version", version);
    h5::write_attribute(file, "kind", std::string(kind));
    h5::write_attribute(file, "trajectory_id", id);
    h5::write_attribute(file, "units", std::string(units_label));
    h5::write_attribute(file, "physical_constants", std::string(units::constants_version));
    h5::write_attribute(file, "definition", definition);
}

Step capacity(const Schedule& schedule, bool frame) {
    const auto stride = frame ? schedule.frame_interval : schedule.sample_interval;
    return (stride ? schedule.nstep / stride : 0) + (schedule.initial_sample && (!frame || stride));
}

// Check just the published boundary and its parent sample. Earlier rows are never replayed.
Step read_last_frame(h5::File& file, const Json& saved, bool read_momentum, ParticleState& particles, Step nstep) {
    const auto  n       = particles.position.size();
    const auto& solver  = saved.at("solver");
    const auto  frames  = h5::read_attribute<Step>(file, "valid_frame_count");
    const auto  stride  = input::integer(saved.at("output").at("frame_interval"), "frame_interval");
    const bool  initial = saved.at("control").at("initial_sample").get<bool>();
    if (!frames || !stride) { throw std::invalid_argument("no valid frame to import"); }
    const Step rows = nstep / stride + initial;
    if (frames > rows) { throw std::invalid_argument("invalid frame count"); }
    const auto row  = frames - 1;
    const Step step = (row + !initial) * stride;

    const auto interval = input::integer(saved.at("control").at("sample_interval"), "sample_interval");
    const auto samples  = h5::read_attribute<Step>(file, "valid_sample_count");
    if (!interval || stride % interval || !samples || samples > nstep / interval + initial) {
        throw std::invalid_argument("invalid sample count or interval for frame");
    }
    // Each due frame is published before its sample. Reject both missing and extra frames.
    const Step samples_per_frame = stride / interval;
    if (frames != (samples - initial) / samples_per_frame + initial) {
        throw std::invalid_argument("frame count differs from committed sample grid");
    }
    const Real                   dt          = input::number(solver.at("dt"), "solver.dt");
    const auto                   sample_row  = step / interval + initial - 1;
    const auto                   sample_rows = nstep / interval + initial;
    const h5::ScalarSeries<Step> sample_steps(file, "sample_step", {sample_rows}, h5::Access::open);
    const h5::ScalarSeries<Real> sample_times(file, "time", {sample_rows}, h5::Access::open);
    const h5::ScalarSeries<Real> frame_times(file, "frame_time", {rows}, h5::Access::open);
    if (!(dt > 0) || !std::isfinite(step * dt) || h5::read_scalar(sample_steps, sample_row) != step ||
        h5::read_scalar(sample_times, sample_row) != step * dt || h5::read_scalar(frame_times, row) != step * dt) {
        throw std::invalid_argument("invalid frame step or time");
    }
    const h5::ScalarSeries<Step> steps(file, "frame_step", {rows}, h5::Access::open);
    if (h5::read_scalar(steps, row) != step || h5::read_attribute<Step>(file, "last_frame_step") != step) {
        throw std::invalid_argument("invalid last frame step");
    }
    const auto read_field = [&](const char* key, Array& values) {
        if (!file.exist(key)) { throw std::invalid_argument(std::string("no valid frame with ") + key); }
        h5::read_vector(h5::VectorSeries(file, key, {rows, n}, h5::Access::open), row, values);
    };
    read_field("position", particles.position);
    if (read_momentum) { read_field("momentum", particles.momentum); }
    return step;
}
}  // namespace

// Dataset handles are opened once and released before the file is closed.
struct MdIO::Output {
    Output(const fs::path& directory, Step id, const Json& definition, const Schedule& schedule, std::size_t ndof)
        : encoded(definition.dump()), file(h5::create_file(file_path(directory, "trajectory", id))) {
        write_header(file, "trajectory", id, encoded);
        const auto samples = capacity(schedule, false);
        const auto frames  = capacity(schedule, true);
        steps.emplace(h5::create_scalar_series<Step>(file, "sample_step", samples));
        times.emplace(h5::create_scalar_series<Real>(file, "time", samples));
        for (std::size_t i = 0; i < energies.size(); ++i) {
            const auto& selected = definition.at("estimators");
            if (std::find(selected.begin(), selected.end(), energy_names[i]) != selected.end()) {
                energies[i].emplace(h5::create_scalar_series<Real>(file, energy_names[i], samples));
            }
        }
        if (schedule.frame_interval) {
            frame_steps.emplace(h5::create_scalar_series<Step>(file, "frame_step", frames));
            frame_times.emplace(h5::create_scalar_series<Real>(file, "frame_time", frames));
            const auto& selected = definition.at("output").at("frame_fields");
            for (std::size_t i = 0; i < vectors.size(); ++i) {
                if (std::find(selected.begin(), selected.end(), frame_names[i]) != selected.end()) {
                    vectors[i].emplace(h5::create_vector_series(file, frame_names[i], frames, ndof));
                }
            }
        }
    }

    std::string         encoded;
    h5::File            file;
    HighFive::Attribute valid_samples = file.createAttribute("valid_sample_count", Step{0});
    HighFive::Attribute valid_frames  = file.createAttribute("valid_frame_count", Step{0});
    HighFive::Attribute last_sample   = file.createAttribute("last_sample_step", Step{0});
    HighFive::Attribute last_frame    = file.createAttribute("last_frame_step", Step{0});

    // Sample rows contain a step, atomic time and selected energies in energy_names order.
    Step                                                 sample_count = 0;
    std::optional<h5::ScalarSeries<Step>>                steps;
    std::optional<h5::ScalarSeries<Real>>                times;
    std::array<std::optional<h5::ScalarSeries<Real>>, 3> energies;

    // Frame rows form a subset of sample rows. Each selected field has D contiguous components.
    Step                                           frame_count = 0;
    std::optional<h5::ScalarSeries<Step>>          frame_steps;
    std::optional<h5::ScalarSeries<Real>>          frame_times;
    std::array<std::optional<h5::VectorSeries>, 3> vectors;
};

MdIO::MdIO(const Json& root, const System& system, const AbstractModel& model, const MdParameters& params,
           const Schedule& schedule, fs::path directory)
    : system_(system), schedule_(schedule), dt_(params.dt), directory_(std::move(directory)) {
    if (!std::isfinite(schedule.nstep * dt_)) { throw std::invalid_argument("nonfinite terminal time"); }
    const auto               frames = read_frame_fields(root.value("output", Json::object()));
    std::vector<std::string> estimators;
    if (root.contains("estimators")) { estimators = input::names(root.at("estimators"), "estimators"); }
    if ((schedule.initial_sample || schedule.sample_interval) && estimators.empty()) {
        throw std::invalid_argument("sampling requires estimators");
    }
    std::set<std::string> seen;
    for (const auto& name : estimators) {
        if (std::find(energy_names.begin(), energy_names.end(), name) == energy_names.end() ||
            !seen.insert(name).second) {
            throw std::invalid_argument("unsupported or duplicate estimator " + name);
        }
    }
    definition_["system"] = {
        {"dimension",     system.dimension    },
        {"physical_mass", system.physical_mass},
        {"atom_types",    system.atom_types   },
        {"bonds",         system.bonds        }
    };
    // The fixed cell applies to every frame and checkpoint. Preserve isolated v3 headers.
    const auto cell = model.reference_cell();
    if (!cell.empty()) { definition_["cell"] = cell; }
    definition_["model"]  = model.parameters();
    definition_["solver"] = {
        {"method",         "md"             },
        {"nbead",          1                },
        {"representation", "cartesian"      },
        {"action",         "classical"      },
        {"integrator",     params.integrator},
        {"dt",             params.dt        }
    };
    definition_["control"] = {
        {"type",            "time_evolution"        },
        {"nstep",           schedule.nstep          },
        {"check_interval",  schedule.check_interval },
        {"sample_interval", schedule.sample_interval},
        {"initial_sample",  schedule.initial_sample }
    };
    definition_["estimators"] = estimators;
    definition_["output"]     = {
        {"frame_interval",      schedule.frame_interval     },
        {"frame_fields",        frames                      },
        {"checkpoint_interval", schedule.checkpoint_interval}
    };
    if (params.thermostat) { definition_["thermostat"] = encode_langevin(*params.thermostat); }
}

MdIO::~MdIO() = default;

void MdIO::open(const RunState& run, bool restored) {
    definition_["random"] = {
        {"seed",        run.run_seed},
        {"restore_rng", restored    }
    };
    output_ = std::make_unique<Output>(directory_, run.trajectory_id, definition_, schedule_, system_.ndof());
}

void MdIO::close() {
    // Destroy all bound dataset and attribute handles before checking the file close.
    auto file = std::move(output_->file);
    output_.reset();
    file.close();
}

void MdIO::record(Step step, const MdState& state, MdEnergies energies) {
    auto&      out  = *output_;
    const Real time = step * dt_;
    h5::write_scalar(*out.steps, out.sample_count, step);
    h5::write_scalar(*out.times, out.sample_count, time);
    const Real values[]{energies.potential, energies.kinetic, energies.total};
    for (std::size_t i = 0; i < out.energies.size(); ++i) {
        if (out.energies[i]) { h5::write_scalar(*out.energies[i], out.sample_count, values[i]); }
    }
    const bool frame = schedule_.writes_frame(step);
    if (frame) {
        h5::write_scalar(*out.frame_steps, out.frame_count, step);
        h5::write_scalar(*out.frame_times, out.frame_count, time);
        const ConstView fields[]{state.particles.position, state.particles.momentum, state.force.gradient};
        for (std::size_t i = 0; i < out.vectors.size(); ++i) {
            if (out.vectors[i]) { h5::write_vector(*out.vectors[i], out.frame_count, fields[i]); }
        }
    }
    // Publish valid rows only after every column has been written.
    out.file.flush();
    if (frame) {
        out.last_frame.write(step);
        out.valid_frames.write(out.frame_count + 1);
    }
    out.last_sample.write(step);
    out.valid_samples.write(out.sample_count + 1);
    out.file.flush();
    ++out.sample_count;
    if (frame) { ++out.frame_count; }
}

// A checkpoint is an independent source of Cartesian initial data. No history is needed.
void MdIO::write_checkpoint(const MdTrajectory& trajectory) const {
    const auto& run = trajectory.run;
    if (run.phase != Phase::committed || run.next_step <= 1) { throw std::logic_error("expected committed MD state"); }
    const auto path      = file_path(directory_, "checkpoint", run.trajectory_id);
    const auto temporary = path.string() + ".tmp";
    auto       file      = h5::create_file(temporary);
    try {
        write_header(file, "checkpoint", run.trajectory_id, output_->encoded);
        h5::write_attribute(file, "step", run.next_step - 1);
        const auto& particles = trajectory.state.particles;
        const auto  n         = system_.ndof();
        h5::write_dataset(file, "position", {n}, particles.position);
        h5::write_dataset(file, "momentum", {n}, particles.momentum);
        const auto words = serialize_engine(run.rng);
        h5::write_dataset(file, "rng_state", {words.size()}, words);
        file.close();
        // Check the closed file through the same reader before publishing it.
        Initialization verify;
        verify.restart_file = temporary;
        verify.restore_rng  = true;
        MdTrajectory restored{RunState(0, run.trajectory_id), MdState(n)};
        const auto   step = read_initial_state(verify, restored);
        if (step != run.next_step - 1 || restored.state.particles.position != particles.position ||
            restored.state.particles.momentum != particles.momentum || restored.run.rng != run.rng ||
            restored.run.run_seed != run.run_seed) {
            throw std::runtime_error("checkpoint verification failed");
        }
        fs::rename(temporary, path);
    } catch (...) {
        std::error_code ignored;
        fs::remove(temporary, ignored);
        throw;
    }
}

Step MdIO::read_initial_state(const Initialization& start, MdTrajectory& trajectory) const {
    auto&      run       = trajectory.run;
    auto&      particles = trajectory.state.particles;
    const bool directory = fs::is_directory(start.restart_file);
    const auto path =
        directory ? file_path(start.restart_file, "checkpoint", run.trajectory_id) : fs::path(start.restart_file);
    auto file = h5::open_file_readonly(path);
    if (h5::read_attribute<Step>(file, "format_version") != version ||
        h5::read_attribute<std::string>(file, "units") != units_label) {
        throw std::invalid_argument("unsupported MD file version or units, expected version 3");
    }
    const auto kind = h5::read_attribute<std::string>(file, "kind");
    if ((directory || start.restore_rng) && h5::read_attribute<Step>(file, "trajectory_id") != run.trajectory_id) {
        throw std::invalid_argument("wrong checkpoint trajectory ID");
    }
    const auto  saved  = input::read_json(h5::read_attribute<std::string>(file, "definition"));
    const auto& system = saved.at("system");
    const auto& solver = saved.at("solver");
    if (solver.at("representation") != "cartesian" || solver.at("nbead") != 1 ||
        system.at("dimension") != system_.dimension || system.at("atom_types") != system_.atom_types) {
        throw std::invalid_argument("incompatible MD import: Cartesian dimensions or atom order");
    }
    if (saved.contains("cell") != definition_.contains("cell") ||
        (saved.contains("cell") &&
         !same_fixed_cell(input::array(saved.at("cell"), "fixed cell"), definition_.at("cell").get<Array>()))) {
        throw std::invalid_argument("incompatible MD import: fixed cell");
    }
    if (saved.contains("cell") && system.at("bonds") != definition_.at("system").at("bonds")) {
        throw std::invalid_argument("incompatible MD import: periodic system bonds");
    }
    const auto n     = system_.ndof();
    const auto nstep = input::integer(saved.at("control").at("nstep"), "control.nstep");
    if (!nstep || nstep == std::numeric_limits<Step>::max()) { throw std::invalid_argument("invalid source nstep"); }
    Step step;
    if (kind == "checkpoint") {
        step = h5::read_attribute<Step>(file, "step");
        if (!step || step > nstep) { throw std::invalid_argument("invalid checkpoint step"); }
        h5::read_dataset(file, "position", {n}, particles.position);
        if (start.read_momentum) { h5::read_dataset(file, "momentum", {n}, particles.momentum); }
        if (start.restore_rng) {
            RandomWords words;
            h5::read_dataset(file, "rng_state", {words.size()}, words);
            run.rng      = deserialize_engine(words);
            run.run_seed = input::integer(saved.at("random").at("seed"), "random.seed");
        }
    } else if (kind == "trajectory" && !directory) {
        if (start.restore_rng) { throw std::invalid_argument("restart.restore_rng requires a checkpoint"); }
        step = read_last_frame(file, saved, start.read_momentum, particles, nstep);
    } else {
        throw std::invalid_argument("unsupported restart file kind");
    }
    for (const auto* values : {&particles.position, &particles.momentum}) {
        for (Real value : *values) {
            if (!std::isfinite(value)) { throw std::invalid_argument("nonfinite initial state"); }
        }
    }
    return step;
}
}  // namespace psiqmd::pimd
