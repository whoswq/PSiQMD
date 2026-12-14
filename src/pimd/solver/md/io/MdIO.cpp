#include "solver/md/io/MdIO.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <utility>

#include "core/io/hdf5_io.h"
#include "core/math/constants.h"
#include "core/math/random.h"
#include "solver/md/io/NptIO.h"

namespace psiqmd::pimd {

namespace fs = std::filesystem;
using input::Json;
namespace {
constexpr Step fixed_version = 3;
constexpr Step cell_version  = 4;
constexpr char units_label[] =
    "atomic units: time, position (bohr), canonical momentum, energy (hartree), positive gradient";
constexpr char cell_units[] =
    "atomic units: time, position and cell (bohr), canonical and strain momentum, energy and affine virial (hartree), "
    "positive gradient, volume (bohr^3), pressure (hartree/bohr^3)";
constexpr std::array<const char*, 3> energy_names{"potential_energy", "kinetic_energy", "total_energy"};
constexpr std::array<const char*, 3> frame_names{"position", "momentum", "gradient"};

fs::path file_path(const fs::path& directory, const char* kind, Step id) {
    std::ostringstream name;
    name << kind << '_' << std::setw(6) << std::setfill('0') << id << ".h5";
    return directory / name.str();
}

void write_header(h5::File& file, const char* kind, Step id, const std::string& definition, Step version) {
    h5::write_attribute(file, "format_version", version);
    h5::write_attribute(file, "kind", std::string(kind));
    h5::write_attribute(file, "trajectory_id", id);
    h5::write_attribute(file, "units", std::string(version == cell_version ? cell_units : units_label));
    h5::write_attribute(file, "physical_constants", std::string(units::constants_version));
    h5::write_attribute(file, "definition", definition);
}

Step capacity(const Schedule& schedule, bool frame) {
    const auto stride = frame ? schedule.frame_interval : schedule.sample_interval;
    return (stride ? schedule.nstep / stride : 0) + (schedule.initial_sample && (!frame || stride));
}

// Particle rows use the frame grid. Cell and piston rows use the sample grid.
void read_last_frame(h5::File& file, MdState& state, bool read_cell) {
    const auto frames = h5::read_attribute<Step>(file, "valid_frame_count");
    if (!frames) { throw std::invalid_argument("no valid frame to import"); }
    const auto rows = file.getDataSet("position").getDimensions().at(0);
    if (frames > rows) { throw std::invalid_argument("invalid frame count"); }
    const auto read_field = [&](const char* name, Array& values) {
        h5::read_vector(h5::VectorSeries(file, name, {rows, values.size()}, h5::Access::open), frames - 1, values);
    };
    read_field("position", state.particles.position);
    read_field("momentum", state.particles.momentum);
    if (!read_cell) { return; }

    const auto step = h5::read_scalar(h5::ScalarSeries<Step>(file, "frame_step", {rows}, h5::Access::open), frames - 1);
    const auto samples = file.getDataSet("cell").getDimensions().at(0);
    const auto count   = h5::read_attribute<Step>(file, "valid_sample_count");
    if (count > samples) { throw std::invalid_argument("invalid cell sample count"); }
    const h5::ScalarSeries<Step> steps(file, "sample_step", {samples}, h5::Access::open);
    // Locate the cell at this frame without relying on the previous run's output schedule.
    Step row = 0, end = count;
    while (row < end) {
        const auto mid = row + (end - row) / 2;
        if (h5::read_scalar(steps, mid) < step) {
            row = mid + 1;
        } else {
            end = mid;
        }
    }
    if (row == count || h5::read_scalar(steps, row) != step) {
        throw std::invalid_argument("missing cell for the selected frame");
    }
    h5::read_vector(h5::VectorSeries(file, "cell", {samples, 9}, h5::Access::open), row, state.cell.cell);
    if (state.npt && file.exist("piston_momentum")) {
        auto& p = state.npt->piston_momentum;
        h5::read_vector(h5::VectorSeries(file, "piston_momentum", {samples, p.size()}, h5::Access::open), row, p);
    }
}
}  // namespace

// Dataset handles are opened once and released before the file is closed.
struct MdIO::Output {
    Output(const fs::path& directory, Step id, const Json& definition, const Schedule& schedule, std::size_t ndof)
        : version(definition.contains("cell_mode") ? cell_version : fixed_version),
          encoded(definition.dump()),
          file(h5::create_file(file_path(directory, "trajectory", id))) {
        write_header(file, "trajectory", id, encoded, version);
        const auto samples = capacity(schedule, false);
        const auto frames  = capacity(schedule, true);
        steps.emplace(h5::create_scalar_series<Step>(file, "sample_step", samples));
        times.emplace(h5::create_scalar_series<Real>(file, "time", samples));
        if (version == cell_version) { cells.emplace(file, samples, definition); }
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

    Step                version;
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
    std::optional<CellSamples>                           cells;

    // Frame rows form a subset of sample rows. Each selected field has D contiguous components.
    Step                                           frame_count = 0;
    std::optional<h5::ScalarSeries<Step>>          frame_steps;
    std::optional<h5::ScalarSeries<Real>>          frame_times;
    std::array<std::optional<h5::VectorSeries>, 3> vectors;
};

MdIO::MdIO(const Json& root, const System& system, const AbstractModel& model, const MdParameters& params,
           const Schedule& schedule, fs::path directory)
    : system_(system), params_(params), schedule_(schedule), directory_(std::move(directory)) {
    if (!std::isfinite(schedule.nstep * params_.dt)) { throw std::invalid_argument("nonfinite terminal time"); }
    const auto               frames = read_frame_fields(root.value("output", Json::object()));
    std::vector<std::string> estimators;
    if (root.contains("estimators")) { estimators = input::names(root.at("estimators"), "estimators"); }
    std::vector<std::string> allowed(energy_names.begin(), energy_names.end());
    if (params.barostat) {
        if (!root.contains("estimators")) { estimators = allowed; }
        add_npt_estimators(allowed, params.barostat->mode);
        add_npt_estimators(estimators, params.barostat->mode);
    }
    if ((schedule.initial_sample || schedule.sample_interval) && estimators.empty()) {
        throw std::invalid_argument("sampling requires estimators");
    }
    std::set<std::string> seen;
    for (const auto& name : estimators) {
        if (std::find(allowed.begin(), allowed.end(), name) == allowed.end() || !seen.insert(name).second) {
            throw std::invalid_argument("unsupported or duplicate estimator " + name);
        }
    }
    definition_["system"] = {
        {"dimension",     system.dimension    },
        {"physical_mass", system.physical_mass},
        {"atom_types",    system.atom_types   },
        {"bonds",         system.bonds        }
    };
    // This is a template. The active v4 file takes its own trajectory's starting cell.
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
    if (params.barostat) {
        definition_["thermostat"]["interval"] = params.thermostat->interval;
        definition_["barostat"]               = encode_barostat(*params.barostat);
        definition_["stages"]                 = npt_stages(*params.npt_split);
    }
}

MdIO::~MdIO() = default;

void MdIO::open(const MdTrajectory& trajectory, bool restored) {
    const auto& run        = trajectory.run;
    const auto& state      = trajectory.state;
    auto        definition = definition_;
    if (state.npt.has_value() != definition.contains("barostat") || (state.npt && state.frozen_cell)) {
        throw std::invalid_argument("MD state and output ensemble mismatch");
    }
    if (!state.cell.cell.empty()) { definition["cell"] = state.cell.cell; }
    if (state.npt || state.frozen_cell) { definition["cell_mode"] = state.npt ? "npt" : "frozen"; }
    definition["random"] = {
        {"restore_rng", restored}
    };
    if (!restored) { definition["random"]["seed"] = run.run_seed; }
    output_ = std::make_unique<Output>(directory_, run.trajectory_id, definition, schedule_, system_.ndof());
}

void MdIO::close() {
    // Destroy all bound dataset and attribute handles before checking the file close.
    auto file = std::move(output_->file);
    output_.reset();
    file.close();
}

void MdIO::record(Step step, const MdState& state, MdEnergies energies) {
    auto&      out  = *output_;
    const Real time = step * params_.dt;
    h5::write_scalar(*out.steps, out.sample_count, step);
    h5::write_scalar(*out.times, out.sample_count, time);
    const Real values[]{energies.potential, energies.kinetic, energies.total};
    for (std::size_t i = 0; i < out.energies.size(); ++i) {
        if (out.energies[i]) { h5::write_scalar(*out.energies[i], out.sample_count, values[i]); }
    }
    if (out.cells) { out.cells->record(out.sample_count, state); }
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

// Save only the physical state and the optional starting stream for a new simulation.
void MdIO::write_checkpoint(const MdTrajectory& trajectory) const {
    const auto& run = trajectory.run;
    if (run.phase != Phase::committed || run.next_step <= 1) { throw std::logic_error("expected committed MD state"); }
    const auto path      = file_path(directory_, "checkpoint", run.trajectory_id);
    const auto temporary = path.string() + ".tmp";
    auto       file      = h5::create_file(temporary);
    try {
        write_header(file, "checkpoint", run.trajectory_id, output_->encoded, output_->version);
        h5::write_attribute(file, "step", run.next_step - 1);
        const auto& particles = trajectory.state.particles;
        const auto  n         = system_.ndof();
        h5::write_dataset(file, "position", {n}, particles.position);
        h5::write_dataset(file, "momentum", {n}, particles.momentum);
        if (output_->version == cell_version) { h5::write_dataset(file, "cell", {9}, trajectory.state.cell.cell); }
        if (trajectory.state.npt) {
            const auto& p = trajectory.state.npt->piston_momentum;
            h5::write_dataset(file, "piston_momentum", {p.size()}, p);
        }
        const auto words = serialize_engine(run.rng);
        h5::write_dataset(file, "rng_state", {words.size()}, words);
        file.close();
        // Check the closed file through the same reader before publishing it.
        Initialization verify;
        verify.restart_file = temporary;
        verify.restore_rng  = true;
        MdTrajectory restored{RunState(0, run.trajectory_id), MdState(n)};
        if (params_.barostat) { restored.state.npt.emplace(params_.barostat->mode); }
        read_initial_state(verify, restored);
        if (restored.state.particles.position != particles.position ||
            restored.state.particles.momentum != particles.momentum || restored.run.rng != run.rng ||
            restored.state.cell.cell != trajectory.state.cell.cell ||
            (trajectory.state.npt && restored.state.npt->piston_momentum != trajectory.state.npt->piston_momentum)) {
            throw std::runtime_error("checkpoint verification failed");
        }
        fs::rename(temporary, path);
    } catch (...) {
        std::error_code ignored;
        fs::remove(temporary, ignored);
        throw;
    }
}

void MdIO::read_initial_state(const Initialization& start, MdTrajectory& trajectory) const {
    auto&      run       = trajectory.run;
    auto&      state     = trajectory.state;
    const bool directory = fs::is_directory(start.restart_file);
    const auto path =
        directory ? file_path(start.restart_file, "checkpoint", run.trajectory_id) : fs::path(start.restart_file);
    auto       file    = h5::open_file_readonly(path);
    const auto version = h5::read_attribute<Step>(file, "format_version");
    if ((version != fixed_version && version != cell_version) ||
        h5::read_attribute<std::string>(file, "units") != (version == cell_version ? cell_units : units_label)) {
        throw std::invalid_argument("unsupported MD file version or units, expected version 3 or 4");
    }
    const auto kind      = h5::read_attribute<std::string>(file, "kind");
    const bool read_cell = version == cell_version && definition_.contains("cell");
    if (read_cell) {
        state.cell.cell.resize(9);
        state.frozen_cell = !state.npt;
    } else if (definition_.contains("cell")) {
        // Fixed-cell version 3 stores the box only in its header.
        const auto saved = input::read_json(h5::read_attribute<std::string>(file, "definition"));
        state.cell.cell  = input::array(saved.at("cell"), "cell");
    }

    if (kind == "trajectory" && !directory) {
        if (start.restore_rng) { throw std::invalid_argument("restart.restore_rng requires a checkpoint"); }
        read_last_frame(file, state, read_cell);
        return;
    }
    if (kind != "checkpoint") { throw std::invalid_argument("unsupported restart file kind"); }

    const auto n = system_.ndof();
    h5::read_dataset(file, "position", {n}, state.particles.position);
    h5::read_dataset(file, "momentum", {n}, state.particles.momentum);
    if (read_cell) { h5::read_dataset(file, "cell", {9}, state.cell.cell); }
    if (state.npt && file.exist("piston_momentum")) {
        auto& p = state.npt->piston_momentum;
        h5::read_dataset(file, "piston_momentum", {p.size()}, p);
    }
    if (start.restore_rng) {
        RandomWords words;
        h5::read_dataset(file, "rng_state", {words.size()}, words);
        run.rng = deserialize_engine(words);
    }
}
}  // namespace psiqmd::pimd
