#include "solver/md/io/MdIO.h"

#include <array>
#include <iomanip>
#include <iterator>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <utility>

#include "core/io/hdf5_io.h"
#include "core/math/Matrix3.h"
#include "core/math/constants.h"
#include "core/math/random.h"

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

// Particle rows use the frame grid. Cell and piston rows use the sample grid.
void read_last_frame(const h5::File& file, MdState& state, bool read_cell, bool read_piston) {
    const auto frames = h5::read_attribute<Step>(file, "valid_frame_count");
    if (!frames) { throw std::invalid_argument("no valid frame to import"); }
    auto&      particles = state.particles;
    const auto positions = h5::open_vector_series(file, "position", particles.position.size());
    const auto rows      = positions.extent(0);
    if (frames > rows) { throw std::invalid_argument("invalid frame count"); }
    h5::read_vector(positions, frames - 1, particles.position);
    const auto momenta = h5::open_vector_series(file, "momentum", particles.momentum.size(), rows);
    h5::read_vector(momenta, frames - 1, particles.momentum);
    if (!read_cell) { return; }

    const auto step    = h5::read_scalar(h5::open_scalar_series<Step>(file, "frame_step", rows), frames - 1);
    const auto cells   = h5::open_vector_series(file, "cell", 9);
    const auto samples = cells.extent(0);
    const auto count   = h5::read_attribute<Step>(file, "valid_sample_count");
    if (count > samples) { throw std::invalid_argument("invalid cell sample count"); }
    const auto steps = h5::open_scalar_series<Step>(file, "sample_step", samples);
    // Locate the cell at this frame without relying on the previous run's output schedule.
    Step row = 0;
    Step end = count;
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
    h5::read_vector(cells, row, state.cell.cell);
    if (read_piston) {
        auto& p = state.npt->piston_momentum;
        h5::read_vector(h5::open_vector_series(file, "piston_momentum", p.size(), samples), row, p);
    }
}

// Dense time series for the last force and pressure stages of each sampled step.
struct PressureSamples {
    PressureSamples(h5::File& file, Step rows, bool flexible, bool cutoff_pressure)
        : pressure(h5::create_scalar_series<Real>(file, "pressure", rows)),
          pressure_volume(h5::create_scalar_series<Real>(file, "pressure_volume", rows)),
          piston(h5::create_vector_series(file, "piston_momentum", rows, flexible ? 9 : 1)),
          virial(h5::create_vector_series(file, "virial", rows, 9)),
          pressure_virial(h5::create_vector_series(file, "pressure_virial", rows, 9)),
          force_cell(h5::create_vector_series(file, "force_cell", rows, 9)),
          force_stage(h5::create_scalar_series<Step>(file, "force_stage", rows)),
          pressure_stage(h5::create_scalar_series<Step>(file, "pressure_stage", rows)),
          pressure_force_stage(h5::create_scalar_series<Step>(file, "pressure_force_stage", rows)) {
        if (cutoff_pressure) {
            cutoff.emplace(h5::create_scalar_series<Real>(file, "pressure_cutoff_correction", rows));
        }
        if (flexible) { tensor.emplace(h5::create_vector_series(file, "pressure_tensor", rows, 9)); }
    }

    void record(Step row, const NptState& state) {
        h5::write_scalar(pressure, row, state.int_pressure);
        h5::write_scalar(pressure_volume, row, state.pressure_volume);
        h5::write_vector(piston, row, state.piston_momentum);
        h5::write_vector(virial, row, state.virial);
        h5::write_vector(pressure_virial, row, state.pressure_virial);
        h5::write_vector(force_cell, row, state.force_cell);
        if (cutoff) { h5::write_scalar(*cutoff, row, state.pressure_cutoff_correction); }
        if (tensor) { h5::write_vector(*tensor, row, state.pressure_tensor); }
        h5::write_scalar(force_stage, row, state.force_stage);
        h5::write_scalar(pressure_stage, row, state.pressure_stage);
        h5::write_scalar(pressure_force_stage, row, state.pressure_force_stage);
    }

    h5::ScalarSeries<Real>                pressure;              // [samples] hartree/bohr^3
    h5::ScalarSeries<Real>                pressure_volume;       // [samples] bohr^3
    h5::VectorSeries                      piston;                // [samples,1 or 9] atomic strain momentum
    h5::VectorSeries                      virial;                // [samples,9] last affine derivative, hartree
    h5::VectorSeries                      pressure_virial;       // [samples,9] derivative used in pressure, hartree
    h5::VectorSeries                      force_cell;            // [samples,9] bohr
    std::optional<h5::ScalarSeries<Real>> cutoff;                ///< [samples] hartree/bohr^3
    std::optional<h5::VectorSeries>       tensor;                // [samples,9] hartree/bohr^3 for flexible cells
    h5::ScalarSeries<Step>                force_stage;           // [samples] last evaluation ordinal
    h5::ScalarSeries<Step>                pressure_stage;        // [samples] last pressure kick ordinal
    h5::ScalarSeries<Step>                pressure_force_stage;  // [samples] virial ordinal used in pressure
};

// Version 4 always records the endpoint cell, even for frozen fixed-cell runs.
struct CellSamples {
    CellSamples(h5::File& file, Step rows, const MdState& state, const MdOutputOptions& options)
        : cell(h5::create_vector_series(file, "cell", rows, 9)),
          volume(h5::create_scalar_series<Real>(file, "volume", rows)) {
        if (options.piston) {
            pressure.emplace(file, rows, *options.piston != CellMode::Isotropic, options.cutoff_pressure);
        } else {
            frozen_volume = determinant(matrix3(state.cell.cell));
        }
    }

    void record(Step row, const MdState& state) {
        h5::write_vector(cell, row, state.cell.cell);
        h5::write_scalar(volume, row, pressure ? state.npt.value().volume : frozen_volume);
        if (pressure) { pressure->record(row, state.npt.value()); }
    }

    h5::VectorSeries               cell;    ///< [samples,9] row-major, bohr
    h5::ScalarSeries<Real>         volume;  ///< [samples] bohr^3
    std::optional<PressureSamples> pressure;
    Real                           frozen_volume = 0;  ///< Constant for this trajectory, bohr^3
};

struct FrameSamples {
    FrameSamples(h5::File& file, Step rows, const MdOutputOptions& options)
        : steps(h5::create_scalar_series<Step>(file, "frame_step", rows)),
          times(h5::create_scalar_series<Real>(file, "frame_time", rows)) {
        for (std::size_t i = 0; i < vectors.size(); ++i) {
            if (options.frames[i]) {
                vectors[i].emplace(h5::create_vector_series(file, options.frame_names[i], rows, options.ndof));
            }
        }
    }

    void record(Step row, Step step, Real time, const MdState& state) {
        h5::write_scalar(steps, row, step);
        h5::write_scalar(times, row, time);
        const ConstView fields[]{state.particles.position, state.particles.momentum, state.force.gradient};
        static_assert(std::size(fields) == MdOutputOptions::frame_names.size());
        for (std::size_t i = 0; i < vectors.size(); ++i) {
            if (vectors[i]) { h5::write_vector(*vectors[i], row, fields[i]); }
        }
    }

    h5::ScalarSeries<Step> steps;
    h5::ScalarSeries<Real> times;

    std::array<std::optional<h5::VectorSeries>, MdOutputOptions::frame_names.size()> vectors;
};
}  // namespace

// Dataset handles are opened once and released before the file is closed.
struct MdIO::Output {
    Output(const fs::path& directory, const MdTrajectory& trajectory, const Json& definition,
           const MdOutputOptions& options)
        : version(trajectory.state.npt || trajectory.state.frozen_cell ? cell_version : fixed_version),
          encoded(definition.dump()),
          file(h5::create_file(file_path(directory, "trajectory", trajectory.run.trajectory_id))),
          steps(h5::create_scalar_series<Step>(file, "sample_step", options.sample_capacity)),
          times(h5::create_scalar_series<Real>(file, "time", options.sample_capacity)) {
        write_header(file, "trajectory", trajectory.run.trajectory_id, encoded, version);
        if (version == cell_version) { cells.emplace(file, options.sample_capacity, trajectory.state, options); }
        for (std::size_t i = 0; i < energies.size(); ++i) {
            if (options.energies[i]) {
                energies[i].emplace(
                    h5::create_scalar_series<Real>(file, options.energy_names[i], options.sample_capacity));
            }
        }
        if (options.frame_capacity) { frames.emplace(file, *options.frame_capacity, options); }
    }

    Step          version;
    std::string   encoded;
    h5::File      file;
    h5::Attribute valid_samples = h5::write_attribute(file, "valid_sample_count", Step{0});
    h5::Attribute valid_frames  = h5::write_attribute(file, "valid_frame_count", Step{0});
    h5::Attribute last_sample   = h5::write_attribute(file, "last_sample_step", Step{0});
    h5::Attribute last_frame    = h5::write_attribute(file, "last_frame_step", Step{0});

    h5::ScalarSeries<Step> steps;
    h5::ScalarSeries<Real> times;

    std::array<std::optional<h5::ScalarSeries<Real>>, MdOutputOptions::energy_names.size()> energies;

    std::optional<CellSamples>  cells;
    std::optional<FrameSamples> frames;
};

MdIO::MdIO(MdOutputOptions options, fs::path directory)
    : options_(std::move(options)), directory_(std::move(directory)) {}

MdIO::~MdIO() = default;

void MdIO::open(const MdTrajectory& trajectory, bool restored) {
    const auto& run        = trajectory.run;
    const auto& state      = trajectory.state;
    auto        definition = options_.definition;
    if (state.npt.has_value() != options_.piston.has_value() || (state.npt && state.frozen_cell)) {
        throw std::invalid_argument("MD state and output ensemble mismatch");
    }
    if (!state.cell.cell.empty()) { definition["cell"] = state.cell.cell; }
    if (state.npt || state.frozen_cell) { definition["cell_mode"] = state.npt ? "npt" : "frozen"; }
    definition["random"] = {
        {"restore_rng", restored}
    };
    if (!restored) { definition["random"]["seed"] = run.run_seed; }
    output_ = std::make_unique<Output>(directory_, trajectory, definition, options_);
}

void MdIO::close() {
    // Destroy all bound dataset and attribute handles before checking the file close.
    auto file = std::move(output_->file);
    output_.reset();
    file.close();
}

void MdIO::record(SamplePosition sample, const MdState& state, MdEnergies energies) {
    auto& out                     = *output_;
    const auto [step, row, frame] = sample;
    const Real time               = step * options_.dt;
    h5::write_scalar(out.steps, row, step);
    h5::write_scalar(out.times, row, time);
    const Real values[]{energies.potential, energies.kinetic, energies.total};
    static_assert(std::size(values) == MdOutputOptions::energy_names.size());
    for (std::size_t i = 0; i < out.energies.size(); ++i) {
        if (out.energies[i]) { h5::write_scalar(*out.energies[i], row, values[i]); }
    }
    if (out.cells) { out.cells->record(row, state); }
    if (frame) { out.frames.value().record(*frame, step, time, state); }

    // Publish only after all columns on both grids have been flushed.
    out.file.flush();
    if (frame) {
        out.last_frame.write(step);
        out.valid_frames.write(*frame + 1);
    }
    out.last_sample.write(step);
    out.valid_samples.write(row + 1);
    out.file.flush();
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
        const auto  n         = options_.ndof;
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
        if (options_.piston) { restored.state.npt.emplace(*options_.piston); }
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
    const bool read_cell = version == cell_version && options_.periodic;
    // Version 3 has no piston, even if the file contains extra datasets.
    const bool read_piston = read_cell && state.npt && file.exist("piston_momentum");
    if (read_cell) {
        state.cell.cell.resize(9);
        state.frozen_cell = !state.npt;
    } else if (options_.periodic) {
        // Fixed-cell version 3 stores the box only in its header.
        const auto saved = input::read_json(h5::read_attribute<std::string>(file, "definition"));
        state.cell.cell  = input::array(saved.at("cell"), "cell");
    }

    if (kind == "trajectory" && !directory) {
        if (start.restore_rng) { throw std::invalid_argument("restart.restore_rng requires a checkpoint"); }
        read_last_frame(file, state, read_cell, read_piston);
        return;
    }
    if (kind != "checkpoint") { throw std::invalid_argument("unsupported restart file kind"); }

    const auto n = options_.ndof;
    h5::read_dataset(file, "position", {n}, state.particles.position);
    h5::read_dataset(file, "momentum", {n}, state.particles.momentum);
    if (read_cell) { h5::read_dataset(file, "cell", {9}, state.cell.cell); }
    if (read_piston) {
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
