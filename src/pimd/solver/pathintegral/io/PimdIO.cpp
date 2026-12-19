#include "solver/pathintegral/io/PimdIO.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <tuple>

#include "core/math/constants.h"
#include "solver/io/TrajectoryFileFormat.h"
#include "solver/pathintegral/Action.h"
#include "solver/pathintegral/io/PimdOutput.h"

namespace psiqmd::pimd::pathintegral {

namespace fs = std::filesystem;
using namespace trajectory_format;
using input::Json;
namespace {
using PathSeries = h5::Series<Real, 3>;

bool weighted_modes(Representation basis, ConstView links) {
    return basis == Representation::normal_mode &&
           std::any_of(links.begin(), links.end(), [](Real x) { return x != 1; });
}

void header(h5::File& file, const char* kind, const PimdTrajectory& t, const PimdInput& in) {
    const auto& p   = in.parameters;
    auto        def = in.definition;
    def["random"]   = {
        {"restore_rng", in.start.restore_rng}
    };
    if (!in.start.restore_rng) { def["random"]["seed"] = t.run.run_seed; }
    if (!t.state.cell.empty()) { def["cell"] = t.state.cell; }
    h5::write_attribute(file, "format_version", path_version);
    h5::write_attribute(file, "kind", std::string(kind));
    h5::write_attribute(file, "trajectory_id", t.run.trajectory_id);
    h5::write_attribute(file, "units", std::string(path_units));
    h5::write_attribute(file, "physical_constants", std::string(units::constants_version));
    h5::write_attribute(file, "definition", def.dump());
    if (weighted_modes(p.basis, p.links)) {
        h5::write_dataset(file, "normal_basis", {p.beads, p.beads}, p.transform.modes);
    }
}

ConstView field_values(const PimdState& s, const std::string& key) {
    if (key == "position") { return s.position; }
    if (key == "momentum") { return s.p; }
    if (key == "gradient") { return s.gradient; }
    if (key == "sampling_gradient") { return s.sampling; }
    throw std::logic_error("unknown path frame field");
}

Step matching_sample(const h5::File& file, Step frames, Step rows) {
    const auto step  = h5::read_scalar(h5::open_scalar_series<Step>(file, "frame_step", rows), frames - 1);
    Step       end   = h5::read_attribute<Step>(file, "valid_sample_count");
    const auto count = end;
    const auto steps = file.getDataSet("sample_step").getDimensions();
    if (steps.size() != 1 || end > steps.front()) { throw std::invalid_argument("invalid sample count"); }
    const auto samples = h5::open_scalar_series<Step>(file, "sample_step", steps.front());
    Step       row     = 0;
    while (row < end) {
        const auto mid = row + (end - row) / 2;
        if (h5::read_scalar(samples, mid) < step) {
            row = mid + 1;
        } else {
            end = mid;
        }
    }
    if (row == count || h5::read_scalar(samples, row) != step) {
        throw std::invalid_argument("missing sample for frame");
    }
    return row;
}

// R=F Q implies Pi=F^T p_R. Retain identical arrays when no change of basis is needed.
void import_momentum(const h5::File& file, const Json& def, const PimdParameters& p, Array& momentum) {
    const auto& solver     = def.at("solver");
    const auto  basis      = read_basis(solver.at("representation").get<std::string>());
    const auto  convention = solver.at("normal_mode_convention").get<std::string>();
    const bool  scaled     = convention == "scaled";
    if ((!scaled && convention != "legacy") || (scaled && basis != Representation::normal_mode)) {
        throw std::invalid_argument("unknown source normal_mode_convention");
    }
    const auto links = input::array(def.at("incoming_links"), "incoming_links");
    Settings   mesh{};
    mesh.beads  = p.beads;
    mesh.basis  = basis;
    mesh.action = read_action(solver.at("action").get<std::string>());
    if (mesh.action == Action::g4t3v) { mesh.split_t = input::number(solver.at("split_t"), "split_t"); }
    if (links != make_links(mesh)) { throw std::invalid_argument("incompatible source incoming_links"); }
    if (file.exist("normal_basis") != weighted_modes(basis, links)) {
        throw std::invalid_argument("incompatible source normal_basis");
    }
    Transform source(basis, scaled, links, p.mass, p.beta);
    if (weighted_modes(basis, links)) {
        Array saved(source.modes.size());
        h5::read_dataset(file, "normal_basis", {p.beads, p.beads}, saved);
        source.restore_modes(saved);
    }
    if (basis == p.basis && scaled == p.scaled && links == p.links && source.modes == p.transform.modes) { return; }
    Array physical(momentum.size());
    source.momentum_to_beads(momentum, physical);
    p.transform.momentum_from_beads(physical, momentum);
}
}  // namespace

PimdIO::Output::Output(const fs::path& dir, const PimdTrajectory& t, const PimdInput& in)
    : file(h5::create_file(file_path(dir, "trajectory", t.run.trajectory_id))) {
    header(file, "trajectory", t, in);
    const auto& p        = in.parameters;
    const auto& schedule = in.schedule;
    if (schedule.auto_recovery) { h5::write_attribute(file, "recovery_count", Step{0}); }
    const auto  capacity = [&](Step interval) {
        return schedule.initial_sample + (interval ? schedule.nstep / interval : 0);
    };
    const auto rows = capacity(schedule.sample_interval);
    steps.emplace(h5::create_scalar_series<Step>(file, "sample_step", rows));
    time.emplace(h5::create_scalar_series<Real>(file, "time", rows));
    for (std::size_t i = 0; i < in.selected.size(); ++i) {
        if (in.selected[i]) { values[i].emplace(h5::create_scalar_series<Real>(file, in.selected[i], rows)); }
    }
    if (p.umbrella) { umbrella.emplace(file, rows, p.beads, !p.umbrella->bead); }
    if (t.state.npt) {
        cells.emplace(h5::create_vector_series(file, "cell", rows, 9));
        volume.emplace(h5::create_scalar_series<Real>(file, "volume", rows));
        pressure.emplace(file, rows, p.barostat->mode != CellMode::Isotropic, p.barostat->cutoff_coefficient != 0);
    }
    if (!in.frames.empty()) {
        const auto n = capacity(schedule.frame_interval);
        frame_steps.emplace(h5::create_scalar_series<Step>(file, "frame_step", n));
        frame_time.emplace(h5::create_scalar_series<Real>(file, "frame_time", n));
        for (const auto& key : in.frames) {
            frames.emplace_back(file, key, std::array<std::size_t, 3>{n, p.beads, p.ndof});
        }
    }
}

PimdIO::PimdIO(const PimdInput& in, fs::path dir) : input_(in), directory_(std::move(dir)) {}
PimdIO::~PimdIO() = default;
void PimdIO::open(const PimdTrajectory& t) { output_ = std::make_unique<Output>(directory_, t, input_); }
void PimdIO::rewind(const OutputProgress& output, Step count) { rewind_output(output_->file, output, count); }

void PimdIO::close() {
    auto file = std::move(output_->file);
    output_.reset();
    file.close();
}

void PimdIO::record(SamplePosition sample, const PimdState& s, const Sample& values) {
    const auto [step, row, frame] = sample;
    const auto& p                 = input_.parameters;
    auto&       o                 = *output_;
    const Real  time              = step * p.dt;
    h5::write_scalar(*o.steps, row, step);
    h5::write_scalar(*o.time, row, time);
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (o.values[i]) { h5::write_scalar(*o.values[i], row, values[i]); }
    }
    if (o.umbrella) { o.umbrella->record(row, s.umbrella->frame(), values[0]); }
    if (s.npt) {
        h5::write_vector(*o.cells, row, s.cell);
        h5::write_scalar(*o.volume, row, s.npt->volume);
        o.pressure->record(row, *s.npt);
    }
    if (frame) {
        h5::write_scalar(*o.frame_steps, *frame, step);
        h5::write_scalar(*o.frame_time, *frame, time);
        for (std::size_t i = 0; i < o.frames.size(); ++i) {
            const auto data = field_values(s, input_.frames[i]);
            o.frames[i].dataset().select({*frame, 0, 0}, {1, p.beads, p.ndof}).write_raw(data.data());
        }
    }
    o.file.flush();
    if (frame) {
        o.last_frame.write(step);
        o.count.write(*frame + 1);
    }
    o.last.write(step);
    o.samples.write(row + 1);
    o.file.flush();
}

void PimdIO::read_initial_state(PimdTrajectory& t) const {
    auto&       s         = t.state;
    const auto& p         = input_.parameters;
    const auto& start     = input_.start;
    const bool  directory = fs::is_directory(start.restart_file);
    const auto  path =
        directory ? file_path(start.restart_file, "checkpoint", t.run.trajectory_id) : fs::path(start.restart_file);
    const auto file  = h5::open_file_readonly(path);
    const Step v     = h5::read_attribute<Step>(file, "format_version");
    const auto label = h5::read_attribute<std::string>(file, "units");
    const auto kind  = h5::read_attribute<std::string>(file, "kind");
    const bool frame = kind == "trajectory" && !directory;
    if (!frame && kind != "checkpoint") { throw std::invalid_argument("unsupported restart file kind"); }
    if ((v != path_version || label != path_units) && (v != fixed_version || label != fixed_units) &&
        (v != cell_version || label != cell_units)) {
        throw std::invalid_argument("unsupported path import version or units");
    }
    const auto  def    = input::read_json(h5::read_attribute<std::string>(file, "definition"));
    const auto& solver = def.at("solver");
    const bool  multi  = v == path_version;
    if (solver.at("method") != (multi ? "pimd" : "md") ||
        input::count(solver.at("nbead"), "solver.nbead") != (multi ? p.beads : 1)) {
        throw std::invalid_argument("incompatible restart method or bead count");
    }
    const auto& system = def.at("system");
    if (system.at("dimension") != input_.definition.at("system").at("dimension") ||
        system.at("atom_types") != input_.definition.at("system").at("atom_types") ||
        system.at("physical_mass").size() != p.ndof) {
        throw std::invalid_argument("incompatible restart system");
    }
    if (def.contains("cell") != !input_.reference_cell.empty()) {
        throw std::invalid_argument("incompatible periodicity");
    }
    const bool variable = v == cell_version || (multi && def.contains("barostat"));
    const bool piston   = variable && s.npt && def.contains("barostat");
    if (!input_.reference_cell.empty()) { s.cell = input::array(def.at("cell"), "cell"); }
    if (s.cell.size() != input_.reference_cell.size()) { throw std::invalid_argument("invalid restart cell size"); }
    Step sample = 0;
    if (frame) {
        const auto n     = h5::read_attribute<Step>(file, "valid_frame_count");
        const auto shape = file.getDataSet("position").getDimensions();
        if (shape.empty() || !n || n > shape[0]) { throw std::invalid_argument("invalid frame count"); }
        sample = matching_sample(file, n, shape[0]);
        if (multi) {
            auto read = [&](const char* name, Array& data) {
                const PathSeries field(file, name, shape[0], {p.beads, p.ndof});
                field.dataset().select({n - 1, 0, 0}, {1, p.beads, p.ndof}).read(data.data());
            };
            read("position", s.position);
            read("momentum", s.p);
        } else {
            h5::read_vector(h5::open_vector_series(file, "position", p.ndof), n - 1, View(s.position).first(p.ndof));
        }
        if (variable) {
            const auto rows = file.getDataSet("sample_step").getDimensions().front();
            h5::read_vector(h5::open_vector_series(file, "cell", 9, rows), sample, s.cell);
            if (piston) {
                auto& mom = s.npt->piston_momentum;
                h5::read_vector(h5::open_vector_series(file, "piston_momentum", mom.size(), rows), sample, mom);
            }
        }
    } else {
        if (multi) {
            h5::read_dataset(file, "position", {p.beads, p.ndof}, s.position);
            h5::read_dataset(file, "momentum", {p.beads, p.ndof}, s.p);
        } else {
            auto first = View(s.position).first(p.ndof);
            h5::read_dataset(file, "position", {p.ndof}, first);
        }
        if (variable || (multi && !s.cell.empty())) { h5::read_dataset(file, "cell", {s.cell.size()}, s.cell); }
        if (piston) {
            auto& mom = s.npt->piston_momentum;
            h5::read_dataset(file, "piston_momentum", {mom.size()}, mom);
        }
    }
    if (start.restore_rng) {
        if (frame) { throw std::invalid_argument("restart.restore_rng requires a checkpoint"); }
        RandomWords words;
        h5::read_dataset(file, "rng_state", {words.size()}, words);
        t.run.rng = deserialize_engine(words);
    }
    if (multi) {
        import_momentum(file, def, p, s.p);
    } else {
        for (std::size_t b = 1; b < p.beads; ++b) {
            std::copy_n(s.position.begin(), p.ndof, s.position.begin() + b * p.ndof);
        }
        sample_momenta(p.transform.mass, p.thermostat.temperature, s.p, t.run.rng);
    }
}

void PimdIO::write_checkpoint(const PimdTrajectory& t) const {
    if (t.run.phase != Phase::committed || t.run.next_step <= 1) { throw std::logic_error("uncommitted path"); }
    const auto  path = file_path(directory_, "checkpoint", t.run.trajectory_id);
    const auto  tmp  = path.string() + ".tmp";
    const auto& p    = input_.parameters;
    const auto& s    = t.state;
    auto        file = h5::create_file(tmp);
    try {
        header(file, "checkpoint", t, input_);
        h5::write_attribute(file, "step", t.run.next_step - 1);
        const auto words = serialize_engine(t.run.rng);
        h5::write_dataset(file, "rng_state", {words.size()}, words);
        h5::write_dataset(file, "position", {p.beads, p.ndof}, s.position);
        h5::write_dataset(file, "momentum", {p.beads, p.ndof}, s.p);
        if (!s.cell.empty()) { h5::write_dataset(file, "cell", {s.cell.size()}, s.cell); }
        if (s.npt) {
            const auto& mom = s.npt->piston_momentum;
            h5::write_dataset(file, "piston_momentum", {mom.size()}, mom);
        }
        file.close();
        // Compare stored components directly, before any basis change can introduce roundoff.
        {
            const auto check  = h5::open_file_readonly(tmp);
            auto       verify = [&](const char* key, const h5::Shape& shape, const Array& data) {
                Array copy(data.size());
                h5::read_dataset(check, key, shape, copy);
                if (copy != data) { throw std::runtime_error("invalid checkpoint dataset " + std::string(key)); }
            };
            verify("position", {p.beads, p.ndof}, s.position);
            verify("momentum", {p.beads, p.ndof}, s.p);
            if (!s.cell.empty()) { verify("cell", {s.cell.size()}, s.cell); }
            if (s.npt) { verify("piston_momentum", {s.npt->piston_momentum.size()}, s.npt->piston_momentum); }
            if (weighted_modes(p.basis, p.links)) { verify("normal_basis", {p.beads, p.beads}, p.transform.modes); }
            RandomWords read;
            h5::read_dataset(check, "rng_state", {read.size()}, read);
            if (read != words) { throw std::runtime_error("invalid checkpoint stream"); }
        }
        fs::rename(tmp, path);
    } catch (...) {
        std::error_code ignored;
        fs::remove(tmp, ignored);
        throw;
    }
}
}  // namespace psiqmd::pimd::pathintegral
