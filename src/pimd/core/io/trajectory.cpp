#include "core/io/trajectory.h"

#include <cmath>
#include <iomanip>
#include <sstream>

#include "core/io/hdf5.h"

namespace psiqmd::pimd {
namespace fs = std::filesystem;
namespace {

fs::path numbered(const fs::path& directory, const char* prefix, Step id) {
    std::ostringstream name;
    name << prefix << '_' << std::setw(6) << std::setfill('0') << id << ".h5";
    return directory / name.str();
}

fs::path source_path(const fs::path& source, Step id, bool importing) {
    if (!fs::is_directory(source)) { return source; }
    auto checkpoint = checkpoint_path(source, id);
    if (importing && !fs::exists(checkpoint)) { return trajectory_path(source, id); }
    return checkpoint;
}

Step capacity(const Schedule& s, bool frame) {
    const auto interval = frame ? s.frame_interval : s.sample_interval;
    return (interval ? s.nstep / interval : 0) + (s.initial_sample && (!frame || interval));
}

Step grid(const Schedule& s, bool frame, Step row) {
    if (row >= capacity(s, frame)) { throw std::invalid_argument("MD record outside output grid"); }
    return (row + !s.initial_sample) * (frame ? s.frame_interval : s.sample_interval);
}

Real time_at(Step step, const RunDefinition& d) {
    const Real time = step * d.solver.dt;
    if (!std::isfinite(time)) { throw std::invalid_argument("nonfinite MD output time"); }
    return time;
}

OutputProgress checked_progress(const h5::File& file, const RunDefinition& d) {
    const auto  p = h5::progress(file);
    const auto& s = d.schedule;
    if ((p.samples && grid(s, false, p.samples - 1) != *p.last_sample) ||
        (p.frames && grid(s, true, p.frames - 1) != *p.last_frame) ||
        p.frames != (s.frame_interval && p.samples ? *p.last_sample / s.frame_interval + s.initial_sample : 0)) {
        throw std::invalid_argument("inconsistent MD output progress");
    }
    return p;
}

template <class T>
HighFive::DataSet column(h5::File& file, const std::string& key, h5::Shape shape, bool create) {
    if (create) { return file.createDataSet<T>(key, HighFive::DataSpace(shape)); }
    return h5::dataset<T>(file, key, shape);
}

template <class T>
T scalar(const HighFive::DataSet& field, Step row) {
    T value;
    field.select({row}, {1}).read(&value);
    return value;
}

void read_vector(const HighFive::DataSet& field, Step row, Array& buffer) {
    field.select({row, 0}, {1, buffer.size()}).read(buffer.data());
    for (Real x : buffer) {
        if (!std::isfinite(x)) { throw std::invalid_argument("nonfinite frame field " + field.getPath()); }
    }
}

// Open each selected column once. Rows use one contiguous vector per Cartesian field.
struct Columns {
    Columns(h5::File& file, const RunDefinition& d, bool create)
        : samples(capacity(d.schedule, false)),
          frames(capacity(d.schedule, true)),
          step(column<Step>(file, "sample_step", {samples}, create)),
          time(column<Real>(file, "time", {samples}, create)),
          frame_step(column<Step>(file, "frame_step", {frames}, create)),
          frame_time(column<Real>(file, "frame_time", {frames}, create)) {
        for (const auto& key : d.estimators) { energies.emplace(key, column<Real>(file, key, {samples}, create)); }
        for (const auto* key : {"position", "momentum", "gradient"}) {
            vectors.push_back(column<Real>(file, key, {frames, d.system.ndof()}, create));
        }
    }
    Step                                     samples;
    Step                                     frames;
    HighFive::DataSet                        step, time, frame_step, frame_time;
    std::map<std::string, HighFive::DataSet> energies;
    std::vector<HighFive::DataSet>           vectors;
};

void check_time(const HighFive::DataSet& steps, const HighFive::DataSet& times, Step row, Step expected,
                const RunDefinition& d) {
    if (scalar<Step>(steps, row) != expected || scalar<Real>(times, row) != time_at(expected, d)) {
        throw std::invalid_argument("invalid MD output step or time at row " + std::to_string(row));
    }
}

// Validate the prefix with bounded memory. Extra records beyond the checkpoint stay in the source.
void copy_prefix(h5::File& source, const RunDefinition& old, Columns& destination, const OutputProgress& prefix) {
    Columns from(source, old, false);
    Array   buffer(old.system.ndof());  // [D] one Cartesian field
    for (Step i = 0; i < prefix.samples; ++i) {
        const Step step = grid(old.schedule, false, i);
        check_time(from.step, from.time, i, step, old);
        destination.step.select({i}, {1}).write(step);
        destination.time.select({i}, {1}).write(time_at(step, old));
        for (auto& [key, column] : destination.energies) {
            const Real x = scalar<Real>(from.energies.at(key), i);
            if (!std::isfinite(x)) { throw std::invalid_argument("nonfinite MD sample " + key); }
            column.select({i}, {1}).write(x);
        }
    }
    for (Step i = 0; i < prefix.frames; ++i) {
        const Step step = grid(old.schedule, true, i);
        check_time(from.frame_step, from.frame_time, i, step, old);
        destination.frame_step.select({i}, {1}).write(step);
        destination.frame_time.select({i}, {1}).write(time_at(step, old));
        for (std::size_t j = 0; j < from.vectors.size(); ++j) {
            read_vector(from.vectors[j], i, buffer);
            destination.vectors[j].select({i, 0}, {1, buffer.size()}).write_raw(buffer.data());
        }
    }
}

}  // namespace

fs::path trajectory_path(const fs::path& directory, Step id) { return numbered(directory, "trajectory", id); }
fs::path checkpoint_path(const fs::path& directory, Step id) { return numbered(directory, "checkpoint", id); }

struct TrajectoryWriter::Impl {
    Impl(const fs::path& directory, const RunDefinition& d, Step id)
        : definition(d),
          trajectory_id(id),
          checkpoint_file(checkpoint_path(directory, id)),
          file(trajectory_path(directory, id).string(), h5::File::Excl) {
        h5::write_header(file, "trajectory", d, id);
        columns.emplace(file, d, true);
        h5::publish(file, output);
    }
    const RunDefinition&   definition;
    Step                   trajectory_id;
    fs::path               checkpoint_file;
    h5::File               file;
    std::optional<Columns> columns;
    OutputProgress         output;
};

TrajectoryWriter::TrajectoryWriter(const fs::path& directory, const RunDefinition& definition, Step id)
    : impl_(std::make_unique<Impl>(directory, definition, id)) {}
TrajectoryWriter::~TrajectoryWriter() = default;

void TrajectoryWriter::record(Step step, const MdState& state, Real kinetic) {
    auto&       w       = *impl_;
    auto&       columns = w.columns.value();
    const auto& d       = w.definition;
    validate_md_state(d.system.ndof(), state);
    const auto potential = state.force.energy[0];
    const auto total     = potential + kinetic;
    if (!std::isfinite(total)) { throw std::invalid_argument("nonfinite MD energy"); }
    auto       next = w.output;
    const auto i    = next.samples++;
    if (step != grid(d.schedule, false, i)) { throw std::invalid_argument("unexpected sample step"); }
    const Real time = time_at(step, d);
    columns.step.select({i}, {1}).write(step);
    columns.time.select({i}, {1}).write(time);
    for (auto& [key, column] : columns.energies) {
        Real value;
        if (key == "potential_energy") {
            value = potential;
        } else if (key == "kinetic_energy") {
            value = kinetic;
        } else if (key == "total_energy") {
            value = total;
        } else {
            throw std::invalid_argument("unknown estimator " + key);
        }
        column.select({i}, {1}).write(value);
    }
    next.last_sample = step;
    if (d.schedule.writes_frame(step)) {
        const auto j = next.frames++;
        if (step != grid(d.schedule, true, j)) { throw std::invalid_argument("unexpected frame step"); }
        columns.frame_step.select({j}, {1}).write(step);
        columns.frame_time.select({j}, {1}).write(time);
        std::size_t index = 0;
        for (const auto* data : {&state.particles.position, &state.particles.momentum, &state.force.gradient}) {
            columns.vectors[index++].select({j, 0}, {1, data->size()}).write_raw(data->data());
        }
        next.last_frame = step;
    }
    h5::publish(w.file, next);
    w.output = next;
}

MdTrajectory TrajectoryWriter::restore(const fs::path& checkpoint) {
    auto& w = *impl_;
    if (w.output.samples) { throw std::logic_error("resume requires empty destination"); }
    const auto  path  = source_path(checkpoint, w.trajectory_id, false);
    const auto  saved = read_checkpoint(path);
    h5::File    history(trajectory_path(path.parent_path(), w.trajectory_id).string());
    const auto  old       = h5::read_header(history, "trajectory");
    const auto  available = checked_progress(history, old);
    const auto& prefix    = saved.run->output;
    if (h5::attribute<Step>(history, "trajectory_id") != w.trajectory_id || !compatible(old, w.definition) ||
        available.samples < prefix.samples || available.frames < prefix.frames) {
        throw std::invalid_argument("incompatible or incomplete trajectory history");
    }
    auto live = resume(w.definition, w.trajectory_id, saved, prefix,
                       [](const RunDefinition& d, const MdState& state) { validate_md_state(d.system.ndof(), state); });
    copy_prefix(history, old, w.columns.value(), prefix);
    h5::publish(w.file, prefix);
    w.output = prefix;
    return live;
}

void TrajectoryWriter::checkpoint(const MdTrajectory& trajectory) {
    const auto& w   = *impl_;
    const auto& run = trajectory.run;
    if (run.trajectory_id != w.trajectory_id || run.output.samples != w.output.samples ||
        run.output.frames != w.output.frames) {
        throw std::invalid_argument("checkpoint disagrees with MD output");
    }
    write_checkpoint(w.checkpoint_file, w.definition, trajectory);
}

void TrajectoryWriter::close() {
    impl_->columns.reset();
    impl_->file.close();
}

InitialConfiguration read_initial(const RestartInput& selection, const System& system, Step id) {
    const fs::path source(selection.file);
    const auto     path = source_path(source, id, true);
    h5::File       file(path.string());
    const auto     kind = h5::attribute<std::string>(file, "kind");
    if (kind != "trajectory" && kind != "checkpoint") { throw std::invalid_argument("unsupported MD import file"); }
    const auto old       = h5::read_header(file, kind);
    const auto source_id = h5::attribute<Step>(file, "trajectory_id");
    const auto n         = system.ndof();
    if ((fs::is_directory(source) && source_id != id) || old.system.ndof() != n ||
        old.system.dimension != system.dimension ||
        (!system.atom_types.empty() && !old.system.atom_types.empty() && system.atom_types != old.system.atom_types)) {
        throw std::invalid_argument("incompatible MD import system or trajectory");
    }
    InitialConfiguration result{Array(n), selection.momentum ? Array(n) : Array(), {}};
    if (kind == "checkpoint") {
        h5::dataset<Real>(file, "position", {n}).read(result.position.data());
        if (selection.momentum) { h5::dataset<Real>(file, "momentum", {n}).read(result.momentum.data()); }
    } else {
        const auto p = checked_progress(file, old);
        if (!p.frames) { throw std::invalid_argument("no valid frame to import"); }
        const Step count = capacity(old.schedule, true);
        check_time(h5::dataset<Step>(file, "frame_step", {count}), h5::dataset<Real>(file, "frame_time", {count}),
                   p.frames - 1, *p.last_frame, old);
        read_vector(h5::dataset<Real>(file, "position", {count, n}), p.frames - 1, result.position);
        if (selection.momentum) {
            read_vector(h5::dataset<Real>(file, "momentum", {count, n}), p.frames - 1, result.momentum);
        }
    }
    result.validate(system);
    return result;
}

}  // namespace psiqmd::pimd
