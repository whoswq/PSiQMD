#include "solver/md/io/trajectory.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>

#include "solver/md/io/format.h"

namespace psiqmd::pimd::md_io {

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

Step grid(const Schedule& s, bool frame, Step row, Step limit) {
    if (row >= limit) { throw std::invalid_argument("MD record outside output grid"); }
    return (row + !s.initial_sample) * (frame ? s.frame_interval : s.sample_interval);
}

Real time_at(Step step, const MdDefinition& d) {
    const Real time = step * d.dt;
    if (!std::isfinite(time)) { throw std::invalid_argument("nonfinite MD output time"); }
    return time;
}

OutputProgress checked_progress(const h5::File& file, const MdDefinition& d) {
    const auto  p = progress(file);
    const auto& s = d.schedule;
    if ((p.samples && grid(s, false, p.samples - 1, capacity(s, false)) != *p.last_sample) ||
        (p.frames && grid(s, true, p.frames - 1, capacity(s, true)) != *p.last_frame) ||
        p.frames != (s.frame_interval && p.samples ? *p.last_sample / s.frame_interval + s.initial_sample : 0)) {
        throw std::invalid_argument("inconsistent MD output progress");
    }
    return p;
}

void read_frame(const h5::VectorSeries& field, Step row, View buffer) {
    h5::read_vector(field, row, buffer);
    for (Real x : buffer) {
        if (!std::isfinite(x)) { throw std::invalid_argument("nonfinite frame field " + field.dataset().getPath()); }
    }
}

// Resolve the input names once, preserving estimator order in files and checkpoint histories.
struct Energies {
    Real potential, kinetic, total;
};

using EnergyField = Real Energies::*;
EnergyField              energy_field(const std::string& key) {
    if (key == "potential_energy") { return &Energies::potential; }
    if (key == "kinetic_energy") { return &Energies::kinetic; }
    if (key == "total_energy") { return &Energies::total; }
    throw std::invalid_argument("unknown estimator " + key);
}

struct EnergyColumn {
    EnergyField            field;
    h5::ScalarSeries<Real> data;
};

struct FrameColumn {
    ConstView (*values)(const MdState&);
    h5::VectorSeries data;
};

FrameColumn bind_frame(const std::string& key, h5::VectorSeries data) {
    if (key == "position") {
        return {[](const MdState& s) -> ConstView { return s.particles.position; }, data};
    }
    if (key == "momentum") {
        return {[](const MdState& s) -> ConstView { return s.particles.momentum; }, data};
    }
    if (key == "gradient") {
        return {[](const MdState& s) -> ConstView { return s.force.gradient; }, data};
    }
    throw std::invalid_argument("unknown frame field " + key);
}

// Open each selected column once. Rows use one contiguous vector per Cartesian field.
struct Columns {
    Columns(h5::File& file, const MdDefinition& d, h5::Access access)
        : samples(capacity(d.schedule, false)),
          frames(capacity(d.schedule, true)),
          step(file, "sample_step", {samples}, access),
          time(file, "time", {samples}, access) {
        if (!d.frame_fields.empty()) {
            frame_step = h5::ScalarSeries<Step>(file, "frame_step", {frames}, access);
            frame_time = h5::ScalarSeries<Real>(file, "frame_time", {frames}, access);
        }
        for (const auto& key : d.estimators) {
            energies.push_back({energy_field(key), h5::ScalarSeries<Real>(file, key, {samples}, access)});
        }
        for (const auto& key : d.frame_fields) {
            h5::VectorSeries data(file, key, {frames, d.system.ndof()}, access);
            vectors.push_back(bind_frame(key, data));
        }
    }
    Step                                  samples;
    Step                                  frames;
    h5::ScalarSeries<Step>                step;
    h5::ScalarSeries<Real>                time;
    std::optional<h5::ScalarSeries<Step>> frame_step;
    std::optional<h5::ScalarSeries<Real>> frame_time;
    std::vector<EnergyColumn>             energies;
    std::vector<FrameColumn>              vectors;
};

HistoryEnd boundary(const Columns& columns, const MdDefinition& d, const OutputProgress& progress) {
    HistoryEnd result;
    if (progress.samples) {
        for (const auto& column : columns.energies) {
            result.energies.push_back(h5::read_scalar<Real>(column.data, progress.samples - 1));
        }
    }
    if (progress.frames) {
        const auto n = d.system.ndof();
        result.frame.resize(checked_product(columns.vectors.size(), n));
        for (std::size_t i = 0; i < columns.vectors.size(); ++i) {
            read_frame(columns.vectors[i].data, progress.frames - 1, View(result.frame).subspan(i * n, n));
        }
    }
    return result;
}

// An overlapping sample or frame must also match the saved dynamical state.
void check_boundary(const MdCheckpoint& saved, const Columns& columns) {
    const auto  found = boundary(columns, *saved.definition, saved.run->output);
    const auto& run   = *saved.run;
    const auto& d     = *saved.definition;
    const auto& state = *saved.state;
    if (saved.history.energies != found.energies || saved.history.frame != found.frame) {
        throw std::invalid_argument("checkpoint and trajectory history boundary differ");
    }
    if (run.output.last_sample == run.next_step - 1) {
        const Real     kinetic   = kinetic_energy(MdParameters(d.system.physical_mass, d.dt), state);
        const Real     potential = state.force.energy[0];
        const Energies values{potential, kinetic, potential + kinetic};
        for (std::size_t i = 0; i < columns.energies.size(); ++i) {
            if (values.*columns.energies[i].field != found.energies[i]) {
                throw std::invalid_argument("checkpoint energy disagrees with sample");
            }
        }
    }
    if (run.output.last_frame == run.next_step - 1) {
        auto first = found.frame.begin();
        for (const auto& column : columns.vectors) {
            const auto data = column.values(state);
            if (!std::equal(data.begin(), data.end(), first)) {
                throw std::invalid_argument("checkpoint disagrees with frame");
            }
            first += data.size();
        }
    }
}

Real check_time(const h5::ScalarSeries<Step>& steps, const h5::ScalarSeries<Real>& times, Step row, Step expected,
                const MdDefinition& d) {
    const Real time = time_at(expected, d);
    if (h5::read_scalar<Step>(steps, row) != expected || h5::read_scalar<Real>(times, row) != time) {
        throw std::invalid_argument("invalid MD output step or time at row " + std::to_string(row));
    }
    return time;
}

// Validate the prefix with bounded memory. Extra records beyond the checkpoint stay in the source.
OutputProgress copy_prefix(const Columns& from, const MdDefinition& old, Columns& destination,
                           const OutputProgress& prefix) {
    OutputProgress copied;
    Array          buffer(prefix.frames ? old.system.ndof() : 0);  // [D] one Cartesian field
    for (Step i = 0; i < prefix.samples; ++i) {
        const Step step = grid(old.schedule, false, i, from.samples);
        const Real time = check_time(from.step, from.time, i, step, old);
        ++copied.samples;
        copied.last_sample = step;
        h5::write_scalar(destination.step, i, step);
        h5::write_scalar(destination.time, i, time);
        for (std::size_t j = 0; j < from.energies.size(); ++j) {
            const Real x = h5::read_scalar<Real>(from.energies[j].data, i);
            if (!std::isfinite(x)) { throw std::invalid_argument("nonfinite MD sample " + old.estimators[j]); }
            h5::write_scalar(destination.energies[j].data, i, x);
        }
    }
    for (Step i = 0; i < prefix.frames; ++i) {
        const Step step = grid(old.schedule, true, i, from.frames);
        const Real time = check_time(*from.frame_step, *from.frame_time, i, step, old);
        ++copied.frames;
        copied.last_frame = step;
        h5::write_scalar(*destination.frame_step, i, step);
        h5::write_scalar(*destination.frame_time, i, time);
        for (std::size_t j = 0; j < from.vectors.size(); ++j) {
            read_frame(from.vectors[j].data, i, buffer);
            h5::write_vector(destination.vectors[j].data, i, buffer);
        }
    }
    return copied;
}

}  // namespace

fs::path trajectory_path(const fs::path& directory, Step id) { return numbered(directory, "trajectory", id); }
fs::path checkpoint_path(const fs::path& directory, Step id) { return numbered(directory, "checkpoint", id); }

struct TrajectoryWriter::Impl {
    Impl(const fs::path& directory, const MdDefinition& d, Step id)
        : definition(d),
          encoded(encode_definition(d)),
          trajectory_id(id),
          checkpoint_file(checkpoint_path(directory, id)),
          file(h5::create_file(trajectory_path(directory, id))) {
        write_header(file, "trajectory", d, encoded, id);
        columns.emplace(file, d, h5::Access::create);
        progress.emplace(file, output);
    }
    const MdDefinition&           definition;
    const std::string             encoded;
    Step                          trajectory_id;
    fs::path                      checkpoint_file;
    h5::File                      file;
    std::optional<Columns>        columns;
    std::optional<ProgressWriter> progress;
    OutputProgress                output;
};

TrajectoryWriter::TrajectoryWriter(const fs::path& directory, const MdDefinition& definition, Step id) {
    definition.schedule.validate();
    if (definition.frame_fields.empty() != (definition.schedule.frame_interval == 0)) {
        throw std::invalid_argument("output.frame_fields and frame_interval disagree");
    }
    impl_ = std::make_unique<Impl>(directory, definition, id);
}
TrajectoryWriter::~TrajectoryWriter() = default;

void TrajectoryWriter::record(Step step, const MdState& state, Real kinetic) {
    auto&       w       = *impl_;
    auto&       columns = w.columns.value();
    const auto& d       = w.definition;
    validate_md_values(state);
    const auto potential = state.force.energy[0];
    const auto total     = potential + kinetic;
    if (!std::isfinite(total)) { throw std::invalid_argument("nonfinite MD energy"); }
    auto       next = w.output;
    const auto i    = next.samples++;
    if (step != grid(d.schedule, false, i, columns.samples)) { throw std::invalid_argument("unexpected sample step"); }
    const Real time = time_at(step, d);
    h5::write_scalar(columns.step, i, step);
    h5::write_scalar(columns.time, i, time);
    const Energies values{potential, kinetic, total};
    for (auto& column : columns.energies) { h5::write_scalar(column.data, i, values.*column.field); }
    next.last_sample = step;
    if (d.schedule.writes_frame(step)) {
        const auto j = next.frames++;
        if (step != grid(d.schedule, true, j, columns.frames)) { throw std::invalid_argument("unexpected frame step"); }
        h5::write_scalar(*columns.frame_step, j, step);
        h5::write_scalar(*columns.frame_time, j, time);
        for (auto& column : columns.vectors) { h5::write_bound_vector(column.data, j, column.values(state).data()); }
        next.last_frame = step;
    }
    w.progress->publish(next);
    w.output = next;
}

MdTrajectory TrajectoryWriter::restore(const fs::path& checkpoint) {
    auto& w = *impl_;
    if (w.output.samples) { throw std::logic_error("resume requires empty destination"); }
    const auto  path      = source_path(checkpoint, w.trajectory_id, false);
    const auto  saved     = read_checkpoint(path);
    auto        history   = h5::open_file_readonly(trajectory_path(path.parent_path(), w.trajectory_id));
    const auto  old       = read_header(history, "trajectory");
    const auto  available = checked_progress(history, old);
    const auto& prefix    = saved.run->output;
    if (h5::read_attribute<Step>(history, "trajectory_id") != w.trajectory_id || !compatible(old, w.definition) ||
        !compatible(*saved.definition, w.definition) || saved.run->trajectory_id != w.trajectory_id ||
        saved.run->next_step - 1 > w.definition.schedule.nstep || available.samples < prefix.samples ||
        available.frames < prefix.frames) {
        throw std::invalid_argument("incompatible or incomplete trajectory history");
    }
    const Columns from(history, old, h5::Access::open);
    check_boundary(saved, from);
    const auto copied = copy_prefix(from, old, w.columns.value(), prefix);
    auto live = resume(w.definition, w.trajectory_id, saved, copied,
                       [](const MdDefinition& d, const MdState& state) { validate_md_state(d.system.ndof(), state); });
    w.progress->publish(prefix);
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
    write_checkpoint(w.checkpoint_file, w.definition, w.encoded, trajectory,
                     boundary(w.columns.value(), w.definition, w.output));
}

void TrajectoryWriter::close() {
    impl_->progress.reset();
    impl_->columns.reset();
    impl_->file.close();
}

InitialConfiguration read_initial(const RestartInput& selection, const MdDefinition& definition, Step id) {
    const auto&    system = definition.system;
    const fs::path source(selection.file);
    const auto     path = source_path(source, id, true);
    auto           file = h5::open_file_readonly(path);
    const auto     kind = h5::read_attribute<std::string>(file, "kind");
    if (kind != "trajectory" && kind != "checkpoint") { throw std::invalid_argument("unsupported MD import file"); }
    const auto  old       = read_header(file, kind);
    const auto  source_id = h5::read_attribute<Step>(file, "trajectory_id");
    const auto  n         = system.ndof();
    const auto& model     = definition.model;
    const bool  accepts =
        model.accepts_import ? model.accepts_import(old.model.parameters) : model.parameters == old.model.parameters;
    if (!accepts || (fs::is_directory(source) && source_id != id) || old.system.ndof() != n ||
        old.system.dimension != system.dimension ||
        (!system.atom_types.empty() && !old.system.atom_types.empty() && system.atom_types != old.system.atom_types)) {
        throw std::invalid_argument("incompatible MD import system or trajectory");
    }
    InitialConfiguration result{Array(n), selection.momentum ? Array(n) : Array(), {}};
    if (kind == "checkpoint") {
        h5::read_dataset(file, "position", {n}, result.position);
        if (selection.momentum) { h5::read_dataset(file, "momentum", {n}, result.momentum); }
    } else {
        const auto has_field = [&](const std::string& key) {
            return std::find(old.frame_fields.begin(), old.frame_fields.end(), key) != old.frame_fields.end() &&
                   file.exist(key);
        };
        if (!has_field("position")) { throw std::invalid_argument("no valid frame with position to import"); }
        if (selection.momentum && !has_field("momentum")) { throw std::invalid_argument("missing imported momentum"); }
        const auto p = checked_progress(file, old);
        if (!p.frames) { throw std::invalid_argument("no valid frame to import"); }
        const Step count = capacity(old.schedule, true);
        check_time(h5::ScalarSeries<Step>(file, "frame_step", {count}, h5::Access::open),
                   h5::ScalarSeries<Real>(file, "frame_time", {count}, h5::Access::open), p.frames - 1, *p.last_frame,
                   old);
        read_frame(h5::VectorSeries(file, "position", {count, n}, h5::Access::open), p.frames - 1, result.position);
        if (selection.momentum) {
            read_frame(h5::VectorSeries(file, "momentum", {count, n}, h5::Access::open), p.frames - 1, result.momentum);
        }
    }
    result.validate(system);
    return result;
}

}  // namespace psiqmd::pimd::md_io
