#include "solver/md/io/format.h"

#include "solver/thermostat/input.h"

namespace psiqmd::pimd::md_io {

using h5::File;
using h5::read_attribute;
using h5::write_attribute;
using namespace input;

std::string encode_definition(const MdDefinition& d) {
    const auto& s    = d.system;
    const auto& c    = d.schedule;
    Json        root = {
        {"system",
         {{"dimension", s.dimension},
          {"physical_mass", s.physical_mass},
          {"atom_types", s.atom_types},
          {"bonds", s.bonds}}                            },
        {"model",      d.model.parameters                },
        {"solver",
         {{"method", "md"},
          {"representation", "cartesian"},
          {"nbead", 1},
          {"action", "classical"},
          {"integrator", d.integrator},
          {"dt", d.dt}}                                  },
        {"control",
         {{"type", "time_evolution"},
          {"nstep", c.nstep},
          {"check_interval", c.check_interval},
          {"sample_interval", c.sample_interval},
          {"initial_sample", c.initial_sample}}          },
        {"estimators", d.estimators                      },
        {"random",     {{"seed", d.seed}}                },
        {"output",
         {{"frame_fields", d.frame_fields},
          {"frame_interval", c.frame_interval},
          {"checkpoint_interval", c.checkpoint_interval}}}
    };
    if (d.thermostat) { root["thermostat"] = encode_langevin(*d.thermostat); }
    return root.dump();
}

MdDefinition decode_definition(const std::string& encoded) {
    const auto root = read_json(encoded);
    auto       d    = read_md_definition(root, count(root.at("solver").at("nbead"), "solver.nbead"));
    // Reject absent fields even where the input reader offers a default.
    if (encode_definition(d) != root.dump()) {
        throw std::invalid_argument("incomplete or invalid MD file definition");
    }
    return d;
}

namespace {

constexpr char units[] =
    "atomic units: time, Cartesian position (bohr), canonical momentum, energy (hartree), positive gradient "
    "(hartree/bohr)";

std::string layout(const MdDefinition& d, const std::string& kind) {
    if (kind == "checkpoint") {
        return "position,momentum,gradient [D]; potential_energy [1]; rng_state; last_sample [estimators]; last_frame "
               "[selected,D] when present";
    }
    std::string fields = "sample_step,time";
    for (const auto& name : d.estimators) { fields += "," + name; }
    fields += " [sample]";
    if (!d.frame_fields.empty()) {
        fields += "; frame_step,frame_time [frame]; ";
        for (const auto& name : d.frame_fields) { fields += name + " [frame,D] "; }
    }
    return fields;
}
std::optional<Step> last(const File& file, const char* key, Step count) {
    const auto step = read_attribute<Step>(file, key);
    if (count) { return step; }
    if (step) { throw std::invalid_argument(std::string("unexpected ") + key); }
    return std::nullopt;
}
}  // namespace

void write_header(File& file, const std::string& kind, const MdDefinition& d, const std::string& encoded,
                  std::uint64_t id) {
    write_attribute(file, "format_version", std::uint64_t{2});
    write_attribute(file, "kind", kind);
    write_attribute(file, "units", std::string(units));
    write_attribute(file, "fields", layout(d, kind));
    write_attribute(file, "trajectory_id", id);
    write_attribute(file, "definition", encoded);
}

MdDefinition read_header(const File& file, const std::string& kind) {
    if (read_attribute<Step>(file, "format_version") != 2 || read_attribute<std::string>(file, "kind") != kind ||
        read_attribute<std::string>(file, "units") != units) {
        throw std::invalid_argument("unsupported MD HDF5 header or units");
    }
    auto definition = decode_definition(read_attribute<std::string>(file, "definition"));
    if (read_attribute<std::string>(file, "fields") != layout(definition, kind)) {
        throw std::invalid_argument("inconsistent MD HDF5 fields");
    }
    return definition;
}

ProgressWriter::ProgressWriter(File& file, const OutputProgress& initial)
    : file_(file),
      last_sample_(file.createAttribute<Step>("last_sample_step", HighFive::DataSpace::From(Step{}))),
      last_frame_(file.createAttribute<Step>("last_frame_step", HighFive::DataSpace::From(Step{}))),
      frames_(file.createAttribute<Step>("valid_frame_count", HighFive::DataSpace::From(Step{}))),
      samples_(file.createAttribute<Step>("valid_sample_count", HighFive::DataSpace::From(Step{}))) {
    publish(initial);
}

void ProgressWriter::publish(const OutputProgress& p) {
    // Flush complete data before exposing the corresponding valid counts.
    file_.flush();
    last_sample_.write(p.last_sample.value_or(0));
    last_frame_.write(p.last_frame.value_or(0));
    frames_.write(p.frames);
    samples_.write(p.samples);
    file_.flush();
}

OutputProgress progress(const File& file) {
    const auto samples = read_attribute<Step>(file, "valid_sample_count");
    const auto frames  = read_attribute<Step>(file, "valid_frame_count");
    return {samples, last(file, "last_sample_step", samples), frames, last(file, "last_frame_step", frames)};
}

}  // namespace psiqmd::pimd::md_io
