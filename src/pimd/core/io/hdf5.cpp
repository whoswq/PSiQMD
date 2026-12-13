#include "core/io/hdf5.h"

namespace psiqmd::pimd::h5 {
namespace {

constexpr char units[] =
    "atomic units: time, Cartesian position (bohr), canonical momentum, energy (hartree), positive gradient "
    "(hartree/bohr)";
constexpr char layout[] =
    "sample_step,time,energies [sample]; frame_step,frame_time [frame]; position,momentum,gradient [frame,D] or [D] at "
    "checkpoint; D = atom then xyz";

void store(File& file, const char* key, Step value) {
    if (file.hasAttribute(key)) {
        file.getAttribute(key).write(value);
    } else {
        file.createAttribute(key, value);
    }
}

std::optional<Step> last(const File& file, const char* key, Step count) {
    const auto step = attribute<Step>(file, key);
    if (count) { return step; }
    if (step) { throw std::invalid_argument(std::string("unexpected ") + key); }
    return std::nullopt;
}
}  // namespace

void File::close() {
    flush();
    if (H5Fget_obj_count(_hid, H5F_OBJ_ALL) != 1 || H5Fclose(_hid) < 0) {
        throw std::runtime_error("cannot close MD HDF5 file");
    }
    _hid = H5I_INVALID_HID;
}

void write_header(File& file, const std::string& kind, const RunDefinition& definition, std::uint64_t id) {
    file.createAttribute("format_version", std::uint64_t{1});
    file.createAttribute("kind", kind);
    file.createAttribute("units", std::string(units));
    file.createAttribute("fields", std::string(layout));
    file.createAttribute("trajectory_id", id);
    file.createAttribute("definition", encode_definition(definition));
}

RunDefinition read_header(const File& file, const std::string& kind) {
    if (attribute<Step>(file, "format_version") != 1 || attribute<std::string>(file, "kind") != kind ||
        attribute<std::string>(file, "units") != units || attribute<std::string>(file, "fields") != layout) {
        throw std::invalid_argument("unsupported MD HDF5 header or units");
    }
    return decode_definition(attribute<std::string>(file, "definition"));
}

void publish(File& file, const OutputProgress& p) {
    // Flush complete data before exposing the corresponding valid counts.
    file.flush();
    store(file, "last_sample_step", p.last_sample.value_or(0));
    store(file, "last_frame_step", p.last_frame.value_or(0));
    store(file, "valid_frame_count", p.frames);
    store(file, "valid_sample_count", p.samples);
    file.flush();
}

OutputProgress progress(const File& file) {
    const auto samples = attribute<Step>(file, "valid_sample_count");
    const auto frames  = attribute<Step>(file, "valid_frame_count");
    return {samples, last(file, "last_sample_step", samples), frames, last(file, "last_frame_step", frames)};
}

}  // namespace psiqmd::pimd::h5
