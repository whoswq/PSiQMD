#include "core/io/hdf5_io.h"

namespace psiqmd::pimd::h5 {

File create_file(const std::filesystem::path& path) { return File(path.string(), File::Excl); }
File open_file_readonly(const std::filesystem::path& path) { return File(path.string(), File::ReadOnly); }
void File::close() {
    flush();
    if (H5Fget_obj_count(_hid, H5F_OBJ_ALL) != 1 || H5Fclose(_hid) < 0) {
        throw std::runtime_error("cannot close HDF5 file");
    }
    _hid = H5I_INVALID_HID;
}

VectorSeries create_vector_series(File& file, const std::string& key, std::size_t rows, std::size_t width) {
    return {
        file, key, {rows, width},
          Access::create
    };
}

void write_bound_vector(const VectorSeries& field, std::size_t row, const Real* values) {
    field.dataset().select({row, 0}, {1, field.extent(1)}).write_raw(values);
}

void write_vector(const VectorSeries& field, std::size_t row, ConstView values) {
    if (values.size() != field.extent(1)) { throw std::invalid_argument("HDF5 vector width mismatch"); }
    write_bound_vector(field, row, values.data());
}

void read_vector(const VectorSeries& field, std::size_t row, View values) {
    if (values.size() != field.extent(1)) { throw std::invalid_argument("HDF5 vector width mismatch"); }
    field.dataset().select({row, 0}, {1, field.extent(1)}).read(values.data());
}

void check_size(const Shape& shape, std::size_t elements) {
    std::size_t size = 1;
    for (auto dim : shape) { size = checked_product(size, dim); }
    if (size != elements) { throw std::invalid_argument("HDF5 array size does not match shape"); }
}
}  // namespace psiqmd::pimd::h5
