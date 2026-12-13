// Serial MD file primitives. One group leader owns the file and all borrowed HDF5 handles.
#pragma once

#include <highfive/H5File.hpp>

#include "core/io/input.h"
#include "core/state/run_state.h"

namespace psiqmd::pimd::h5 {

// HighFive otherwise reports close errors only in the destructor. Close explicitly before publishing.
class File final : public HighFive::File {
   public:
    using HighFive::File::File;
    void close();
};

template <class T>
T attribute(const File& file, const std::string& key) {
    const auto field = file.getAttribute(key);
    if (H5Sget_simple_extent_type(field.getSpace().getId()) != H5S_SCALAR ||
        !(field.getDataType() == HighFive::create_datatype<T>())) {
        throw std::invalid_argument("invalid HDF5 attribute " + key);
    }
    return field.read<T>();
}

// Fixed extents include unused capacity. Inspect only the committed prefix.
using Shape = std::vector<std::size_t>;
template <class T>
HighFive::DataSet dataset(const File& file, const std::string& key, const Shape& shape) {
    auto field = file.getDataSet(key);
    if (field.getDimensions() != shape || !(field.getDataType() == HighFive::create_datatype<T>())) {
        throw std::invalid_argument("invalid HDF5 type or shape for " + key);
    }
    return field;
}

void           write_header(File& file, const std::string& kind, const RunDefinition& definition, std::uint64_t id);
RunDefinition  read_header(const File& file, const std::string& kind);
void           publish(File& file, const OutputProgress& progress);
OutputProgress progress(const File& file);

}  // namespace psiqmd::pimd::h5
