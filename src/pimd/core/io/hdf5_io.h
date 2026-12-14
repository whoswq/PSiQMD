#pragma once

/**
 * @file hdf5_io.h
 * @brief Serial HDF5 transfers for trajectory and checkpoint files.
 *
 * The solver owns the file, binds each series once and publishes complete rows.
 * Array extents count elements in row-major order. The solver defines physical units.
 */

#include <hdf5.h>

#include <array>
#include <cstddef>
#include <filesystem>
#include <highfive/H5File.hpp>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "core/types/array.h"

namespace psiqmd::pimd::h5 {

/// The writing rank explicitly closes the file before publishing a checkpoint.
class File final : public HighFive::File {
   public:
    using HighFive::File::File;

    /// Release all series, dataset and attribute handles before closing the file.
    void close();
};

/// Create a file exclusively. An existing path is an error.
File create_file(const std::filesystem::path& path);
/// Open an existing trajectory or checkpoint without write access.
File open_file_readonly(const std::filesystem::path& path);

/// Create a scalar file attribute.
template <class T>
void write_attribute(File& file, const std::string& key, const T& value) {
    file.createAttribute(key, value);
}

/// Read one scalar attribute with the requested HDF5 type.
template <class T>
T read_attribute(const File& file, const std::string& key) {
    const auto attribute = file.getAttribute(key);
    if (H5Sget_simple_extent_type(attribute.getSpace().getId()) != H5S_SCALAR ||
        !(attribute.getDataType() == HighFive::create_datatype<T>())) {
        throw std::invalid_argument("invalid HDF5 attribute " + key);
    }

    if constexpr (std::is_same_v<T, std::string>) {
        // HighFive 2.2.2 does not reclaim variable-length H5T_STRING attribute storage.
        char*      value  = nullptr;
        const auto status = H5Aread(attribute.getId(), attribute.getDataType().getId(), &value);
        const std::unique_ptr<char, decltype(&H5free_memory)> owner(value, H5free_memory);
        if (status < 0 || !owner) { throw std::runtime_error("cannot read HDF5 string " + key); }
        return std::string(owner.get());
    } else {
        return attribute.read<T>();
    }
}

/// Dataset dimensions in elements, with the last axis contiguous.
using Shape = std::vector<std::size_t>;

/// Require the product of all extents to match the caller's buffer size.
void check_size(const Shape& shape, std::size_t elements);

/// Return a dataset handle after checking the element type, rank and all extents.
template <class T>
HighFive::DataSet open_dataset(const File& file, const std::string& key, const Shape& shape) {
    auto field = file.getDataSet(key);
    if (field.getDimensions() != shape || !(field.getDataType() == HighFive::create_datatype<T>())) {
        throw std::invalid_argument("invalid HDF5 type or shape for " + key);
    }
    return field;
}

/// Create a dataset and write the caller's contiguous row-major array.
template <class Container>
void write_dataset(File& file, const std::string& key, const Shape& shape, const Container& values) {
    check_size(shape, values.size());
    auto field = file.createDataSet<typename Container::value_type>(key, HighFive::DataSpace(shape));
    field.write_raw(values.data());
}

/// Fill the caller's contiguous row-major buffer without resizing it.
template <class Container>
void read_dataset(const File& file, const std::string& key, const Shape& shape, Container& values) {
    check_size(shape, values.size());
    const auto field = open_dataset<typename Container::value_type>(file, key, shape);
    field.read(values.data());
}

/// Create a series or open an existing dataset with a matching layout.
enum class Access { create, open };

/// A series owns one dataset handle in the caller's file. The first axis gives
/// the allocated row count. The solver tracks the committed prefix separately.
template <class T, std::size_t Rank>
class Series {
   public:
    Series(File& file, const std::string& key, const std::array<std::size_t, Rank>& extents, Access access)
        : extents_(extents), data_(bind(file, key, access)) {}

    /// The returned reference borrows the handle for the lifetime of this series.
    const HighFive::DataSet& dataset() const { return data_; }
    std::size_t              extent(std::size_t axis) const { return extents_.at(axis); }

   private:
    HighFive::DataSet bind(File& file, const std::string& key, Access access) const {
        const Shape shape(extents_.begin(), extents_.end());
        if (access == Access::create) { return file.createDataSet<T>(key, HighFive::DataSpace(shape)); }
        return open_dataset<T>(file, key, shape);
    }

    std::array<std::size_t, Rank> extents_;  ///< [rows] for scalars or [rows, width] for vectors
    HighFive::DataSet             data_;     ///< Handle bound at construction
};

template <class T>
using ScalarSeries = Series<T, 1>;

using VectorSeries = Series<Real, 2>;

/// Allocate one scalar per scheduled row before sampling begins.
template <class T>
ScalarSeries<T> create_scalar_series(File& file, const std::string& key, std::size_t rows) {
    return {file, key, {rows}, Access::create};
}

/// Allocate a [rows, width] series with contiguous components in each row.
VectorSeries create_vector_series(File& file, const std::string& key, std::size_t rows, std::size_t width);

/// Write one zero-based row without advancing the committed count.
template <class T>
void write_scalar(const ScalarSeries<T>& field, std::size_t row, T value) {
    field.dataset().select({row}, {1}).write(value);
}

/// Read one scalar from a zero-based row.
template <class T>
T read_scalar(const ScalarSeries<T>& field, std::size_t row) {
    T value;
    field.dataset().select({row}, {1}).read(&value);
    return value;
}

/// Overwrite one row after matching the input width to extent(1).
void write_vector(const VectorSeries& field, std::size_t row, ConstView values);
/// Fill the caller's buffer after matching its width to extent(1).
void read_vector(const VectorSeries& field, std::size_t row, View values);

/// Borrow extent(1) contiguous reals for one write. The caller checks the width at setup.
void write_bound_vector(const VectorSeries& field, std::size_t row, const Real* values);

}  // namespace psiqmd::pimd::h5
