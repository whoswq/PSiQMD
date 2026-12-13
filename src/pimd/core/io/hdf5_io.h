// Serial HDF5 operations. Release borrowed dataset and attribute handles before closing the file.
#pragma once

#include <array>
#include <filesystem>
#include <highfive/H5File.hpp>
#include <memory>
#include <type_traits>

#include "core/types/array.h"

namespace psiqmd::pimd::h5 {

// HighFive otherwise reports close errors only in the destructor. Close explicitly before publishing.
class File final : public HighFive::File {
   public:
    using HighFive::File::File;
    void close();
};

template <class T>
T read_attribute(const File& file, const std::string& key) {
    const auto field = file.getAttribute(key);
    if (H5Sget_simple_extent_type(field.getSpace().getId()) != H5S_SCALAR ||
        !(field.getDataType() == HighFive::create_datatype<T>())) {
        throw std::invalid_argument("invalid HDF5 attribute " + key);
    }
    if constexpr (std::is_same_v<T, std::string>) {
        // HighFive 2.2.2 does not reclaim variable-length H5T_STRING attribute storage.
        char*      value  = nullptr;
        const auto status = H5Aread(field.getId(), field.getDataType().getId(), &value);
        std::unique_ptr<char, decltype(&H5free_memory)> owner(value, H5free_memory);
        if (status < 0 || !value) { throw std::runtime_error("cannot read HDF5 string " + key); }
        return std::string(value);
    } else {
        return field.read<T>();
    }
}

// Fixed extents include unused capacity. Inspect only the committed prefix.
using Shape = std::vector<std::size_t>;
template <class T>
HighFive::DataSet open_dataset(const File& file, const std::string& key, const Shape& shape) {
    auto field = file.getDataSet(key);
    if (field.getDimensions() != shape || !(field.getDataType() == HighFive::create_datatype<T>())) {
        throw std::invalid_argument("invalid HDF5 type or shape for " + key);
    }
    return field;
}

File create_file(const std::filesystem::path& path);
File open_file_readonly(const std::filesystem::path& path);

template <class T>
void write_attribute(File& file, const std::string& key, const T& value) {
    file.createAttribute(key, value);
}

// Fixed extents and rank are bound once. A scalar series cannot be used as a vector series.
enum class Access { create, open };

template <class T, std::size_t Rank>
class Series {
   public:
    Series(File& file, const std::string& key, const std::array<std::size_t, Rank>& extents, Access access)
        : extents_(extents), data_(bind(file, key, access)) {}
    const HighFive::DataSet& dataset() const { return data_; }
    std::size_t              extent(std::size_t axis) const { return extents_.at(axis); }

   private:
    HighFive::DataSet bind(File& file, const std::string& key, Access access) const {
        const Shape shape(extents_.begin(), extents_.end());
        if (access == Access::create) { return file.createDataSet<T>(key, HighFive::DataSpace(shape)); }
        return open_dataset<T>(file, key, shape);
    }
    std::array<std::size_t, Rank> extents_;
    HighFive::DataSet             data_;
};

template <class T>
using ScalarSeries = Series<T, 1>;
using VectorSeries = Series<Real, 2>;

template <class T>
ScalarSeries<T> create_scalar_series(File& file, const std::string& key, std::size_t rows) {
    return {file, key, {rows}, Access::create};
}
VectorSeries create_vector_series(File& file, const std::string& key, std::size_t rows, std::size_t width);

template <class T>
void write_scalar(const ScalarSeries<T>& field, std::size_t row, T value) {
    field.dataset().select({row}, {1}).write(value);
}
template <class T>
T read_scalar(const ScalarSeries<T>& field, std::size_t row) {
    T value;
    field.dataset().select({row}, {1}).read(&value);
    return value;
}

// Borrow one full row for this call. Check independently supplied views at the API boundary.
void write_vector(const VectorSeries& field, std::size_t row, ConstView values);
void read_vector(const VectorSeries& field, std::size_t row, View values);

// For a fixed layout bound at setup, values must point to exactly extent(1) reals.
void write_bound_vector(const VectorSeries& field, std::size_t row, const Real* values);

// Transfer a complete, contiguous row-major array. Shape must cover exactly values.size() elements.
void check_size(const Shape& shape, std::size_t elements);
template <class Container>
void write_dataset(File& file, const std::string& key, const Shape& shape, const Container& values) {
    check_size(shape, values.size());
    auto field = file.createDataSet<typename Container::value_type>(key, HighFive::DataSpace(shape));
    field.write_raw(values.data());
}
template <class Container>
void read_dataset(const File& file, const std::string& key, const Shape& shape, Container& values) {
    check_size(shape, values.size());
    open_dataset<typename Container::value_type>(file, key, shape).read(values.data());
}
}  // namespace psiqmd::pimd::h5
