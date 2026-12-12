// Contiguous numeric storage and borrowed C++17 views. The last index varies fastest.
#pragma once

#include <cstddef>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace psiqmd::pimd {

using Real  = double;
using Array = std::vector<Real>;

inline std::size_t checked_product(std::size_t rows, std::size_t columns) {
    if (columns && rows > std::numeric_limits<std::size_t>::max() / columns) {
        throw std::overflow_error("array shape exceeds size_t");
    }
    return rows * columns;
}

// The owner must outlive every view. Reacquire after resize, replacement or restore.
// No implicit views of temporary arrays or conversion from read-only to mutable.
template <class T>
class ArrayView {
   public:
    ArrayView() = default;
    ArrayView(T* data, std::size_t size) : data_(data), size_(size) {
        if (size && !data) { throw std::invalid_argument("null storage for nonempty view"); }
    }

    using Storage = std::vector<std::remove_const_t<T>>;
    using Owner   = std::conditional_t<std::is_const_v<T>, const Storage, Storage>;
    ArrayView(Owner& owner) : ArrayView(owner.data(), owner.size()) {}
    ArrayView(Owner&&) = delete;

    template <class U, std::enable_if_t<std::is_convertible_v<U (*)[], T (*)[]>, int> = 0>
    ArrayView(ArrayView<U> other) : ArrayView(other.data(), other.size()) {}

    T*          data() const { return data_; }
    std::size_t size() const { return size_; }
    bool        empty() const { return size_ == 0; }
    T*          begin() const { return data_; }
    T*          end() const { return size_ ? data_ + size_ : data_; }

    T& operator[](std::size_t i) const {
        if (i >= size_) { throw std::out_of_range("array index outside view"); }
        return data_[i];
    }

    ArrayView subview(std::size_t first, std::size_t length) const {
        if (first > size_ || length > size_ - first) { throw std::out_of_range("subview outside array"); }
        return {first ? data_ + first : data_, length};
    }

   private:
    T*          data_ = nullptr;
    std::size_t size_ = 0;
};

using View      = ArrayView<Real>;
using ConstView = ArrayView<const Real>;

// Row-major matrix over exactly rows * columns elements. Rows are contiguous subviews.
template <class T>
class MatrixView {
   public:
    MatrixView(ArrayView<T> values, std::size_t rows, std::size_t columns)
        : values_(values), rows_(rows), columns_(columns) {
        if (checked_product(rows, columns) != values.size()) {
            throw std::invalid_argument("matrix shape does not match storage");
        }
    }
    std::size_t rows() const { return rows_; }
    std::size_t columns() const { return columns_; }

    ArrayView<T> row(std::size_t i) const {
        if (i >= rows_) { throw std::out_of_range("row outside matrix"); }
        return values_.subview(i * columns_, columns_);
    }
    T& operator()(std::size_t i, std::size_t j) const { return row(i)[j]; }

   private:
    ArrayView<T> values_;
    std::size_t  rows_;
    std::size_t  columns_;
};

}  // namespace psiqmd::pimd
