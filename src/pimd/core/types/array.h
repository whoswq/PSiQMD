// Contiguous numeric storage and borrowed C++17 views. The last index varies fastest.
#pragma once

#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

#include "core/types/scalar.h"
#include "core/types/tcb/span.hpp"

namespace psiqmd::pimd {

using Array = std::vector<Real>;

// Borrow only live storage. Reacquire after resize, replacement or restore.
// Validate ranges at the call boundary before indexing or taking subspans.
using View      = tcb::span<Real>;
using ConstView = tcb::span<const Real>;

inline std::size_t checked_product(std::size_t rows, std::size_t columns) {
    if (columns && rows > std::numeric_limits<std::size_t>::max() / columns) {
        throw std::overflow_error("array shape exceeds size_t");
    }
    return rows * columns;
}

}  // namespace psiqmd::pimd
