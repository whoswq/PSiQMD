#pragma once

/**
 * @file input.h
 * @brief Read layout and calculation parameters from an in-memory JSON snapshot.
 *
 * Startup, solver and model readers share these checks. Numeric arrays retain
 * input order. Unit-aware readers return atomic units.
 */

#include <cstdint>
#include <initializer_list>
#include <nlohmann/json.hpp>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include "core/math/physics.h"
#include "core/state/System.h"
#include "core/types/array.h"
#include "core/types/scalar.h"

namespace psiqmd::pimd {

/// Startup uses these counts to check the requested parallel mode against MPI WORLD.
struct LayoutCounts {
    int                ntraj;                 ///< Number of trajectories (> 0).
    int                nbead;                 ///< Beads per trajectory (> 0).
    std::optional<int> ranks_per_trajectory;  ///< MPI ranks per trajectory (> 0), required only for hybrid_para.

    bool calculation = false;  ///< True if startup must prepare a calculation after checking the layout.
};

/// Validate the JSON document and read the startup layout without modifying the snapshot.
/// @throws std::invalid_argument on malformed JSON, duplicate keys or invalid layout fields.
LayoutCounts parse_layout(const std::string& snapshot);

namespace input {

using Json = nlohmann::json;

/// Select the layout requirements enforced by read_layout().
enum class InputMode {
    startup,  ///< Accept legacy solver_parm and default each missing ntraj or nbead to one.
    run       ///< Require control.ntraj and solver.nbead and reject solver_parm.
};

/// Parse a root object, rejecting raw NUL bytes and duplicate keys within each object.
Json read_json(const std::string& snapshot);

/// Reject non-object sections and unknown fields. Callers check required fields separately.
void fields(const Json& object, const char* section, std::initializer_list<std::string_view> supported);

/// Read layout counts from a parsed document. Startup checks the parallel mode separately.
LayoutCounts read_layout(const Json& root, InputMode mode);

/// Read a nonempty string.
std::string name(const Json& value, const char* key);

/// Read an unsigned integer token without converting from floating point.
std::uint64_t integer(const Json& value, const std::string& key);

/// Require a positive integer that fits an MPI int count.
int count(const Json& value, const std::string& key);

/// Read an unsigned step interval, returning zero when the key is absent.
Step interval(const Json& object, const char* key);

/// Read a finite number without unit conversion.
Real number(const Json& value, const char* key);

/// Read a nonempty flat array of finite numbers in input order without unit conversion.
Array array(const Json& value, const char* key);

/// Read an array of nonempty strings in input order. The array may be empty.
std::vector<std::string> names(const Json& value, const char* key);

/// Read a flat array in atomic units or convert all entries of `values` using one `unit`.
Array quantity_array(const Json& value, const char* key, units::Quantity kind);

/// Read a number in atomic units or convert a number and unit given as a string.
/// The result must be finite and, except for pressure, positive.
Real quantity(const Json& value, const char* key, units::Quantity kind);

/// Read an explicit system or use the selected reader's defaults. The caller checks the reader name.
/// Inline and file isotope labels select one mass per atom, repeated over its Cartesian components.
/// Topology atomic numbers, when present, identify elements independently of the atom names.
System read_system(const Json& section, System defaults = {});

/// Apply an array of isotope labels to an existing system in atom order and validate the result.
System isotope_system(System system, const Json& labels);

}  // namespace input

}  // namespace psiqmd::pimd
