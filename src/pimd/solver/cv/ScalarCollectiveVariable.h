#pragma once

/**
 * @file ScalarCollectiveVariable.h
 * @brief Bead-local coordinates, sparse Cartesian Jacobians and isotropic responses.
 *        Positions use component order within atom, in bohr. Angles are in radians.
 */
#include <array>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "core/io/input.h"
#include "core/math/PeriodicCell.h"

namespace psiqmd::pimd::cv {

/// Geometry at one force stage. Owns its cell, empty for a vacuum.
class GeometryContext {
   public:
    explicit GeometryContext(ConstView cell);
    bool periodic() const { return cell_.has_value(); }
    /// Return the nearest image of to minus from. Reject image ties before differentiation.
    Vector3 displacement(const Vector3& from, const Vector3& to) const;

   private:
    std::optional<PeriodicCell> cell_;
};

/// One entry of the Jacobian of xi with respect to one configuration R.
struct Entry {
    std::size_t index;       ///< Component of R, zero-based
    Real        derivative;  ///< d xi / d R[index]
};

/// Caller-owned results. Evaluate overwrites them, including after a failed attempt.
class Workspace {
   public:
    explicit Workspace(std::size_t capacity) { entries_.reserve(capacity); }
    Real value() const { return value_; }
    /// d xi(exp(lambda) R, exp(lambda) h) / d lambda at zero, when supported.
    Real                      affine() const { return affine_; }
    const std::vector<Entry>& entries() const { return entries_; }

   private:
    friend class ScalarCollectiveVariable;
    void               add(std::size_t index, Real derivative);
    Real               value_  = 0;
    Real               affine_ = 0;
    std::vector<Entry> entries_;  ///< Merged Jacobian, at most one entry per component
};

/// Immutable definition shared by trajectories. The caller owns every mutable result.
class ScalarCollectiveVariable {
   public:
    const input::Json& definition() const { return definition_; }
    const std::string& value_kind() const { return kind_; }
    Real               period() const { return period_; }
    int                type_id() const { return static_cast<int>(type_); }
    bool               supports_affine() const { return affine_; }
    std::size_t        capacity() const { return capacity_; }

    /// Evaluate one bead [D] and overwrite work. Discard results on failure.
    void evaluate(ConstView coordinates, const GeometryContext& geometry, Workspace& work) const;

   private:
    friend class CvRegistry;
    ScalarCollectiveVariable() = default;

    // Stable IDs shared with the analysis convention.
    enum class Type { difference = 0, component, distance, angle, dihedral, combination, plane };
    struct Term {
        Real                                            coefficient;
        std::shared_ptr<const ScalarCollectiveVariable> coordinate;
    };

    /// Return the unscaled value and add scale times the derivatives to work.
    Real accumulate(ConstView coordinates, const GeometryContext& geometry, Real scale, Workspace& work) const;

    input::Json                definition_;  ///< Normalized recursive input, including defaults
    Type                       type_;
    std::string                kind_;                  ///< length, angle or dimensionless
    Real                       period_   = 0;          ///< Zero for a linear value domain
    bool                       affine_   = true;       ///< All leaves support isotropic derivatives
    bool                       periodic_ = false;      ///< Whether the system has a cell
    std::size_t                ndof_     = 0;          ///< Cartesian components per bead
    std::size_t                capacity_ = 0;          ///< Upper bound on sparse Jacobian size
    std::array<std::size_t, 4> indices_{};             ///< Atom indices or one coordinate index
    Real                       epsilon_      = 1e-12;  ///< Shortest allowed bond in bohr
    Real                       sine_epsilon_ = 1e-12;  ///< Plane degeneracy threshold
    Real                       offset_       = 0;      ///< Constant value added to a linear combination
    std::vector<Term>          terms_;                 ///< Ordered children of a linear combination
};

/// Parse a bead-local coordinate and check its domain before starting a trajectory.
std::shared_ptr<const ScalarCollectiveVariable> make_coordinate(const input::Json& reaction_coordinate,
                                                                const std::string& coordinate_layout,
                                                                std::size_t dimension, std::size_t ndof, bool periodic);

/// Signed value in CV units, or a nonnegative spring constant in energy per squared CV unit.
Real quantity(const input::Json& value, const std::string& value_kind, bool force_constant);

}  // namespace psiqmd::pimd::cv
