#pragma once

/**
 * @file CellUpdate.h
 * @brief Exact fixed-rate subflows on the coupled degrees of freedom of one NPT step.
 */

#include <optional>

#include "core/math/Matrix3.h"
#include "solver/barostat/Barostat.h"

namespace psiqmd::pimd {

/// Center every atom in the current primitive parallelepiped at a designated position stage.
void wrap_positions(ConstView cell, View position);

/// Apply the fixed-rate cell and particle substeps using the last propagation piston.
/// The caller supplies disjoint views of the coupled Cartesian triples or mode rows.
/// All quantities are in atomic units. Apply periodic wrapping in the active basis afterwards.
class CellUpdate {
   public:
    CellUpdate(const BarostatParameters& params, NptState& state, Real half_dt, std::size_t coupled)
        : params_(params), state_(state), half_dt_(half_dt), coupled_(coupled) {}

    void kick(View momentum, ConstView gradient) const;
    void drift(View position, ConstView momentum, ConstView mass, Real duration);
    void scale_momentum(View momentum) const;
    void scale_position(View position);
    void advance_cell(View cell);

    /// Invalidate after a pressure kick replaces the propagation piston. A flexible
    /// piston bath leaves that snapshot unchanged.
    void invalidate_position_map() { position_map_.reset(); }

   private:
    Real                      position_exponent(Real dt) const;
    Real                      momentum_exponent() const;
    const matrix3::Evolution& position_map(Real duration);
    matrix3::Evolution        momentum_map() const;

    const BarostatParameters&         params_;            ///< Borrowed for the full step
    NptState&                         state_;             ///< Live cell volume and propagation piston
    Real                              half_dt_;           ///< Half step duration
    std::size_t                       coupled_;           ///< Coordinate count in the kinetic trace correction
    std::optional<matrix3::Evolution> position_map_;      ///< Matrix exponential and phi1
    Real                              map_duration_ = 0;  ///< Cached duration
};
}  // namespace psiqmd::pimd
