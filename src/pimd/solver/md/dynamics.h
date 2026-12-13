// One classical Cartesian trajectory in atomic units. The owner discards failed updates.
#pragma once

#include "core/state/force_frame.h"
#include "solver/thermostat/langevin.h"
#include "solver/update.h"

namespace psiqmd::pimd {

// Valid after initial refresh or a complete step. The gradient is positive and evaluated at position.
struct MdState {
    explicit MdState(std::size_t ndof) : particles(ndof), force(1, ndof) {}
    ParticleState   particles;
    PhysicalResults force;
};

// The two splittings need no additional work buffers.
struct MdWorkspace {};
using MdRefresh = ForceUpdate<MdState, MdWorkspace>;

// Immutable physical parameters. NVE omits the heat bath, NVT uses a full-step Langevin update.
struct MdParameters {
    MdParameters(Array masses, Real dt, std::optional<LangevinInput> thermostat = std::nullopt);
    const Array                   mass;  // [D] physical masses in electron masses
    const Real                    half_dt;
    const std::optional<Langevin> bath;
};

using MdAdvance = Advance<MdParameters, MdState, MdWorkspace>;

// Each update refreshes U and its gradient once after the second half drift.
void velocity_verlet(const MdParameters& params, MdState& state, MdWorkspace& work, const MdRefresh& refresh,
                     RandomEngine& rng, StepInfo info);
void baoab(const MdParameters& params, MdState& state, MdWorkspace& work, const MdRefresh& refresh, RandomEngine& rng,
           StepInfo info);

// Sum p_i^2/(2m_i) over all unconstrained coordinates.
Real kinetic_energy(const MdParameters& params, const MdState& state);
void validate_md_state(std::size_t ndof, const MdState& state);

}  // namespace psiqmd::pimd
