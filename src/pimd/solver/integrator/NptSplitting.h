#pragma once

/**
 * @file NptSplitting.h
 * @brief Shared NPT operation sequences. Each solver supplies the mechanics of one substep.
 */

#include <stdexcept>
#include <string>

#include "core/types/scalar.h"

namespace psiqmd::pimd::integrator {

/// One complete step, the bath durations and force and pressure stages for output.
template <class Operations>
struct NptSplit {
    const char* name;               ///< Canonical integrator name
    Real        particle_fraction;  ///< Duration of each particle bath call divided by dt
    Real        piston_fraction;    ///< Duration of each piston bath call divided by dt

    /// Advance the step with one set of cell operations and a shared random stream.
    void (*advance)(Operations& operations);

    Step force_calls;             ///< Number of force evaluations in one full step
    bool final_cell_change;       ///< The cell changes after the last force evaluation
    bool pressure_at_end_volume;  ///< The last piston kick uses the final volume
};

// Execution order from opendf 93521ba5 nptpimd_dynamics.cpp.
template <class Operations>
void oabcd(Operations& op) {
    op.piston();
    op.kick();
    op.cell();
    op.drift(op.half_dt());
    op.particle_bath();
    op.piston_bath();
    op.drift(op.half_dt());
    op.cell();
    op.force();
    op.kick();
    op.piston();
}

template <class Operations>
void oacdb(Operations& op) {
    op.kick();
    op.piston();
    op.cell();
    op.drift(op.half_dt());
    op.particle_bath();
    op.piston_bath();
    op.drift(op.half_dt());
    op.cell();
    op.force();
    op.piston();
    op.kick();
}

template <class Operations>
void ocdab(Operations& op) {
    op.kick();
    op.drift(op.half_dt());
    op.force();
    op.piston();
    op.cell();
    op.particle_bath();
    op.piston_bath();
    op.cell();
    op.piston();
    op.drift(op.half_dt());
    op.force();
    op.kick();
}

template <class Operations>
void odabc(Operations& op) {
    op.cell();
    op.kick();
    op.drift(op.half_dt());
    op.force();
    op.piston();
    op.particle_bath();
    op.piston_bath();
    op.piston();
    op.drift(op.half_dt());
    op.force();
    op.kick();
    op.cell();
}

template <class Operations>
void oadbc(Operations& op) {
    op.cell();
    op.kick();
    op.piston();
    op.drift(op.half_dt());
    op.particle_bath();
    op.piston_bath();
    op.drift(op.half_dt());
    op.force();
    op.piston();
    op.kick();
    op.cell();
}

template <class Operations>
void oabdc(Operations& op) {
    op.cell();
    op.piston();
    op.kick();
    op.drift(op.half_dt());
    op.particle_bath();
    op.piston_bath();
    op.drift(op.half_dt());
    op.force();
    op.kick();
    op.piston();
    op.cell();
}

template <class Operations, bool Cayley>
void u_split(Operations& op) {
    op.fixed_kick();
    if constexpr (!Cayley && Operations::has_springs) { op.spring_kick(); }
    op.momentum_scale();
    op.piston();
    op.cell();
    op.position_scale();
    op.piston_bath();

    if constexpr (Cayley) {
        op.cayley_half();
    } else {
        op.fixed_drift();
    }
    op.particle_bath();
    if constexpr (Cayley) {
        op.cayley_half();
    } else {
        op.fixed_drift();
    }

    op.piston_bath();
    op.cell();
    op.position_scale();
    op.force();
    op.piston();
    op.momentum_scale();
    if constexpr (!Cayley && Operations::has_springs) { op.spring_kick(); }
    op.fixed_kick();
}

template <class Operations>
void gromacs_vv(Operations& op) {
    op.piston_bath();
    op.particle_bath();
    op.piston();
    op.cell();
    op.kick();
    op.drift(op.dt());
    op.force();
    op.kick();
    op.cell();
    op.piston();
    op.particle_bath();
    op.piston_bath();
}

template <class Operations>
void gromacs_vv_avek(Operations& op) {
    op.piston_bath();
    op.piston();
    op.kick();
    op.particle_bath();
    op.cell();
    op.drift(op.dt());
    op.cell();
    op.force();
    op.particle_bath();
    op.kick();
    op.piston();
    op.piston_bath();
}

template <class Operations>
const NptSplit<Operations>& select_npt(const std::string& name) {
    // Name, bath fractions, step, force count, cell after force, pressure at final volume.
    static constexpr NptSplit<Operations> methods[] = {
        {"OABCD", 1, 1, oabcd, 1, false, true},
        {"OACDB", 1, 1, oacdb, 1, false, true},
        {"OCDAB", 1, 1, ocdab, 2, false, true},
        {"ODABC", 1, 1, odabc, 2, true, false},
        {"OADBC", 1, 1, oadbc, 1, true, false},
        {"OABDC", 1, 1, oabdc, 1, true, false},
        {"U_Middle", 1, .5, u_split<Operations, false>, 1, false, true},
        {"GROMACS_vv", .5, .5, gromacs_vv, 1, true, true},
        {"GROMACS_vv_avek", .5, .5, gromacs_vv_avek, 1, false, true}
    };
    for (const auto& method : methods) {
        if (name == method.name) { return method; }
    }
    if constexpr (Operations::has_springs) {
        static constexpr NptSplit<Operations> cayley{"U_BCOCB", 1, .5, u_split<Operations, true>, 1, false, true};
        if (name == cayley.name) { return cayley; }
    }
    throw std::invalid_argument("unsupported NPT solver.integrator " + name);
}

}  // namespace psiqmd::pimd::integrator
