#pragma once

/**
 * @file NvtSplitting.h
 * @brief Fixed-cell Langevin sequences shared by Cartesian and closed-path dynamics.
 *
 * The force in each first kick is retained from preparation or the previous step.
 * Each complete step refreshes it once, after all position updates.
 */

#include <stdexcept>
#include <string>

#include "core/types/scalar.h"

namespace psiqmd::pimd::integrator {

/// One fixed-cell sequence selected when preparing the particle baths.
template <class Operations>
struct NvtSplit {
    const char* name;                         ///< Canonical integrator name
    Real        particle_fraction;            ///< Duration of each particle bath call divided by dt
    void (*advance)(Operations& operations);  ///< Complete one step with the trajectory's random stream
};

// In A splittings the path kick includes the spring gradient.
template <class Operations>
void baoab(Operations& op) {
    op.kick();
    op.drift(op.half_dt());
    op.particle_bath();
    op.drift(op.half_dt());
    op.force();
    op.kick();
}

template <class Operations>
void obabo(Operations& op) {
    op.particle_bath();
    op.kick();
    op.drift(op.dt());
    op.force();
    op.kick();
    op.particle_bath();
}

// In C splittings the free-path Cayley step already includes the springs.
template <class Operations>
void bcocb(Operations& op) {
    op.fixed_kick();
    op.cayley_half();
    op.particle_bath();
    op.cayley_half();
    op.force();
    op.fixed_kick();
}

template <class Operations>
void obcbo(Operations& op) {
    op.particle_bath();
    op.fixed_kick();
    // Both calls use the same square root of the full-step map.
    op.cayley_half();
    op.cayley_half();
    op.force();
    op.fixed_kick();
    op.particle_bath();
}

template <class Operations>
const NvtSplit<Operations>& select_nvt(const std::string& name) {
    static constexpr NvtSplit<Operations> methods[] = {
        {"BAOAB", 1,  baoab},
        {"OBABO", .5, obabo}
    };
    for (const auto& method : methods) {
        if (name == method.name) { return method; }
    }
    if constexpr (Operations::has_springs) {
        static constexpr NvtSplit<Operations> cayley[] = {
            {"BCOCB", 1,  bcocb},
            {"OBCBO", .5, obcbo}
        };
        for (const auto& method : cayley) {
            if (name == method.name) { return method; }
        }
        throw std::invalid_argument("unsupported PIMD NVT integrator " + name);
    }
    throw std::invalid_argument("unsupported solver.integrator " + name + " for fixed-cell MD");
}

}  // namespace psiqmd::pimd::integrator
