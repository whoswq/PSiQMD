// Cartesian Maxwell draws and exact Ornstein-Uhlenbeck momentum step in atomic units.
#pragma once

#include "core/math/random.h"
#include "core/types/array.h"

namespace psiqmd::pimd {

struct LangevinInput {
    Real temperature;  // thermal energy k_B T in hartree
    Real gamma;        // friction in inverse atomic time
};

inline bool operator==(LangevinInput a, LangevinInput b) {
    return a.temperature == b.temperature && a.gamma == b.gamma;
}

// Overwrite each component with sqrt(m/beta) times an independent scalar normal.
void sample_momenta(ConstView mass, Real temperature, View momentum, RandomEngine& rng);

// Fixed step and masses. Each call consumes one scalar normal per coordinate, in storage order.
class Langevin {
   public:
    Langevin(ConstView mass, Real dt, LangevinInput bath);
    // The caller binds momentum [D] to the same mass layout before the first step.
    void apply(View momentum, RandomEngine& rng) const;

   private:
    Real  decay_;  // exp(-gamma dt)
    Array noise_;  // [D] sqrt((1-decay^2) m/beta) in atomic momentum
};

}  // namespace psiqmd::pimd
