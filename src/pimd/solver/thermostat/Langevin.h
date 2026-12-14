// Cartesian Maxwell draws and exact Ornstein-Uhlenbeck momentum step in atomic units.
#pragma once

#include "core/io/input.h"
#include "core/math/random.h"
#include "core/types/array.h"

namespace psiqmd::pimd {

// Bath settings shared by thermal preparation, fixed-cell NVT and pressure control.
struct LangevinInput {
    Real temperature;   // thermal energy k_B T in hartree
    Real gamma;         // friction in inverse atomic time
    Step interval = 1;  // spacing in complete steps, starting with execution step zero
};

inline bool operator==(LangevinInput a, LangevinInput b) {
    return a.temperature == b.temperature && a.gamma == b.gamma && a.interval == b.interval;
}

// Overwrite each component with sqrt(m/beta) times an independent scalar normal.
void sample_momenta(ConstView mass, Real temperature, View momentum, RandomEngine& rng);

// Update p to c*p + sqrt((1-c*c)*m/beta)*xi with c = exp(-gamma*dt).
// Each call consumes one independent standard normal xi per coordinate in storage order.
class Langevin {
   public:
    Langevin(ConstView mass, Real dt, LangevinInput bath);
    // The caller binds momentum [D] to the same mass layout before the first step.
    void apply(View momentum, RandomEngine& rng) const;

   private:
    Real  decay_;  // exp(-gamma dt)
    Array noise_;  // [D] sqrt((1-decay^2) m/beta) in atomic momentum
};

LangevinInput read_langevin(const input::Json& section);
input::Json   encode_langevin(LangevinInput bath);

}  // namespace psiqmd::pimd
