// Classical Cartesian MD. MdSolver advances one MdTrajectory with fixed MdParameters.
#pragma once

#include <functional>
#include <optional>
#include <string>

#include "core/control/AbstractSolver.h"
#include "core/state/PhaseSpace.h"
#include "core/state/Trajectory.h"
#include "solver/md/io/MdIO.h"
#include "solver/thermostat/Langevin.h"

namespace psiqmd::pimd {

class GroupEvaluator;

// Fixed for all trajectories. The system owns the masses and must outlive these parameters.
struct MdParameters {
    MdParameters(ConstView masses, Real time_step, const std::string& method,
                 std::optional<LangevinInput> thermostat_input = std::nullopt);

    const ConstView   mass;        // [D] electron masses, atom then xyz
    const Real        dt;          // Full step in atomic time
    const Real        half_dt;     // Half step in atomic time
    const std::string integrator;  // velocity_verlet (NVE) or BAOAB (NVT)

    // Only BAOAB uses a heat bath. Keep its input for output and its coefficients for propagation.
    const std::optional<LangevinInput> thermostat;
    const std::optional<Langevin>      bath;
};

// At initialization and each complete step, U and its positive gradient refer to the current R.
struct MdState {
    explicit MdState(std::size_t ndof) : particles(ndof), force(1, ndof) {}
    ParticleState   particles;  // [D] positions and canonical momenta in atomic units
    PhysicalResults force;      // [1] energy in hartree and [1,D] gradient in hartree/bohr
};

// The group leader owns the physical state and the corresponding clock and random stream.
using MdTrajectory = Trajectory<MdState>;

// Integrate dR/dt = p/m and dp/dt = -grad U in isolation or in a fixed cell.
// BAOAB inserts a Langevin momentum update between the two half drifts.
class MdSolver final : public AbstractSolver {
   public:
    // The caller keeps the system, model and evaluator alive across all trajectory batches.
    MdSolver(const input::Json& root, const System& system, AbstractModel& model, GroupEvaluator& evaluator,
             const std::string& directory, std::uint64_t seed);
    const char* completion_message() const override { return "Classical MD completed."; }

   private:
    // The core time loop invokes these operations on the group leader.
    RunState& initialize_trajectory(Step id) override;
    void      advance_step(Step step) override;
    void      check_state() override;
    void      sample_observables(Step step) override;
    void      write_checkpoint() override;
    void      finalize_trajectory() override;

    // The model index selects the energy and gradient request registered at setup.
    GroupEvaluator& evaluator_;
    const Array     cell_;  // [d,d] fixed cell in bohr for all trajectories, empty in isolation
    const int       primary_;

    // Shared run settings and output destination.
    const std::uint64_t seed_;
    const MdParameters  parameters_;
    Initialization      start_;
    MdIO                files_;

    // Release the bound evaluation before replacing trajectory storage.
    std::optional<MdTrajectory> trajectory_;     // Allocated only on the active leader
    std::function<void()>       refresh_force_;  // Borrows arrays of the current trajectory
};

}  // namespace psiqmd::pimd
