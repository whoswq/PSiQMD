#pragma once

/**
 * @file PimdSolverState.h
 * @brief Closed path parameters and leader-owned state in atomic units.
 */

#include <optional>
#include <string>
#include <vector>

#include "core/state/PhaseSpace.h"
#include "core/state/Trajectory.h"
#include "solver/barostat/Barostat.h"
#include "solver/bias/HarmonicSingleInsertionUmbrella.h"
#include "solver/integrator/NptSplitting.h"
#include "solver/integrator/NvtSplitting.h"
#include "solver/pathintegral/Representation.h"
#include "solver/thermostat/Langevin.h"

namespace psiqmd::pimd::pathintegral {

struct NvtOperations;
class NptOperations;
using NvtSplit = integrator::NvtSplit<NvtOperations>;
using NptSplit = integrator::NptSplit<NptOperations>;

/// Imaginary-time factorization used to propagate a closed path.
enum class Action { trotter, chin4a, ti, g4t3v };
/// Optional perturbative measurements on a Trotter path.
enum class Ppi { off, free_energy, full };

/// Validated settings for one imaginary-time mesh.
struct Settings {
    std::size_t                       beads;                             ///< Closed path size
    Representation                    basis  = Representation::staging;  ///< Propagation coordinates
    bool                              scaled = false;                    ///< Use sqrt(P) in the map from modes to beads
    Action                            action = Action::trotter;          ///< Imaginary-time factorization
    Real                              dt;                                ///< Time step in atomic units
    std::string                       integrator;                        ///< Complete splitting sequence
    LangevinInput                     thermostat;                        ///< Particle temperature and row-zero friction
    std::optional<BarostatParameters> barostat;                          ///< Present for NPT
    bool                              reduced   = false;                 ///< Couple only the anchor to cell changes
    Ppi                               ppi       = Ppi::off;              ///< Optional contractions for Trotter paths
    std::optional<bias::UmbrellaInput> umbrella;                          ///< Single harmonic window, if selected
    Real                              sc_a      = 1. / 6;                ///< Chin outer weight parameter
    Real                              split_t   = .290886;               ///< G4 time fraction
    Real                              split_v   = .2973755755022226;     ///< G4 potential fraction
    Real                              split_c   = 1;                     ///< G4 squared-gradient fraction
    Real                              sc_fd_eps = 1e-4;  ///< Force displacement in bohr or logarithmic volume increment
    Real                              fd_eps1st = 1e-5;  ///< First derivative probe size in bohr
    Real                              fd_eps2nd = 1e-3;  ///< Second derivative probe size in bohr
};

/// Shared across trajectories. Physical masses are borrowed from System.
struct PimdParameters : Settings {
    PimdParameters(Settings settings, ConstView masses);
    ConstView               mass;                 ///< [D] physical masses
    std::size_t             ndof;                 ///< D Cartesian components per bead
    Real                    beta;                 ///< Inverse thermal energy in atomic units
    Real                    half_dt;              ///< Half a time step in atomic units
    Array                   links;                ///< [P] incoming imaginary-time intervals in units of beta/P
    Array                   weights;              ///< [P] potential weights
    Array                   coefficients;         ///< [P] gradient-square weights
    Transform               transform;            ///< Coordinate maps, sampling masses and spring frequencies
    const NvtSplit*         nvt_split = nullptr;  ///< Set only for a fixed cell
    const NptSplit*         npt_split = nullptr;  ///< Set only for a pressure-controlled cell
    std::vector<Langevin>   baths;                ///< [P] baths in propagation order
    std::optional<Langevin> piston_bath;          ///< Prepared only for a moving cell
};

/// Propagation variables with P rows and D contiguous Cartesian components per row.
struct PathIntegralState {
    PathIntegralState(std::size_t beads, std::size_t ndof) : q(phase_size(beads, ndof)), p(q.size()) {}
    Array q;  ///< [P,D] bead, staging or normal-mode coordinates in atomic units
    Array p;  ///< [P,D] conjugate momenta in the same representation
};

/// Per-trajectory scratch. Action probes and measurements use the same arrays at different stages.
struct PimdWorkspace {
    explicit PimdWorkspace(const PimdParameters& params);
    Array spring;          ///< [P,D] spring gradient
    Array q;               ///< [P,D] Cayley coordinates or coupled NPT gradient
    Array p;               ///< [P,D] Cayley scratch
    Array displaced;       ///< [P,D] probe positions
    Array plus;            ///< [P,D] positive probe gradient
    Array minus;           ///< [P,D] negative probe gradient
    Array scratch_energy;  ///< [P] discarded auxiliary energies
    Array scale;           ///< [P] displacement denominators
    Array centroid;        ///< [D] all-bead centroid in bohr
};

/// Cartesian data refer to the last force stage, even across subsequent cell changes.
struct PimdSnapshot : PathIntegralState {
    explicit PimdSnapshot(const PimdParameters& params);
    Array                   cell;  ///< [d,d] current cell or empty
    std::optional<NptState> npt;
    Array                   position;     ///< [P,D] Cartesian beads in bohr
    Array                   energy;       ///< [P] bare potential in hartree
    Array                   gradient;     ///< [P,D] bare positive gradient in hartree/bohr
    Array                   virial;       ///< [P,3,3] bare affine derivative in hartree for NPT
    Array                   sampling;     ///< [P,D] corrected real-space gradient before averaging
    Array                   integration;  ///< [P,D] projected and normalized gradient
    std::optional<bias::HarmonicSingleInsertionUmbrella> umbrella;     ///< Last force stage and private scratch
};

/// Recovery copies the committed force frame but never the temporary probe arrays.
struct PimdState : PimdSnapshot {
    explicit PimdState(const PimdParameters& params) : PimdSnapshot(params), work(params) {}
    PimdWorkspace           work;         ///< Temporary arrays reused between substeps and samples
};
using PimdTrajectory = Trajectory<PimdState>;
}  // namespace psiqmd::pimd::pathintegral
