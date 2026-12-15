#pragma once

/**
 * @file Barostat.h
 * @brief Shared NPT pressure control for Cartesian and path coordinates.
 *
 * The input supplies the external pressure. Each piston kick records the
 * internal pressure for sampling. All matrices are row-major.
 */

#include "core/io/input.h"
#include "core/math/Matrix3.h"
#include "core/types/array.h"
#include "solver/thermostat/Langevin.h"

namespace psiqmd::pimd {

/// Allowed cell deformations and corresponding piston components.
enum class CellMode { Isotropic, Diag, Upper };

/// Equilibrium measure for an upper triangular cell.
enum class CellMeasure { MTK, QR };

/// Momentum flux used in the internal pressure tensor.
enum class PressureDrive { Ek, kT };

/// Fixed barostat inputs. All active piston components share one mass W.
struct BarostatParameters {
    CellMode      mode;                    ///< Uniform scaling, diagonal or upper triangular deformation
    CellMeasure   measure;                 ///< QR adds thermal drift only in Upper mode
    PressureDrive pin_type;                ///< Kinetic (Ek) or thermal (kT) momentum flux
    Real          ext_pressure;            ///< Applied external pressure, hartree/bohr^3
    Real          mass;                    ///< Piston mass W, m_e * bohr^2
    LangevinInput thermostat;              ///< Piston bath at the particle bath temperature, atomic units
    Real          cutoff_coefficient = 0;  ///< Model pressure correction times force and piston volumes, hartree bohr^3
};

/// One trajectory's piston, force and pressure records can belong to different substeps.
struct NptState {
    explicit NptState(CellMode mode);

    /// Save the mechanical cutoff term at the same cell as the affine derivative.
    void record_force(ConstView cell, Step stage, Real coefficient);

    Array piston_momentum;     ///< Strain momentum, [1] isotropic or [3,3] flexible, atomic units
    Array propagation_piston;  ///< Same shape and units, snapshot for the next exponential
    Real  volume = 0;          ///< Current cell determinant, bohr^3

    // Last force evaluation.
    Matrix3 virial{};         ///< [3,3] positive affine energy derivative D, hartree
    Matrix3 force_cell{};     ///< [3,3] cell at that evaluation, bohr
    Step    force_stage = 0;  ///< Evaluation number within the step, 0 at initialization

    Real cutoff_impulse = 0;  ///< Extra isotropic pressure numerator from the last force, hartree

    // Last piston kick. The cell and virial can change again before the step ends.
    Real    int_pressure               = 0;  ///< Internal pressure tr(P)/3, hartree/bohr^3
    Real    pressure_cutoff_correction = 0;  ///< Added to the pressure diagonal, hartree/bohr^3
    Matrix3 pressure_tensor{};               ///< [3,3] unprojected internal pressure P, hartree/bohr^3
    Real    pressure_volume = 0;             ///< Volume V used at the last piston kick, bohr^3
    Matrix3 pressure_virial{};               ///< [3,3] affine derivative D used in P, hartree
    Step    pressure_force_stage = 0;        ///< Force evaluation that supplied D for this kick
    Step    pressure_stage       = 0;        ///< Piston kick number within the step, 0 at initialization
};

/// Parse the cell constraints and piston bath at the particle temperature.
BarostatParameters read_barostat(const input::Json& section, Real temperature);
/// Store normalized barostat settings in atomic units in the trajectory definition.
input::Json encode_barostat(const BarostatParameters& params);

/// Check geometry and return the volume in bohr^3. Model limits apply separately.
Real validated_volume(CellMode mode, ConstView cell);
void validate_barostat(const BarostatParameters& params, ConstView masses, LangevinInput particles);
void validate_piston(CellMode mode, ConstView piston);

/// Validate the live cell, both piston arrays and the last force and pressure stages.
void validate_npt_state(const BarostatParameters& params, ConstView cell, const NptState& state);

/// Use one or nine independent OU draws in row-major order and project after the update.
void thermostat_piston(CellMode mode, const Langevin& bath, NptState& state, RandomEngine& rng);

}  // namespace psiqmd::pimd
