# Code examples for review

These snapshots illustrate [style](coding-style.md). Check the target module and tests for current types, errors and supported methods. Rewrites are labeled.

## PIMD headers and records

**File.** [`topology.h`](../../src/pimd/model/generalff/topology.h) states the units and atom order shared by readers and kernels.

```text
#pragma once

/**
 * @file topology.h
 * @brief Format-agnostic internal topology/parameter container for the general
 *        (AMBER/OPLS/GROMACS-class) classical force field.
 *
 * Both readers convert coordinates, parameters and masses to atomic units.
 * The model and its kernels consume the resulting topology in source atom order.
 * Angles are in radians.
 */
```

**Record.** The type comment identifies the table. Aligned field comments give the index base, units and valid range.

```text
/// One atom. `lj_type` indexes the LJ type axis of LJTypeTable.
struct AtomRecord {
    int         lj_type = 0;    ///< 0-based LJ type index
    Real        charge  = 0.0;  ///< partial charge, elementary-charge units (au)
    Real        mass    = 0.0;  ///< mass in m_e (au)
    int         mol_id  = 0;    ///< owning molecule index, [0, nmol)
    std::string name;           ///< topology atom name in source order
};
```

**Physical definition.** The factor of one half fixes the meaning of `k`.

```text
/// Harmonic bond: U = 0.5 * k * (r - r0)^2.
struct BondTerm {
    int  i  = 0;
    int  j  = 0;
    Real k  = 0.0;  ///< au: Hartree / Bohr^2
    Real r0 = 0.0;  ///< au: Bohr
};
```

**Arrays.** In `Topology`, `nmol` sets the length of `mol_list` and `Natom` constrains its sum.

```text
    int              Natom = 0;
    int              nmol  = 0;
    std::vector<int> mol_list;  ///< atoms per molecule, [nmol]; sum == Natom

    std::vector<AtomRecord>   atoms;  ///< [Natom]
```

For `box_tensor`, `d` selects the Cartesian component and `axis` the lattice vector.

```text
    /// Initial cell from the coordinate file. Column vectors a, b, c in au
    /// (row-major: box_tensor[d*3 + axis]), lattice vectors in columns.
    Real              box_tensor[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
    bool              has_box       = false;
    std::vector<Real> coords;  ///< initial coordinates, [Natom*3] au (Bohr)
```

## Array declarations

[`Kernel_Update_U`](../../src/nad/kernels/include/psnd/Kernel_Update_U.h) distinguishes the substep and accumulated propagators.

```text
    span<psnd_complex> Udt;  ///< short time propagator
    span<psnd_complex> U;    ///< full propagator along classical path approximation (CPA)
```

The same class gives two arrays of different ranks one description.

```text
    span<psnd_real> eig, dE;        ///< Eigenvalue for diabatic V
```

**Rewrite.** From the [definitions](../../src/nad/core/src/vars_list.cpp) and [real transformation](../../src/nad/kernels/src/Kernel_Representation.cpp), `P` counts configurations, `N` nuclear degrees of freedom and `F` electronic states.

```text
    // Views into the bound DataSet, with the last state index contiguous.
    span<psnd_real> eig;  ///< Adiabatic energies [P, F], in hartree.
    span<psnd_real> dE;   ///< Potential gradient in the adiabatic basis [P, N, F, F], in hartree/bohr for Cartesian input.
```

### Bead distribution and work arrays

`BeadParallelData` groups MPI descriptors, local storage and pressure buffers. `N` counts Cartesian coordinates per bead, `Ndim` spatial dimensions and `scalperproc[rank]` local beads.

```text
    // ---- MPI distribution descriptors ----
    std::vector<int> vecperproc;   ///< NDOF per process for vector properties (positions, forces)
    std::vector<int> vecdispl;     ///< displacement for vector properties
    std::vector<int> scalperproc;  ///< bead count per process for scalar properties (energies, virial)
    std::vector<int> scaldispl;    ///< displacement for scalar properties

    // ---- Per-process work arrays (NVT common) ----
    std::vector<num_real> nr;     ///< local real-space positions  [N * scalperproc[rank]]
    std::vector<num_real> nf;     ///< local real-space forces     [N * scalperproc[rank]]
    std::vector<num_real> vpes;   ///< local potential energies   [scalperproc[rank]]
    std::vector<num_real> grad;   ///< local raw gradV before SC weighting [optional]

    // ---- NPT extras (only allocated when need_npt is true) ----
    std::vector<num_real> Vir_iso;   ///< local isotropic virial   [scalperproc[rank]]
    std::vector<num_real> dUdV_iso;  ///< local dU/dV              [scalperproc[rank]]
    std::vector<num_real> Vir_tmp;   ///< temporary anisotropic virial [Ndim*Ndim]
    std::vector<num_real> dUdh_tmp;  ///< temporary dU/dh              [Ndim*Ndim]
```

**Rewrite.** Two beads with nine coordinates each need 18 coordinate values and two energies. For contiguous whole beads, specify each offset's unit and the optional gradient's shape.

```text
    // Distribution over R ranks. Offsets count Real elements from the start of each global buffer.
    std::vector<int> vecdispl;   ///< [R] First coordinate of each rank's first bead.
    std::vector<int> scaldispl;  ///< [R] First energy of each rank's first bead.

    // Allocate only when an estimator needs the unweighted gradient. B is the local bead count.
    Array raw_gradient;  ///< [B, N] Positive dV/dx in hartree/bohr, coordinate index contiguous.
```

## Interface contracts

[`Shape`](../../src/nad/core/include/psnd/Shape.h) defines both storage modes and the indexing rule. For borrowed dimensions, also identify the owner.

```text
/**
 * @class Shape
 * @brief Manages tensor shape information with support for static and dynamic dimensions
 * @details
 * The Shape class encapsulates the dimensionality (rank) and size of tensors. It handles two types of shapes:
 * - Static: Dimensions are fixed and stored in a vector of size_t.
 * - Dynamic: Dimensions are tracked via pointers to size_t variables, allowing automatic updates when the pointed
 * values change. It also computes leading dimensions (_ldims) where _ldims[i] = product of dimensions from i+1 to
 * rank-1, which is critical for efficient tensor index calculations.
 */
class Shape {
```

[`VariableDescriptor`](../../src/nad/core/include/psnd/VariableDescriptor.h) leaves the original value and recorded sample indistinguishable in its comments.

```text
    void*      dataPointerRaw;   /**< Pointer to the data of the variable. */
    void*      dataPointerTrace; /**< Pointer to the data of the variable. */
```

[`Kernel_Representation::transform`](../../src/nad/kernels/src/Kernel_Representation.cpp) specifies the basis, dimensions and directions for the real overload.

```text
// Real ADT (orthogonal T from diagonalizing real-symmetric V):  V T = T diag(eig), T^T T = I.
//   Stype = H (Hilbert, vector ψ, fdim x 1):
//     dia -> adi:  ψ_adi = T^T ψ_dia
//     adi -> dia:  ψ_dia = T   ψ_adi
//   Stype = L (Liouville, matrix A, fdim x fdim):
//     dia -> adi:  A_adi = T^T A_dia T
//     adi -> dia:  A_dia = T   A_adi T^T
```

## Physical class definition

`HarmonicSingleInsertionUmbrella` [defines the bias](coding-style.md#headers-and-classes) and separates placement from the collective variable (CV).

```text
/**
 * A harmonic scalar bias inserted once along a PIMD imaginary-time path.
 *
 * Notation: P = bead count, xi_s = xi(R_s), z = center, kappa = force_constant,
 * beta = 1/(k_B T). Let d_s be xi_s - z, wrapped to the shortest displacement
 * for a periodic CV. Each possible insertion has energy B_s = kappa*d_s^2/2.
 *
 * Fixed placement:   B = B_s0.
 * Cyclic placement:  B = -log[(1/P) * sum_s exp(-beta * B_s)] / beta.
 *
 * Cyclic placement marginalizes the position of ONE insertion; it does not
 * sum the component energies. Its posterior insertion weights are
 * omega_s = exp(-beta * B_s) / sum_t exp(-beta * B_t), giving
 * grad_s(B) = omega_s * kappa * d_s * grad_s(xi_s).
 * Fixed placement uses the same expression with omega_s = delta_(s,s0).
 *
 * The CV supplies values and derivatives; this class owns the window and
 * insertion policy.
 */
class HarmonicSingleInsertionUmbrella {
public:
```

The factor `P` applies only to the accumulated gradient. The interface also specifies frame lifetime.

```text
    // Construction and physical masses ---------------------------------------

    // bead_index selects s0 for fixed placement and must be -1 for cyclic.
    HarmonicSingleInsertionUmbrella(
        std::unique_ptr<psiqmd::cv::ScalarCollectiveVariable> coordinate,
        int coordinate_count, int bead_count,
        SingleInsertionPlacement placement, int bead_index, num_real beta,
        num_real center, num_real force_constant, int window_id);

    /** Cache 1/m_i for physical-force projections; masses has coordinate_count entries. */
    void initialize_masses(const num_real* masses);

    // Evaluation -------------------------------------------------------------

    /**
     * Evaluate B and ADD P*grad(B) to the caller's propagation gradient.
     * Arrays have P * coordinate_count entries, with each bead contiguous.
     * The subsequent real-to-internal transform supplies 1/P, so the extra P
     * compensates the buffer convention. The returned energy remains B.
     * This is a positive gradient; the integrator supplies the force minus sign.
     * Pass a separate propagation buffer to keep the physical PES gradient intact.
     * The returned frame is owned by this object and updated on the next call.
     */
    const HarmonicSingleInsertionUmbrellaFrame& evaluate_and_apply(
        const num_real* positions, num_real* dynamics_gradient,
        const psiqmd::geometry::GeometryContext3D& geometry);
```

Private members separate evaluation paths, window parameters, results and workspace.

```cpp
private:
    // Signed displacement from the window center in the CV's value topology.
    num_real value_displacement(num_real value) const;
    void evaluate_fixed(const num_real* positions, num_real* dynamics_gradient,
                        const psiqmd::geometry::GeometryContext3D& geometry);
    void evaluate_cyclic(const num_real* positions, num_real* dynamics_gradient,
                         const psiqmd::geometry::GeometryContext3D& geometry);

    // Immutable CV and window definition.
    std::unique_ptr<psiqmd::cv::ScalarCollectiveVariable> coordinate_;
    int coordinate_count_;
    int bead_count_;
    SingleInsertionPlacement placement_;
    int bead_index_;
    num_real beta_;
    num_real center_;
    num_real force_constant_;
    int window_id_;
    std::string reaction_coordinate_definition_;

    // Current results and one reusable sparse CV Jacobian workspace.
    HarmonicSingleInsertionUmbrellaFrame frame_;
    psiqmd::cv::ScalarCvWorkspace workspace_;
};
```

## Output views and writers

**Counterexample.** `PIMDOutputView` specifies lifetime but leaves the record, `trajectory` versus `itraj` and the gradients ambiguous.

```cpp
#pragma once

// A synchronous, immutable view. No view is retained after a write returns.
struct PIMDOutputView {
    File *outh5_ener = nullptr, *outh5_traj = nullptr;
    std::size_t trajectory = 0, trajectories = 1, frame = 0, frames = 0;
    int nsamp = 0, N = 0, P = 0, PN = 0, itraj = 0, istep = 0;
    num_real sample_unit = 0, beta = 0;
    bool flush = false, save_frame = false, nested_ = false;
    const num_real *nrs = nullptr, *nps = nullptr, *nfs = nullptr,
                   *grads = nullptr, *vpeses = nullptr, *coarse_gradient = nullptr;
```

`write_sample` leaves the index, destination and status unexplained.

```cpp
    int write_sample(const PIMDOutputView&, int, const PIMDSampleResult&) const;
```

**Rewrite.** The solver owns the file and publishes counts after a successful write.

```text
/// One Cartesian frame borrowed read-only from the solver until write_frame returns.
struct SampleView {
    // Zero-based destination in the trajectory file.
    std::size_t trajectory;  ///< Row assigned to this trajectory.
    std::size_t frame;       ///< Frame within that row.

    // B beads, D coordinates per bead. The coordinate index varies fastest.
    ConstView position;      ///< [B, D] Cartesian coordinates in bohr.
    ConstView raw_gradient;  ///< [B, D] Positive dV/dx in hartree/bohr before biasing.
};

/// Writes frames to a writable trajectory file owned by the solver.
class SampleWriter {
   public:
    // Overwrite the specified slot. On failure throw and leave the slot unpublished.
    // The caller publishes the count only after all writes for this sample succeed.
    void write_frame(File& trajectory_file, const SampleView& sample) const;
};
```

## Force evaluation stages

**Counterexample.** In `PIMDDynamics::evaluate_force`, combined checks and inline offset arithmetic obscure which buffers count beads or coordinates.

```cpp
        CHECK_GT(batch_size,0);CHECK_EQ(config.P%batch_size,0);
        for (int bead=0;!status && bead<config.P;bead+=batch_size) {
            status=services.evaluate_batch(state.vpeses.data()+bead,state.grads.data()+bead*config.N,
                hessian,state.nrs.data()+bead*config.N,request.order,config.N,batch_size);
            if (!status) std::copy_n(state.grads.data()+bead*config.N,batch_size*config.N,state.nfs.data()+bead*config.N);
        }
```

**Rewrite.** Setup verifies buffer lengths, index products and a positive batch size dividing the bead count.

```cpp
const auto count = batch_size * config.N;
for (int bead = 0; bead < config.P; bead += batch_size) {
    const auto offset = bead * config.N;

    // Each bead produces one energy and N Cartesian derivatives.
    status = services.evaluate_batch(state.vpeses.data() + bead, state.grads.data() + offset,
                                     hessian, state.nrs.data() + offset, request.order, config.N, batch_size);
    if (status) {
        return status;
    }

    // Keep the raw PES gradient in grads. Sampling corrections and bias may change nfs.
    std::copy_n(state.grads.data() + offset, count, state.nfs.data() + offset);
}
```

The caller [orders the stages](coding-style.md#statements-and-stages). Transform to Cartesian coordinates, evaluate, correct sampling, apply bias and return to modes. Stop on failure before corrections.

## Sampling and publication

**Counterexample.** Nested lambdas in `PIMDCore_Solver::sample_pimd_step` obscure collective sampling, root writes and failure propagation.

```cpp
int PIMDCore_Solver::sample_pimd_step(TrajectoryStepContext& current, const calcpara::BeadParallelData* beads) {
    auto root = [&](auto operation) { return beads ? root_operation(*beads, operation) : operation(); };
    if (beads && nested_) nested_->ppi_ready=false;
    int status=sampler(current.sample_index); // May perform collective estimation.
    if (beads && nested_) nested_->ppi_ready=false;
    if (!status && current.sample_index==0 && nested_)
        status=root([&]{int value=0;return check_break(value);});
    if (status || !beads) return status;
    status=root([&] {
        const auto samples=std::uint64_t(current.sample_index)+1;
        auto frames=valid_frame_count_;
        int frame=frame_isamp;
        if (outh5_traj && h5_should_save_frame(current.sample_index)) {
            frame=h5_frame_isamp(current.sample_index);
            frames=std::uint64_t(frame)+1;
        }
        const int result=PIMDOutput::publish_counts(outh5_ener,outh5_traj,
            h5_local_itraj(),h5_local_ntraj(),samples,frames);
        if (result) return 2;
        // Commit progress only after both sample and publication succeed.
        valid_sample_count_=samples; valid_frame_count_=frames; frame_isamp=frame;
        return 0;
    });
    return status ? 2 : 0;
}
```

Before extracting helpers, check three dependencies.

1. Trace `ppi_ready` through `sampler`. Does it read the old value or produce one that must be invalidated? Merge resets only if [equivalent](#substeps-and-callbacks).
2. Identify sampling ranks and the root for the first check and publication. Propagate failures before the next collective.
3. Propose counts, publish, then commit. Explain which failures map to `2` and which retain their status.

## Substeps and callbacks

[`NAD_Kernel`](../../src/nad/solvers/src/NAD_Kernel.cpp) needs both half steps to evaluate the model at the new position.

```cpp
    kinte->appendChild(ku_x);       // A: x += p/m * dt/2
    kinte->appendChild(ku_x);       // A: x += p/m * dt/2
    kinte->appendChild(kmodel);     // evaluate V(x), dV(x) at new position
```

`reduce_record` at `4ed0fb9` captures only the weight by value and keeps the root and communicator visible. The [current guard](../../src/nad/cpprun/mpi_guard.cpp) uses WORLD reductions.

```cpp
        std::transform(local, local + count, result, [weight](T value) { return value * weight; });
        MPI_Reduce(rank == 0 ? MPI_IN_PLACE : result, rank == 0 ? result : nullptr, count, type, MPI_SUM, 0, workers);
```

## Validation and comments

[`get_loaded_real`](../../src/nad/kernels/src/Kernel_Iterative.cpp) checks type and size before casting and reports the key on failure.

```cpp
    std::tie(dtype, data, shape) = dataset->obtain(key);
    if (dtype != psnd_real_type || shape->size() != 1) {
        throw psnd_error(utils::concat("resume requires scalar real key ", key));
    }
    return static_cast<psnd_real*>(data)[0];
```

`Kernel_Random::beginTrajectory` at `4ed0fb9` explains why reseeding alone could couple trajectories. The [current kernel](../../src/nad/kernels/src/Kernel_Random.cpp) initializes a stream during dataset binding.

```cpp
    // A normal distribution can retain a second draw from the previous trajectory.
    rand_nd.reset();
    rand_pd.reset();
```
