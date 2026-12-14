# Code examples for review

Use these snapshots to review one [coding convention](coding-style.md) at a time. Each example identifies the symbol and the point to check. Keep the relevant comments with each excerpt and label rewrites separately. A later source change need not replace a useful counterexample.

The PIMD excerpts illustrate style. Names such as `num_real`, `CHECK_GT` and the example solver classes belong to the snapshots. Use the target module's types and error mechanism in new code. Check the module documentation and tests for supported methods.

## Array declarations

In [`Kernel_Update_U`](../../src/nad/kernels/include/psnd/Kernel_Update_U.h), separate declarations distinguish the substep propagator from the accumulated one.

```text
    span<psnd_complex> Udt;  ///< short time propagator
    span<psnd_complex> U;    ///< full propagator along classical path approximation (CPA)
```

The following declaration from the same class hides a difference in both meaning and rank.

```text
    span<psnd_real> eig, dE;        ///< Eigenvalue for diabatic V
```

The [field definitions](../../src/nad/core/src/vars_list.cpp) and [real adiabatic transformation](../../src/nad/kernels/src/Kernel_Representation.cpp) show why a single comment is misleading. For this path, `P` counts configurations, `N` nuclear degrees of freedom and `F` electronic states. An illustrative rewrite gives each borrowed view its own meaning.

```text
    // Views into the bound DataSet, with the last state index contiguous.
    span<psnd_real> eig;  ///< Adiabatic energies [P, F], in hartree.
    span<psnd_real> dE;   ///< Potential gradient in the adiabatic basis [P, N, F, F], in hartree/bohr for Cartesian input.
```

### Bead distribution and work arrays

**Good grouping.** `BeadParallelData` separates the MPI layout, rank-local storage and extra buffers for pressure calculations. Here `N` counts Cartesian coordinates per bead, `Ndim` is the spatial dimension and `scalperproc[rank]` counts local beads.

```cpp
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

**Review point.** For two local beads with nine coordinates each, `nr` holds 18 values and `vpes` holds two. A vector displacement and a scalar displacement therefore use different scales. In new declarations, also give the units, offset convention and the size of optional arrays. For example, if each rank owns a contiguous range of whole beads, the following comments make the layout explicit.

```cpp
    // Distribution over R ranks. Offsets count Real elements from the start of each global buffer.
    std::vector<int> vecdispl;   ///< [R] First coordinate of each rank's first bead.
    std::vector<int> scaldispl;  ///< [R] First energy of each rank's first bead.

    // Allocate only when an estimator needs the unweighted gradient. B is the local bead count.
    Array raw_gradient;  ///< [B, N] Positive dV/dx in hartree/bohr, coordinate index contiguous.
```

## Interface contracts

This excerpt from [`Shape`](../../src/nad/core/include/psnd/Shape.h) explains the two storage modes and the indexing rule before a caller has to interpret a member name.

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

For a borrowed pointer, add who keeps the pointed-to value alive. In this excerpt from [`VariableDescriptor`](../../src/nad/core/include/psnd/VariableDescriptor.h), identical descriptions leave the reader guessing which buffer holds the original value and which holds the recorded sample.

```text
    void*      dataPointerRaw;   /**< Pointer to the data of the variable. */
    void*      dataPointerTrace; /**< Pointer to the data of the variable. */
```

For a scientific interface, the real overload of [`Kernel_Representation::transform`](../../src/nad/kernels/src/Kernel_Representation.cpp) states the basis convention, dimensions and direction of each operation. The qualification that the transformation is real matters when reading a complex implementation.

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

**Good example.** The three excerpts from `HarmonicSingleInsertionUmbrella` show how to [organize a physical class](coding-style.md#headers-and-classes). The opening comment defines the bias and its two placement modes. The collective variable (CV) supplies the coordinate and its derivative. The bias chooses the window and placement.

```cpp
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

The public interface explains the unusual factor of `P` at the point of use. The returned energy, accumulated gradient and borrowed frame have different contracts. The scaling depends on the transform in this example.

```cpp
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

The private section separates the two evaluation paths from the window parameters, current frame and reusable workspace. A caller can use the public interface without managing the scratch storage.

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

**Counterexample.** The header opens with no description of the data it exposes. The comment on `PIMDOutputView` says how long the borrow lasts. It leaves the reader to infer what one record contains, how `trajectory` relates to `itraj`, and which gradient each pointer addresses.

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
    std::size_t coarse_size = 0;
    num_real propagation_seconds = 0, ppi_seconds = 0;
    const HarmonicSingleInsertionUmbrella* umbrella_bias_ = nullptr;
    std::string umbrella_model_scientific_fingerprint_;
};
```

The writer mixes file operations, restart, statistics and sampling. From the declaration of `write_sample`, a caller cannot tell what the integer selects, which file changes or what the return code means.

```cpp
class PIMDOutput {
public:
    static int read_legacy_restart(File*, const PIMDLegacyRestartBuffers&);
    static int write_legacy_restart(File*, const PIMDLegacyRestartFrame&);
    static int open_file(File*&, global::OFS::_enum, const std::string&);
    static int open_local(PIMDLocalOutput,const std::string& prefix,bool per_trajectory);
    static void close_local(PIMDLocalOutput);
    static int publish_counts(File* energy,File* trajectory,std::size_t row,std::size_t rows,
                              std::uint64_t samples,std::uint64_t frames);
    void create_thermal_mass_schema(File*, int trajectories, int policy, const PIMDMthermStatistics&) const;
    int write_thermal_mass_statistics(File*, int trajectories, int trajectory, int policy, const PIMDMthermStatistics&) const;
    int write_thermal_mass(File*, int trajectories, int trajectory, const PIMDThermalMassResult&) const;
    int read_thermal_mass(File*, int trajectories, int trajectory, int policy, PIMDMthermStatistics&) const;
    int write_sample(const PIMDOutputView&, int, const PIMDSampleResult&) const;
    void write_umbrella_energy(const PIMDOutputView&, int, num_real, bool) const;
    void write_umbrella_gradients(const PIMDOutputView&, int, std::size_t, std::size_t, bool) const;
    void write_dynamics_diagnostics(const PIMDOutputView&, int, num_real) const;
};
```

**A narrower interface.** This illustrative header defines one write operation. Its indices refer to file slots. The solver owns the data and decides when to publish the new record count. The example omits the includes and unrelated operations.

```cpp
// Trajectory output. SampleView describes one frame and SampleWriter stores it.
#pragma once

// One Cartesian frame borrowed read-only from the solver until write_frame returns.
struct SampleView {
    // Zero-based destination in the trajectory file.
    std::size_t trajectory;  ///< Row assigned to this trajectory.
    std::size_t frame;       ///< Frame within that row.

    // B beads, D coordinates per bead. The coordinate index varies fastest.
    ConstView position;      ///< [B, D] Cartesian coordinates in bohr.
    ConstView raw_gradient;  ///< [B, D] Positive dV/dx in hartree/bohr before biasing.
};

// Writes frames to a writable trajectory file owned by the solver.
class SampleWriter {
   public:
    // Overwrite the specified slot. On failure throw and leave the slot unpublished.
    // The caller publishes the count only after all writes for this sample succeed.
    void write_frame(File& trajectory_file, const SampleView& sample) const;
};
```

## Force evaluation stages

**Counterexample.** In `PIMDDynamics::evaluate_force`, two checks share a line and the batch call obscures which offsets count beads and which count coordinates. The copy is easy to miss between evaluation and sampling corrections.

```cpp
int PIMDDynamics::evaluate_force(PIMDState& state,const PIMDDynamicsConfig& config,
    const psiqmd::pimd::EvaluationRequest& request,const num_real* mass,
    const psiqmd::pimd::PhysicalEvaluator& evaluator,num_real* hessian,
    int batch_mode,int batch_size,const PIMDForceServices& services) {
    int status=services.to_cartesian();
    if (status) return status;
    if (batch_mode==ForceFieldBatch_Policy::None) {
        auto input=request;input.position=state.nrs.data();
        status=psiqmd::pimd::OrdinaryPIMDAction::evaluate_range({input,0,config.P,mass},
            {state.vpeses.data(),state.nfs.data(),state.grads.data(),hessian,nullptr,nullptr,0},evaluator);
    } else if (batch_mode==ForceFieldBatch_Policy::Batch) {
        CHECK_GT(batch_size,0);CHECK_EQ(config.P%batch_size,0);
        for (int bead=0;!status && bead<config.P;bead+=batch_size) {
            status=services.evaluate_batch(state.vpeses.data()+bead,state.grads.data()+bead*config.N,
                hessian,state.nrs.data()+bead*config.N,request.order,config.N,batch_size);
            if (!status) std::copy_n(state.grads.data()+bead*config.N,batch_size*config.N,state.nfs.data()+bead*config.N);
        }
    } else throw std::invalid_argument("PIMD force: unknown batch mode");
    if (!status) status=services.correct_sampling();
    if (status) return status;
    services.apply_bias();
    return services.to_modes();
}
```

**A clearer batch loop.** Here the batch size is positive and divides the bead count. Setup has already checked the buffer lengths and index products. The example keeps the existing success code and the two different gradients visible.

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

At the caller, keep the [stages](coding-style.md#statements-and-stages) visible in order. Transform to Cartesian coordinates, evaluate the selected path, correct sampling, apply the bias and transform back to modes. A failed evaluation must stop before the corrections.

## Sampling and publication

**Counterexample.** In `PIMDCore_Solver::sample_pimd_step`, nested lambdas hide which ranks sample, which rank writes and how a failed write reaches the other ranks. The callback also computes file offsets, converts error codes and commits state.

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

**Review the protocol before extracting helpers.**

1. Trace the reads and writes of `ppi_ready` inside `sampler`. Could it consume a stale value on entry or produce a value that must be invalidated on exit? Document each necessary reset. Merge them only if they are equivalent.
2. Keep collective sampling visible. Identify the participants and the root for the first-sample check and file publication. Verify that all participants learn of a failure before any rank proceeds to a later collective. The name `root` alone gives no such guarantee.
3. Separate computing proposed counts, publishing them and committing in-memory progress. Preserve the order in the comment. Explain why a publication failure maps to status `2` and which other errors retain their original codes.

Compare the [small callback and repeated half steps](#substeps-and-callbacks) below.

## Substeps and callbacks

In [`NAD_Kernel`](../../src/nad/solvers/src/NAD_Kernel.cpp), the two identical calls represent two half steps. Removing one would change the position at which the model is evaluated.

```cpp
    kinte->appendChild(ku_x);       // A: x += p/m * dt/2
    kinte->appendChild(ku_x);       // A: x += p/m * dt/2
    kinte->appendChild(kmodel);     // evaluate V(x), dV(x) at new position
```

In the historical `reduce_record` example from `4ed0fb9`, the callback captures a single weight by value. The collective stays visible to the reader, including its root and communicator. The [current guard](../../src/nad/cpprun/mpi_guard.cpp) uses WORLD reductions.

```cpp
        std::transform(local, local + count, result, [weight](T value) { return value * weight; });
        MPI_Reduce(rank == 0 ? MPI_IN_PLACE : result, rank == 0 ? result : nullptr, count, type, MPI_SUM, 0, workers);
```

## Validation and comments

In [`get_loaded_real`](../../src/nad/kernels/src/Kernel_Iterative.cpp), type and size are checked before the cast. Failure names the key, leaving the full range of real values available to the caller.

```cpp
    std::tie(dtype, data, shape) = dataset->obtain(key);
    if (dtype != psnd_real_type || shape->size() != 1) {
        throw psnd_error(utils::concat("resume requires scalar real key ", key));
    }
    return static_cast<psnd_real*>(data)[0];
```

In the historical `Kernel_Random::beginTrajectory` example from `4ed0fb9`, the comment explains why reseeding the generator alone would leave trajectories coupled. The [current random kernel](../../src/nad/kernels/src/Kernel_Random.cpp) initializes a stream during dataset binding.

```cpp
    // A normal distribution can retain a second draw from the previous trajectory.
    rand_nd.reset();
    rand_pd.reset();
```
