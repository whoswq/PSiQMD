# Code examples for review

These short snapshots illustrate specific [coding conventions](coding-style.md). Keep the original excerpt, including relevant comments, with its source, symbol and review point. An example remains useful after the live code changes. Check current behavior against the implementation and tests.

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
