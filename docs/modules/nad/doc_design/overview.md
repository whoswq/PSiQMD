# Nonadiabatic dynamics in PSiQMD

The NAD module retains the kernel tree from PSiNaD. Solvers assemble kernels to implement an algorithm. Models supply the physical quantities used by the kernels. A `DataSet` holds the runtime data and a `Param` supplies the configuration.

## Architecture

- Kernel ([Kernel.h](../../../../src/nad/core/include/psnd/Kernel.h))
  - Non-virtual entry points: `initializeKernel(stat)`, `executeKernel(stat)`, `finalizeKernel(stat)`
  - Virtual hooks: `*_impl(stat)`; the entry points call the corresponding hook and then (if enabled) call child kernels in order
  - Supports a tree of child kernels (composition over inheritance)
- DataSet ([DataSet.h](../../../../src/nad/core/include/psnd/DataSet.h))
  - Tree-structured container of tensors; variables defined via `DS->def(DATA::...)` returning `span<T>` views
- Param ([Param.h](../../../../src/nad/core/include/psnd/Param.h))
  - Parameter store (JSON today), load from file or string
- Status ([Status.h](../../../../src/nad/core/include/psnd/Status.h))
  - Execution flags and counters (first_step, frozen, istep, icalc, etc.)
- Dimensions ([vars_list.h](../../../../src/nad/core/include/psnd/vars_list.h) + `src/nad/core/src/vars_list.cpp`)
  - Global sizes `Dimension::M/P/N/F` and derived sizes (FF, NFF, ...)
  - `Kernel_Read_Dimensions` reads sizes from Param and calls `Dimension::static_build_shapes()`

## Execution flow (cpprun/psinad.cpp)

1) Build `Param` from input; sync gflags if needed
2) Create `Model` and two `Solver`s (Sampling + main), each exposing a root `Kernel` (a kernel tree)
3) For each root kernel: `setInputParam(PM) -> setInputDataSet(DS)`
4) In Monte Carlo loop, call in order:
   - `initializeKernel(stat)` -> `executeKernel(stat)` -> `finalizeKernel(stat)`
   - Each entry calls its `*_impl` then, if enabled, recurses to children

Note: Many kernels perform a one-off compute in `initializeKernel_impl` (sometimes calling `executeKernel(stat)` once).

## MPI and trajectory state

The six [NAD programs](../../../../src/nad/CMakeLists.txt) use the trajectory and sampling behavior from `6dd5a32`. In [psinad_mpi](../../../../src/nad/cpprun/psinad_mpi.cpp), each process handles its own [directory setup](../../../../src/nad/cpprun/defined_gflags.cpp) and writes the same snapshot path before constructing the MPI guard. A failure at this stage can leave partial files and other processes waiting. Use a fresh, pre-created directory and `-w` for the [MPI smoke check](../doc_develop/runbooks/validation.md#kernel-and-mpi-checks).

The [guard](../../../../src/nad/cpprun/mpi_guard.cpp) gives every rank the integer quotient of trajectory count divided by WORLD size and assigns the entire remainder to the last rank. Its single-record reduction sums over WORLD and divides by the process count. This can give incorrect sums or averages when work is uneven. Idle ranks can lack record buffers. The [random kernel](../../../../src/nad/kernels/src/Kernel_Random.cpp) seeds a process-local stream during dataset binding. Processes given the same seed can repeat initial samples. The trajectory loop reuses `Status`, so flags such as `frozen` can persist across trajectories. Changing the process count can change initial samples and output.

The [sampling assembly](../../../../src/nad/solvers/src/Sampling_Kernel.cpp) and [electronic observables](../../../../src/nad/kernels/src/Kernel_Elec_Functions.cpp) use the same historical initialization order. The validation of fixed-step serial FMO restart applies only to the documented input. It does not establish serial and MPI equivalence or independent random streams.

## Representation & transforms

- `Kernel_Representation` manages electronic representations (Diabatic/Adiabatic)
- `transform(A, T, F, from, to, SpacePolicy)` converts quantities between bases
  - `SpacePolicy::L` (Liouvillian, matrix): similar transform (e.g., `A' = T^† A T`)
  - `SpacePolicy::H` (Hilbert, vector): single-side multiply

## Running

Typical build & run:

```bash
cmake -S . -B build -DPSINAD_BUILD_SHARED_LIB=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
./build/psinad -p params.json -d out
```

Optional CMake switches:
- `PSINAD_BUILD_SHARED_LIB` / `PSINAD_BUILD_STATIC_LIB`
- `BUILD_TESTS` (enable internal Catch2 tests)
- `BUILD_PYTHONLIB`

## Extending a Kernel

Implement a class deriving from `Kernel` and override:
- `setInputParam_impl(std::shared_ptr<Param>)`
- `setInputDataSet_impl(std::shared_ptr<DataSet>)`
- `initializeKernel_impl(Status&)`
- `executeKernel_impl(Status&)`

Attach it to a solver’s kernel tree (e.g., during solver assembly via `appendChild`).

## Minimal testing approach (standalone)

For an isolated kernel test (without touching the built-in tests):
- Set `Dimension::M/P/N/F`, then call `Dimension::static_build_shapes()`
- Prepare `Param` and `DataSet`; define all required `DATA::...` variables with `DS->def`
- Create the kernel, `setInputParam(pm)`, `setInputDataSet(ds)`, and call `initializeKernel(stat)` or `executeKernel(stat)`

See the [kernel fixture](../../../../tests/nad/unittest/test_Kernel.cpp) and [targeted checks](../doc_develop/runbooks/validation.md#kernel-and-mpi-checks). The standalone NAForce example was removed. [test_Kernel_NAForce.cpp](../../../../tests/nad/unittest/test_Kernel_NAForce.cpp) is empty, so building that target provides no force validation.

## Typical kernel contract (simplified)

- Inputs: Param (configuration), DataSet (tensors), Status (flow control)
- Outputs: DataSet mutated (e.g., forces, densities), Status updated
- Error modes: missing variables/dimensions raise exceptions (`kids_error`/asserts)
