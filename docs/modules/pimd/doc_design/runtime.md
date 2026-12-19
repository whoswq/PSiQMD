# PIMD startup and MPI ownership

[psipimd](../../../../src/pimd/cpprun/psipimd.cpp) handles command-line queries, starts a session and calls [Simulation::initialize, execute and finalize](../../../../src/pimd/cpprun/Simulation.cpp). Its [CMake target](../../../../src/pimd/CMakeLists.txt) links the trajectory and bead routines, molecular kernels, serial HDF5 writer, MPI, gflags and glog. The generated repository version supplies the log revision. Layout probes create no trajectory state or random stream. Neither path uses NAD.

## Input and output

The [startup guide](../doc_guide/startup.md#choose-a-layout) defines the flags, counts and defaults. All ranks parse the same command line before MPI initialization. WORLD rank zero alone [reads the original bytes](../../../../src/pimd/core/io/snapshot.cpp), calls `parse_layout`, selects the mode and checks the group size against WORLD. The root retains the mode name for logging.

Layout probes and calculations use [one JSON reader](../../../../src/pimd/core/io/input.cpp) with the bundled [nlohmann JSON 3.12.0 header](../../../../thirdpart/nlohmann_json/include/nlohmann/json.hpp). Each call parses the original bytes once. The reader checks the entire document, including numeric overflow and duplicate keys within each object, before interpreting layout counts. It leaves number tokens and snapshot bytes intact.

The PIMD installation includes the [MIT license](../../../../thirdpart/nlohmann_json/LICENSE.MIT) for nlohmann JSON and the [Apache 2.0 license](../../../../thirdpart/nlohmann_json/LICENSE.Apache-2.0) for the embedded Abseil code.

| Input | `parse_layout` in startup | `read_layout` in run mode |
| --- | --- | --- |
| `{}` or missing counts | Defaults each absent trajectory or bead count to 1 | Requires both counts |
| Legacy `solver_parm` | Reads counts from that object | Rejects legacy input |
| Only structured layout fields | Accepts | Requires the remaining run fields |
| Complete structured input | Returns the layout | Checks the layout before the solver validates the [scientific fields (Chinese)](contracts-zh.md) |
| Mixed layout formats, duplicate keys or invalid counts | Rejects | Rejects |

The [solver factory](../../../../src/pimd/solver/SolverFactory.cpp) dispatches `solver.method` once per rank. The `md` factory enters [MD assembly](../../../../src/pimd/solver/md/MdSolver.cpp). The `pimd` factory enters [closed-path assembly](solvers/pathintegral.md). A `barostat` section selects the [constant-pressure step](solvers/npt.md) and requires a complete scientific input. Unknown methods fail during preparation. Structured scientific sections or solver choices without the required run fields fail. Layout-only inputs including the legacy `solver_parm` form stop after the snapshot and log. A successful probe says nothing about model availability.

The root broadcasts success before sending five integers in order, `ntraj`, `nbead`, ranks per trajectory, verbose flag and calculation flag. For calculations, ranks coordinate buffer allocation before receiving the original bytes and output path. Each rank parses the same input and constructs its local model before communicator splitting. On an input failure no communicator is split and no output is created.

After collective preparation the root creates the directory or checks reuse permission, writes and closes `input.json`, then broadcasts the result. A pre-existing snapshot must be a regular file. Only the root configures glog, suppressing extra links outside the output directory. The root checks that `psipimd.INFO` is a symbolic link and verifies the flushed log size before it reports success. An existing regular file or directory at that link is an error. File failures return a nonzero status and may leave a directory, a replaced snapshot or a partial log. The program reports completion only after every group finishes and the root verifies the final log write. A failed run may leave partial files. Use a fresh destination.

## Communicators and batches

[MpiSession and TrajectoryGroups](../../../../src/pimd/core/parallel/MpiRuntime.cpp) borrow `MPI_COMM_WORLD`. The session initializes MPI only when needed and refuses entry after finalization. The two group communicators last for the whole schedule. Startup on WORLD rank zero and group construction on every rank use the same `checked_group_count` function before splitting communicators. WORLD size W and ranks per trajectory R must be positive, R must divide W, and `ntraj` must be at least the group count G = W / R. All indices start at zero.

1. Every rank r splits WORLD by group `r / R` using integer division, ordered by local rank `r % R`. The resulting `bead_comm` has R ranks.
2. All ranks split WORLD again. Local rank zero joins `leaders_comm` ordered by group number. Workers pass `MPI_UNDEFINED` and receive `MPI_COMM_NULL`.
3. The scheduler assigns group g the candidate `batch * G + g`. The number of batches is `1 + (ntraj - 1) / G`. Candidates at or above `ntraj` leave a group idle. Its members still participate in WORLD status operations and its leader still participates in leader collectives.
4. The log closes before leaders free their communicator. Every group then frees its bead communicator. Only the session that initialized MPI finalizes it.

## Bead partition

For each trajectory, the first `nbead % R` local ranks get one bead above the integer quotient `nbead / R`. Displacements are prefix sums. Each bead has D contiguous components. Counts and displacements in `BeadPartition` are in datatype elements and scale by D. The startup log uses D = 1. Invalid dimensions, out-of-range rank indices and buffers larger than the MPI `int` index range fail explicitly.

A rank assigned no beads in an active group participates in group collectives with a zero count. An idle group skips its local trajectory work. A layout probe stops before executing a batch. The [MPI tests](../../../../tests/pimd/parallel/parallel.cpp) exercise the batch loop and data transfers with synthetic integers.

## Evaluation service

[Simulation::run_trajectories](../../../../src/pimd/cpprun/Trajectories.cpp) runs the same batch loop in the executable and the MPI tests. Each rank independently constructs the selected model and solver. A layout probe constructs neither. The solver registers its [Evaluation](../../../../src/pimd/core/evaluation/Evaluation.h) objects in a fixed order. Each borrows a model. A group must agree on the count, ordered names, positive bead counts and request layouts. Setup rejects incompatible models and oversized MPI fields before trajectories start.

The executable runs one combination. C++ solvers can bind several requests to disjoint output buffers and issue them independently. Each request uses all ranks of its trajectory group, regardless of the number of models. The group leader uses the request index only for communication. For example, with eight beads and four ranks, each rank evaluates two beads with its own instance of the selected model.

Before initialization, each rank calls `begin_trajectory` with the same global trajectory ID for its group. The hook resets trajectory caches. A model shared by multiple requests can receive the same ID several times. Only the leader obtains [reference coordinates](../../../../src/pimd/solver/Initialization.cpp) for a fresh start. Explicit coordinates and imports retain their existing sources. External interpreter state and electronic scratch files are outside the checkpoint.

The [local evaluation loop](../../../../src/pimd/core/evaluation/Evaluation.cpp) calls `evaluate` once per bead when `batch_size()` is zero. Otherwise it splits the local interval into contiguous chunks up to that width. Each call to `evaluate_batch` receives the same cell and disjoint slices of all requested fields, including the final partial chunk. No call spans ranks, trajectories or evaluation requests. [Executable tests](../../../../tests/pimd/runtime/external.py) compare scalar and batched results, including empty ranks, worker failures and checkpoint replay.

`bind` checks sizes, storage and overlap once. Call `evaluate()` for fixed storage and unbind before replacing arrays. The one-shot overload checks new views and finite inputs and results without changing the binding. Multi-bead calls check inputs before dispatch. Bound single-bead MD uses [scheduled state checks](solvers/md.md#validation-and-storage). An exception invalidates the request even if the solver catches it.

[Closed paths](solvers/pathintegral.md) register the primary request first, followed by any action and measurement probes. Each request carries a cache purpose. A worker associates each local row with its global bead offset and that purpose, including in uneven groups. Only the leader advances the path and writes files.

Classical MD binds the current trajectory's cell in place. NPT requires the requested `CellVariation`, an explicit cell, a positive gradient and the full affine virial. The leader calls `validate_cell` after each cell change without dispatching another force. The particle and piston baths use the leader's single trajectory engine and their own absolute execution intervals. Only the leader owns the one classical bead. Freezing a version 4 cell clears retained evaluation ordering before the first force.

Each active rank resets its model caches at the start of a trajectory. A one-rank group evaluates directly. For larger groups the leader broadcasts a command and any cell, scatters positions, and joins the local evaluation. Each rank uses disjoint buffers allocated for its fixed partition, so the local loop can use the validated inputs without rescanning them. In these groups every rank checks its model results for finite values before the group decides whether to gather.

All ranks reduce status within the group before gathering successful fields. A fatal error takes precedence over a numerical failure. During [automatic recovery](../doc_guide/startup.md#retry-a-numerical-failure), workers stay in the command loop and reset each request’s model cache collectively, including on ranks with zero beads. A cache reset failure terminates the group. The leader releases waiting workers on both success and exception. There are no WORLD collectives during a request. All groups, including idle groups, reduce batch status before starting another trajectory. See the [data and recovery contracts (Chinese)](contracts-zh.md) for ownership, progress and the limits of replay.

## Failure handling and checks

[Collective operations](../../../../src/pimd/core/parallel/MpiRuntime.h) require every member of a valid communicator to call them in the same order. The callbacks do local work. A root exception is broadcast within the supplied communicator. A rank-local exception is combined with all other outcomes by an all-reduce. This protects both the bead tables and the verbose root receive buffer before the optional WORLD gather. Group errors reach idle groups at the next WORLD status reduction. The protocol assumes working MPI communication and participating processes.

With tests enabled, run from the repository root using a launcher with eight available ranks.

```sh
cmake --build build --target pimd_tests --parallel 4
ctest --test-dir build -R '^pimd_' --output-on-failure --no-tests=error
```

List the [PIMD tests](../../../../tests/pimd/CMakeLists.txt) registered in the configured build with `ctest --test-dir build -N -R '^pimd_'`. Check for `pimd_hybrid_para` and the executable MPI cases, including `pimd_fluids_mpi`. Without a launcher CMake omits the multi-process cases and MPI behavior remains unverified.

- [Startup](../../../../tests/pimd/runtime/startup.py) checks command-line flags, snapshots, logs, duplicate keys, filesystem errors and invalid group sizes. The [registry check](../../../../tests/pimd/runtime/registry.cpp) constructs the production model and solver through their factories.
- [Partitioning](../../../../tests/pimd/parallel/partition.cpp) uses hand-computed scalar and vector offsets. The [parallel cases](../../../../tests/pimd/parallel/parallel.cpp) check communicator membership, coverage, transfers and MPI session ownership. The [group service](../../../../tests/pimd/parallel/group_evaluation.cpp) exercises empty partitions, idle groups, overlapping views and worker failures. On a worker failure the group skips the gather. A one-rank group evaluates directly into the caller’s buffers and can leave partial results. Discard every output of a failed request.
- [Local contracts](contracts-zh.md) cover inputs, storage, binding, update order and restart. Numerical checks exercise the six [molecular surfaces](model/smallmol.md), [periodic GeneralFF](model/generalff.md), [built-in potentials](model/builtins.md) and [MD integrators](solvers/md.md).
- The [closed-path tests](../../../../tests/pimd/pathintegral/dynamics.py) compare all layouts, restore a stream under a new layout and inject a failing probe on workers.
- The [fluid tests](../../../../tests/pimd/fluids/CMakeLists.txt) check reference forces, water electrostatics, neighbor-list reuse, two-cell LJ derivatives and single-bead trajectories. The [analytic tests](../../../../tests/pimd/analytic/analytic.cpp) cover one-dimensional potentials and OHO. See the [built-in model checks](model/builtins.md#verification) for backend coverage.
- [File checks](md-files.md) and [program tests](../../../../tests/pimd/md/md.py) cover all eight frame selections, checkpoint and last-frame imports, rejection of unsupported versions, four parallel layouts and replay of both BAOAB and OBABO across different group sizes. The five-trajectory case uses four ranks to exercise an uneven final batch.
- The [NPT MPI check](../../../../tests/pimd/md/npt.py) compares serial, trajectory and hybrid runs, then starts new serial and calculation-parallel runs from their checkpoints. It switches from AMBER to GROMACS parameters and another splitting, checks the initial piston and pressure, freezes five different cells in NVT and verifies that a failed cell change publishes no new data. The [extended test](solvers/npt.md#verification) covers all 72 combinations with either electrostatics backend.

## Classical execution foundations

The PIMD build enables Fortran and finds the HDF5 C library. Set `HDF5_ROOT` to the serial installation prefix if discovery fails. The bundled HighFive 2.2.2 headers and license are confined to PIMD. The [unit conversions and element tables](units.md) preserve the time scale and built-in molecular masses. [Scalar Box–Muller draws](../../../../src/pimd/core/math/random.cpp) consume two 32-bit words per coordinate with no saved partner. Replay requires a compatible 624-word MT representation plus cursor. The [math test](../../../../tests/pimd/core/math.cpp) checks conversion values, independent midpoint draws and odd and even continuation.

[PhysicalResults](../../../../src/pimd/core/state/PhaseSpace.h) owns only energies and positive gradients. A path frame adds physical positions. The [schedule](../../../../src/pimd/core/control/Schedule.h) allows a separate frame interval that must be a multiple of the sampling interval. The recorder commits any due frame with its sample, including step zero if enabled. Each [import](md-files.md#recovery) begins a fresh time grid.
