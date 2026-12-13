# PIMD startup and MPI ownership

[psipimd](../../../../src/pimd/cpprun/psipimd.cpp) handles command-line queries, starts a session and calls [initialize](../../../../src/pimd/core/control/startup.cpp). Its [CMake target](../../../../src/pimd/CMakeLists.txt) links the group evaluator, molecular kernels, serial HDF5 writer, MPI, gflags and glog. The generated repository version supplies the log revision. Layout probes create no trajectory state or random stream. Neither path uses NAD.

## Input and output

The [startup guide](../doc_guide/startup.md#choose-a-layout) defines the flags, counts and defaults. All ranks parse the same command line before MPI initialization. WORLD rank zero alone [reads the original bytes](../../../../src/pimd/core/io/snapshot.cpp), calls `parse_layout`, selects the mode and checks the group size against WORLD. The root retains the mode name for logging.

Layout probes and calculations use [one JSON reader](../../../../src/pimd/core/io/input.cpp) with the bundled [nlohmann JSON 3.11.3 header](../../../../thirdpart/nlohmann_json/include/nlohmann/json.hpp) and its [MIT license](../../../../thirdpart/nlohmann_json/LICENSE.MIT). Each call parses the original bytes once. The reader checks the entire document, including numeric overflow and duplicate keys within each object, before interpreting layout counts. It leaves number tokens and snapshot bytes intact.

| Input | `parse_layout` in startup | `prepare_solver` during calculation setup |
| --- | --- | --- |
| `{}` or missing counts | Defaults each absent trajectory or bead count to 1 | Requires both counts |
| Legacy `solver_parm` | Reads counts from that object | Rejects legacy input |
| Only structured layout fields | Accepts | Requires the remaining run fields |
| Complete structured input | Returns the layout | Passes the layout to the selected solver and validates the [scientific fields (Chinese)](contracts-zh.md) |
| Mixed layout formats, duplicate keys or invalid counts | Rejects | Rejects |

The [solver registry](../../../../src/pimd/solver/registry.cpp) dispatches `solver.method` once per rank. The `md` factory enters [MD assembly](../../../../src/pimd/solver/md/run.cpp). Unknown methods fail during preparation. Structured scientific sections or solver choices without the required run fields fail. Layout-only inputs including the legacy `solver_parm` form stop after the snapshot and log. A successful probe says nothing about model availability.

The root broadcasts success before sending five integers in order, `ntraj`, `nbead`, ranks per trajectory, verbose flag and calculation flag. For MD, ranks coordinate buffer allocation before receiving the original bytes and output path. Each rank parses the same input and constructs its local model before communicator splitting. On an input failure no communicator is split and no output is created.

After collective preparation the root creates the directory or checks reuse permission, writes and closes `input.json`, then broadcasts the result. A pre-existing snapshot must be a regular file. Only the root configures glog, suppressing extra links outside the output directory. The root checks that `psipimd.INFO` is a symbolic link and verifies the flushed log size before it reports success. An existing regular file or directory at that link is an error. File failures return a nonzero status and may leave a directory, a replaced snapshot or a partial log. The program reports MD completion only after every group finishes and the root verifies the final log write. A failed MD run may leave partial files. Use a fresh destination.

## Communicators and batches

[MpiSession and TrajectoryGroups](../../../../src/pimd/core/parallel/runtime.cpp) borrow `MPI_COMM_WORLD`. The session initializes MPI only when needed and refuses entry after finalization. The two group communicators last for the whole schedule. Startup on WORLD rank zero and group construction on every rank use the same `checked_group_count` function before splitting communicators. WORLD size W and ranks per trajectory R must be positive, R must divide W, and `ntraj` must be at least the group count G = W / R. All indices start at zero.

1. Every rank r splits WORLD by group `r / R` using integer division, ordered by local rank `r % R`. The resulting `bead_comm` has R ranks.
2. All ranks split WORLD again. Local rank zero joins `leaders_comm` ordered by group number. Workers pass `MPI_UNDEFINED` and receive `MPI_COMM_NULL`.
3. The scheduler assigns group g the candidate `batch * G + g`. The number of batches is `1 + (ntraj - 1) / G`. Candidates at or above `ntraj` leave a group idle. Its members still participate in WORLD status operations and its leader still participates in leader collectives.
4. The log closes before leaders free their communicator. Every group then frees its bead communicator. Only the session that initialized MPI finalizes it.

## Bead partition

For each trajectory, the first `nbead % R` local ranks get one bead above the integer quotient `nbead / R`. Displacements are prefix sums. Each bead has D contiguous components. Counts and displacements in `BeadPartition` are in datatype elements and scale by D. The startup log uses D = 1. Invalid dimensions, out-of-range rank indices and buffers larger than the MPI `int` index range fail explicitly.

A rank assigned no beads in an active group participates in group collectives with a zero count. An idle group skips its local trajectory work. A layout probe stops before executing a batch. The [MPI tests](../../../../tests/pimd/parallel.cpp) exercise the batch loop and data transfers with synthetic integers.

## Evaluation service

The library entry [run_trajectories](../../../../src/pimd/core/evaluation/group.cpp) reuses the schedule independently of executable startup. The caller provides one local potential per rank. Each group checks that its ranks agree on the request layout. During setup, each [LocalEvaluator](../../../../src/pimd/core/evaluation/local.cpp) checks the model capabilities and caches element counts for its partition. The service sets `distributed` whenever WORLD has multiple ranks. This requires independent model instances both for one group with several ranks and for multiple one-rank groups. If setup fails on any rank, no leader starts a trajectory.

Only the leader receives the trajectory ID and [evaluation interface](../../../../src/pimd/core/evaluation/group.h). A one-shot call checks sizes, storage and overlap for the supplied views. For repeated requests on fixed storage, `EvaluateBeads::bind` checks these conditions once and returns a callback that borrows the views for the active trajectory. Rebind after replacing, resizing or swapping storage. Both paths check the current positions and shared cell for finite values before every dispatch.

A one-rank group evaluates directly. For larger groups the leader caches the full path sizes at setup. It then broadcasts a command and any cell, scatters positions, and joins the local evaluation. Each rank uses disjoint buffers allocated for its fixed partition, so the local loop can use the validated inputs without rescanning them. Every rank checks its model results for finite values before the group decides whether to gather.

All ranks reduce status within the group before gathering successful fields. The leader releases waiting workers on both success and exception. There are no WORLD collectives during a request. All groups, including idle groups, reduce batch status before starting another trajectory. See the [data and recovery contracts (Chinese)](contracts-zh.md) for ownership, progress and the limits of replay.

## Failure handling and checks

[Collective operations](../../../../src/pimd/core/parallel/runtime.h) require every member of a valid communicator to call them in the same order. The callbacks do local work. A root exception is broadcast within the supplied communicator. A rank-local exception is combined with all other outcomes by an all-reduce. This protects both the bead tables and the verbose root receive buffer before the optional WORLD gather. Group errors reach idle groups at the next WORLD status reduction. The protocol assumes working MPI communication and participating processes.

With tests enabled, run from the repository root using a launcher with eight available ranks.

```sh
cmake --build build --target pimd_tests --parallel 4
ctest --test-dir build -R '^pimd_' --output-on-failure --no-tests=error
```

Expect 26 [registered PIMD cases](../../../../tests/pimd/CMakeLists.txt). The [registry test](../../../../tests/pimd/registry.cpp) binds an independent model and solver through the public interfaces. Missing multi-process registrations mean that MPI remains unverified. The [partition test](../../../../tests/pimd/partition.cpp) uses hand-computed scalar and vector offsets. Six layouts check communicator membership, exact trajectory coverage, individual scattered elements, gathered arrays and session ownership. The eight-rank case also injects worker and group-root failures with idle groups present. A worker exception or nonfinite energy must leave the leader’s result buffer untouched. Two [executable tests](../../../../tests/pimd/startup.py) check flags, byte-for-byte snapshots, logs, duplicate-key rejection and filesystem state. The [control test](../../../../tests/pimd/control.cpp) compares both input interfaces on the same document and checks the acceptance table, scientific notation, the maximum unsigned 64-bit seed and time conversion. The four-rank cases check that startup and group construction give the same diagnostics for uneven groups and too few trajectories. Four local tests cover storage, binding, control and restart. The [group service test](../../../../tests/pimd/group_evaluation.cpp) also runs inside the six layout cases. It checks repeated requests with different group schedules, exact results, independent stream identity, setup rejection and early shutdown. After a valid request it also checks that an overlapping output causes no further model calls. The eight-rank test rejects a nonfinite coordinate destined for a worker before either rank calls the model for that request. The original 13 cases cover execution contracts. Stage 4 adds math, six [molecular surfaces](model/smallmol.md), [MD checks](solvers/md.md), [file checks](md-files.md) and [program tests](../../../../tests/pimd/md.py). These run all six molecules, compare file contents across the four layouts, resume across group sizes and inject a single bad trajectory ID. The case with five trajectories on four ranks exercises an uneven final batch.

## Classical execution foundations

The PIMD build enables Fortran and finds the HDF5 C library. Set `HDF5_ROOT` to the serial installation prefix if discovery fails. The bundled HighFive 2.2.2 headers and license are confined to PIMD. The [conversion constants](../../../../src/pimd/core/math/constants.h) retain the existing fs convention. [Scalar Box–Muller draws](../../../../src/pimd/core/math/random.cpp) consume two 32-bit words per coordinate with no saved partner. Replay requires a compatible 624-word MT representation plus cursor. The [math test](../../../../tests/pimd/math.cpp) checks conversion values, independent midpoint draws and odd and even continuation.

[PhysicalResults](../../../../src/pimd/core/state/force_frame.h) owns only energies and positive gradients. A path frame adds physical positions. The [schedule](../../../../src/pimd/core/control/schedule.h) allows a separate frame interval that must be a multiple of the sampling interval. The recorder commits any due frame with its sample, including step zero if enabled. Both counts and last steps must match the committed time grid and existing output before [continuation](../../../../src/pimd/core/io/restart.h).
