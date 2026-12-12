# PIMD startup and MPI ownership

[psipimd](../../../../src/pimd/cpprun/psipimd.cpp) handles command-line queries, starts a session and calls [initialize](../../../../src/pimd/core/startup.cpp). Its [CMake target](../../../../src/pimd/CMakeLists.txt) links the PIMD parallel helper, MPI, gflags and glog. It uses the bundled configor headers and the generated repository version. NAD libraries, numerical state, HDF5 and random streams are outside this startup path.

## Input and output

The [startup guide](../doc_guide/startup.md) defines the flags, accepted counts and defaults. All ranks parse the same command line before MPI initialization. WORLD rank zero alone [reads the file](../../../../src/pimd/core/parameters.cpp), selects the mode and validates the group size against the actual process count. It retains the unmodified bytes and mode name locally. The temporary configor input is for extracting positive integer counts only. It screens syntax accepted by the bundled parser, prevents integer overflow and excludes floating-point literals from the counts. It must never be used as the scientific parameter tree or for serialization.

The root broadcasts success before sending the four integers needed by the other ranks, in order `ntraj`, `nbead`, ranks per trajectory and verbose flag. Timing, file paths and overwrite permission affect the root only. On an input failure no communicator is split and no output is created.

After collective preparation the root creates the directory or checks reuse permission, writes and closes `input.json`, then broadcasts the result. A pre-existing snapshot must be a regular file. Only the root configures glog, suppressing extra links outside the output directory. The root checks that `psipimd.INFO` is a symbolic link and verifies the flushed log size before it reports success. An existing regular file or directory at that link is an error. File failures return a nonzero status and may leave a directory, a replaced snapshot or a partial log. The log records initialization only.

## Communicators and batches

[MpiSession and TrajectoryGroups](../../../../src/pimd/core/parallel.cpp) borrow `MPI_COMM_WORLD`. The session initializes MPI only when needed and refuses entry after finalization. The two group communicators last for the whole schedule. For WORLD size W and R ranks per trajectory, group count G is W / R. All indices start at zero.

1. Every rank r splits WORLD by group `r / R` using integer division, ordered by local rank `r % R`. The resulting `bead_comm` has R ranks.
2. All ranks split WORLD again. Local rank zero joins `leaders_comm` ordered by group number. Workers pass `MPI_UNDEFINED` and receive `MPI_COMM_NULL`.
3. The scheduler assigns group g the candidate `batch * G + g`. The number of batches is `1 + (ntraj - 1) / G`. Candidates at or above `ntraj` leave a group idle. Its members still participate in WORLD status operations and its leader still participates in leader collectives.
4. The log closes before leaders free their communicator. Every group then frees its bead communicator. Only the session that initialized MPI finalizes it.

## Bead partition

For each trajectory, the first `nbead % R` local ranks get one bead above the integer quotient `nbead / R`. Displacements are prefix sums. Each bead has D contiguous components. Counts and displacements in `BeadPartition` are in datatype elements and scale by D. The startup log uses D = 1. Invalid dimensions, out-of-range rank indices and buffers larger than the MPI `int` index range fail explicitly.

A rank assigned no beads in an active group participates in group collectives with a zero count. An idle group skips its local trajectory work. Startup only prepares the layout. The [MPI tests](../../../../tests/pimd/parallel.cpp) exercise the batch loop and data transfers with synthetic integers.

## Evaluation service

The library entry [run_trajectories](../../../../src/pimd/core/parallel/evaluation.cpp) reuses the schedule independently of executable startup. The caller provides one local potential per rank. Each group checks a common request layout before WORLD coordinates preparation. A backend that cannot run independently on multiple processes is rejected even for one-rank groups in trajectory parallel mode.

Only the leader receives the global trajectory ID and an evaluation callback. The callback borrows one shared cell and bead-major positions and results for a single request. A one-rank group evaluates directly. For larger groups the leader broadcasts a command and any cell, scatters positions, and joins the local evaluation. All ranks reduce status within the group before gathering successful fields. The leader releases waiting workers on both success and exception. There are no WORLD collectives during a request. All groups, including idle groups, reduce batch status before starting another trajectory. See the [data and recovery contracts (Chinese)](contracts-zh.md) for ownership, progress and the limits of replay.

## Failure handling and checks

[Collective operations](../../../../src/pimd/core/parallel.h) require every member of a valid communicator to call them in the same order. The callbacks do local work. A root exception is broadcast within the supplied communicator. A rank-local exception is combined with all other outcomes by an all-reduce. This protects both the bead tables and the verbose root receive buffer before the optional WORLD gather. Group errors reach idle groups at the next WORLD status reduction. The protocol assumes working MPI communication and participating processes.

With tests enabled, run from the repository root using a launcher with eight available ranks.

```sh
cmake --build build --target pimd_tests --parallel 4
ctest --test-dir build -R '^pimd_' --output-on-failure --no-tests=error
```

Expect 13 [registered cases](../../../../tests/pimd/CMakeLists.txt). Missing multi-process registrations mean that MPI remains unverified. The [partition test](../../../../tests/pimd/partition.cpp) uses hand-computed scalar and vector offsets. Six layouts check communicator membership, exact trajectory coverage, individual scattered elements, gathered arrays and session ownership. The eight-rank case also injects worker and group-root failures with idle groups present. Two [executable tests](../../../../tests/pimd/startup.py) check flags, snapshots, logs, rejection and filesystem state. Four local tests cover storage, binding, control and restart. The [group service test](../../../../tests/pimd/group_evaluation.cpp) also runs inside the six layout cases. It checks repeated requests with different group schedules, exact results, independent stream identity, setup rejection and early shutdown. The test values provide no evidence of physical accuracy.
