# Start psipimd and inspect a parallel layout

Use `psipimd` to check an input and see which MPI ranks would own each trajectory and bead. A layout probe writes an input snapshot and a startup log, releases MPI resources and exits. For a calculation with forces, HDF5 output and restart, follow the [classical MD guide](md.md) or [PIMD guide](pimd.md).

## Build and install

Use CMake 3.22 or newer for the bundled glog, C, C++17 and Fortran compilers, the HDF5 C library (serial suffices), Python 3 and an MPI installation with its matching launcher. Run these commands from the repository root. The `pimd` install component installs the executable and the bundled JSON and HighFive licenses. Set `-DHDF5_ROOT=/prefix` if CMake cannot find the HDF5 installation. Building the `psipimd` target suffices.

To enable MBX, PACE, Python callbacks, PyOpenMM or QM, add the [external potential options](external.md#build-and-check) at configuration time. Each option defaults to `OFF`.

For frequent checkpoints or many short trajectories, see the [HDF5 version note](../doc_design/md-files.md). Serial HDF5 1.14.4-3 kept memory stable in the repeated file tests.

```sh
git submodule update --init --recursive
cmake -S . -B build -DBUILD_TESTS=ON
cmake --build build --target psipimd --parallel 4
cmake --install build --prefix "$PWD/build/stage" --component pimd
exe="$PWD/build/stage/bin/psipimd"
"$exe" --version
"$exe" --help
```

The build-tree executable is `build/psipimd`. To configure a separate PIMD-only tree, add `-DPSINAD_BUILD_CXX_BACKENDS=OFF -DPSINAD_BUILD_SHARED_LIB=OFF` with the default static NAD library option left off. The PIMD executable requires the `thirdpart/gflags` and `thirdpart/glog` submodules. The solver uses the bundled `thirdpart/Eigen` headers. The full test suite also needs NumPy and h5py. The JSON header and license are in the repository. Set `-DPSIPIMD_BUILD=OFF` to omit PIMD from an NAD build.

[GeneralFF](../doc_design/model/generalff.md) and [flexible water](builtins.md#supply-water-data) include direct Ewald in every PIMD build. To enable compressed PME, install the double-precision FFTW library and headers and use an OpenMP-capable C++ compiler. Add `-DPSIPIMD_ENABLE_HELPME=ON` to the CMake configure command. This build also installs the helPME license. Select `"electrostatics_backend": "pme"` under `model` to use it. The [constant-pressure example](md.md#run-at-constant-pressure) uses direct Ewald and runs in either build. For tilted cells both backends use the current lattice with fixed reciprocal settings. Check [mesh convergence](../doc_design/model/generalff.md#verification) before using this backend for quantitative comparisons.

## Try an input

Keep the absolute path in `exe` and use the launcher recorded by CMake. If the launcher is missing, configure with a matching MPI installation before running the multi-process examples. The default input is `param.json` and the default output directory is `default`. Relative paths resolve from the working directory.

```sh
launcher=$(sed -n 's/^MPIEXEC_EXECUTABLE:FILEPATH=//p' build/CMakeCache.txt)
work=$(mktemp -d) && cd "$work" || exit 1
printf '{}\n' > param.json
"$exe"
cat default/psipimd.INFO
test -x "$launcher" || exit 1
"$launcher" -n 4 "$exe" -d calc -verbose
```

The empty object requests one trajectory with one bead. The first run selects `no_para`. The second selects `calc_para`, with bead interval `[0, 1)` on rank 0 and `[1, 1)` on the other three ranks.

For two concurrent trajectory groups, allocate two ranks per trajectory and request three trajectories.

```sh
printf '%s\n' '{"solver_parm":{"ntraj":3,"nbead":7,"ranks_per_trajectory":2}}' > hybrid.json
"$launcher" -n 4 "$exe" -p hybrid.json -d hybrid -para_flag=hybrid_para -verbose -timing
cmp hybrid.json hybrid/input.json
cat hybrid/psipimd.INFO
```

Expect two batches. Ranks 0 and 1 own trajectory 0 in the first batch and trajectory 2 in the second. Ranks 2 and 3 own trajectory 1 and then wait for the other group. Each pair splits the beads into `[0, 4)` and `[4, 7)`. The first rank of each pair is its leader. The log reports planned counts. No batch runs during startup.

## Check an opendf input

For dynamics, first [convert the model and solver fields](builtins.md#convert-an-opendf-input). For a layout check, use `-p` to select the original JSON file. Only the layout counts below are interpreted. Check the effective mode in the log, especially when omitting `-para_flag` on multiple ranks. The snapshot retains model and solver fields even if their values would be invalid for a calculation. It contains no trajectory state.

## Choose a layout

The input must be a JSON object. Keys must be unique within each object, including nested fields that startup ignores. Numbers that overflow the JSON reader, such as `1e400`, fail before layout selection. Use one of the following layouts. Combining `solver_parm` with a structured count is an error.

| Count | Legacy input | Structured input |
| --- | --- | --- |
| Trajectories | `solver_parm.ntraj` | `control.ntraj` |
| Beads per trajectory | `solver_parm.nbead` | `solver.nbead` |
| Ranks per trajectory | `solver_parm.ranks_per_trajectory` | `parallel.ranks_per_trajectory` |

For example, the following structured input gives the same layout as the four-rank hybrid example above.

```json
{"control":{"ntraj":3},"solver":{"nbead":7},"parallel":{"ranks_per_trajectory":2}}
```

Layout probes read only these counts. A structured calculation with `solver.method` goes through [full input validation](../doc_design/runtime.md#input-and-output). Incomplete model or initialization sections in structured input cause an error. Both `ntraj` and `nbead` default to 1. All three counts must be positive integers in the MPI `int` range. Use `2` for a count of two. Both `2.0` and `2e0` fail this check. Each group needs a trajectory in the first batch, so `ntraj` must be at least the group count. Fewer beads than ranks within a group are allowed.

| Mode selected by `-para_flag` | Ranks per trajectory | Number of groups for W ranks |
| --- | --- | --- |
| `no_para` | 1 | 1, requires W = 1 |
| `traj_para` | 1 | W |
| `calc_para` | W | 1 |
| `hybrid_para` | R, given by `ranks_per_trajectory` | W / R, requires R to divide W |

Supply `ranks_per_trajectory` only in hybrid mode. The program chooses the single-process or multi-process default only when `-para_flag` is absent. An explicit `no_para` with several ranks is an error.

## Retry a numerical failure

For MD or closed-path PIMD, merge these fields into the existing `control` object to enable automatic recovery.

```json
{
  "auto_recovery": true,
  "context_sstep": 1000,
  "max_context_history": 5,
  "max_restart_count": 10
}
```

Recovery defaults to off. The three positive integers above show their defaults. The leader saves the initial state and a snapshot every `context_sstep` complete steps. Periodic disk checkpoints also establish recovery points. The leader retains up to `max_context_history` in memory and retries from the newest one. Setting this limit to one minimizes memory. The tenth numerical failure in one trajectory stops the run with the settings above, even if successful steps separated the failures.

For example, a failure at step 121670 with the latest snapshot at 121000 resumes at 121001. Samples and frames after 121000 are invalidated and rewritten. Read only the first `valid_sample_count` and `valid_frame_count` rows. The trajectory attribute `recovery_count` records the number of rollbacks. Standard error reports the trajectory, failure step, reason, count and restored step.

Recovery retains the random draws consumed by the failed attempt. A deterministic run can fail again at the same step. Retrying can bias statistics by selecting paths that survive. Check the recovery log and time-step convergence before using the results. The program never changes the integrator, time step or bath settings. Initialization, file errors, unclassified backend errors and process loss still stop the run. To start another process from a disk checkpoint use `restart.file`. See the [recovery contract](../doc_design/contracts-zh.md).

## Read the output

- `-p` selects the input file. `input.json` preserves the original bytes, including any model, solver and nested fields. The effective defaults appear in the log.
- `-d` selects the output directory. An existing directory requires `-w`. A calculation requires an empty destination even with `-w`. For probes, reuse updates the snapshot and points `psipimd.INFO` to a new timestamped log ending in `.<pid>.log`. Keep separate directories for independent runs.
- `-verbose` adds each WORLD rank, group, group-local rank, leader status and half-open bead interval. `-timing` reports elapsed startup time on rank zero in seconds.
- `--version` and `--help` need no input. Configure scientific output, restart and seed in JSON. The flags `-s`, `-r` and `-read_seed` are unavailable.

For a probe, check for a zero exit status and `Runtime initialization completed.` in the current log. On failure, read the diagnostic for the stage, rank and offending field or path. An output error can leave files behind. Use a fresh directory after correcting the cause. See the [runtime contract](../doc_design/runtime.md) for synchronization and tests.
