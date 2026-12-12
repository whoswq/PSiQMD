# Targeted NAD validation

Choose the case that exercises the changed behavior. Run from the repository root with the [build prerequisites](../../doc_guide/installation.md), initialized submodules, Python 3 and the MPI environment used to build the executables. Use a separate build directory when changing compilers or dependencies.

## Kernel and MPI checks

The [unit tests](../../../../../tests/nad/unittest/CMakeLists.txt) use Catch2 case names. Reconfigure after adding source or test files. Rebuild the executables that exercise the change and verify that the CTest filter selects the intended cases.

```sh
cmake -S . -B build -DBUILD_TESTS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 4 --target test_Kernel test_Param test_phys
cases='^(Kernel Child Management|Param Construction|dimensions template class operations)$'
ctest --test-dir build -N -R "$cases"
ctest --test-dir build --no-tests=error --output-on-failure -R "$cases"
```

These three cases cover child management, parameter construction and dimension operations. For a two-rank MPI smoke check, use the launcher recorded by CMake for this build. Start with two empty output directories. The [restored NAD entry points](../../doc_design/overview.md#mpi-and-trajectory-state) create directories before MPI initialization, so simultaneous creation can fail even with `-w`.

```sh
cmake --build build --parallel 4 --target psinad_mpi psisamp_mpi
bin="$PWD/build"
launcher=$(sed -n 's/^MPIEXEC_EXECUTABLE:FILEPATH=//p' build/CMakeCache.txt)
test -x "$launcher" || exit 1
work=$(mktemp -d) || exit 1
python3 - "$work/param.json" <<'PY'
import json
from pathlib import Path
import sys

data = json.loads(Path("tests/nad/resume_mode/fmo/param_seed.json").read_text())
data["model"].update(Nb=2, N=14, tend="0.2 fs")
data["solver"].update(M=3, sstep=1, dump_only_init=True)
Path(sys.argv[1]).write_text(json.dumps(data))
PY
(
    cd "$work" && mkdir dynamics sampling || exit 1
    timeout 30s "$launcher" -n 2 "$bin/psinad_mpi" -d dynamics -w &&
    timeout 30s "$launcher" -n 2 "$bin/psisamp_mpi" -d sampling -w &&
    test -s dynamics/FMO_NAFTW1.dat && test -f sampling/samp2.ds
)
```

Check both exit codes and the output paths. A timeout is a failure. The file checks exercise startup, an uneven split and output creation only. The previous `mpi_trajectories` test exercised a different seed and reduction policy and has been removed with that implementation.

## FMO restart

The [FMO script](../../../../../tests/nad/resume_mode/fmo/run.sh) clears its own `runs/` directory. Copy the fixtures and scripts to a fresh directory to preserve any existing runs. Set the binary directory explicitly.

```sh
cmake --build build --parallel 4 --target psinad psidyn
case_dir=tests/nad/resume_mode/fmo
work=$(mktemp -d) &&
    cp "$case_dir"/*.json "$case_dir/run.sh" "$case_dir/check_record_prefix.py" "$work/" &&
    PSINAD_BIN_DIR="$PWD/build" bash "$work/run.sh"
```

The [comparison](../../../../../tests/nad/resume_mode/fmo/check_record_prefix.py) should report three original rows and five resumed rows. It checks the original prefix and the complete resumed population table against the uninterrupted trajectory. Inspect `bad_dt.log` and `bad_record.log` in the copied `runs/` directory. The negative cases should fail because the time grid differs and the requested record key is absent. Despite its name, [param_bad_record_shape.json](../../../../../tests/nad/resume_mode/fmo/param_bad_record_shape.json) changes the key. This case leaves a shape-only mismatch untested.

## New physics

Follow the [independent checks](../../../../shared/scientific-computing.md#independent-checks) for the changed operation. For example, fix one nuclear coordinate, set the input momentum to 3 and the gradient to 2 in atomic units, and take a half step with a full time step of 0.1. The expected momentum is `3 - 2 × 0.5 × 0.1 = 2.9`. In the [ordinary momentum update](../../../../../src/nad/kernels/src/Kernel_Update_p.cpp), check the unfrozen branch with smoothing disabled. The code subtracts the stored `f`, so supplying a force with the opposite sign would give 3.1.

For electronic propagation compare a constant two-state Hamiltonian with an independent matrix exponential in the same basis. For a new force check both [initial sampling](../../../../../src/nad/solvers/src/Sampling_Kernel.cpp) and [propagation](../../../../../src/nad/solvers/src/NAD_Kernel.cpp), including any refresh after a state change. The FMO and MPI comparisons alone cannot validate the new equation.

## Kernel timing

For a short timing run, set `solver.timing` to `true` in a copy of the input. [Kernel execution](../../../../../src/nad/core/src/Kernel.cpp) times a node together with its enabled children. Adding parent and child times double counts that work. Follow the [performance comparison rules](../../../../shared/scientific-computing.md#performance-comparisons) and distinguish build time from run time in the [measurement record](../../../../README.md#working-records).
