# Targeted NAD validation

Choose the case that exercises the changed behavior. Run from the repository root with the [build prerequisites](../../doc_guide/installation.md), initialized submodules, Python 3 and the MPI environment used to build the executables. Use a separate build directory when changing compilers or dependencies.

## Kernel and MPI checks

The [unit tests](../../../../../tests/unittest/CMakeLists.txt) use Catch2 case names. Reconfigure after adding source or test files. Rebuild the executables that exercise the change and verify that the CTest filter selects the intended cases.

```sh
cmake -S . -B build -DBUILD_TESTS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 4 --target test_Kernel test_Param test_phys
cases='^(Kernel Child Management|Param Construction|dimensions template class operations)$'
ctest --test-dir build -N -R "$cases"
ctest --test-dir build --no-tests=error --output-on-failure -R "$cases"
```

These three cases cover child management, parameter construction and dimension operations. For parallel work, the [MPI test](../../../../../tests/CMakeLists.txt) also needs the serial and MPI executables and a configured launcher.

```sh
cmake --build build --parallel 4 --target psinad psisamp psinad_mpi psisamp_mpi
ctest --test-dir build -N -R '^mpi_trajectories$'
ctest --test-dir build --no-tests=error --output-on-failure -R '^mpi_trajectories$'
```

Expect one [trajectory comparison](../../../../../tests/mpi_trajectories.py). It compares seeded initialization and records across serial and two-rank runs, including an uneven split, an idle rank and replay using a generated seed. It also checks refusal to reuse an output directory. Report a missing test or launcher as untested.

## FMO restart

The [FMO script](../../../../../tests/resume_mode/fmo/run.sh) clears its own `runs/` directory. Copy the fixtures and scripts to a fresh directory to preserve any existing runs. Set the binary directory explicitly.

```sh
cmake --build build --parallel 4 --target psinad psidyn
case_dir=tests/resume_mode/fmo
work=$(mktemp -d) &&
    cp "$case_dir"/*.json "$case_dir/run.sh" "$case_dir/check_record_prefix.py" "$work/" &&
    PSINAD_BIN_DIR="$PWD/build" bash "$work/run.sh"
```

The [comparison](../../../../../tests/resume_mode/fmo/check_record_prefix.py) should report three original rows and five resumed rows. It checks the original prefix and the complete resumed population table against the uninterrupted trajectory. Inspect `bad_dt.log` and `bad_record.log` in the copied `runs/` directory. The negative cases should fail because the time grid differs and the requested record key is absent. Despite its name, [param_bad_record_shape.json](../../../../../tests/resume_mode/fmo/param_bad_record_shape.json) changes the key. This case leaves a shape-only mismatch untested.

## New physics

Follow the [independent checks](../../../../shared/scientific-computing.md#independent-checks) for the changed operation. For example, fix one nuclear coordinate, set the input momentum to 3 and the gradient to 2 in atomic units, and take a half step with a full time step of 0.1. The expected momentum is `3 - 2 × 0.5 × 0.1 = 2.9`. In the [ordinary momentum update](../../../../../src/kernels/src/Kernel_Update_p.cpp), check the unfrozen branch with smoothing disabled. The code subtracts the stored `f`, so supplying a force with the opposite sign would give 3.1.

For electronic propagation compare a constant two-state Hamiltonian with an independent matrix exponential in the same basis. For a new force check both [initial sampling](../../../../../src/solvers/src/Sampling_Kernel.cpp) and [propagation](../../../../../src/solvers/src/NAD_Kernel.cpp), including any refresh after a state change. The FMO and MPI comparisons alone cannot validate the new equation.

## Kernel timing

For a short timing run, set `solver.timing` to `true` in a copy of the input. [Kernel execution](../../../../../src/core/src/Kernel.cpp) times a node together with its enabled children. Adding parent and child times double counts that work. Follow the [performance comparison rules](../../../../shared/scientific-computing.md#performance-comparisons) and distinguish build time from run time in the [measurement record](../../../../README.md#working-records).
