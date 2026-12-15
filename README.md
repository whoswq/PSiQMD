# PSiQMD

PSiQMD is a molecular dynamics project developed from PSiNaD. Its [nonadiabatic dynamics module (NAD)](docs/modules/nad/README.md) follows coupled electronic and nuclear motion.

In the [path integral molecular dynamics module (PIMD)](docs/modules/pimd/README.md), `psipimd` runs [classical NVE and NVT](docs/modules/pimd/doc_guide/md.md) for six isolated molecules, [built-in fluids and analytic potentials](docs/modules/pimd/doc_guide/builtins.md) and [GeneralFF systems](docs/modules/pimd/doc_design/model/generalff.md). Three-dimensional periodic fluids and GeneralFF also support [classical NPT](docs/modules/pimd/doc_guide/md.md#run-at-constant-pressure) with an isotropic or flexible cell. For quantum sampling, use [closed-path NVT or NPT](docs/modules/pimd/doc_guide/pimd.md) with parallel bead evaluation and optional PPI estimators. The [umbrella sampling guide](docs/modules/pimd/doc_guide/umbrella.md) follows a nine-window NH₃ calculation through MBAR and WHAM to a free energy profile. The executable supports parallel trajectories, HDF5 output and [restart from saved data](docs/modules/pimd/doc_guide/md.md#start-from-saved-data). See the [opendf migration status (Chinese)](docs/modules/pimd/doc_design/migration-zh.md) for supported inputs, library interfaces and remaining work.

## Executables and input

The six [NAD executables](docs/modules/nad/doc_guide/manual.md#basic-usage) share the [NAD source tree](src/nad/). Read the [MPI and random stream limits](docs/modules/nad/doc_design/overview.md#mpi-and-trajectory-state) before comparing runs with different process counts.

`psipimd` accepts [layout counts](docs/modules/pimd/doc_guide/startup.md#choose-a-layout) in the opendf `solver_parm` object or in the `control`, `solver` and `parallel` sections. A layout probe writes a snapshot and log. To run a calculation, [convert legacy fields](docs/modules/pimd/doc_guide/builtins.md#convert-an-opendf-input) to structured input. For dynamics, start with the [water example](docs/modules/pimd/doc_guide/examples/water-md.json) or the [GeneralFF NPT example](docs/modules/pimd/doc_guide/examples/generalff-npt.json). [MD output](docs/modules/pimd/doc_guide/md.md#choose-output-intervals) includes the selected energies and, for NPT, the cell and pressure records. Select trajectory fields explicitly with `output.frame_fields`.

## Getting started

The CMake project is named `PSiQMD`. The NAD executables, library names and `PSINAD_*` build options retain their existing names so that current workflows keep working.

Follow the [installation guide](docs/modules/nad/doc_guide/installation.md) for prerequisites. The default build also needs Fortran and the HDF5 C library for PIMD. For NAD alone add `-DPSIPIMD_BUILD=OFF`. From the repository root, initialize the submodules, build the serial NAD executable and run the supplied FMO input.

```sh
git submodule update --init --recursive
cmake -S . -B build
cmake --build build --target psinad --parallel 4
./build/psinad -p tests/nad/resume_mode/fmo/param_seed.json -d fmo-run
```

The input follows one trajectory for 20 fs and writes electronic population estimates to `fmo-run/FMO_NAFTW1.dat`.

To check the PIMD runtime independently, build `psipimd` in the configured tree and start it with an empty JSON object.

```sh
cmake --build build --target psipimd --parallel 4
printf '{}\n' > build/pimd-example.json
./build/psipimd -p build/pimd-example.json -d pimd-run -verbose
```

Read `pimd-run/psipimd.INFO` for the planned layout. The [PIMD startup guide](docs/modules/pimd/doc_guide/startup.md) covers installation, multi-process runs and error handling.

Browse the [documentation index](docs/README.md) for guides, theory, implementation, development, and proposals in both modules. Use the [project map](PSiQMD.md) to find code and tests.

## License

PSiQMD is licensed under the [GNU General Public License, version 3 only](LICENSE) (`GPL-3.0-only`).

Existing file and component notices take precedence. Scripts in [scripts](scripts/) and [scripts_old](scripts_old/) that specify GPL version 3 or later retain those terms. [Third-party libraries](thirdpart/) and the [Doxygen theme](docs/doxygen-awesome-css/LICENSE) retain their own licenses.
