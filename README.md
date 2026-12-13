# PSiQMD

PSiQMD is a molecular dynamics project developed from PSiNaD. Its [nonadiabatic dynamics module (NAD)](docs/modules/nad/README.md) follows coupled electronic and nuclear motion. In the [path integral molecular dynamics module (PIMD)](docs/modules/pimd/README.md), `psipimd` runs [classical MD](docs/modules/pimd/doc_guide/md.md) for six isolated molecules with velocity Verlet or Langevin BAOAB. It supports parallel trajectories, HDF5 output and restart. Ring-polymer propagation remains pending.

## Migrating to PSiQMD

If you have a PSiNaD checkout, configure a fresh build directory. NAD sources and tests now live in [src/nad/](src/nad/) and [tests/nad/](tests/nad/). The six [NAD executables](docs/modules/nad/doc_guide/manual.md#basic-usage) keep their names. Read the [MPI and random stream limits](docs/modules/nad/doc_design/overview.md#mpi-and-trajectory-state) before comparing runs with different process counts.

`psipimd` reads [layout settings](docs/modules/pimd/doc_guide/startup.md#choose-a-layout) from either the opendf `solver_parm` object or the `control`, `solver` and `parallel` sections. Layout probes stop after the snapshot and log. To run dynamics, use a structured input such as the [water example](docs/modules/pimd/doc_guide/examples/water-md.json). The [migration record (Chinese)](docs/shared/doc_proposals/psiqmd-pimd-migration-zh.md) maps opendf source files to current implementations and lists the acceptance results and remaining work.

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
