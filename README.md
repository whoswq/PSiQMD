# PSiQMD

PSiQMD is a molecular dynamics project developed from PSiNaD. Its [nonadiabatic dynamics module (NAD)](docs/modules/nad/README.md) follows coupled electronic and nuclear motion. The [path integral molecular dynamics module (PIMD)](docs/modules/pimd/README.md) is planned. Its solvers are not yet available in this repository.

## Getting started

The CMake project is named `PSiQMD`. The NAD executables, library names and `PSINAD_*` build options retain their existing names so that current workflows keep working.

Follow the [installation guide](docs/modules/nad/doc_guide/installation.md) for prerequisites. From the repository root, initialize the submodules, build the serial NAD executable and run the supplied FMO input.

```sh
git submodule update --init --recursive
cmake -S . -B build
cmake --build build --target psinad --parallel 4
./build/psinad -p tests/resume_mode/fmo/param_seed.json -d fmo-run
```

The input follows one trajectory for 20 fs and writes electronic population estimates to `fmo-run/FMO_NAFTW1.dat`.

Browse the [documentation index](docs/README.md) for guides, theory, implementation, development, and proposals in both modules. Use the [project map](PSiQMD.md) to find code and tests.

## License

PSiQMD core code is licensed under the [GNU Lesser General Public License, version 3](LICENSE) (`LGPL-3.0-only`). LGPLv3 incorporates the terms of the [GNU General Public License, version 3](COPYING).

Existing file and component notices take precedence. Scripts in [scripts](scripts/) and [scripts_old](scripts_old/) that specify GPL version 3 or later retain those terms. [Third-party libraries](thirdpart/) and the [Doxygen theme](docs/doxygen-awesome-css/LICENSE) retain their own licenses.
