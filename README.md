# PSiQMD

PSiQMD is a molecular dynamics project organized into two scientific modules. **Nonadiabatic dynamics (NAD)** follows coupled electronic and nuclear motion. **Path integral molecular dynamics (PIMD)** covers path-integral and classical molecular dynamics and ensemble sampling.

## Getting started

Follow the [NAD installation guide](docs/modules/nad/doc_guide/installation.md) to build the serial executable. From the repository root, run the supplied FMO input:

```sh
./build/psinad -p tests/resume_mode/fmo/param_seed.json -d fmo-run
```

The input follows one trajectory for 20 fs and writes electronic population estimates to `fmo-run/FMO_NAFTW1.dat`.

Browse the [documentation index](docs/README.md) for guides, theory, implementation, development, and proposals in both modules. Use the [project map](PSiQMD.md) to find code and tests.
