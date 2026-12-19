# Run classical molecular dynamics

[Build psipimd](startup.md#build-and-install) and run the [water input](examples/water-md.json) from the repository root. Use a fresh output directory for each calculation. An existing directory requires `-w` and must be empty.

```sh
input=docs/modules/pimd/doc_guide/examples/water-md.json
./build/psipimd -p "$input" -d water
mpiexec -n 4 ./build/psipimd -p "$input" -d water-mpi -para_flag=traj_para
```

Use the MPI launcher for this build. Each command evolves four independent trajectories for 1 ps with a 0.1 fs step. The first runs them sequentially. The second assigns one trajectory to each rank. The other [parallel layouts](startup.md#choose-a-layout) also work. Only the first rank in each group has a bead to evaluate in classical MD.

Check the exit status and look for `Classical MD completed.` in `psipimd.INFO`. Each group leader writes serial HDF5 files using the global trajectory number. For trajectory 0, expect 1001 energy samples and 101 frames in `trajectory_000000.h5`, including step zero. The latest checkpoint in `checkpoint_000000.h5` covers step 10000. Read only the rows indicated by the [valid counts](../doc_design/md-files.md#record-layout). The input snapshot contains no dynamical state.

## Choose the molecule and ensemble

Set `model.species` to a key from the [atom order table](../doc_design/model/smallmol.md). Keep `system.reader` set to `smallmol` for built-in masses. You can also supply an explicit system with `dimension` set to 3 and one [mass source](#units-and-isotopes). Use an isolated molecule without a cell. The solver requires `md`, one Cartesian bead, the classical action and time evolution.

- Use `"position": "reference"` or a flat array in atom order, xyz per atom. Bare coordinates are in bohr. Momentum defaults to zero. Supply `"zero"`, an array of canonical momenta in atomic units or `"thermal"` for Maxwell draws.
- For NVT use `"integrator": "BAOAB"` or `"integrator": "OBABO"` in `solver`. Both require a Langevin thermostat every step. BAOAB applies one full bath at the midpoint. OBABO applies two independent half baths at the ends. Supply the full `dt` and the physical `gamma` for either choice. Thermal initialization uses the bath temperature unless `initialization.temperature` is supplied.
- For NVE set `solver.integrator` to `velocity_verlet` and remove `thermostat`. To retain thermal initialization, put `"temperature": "300 K"` in `initialization`. The [MD contract](../doc_design/solvers/md.md) specifies the momentum convention and kinetic energy.

Use positive values for step size, temperature and friction. Bare numbers mean atomic time, thermal energy in hartree and inverse atomic time respectively. Strings such as `"0.1 fs"`, `"300 K"` and `"0.01 fs^-1"` select the indicated units. For reproducible fresh streams supply an unsigned 64-bit `random.seed`. Otherwise WORLD rank zero generates one seed, broadcasts it and records it in `psipimd.INFO`. Streams follow global trajectory IDs across group layouts.

## Run a periodic system

For LJ, SG, liquid Ne and flexible water see the [built-in examples and opendf field mapping](builtins.md).

From the repository root, run the [NVE input](examples/generalff-nve.json) or [NVT input](examples/generalff-nvt.json) with the same executable.

```sh
./build/psipimd -p docs/modules/pimd/doc_guide/examples/generalff-nve.json -d chain-nve
./build/psipimd -p docs/modules/pimd/doc_guide/examples/generalff-nvt.json -d chain-nvt
```

Both inputs run 100 steps of 0.25 fs in a 20 Å cubic box with an 8 Å cutoff. Both use direct Ewald with `ewald_kmax=14` and `ewald_alpha=0.5263009708598366` in inverse Å to [match the OpenMM reference](../doc_design/model/generalff-openmm.md). Each trajectory has 101 frames including step zero. NVE starts at rest. NVT draws thermal momenta at 300 K. Use `model.type` and `system.reader` set to `generalff` to read the topology, atom order and masses. The coordinates and fixed cell come from the coordinate file. Keep the topology and coordinate files accessible to every rank, including on restart. See [GeneralFF inputs](../doc_design/model/generalff.md#input-files) for file formats, units and electrostatics.

## Run at constant pressure

Use the [GeneralFF NPT input](examples/generalff-npt.json) with either build. The example uses the same 40-atom periodic system, direct Ewald and the dispersion correction. Its 100 steps of 0.25 fs illustrate how the cell evolves. These 25 fs are too short to estimate an equilibrium density.

```sh
./build/psipimd -p docs/modules/pimd/doc_guide/examples/generalff-npt.json -d chain-npt
```

The example starts at 300 K with a 1 bar external load. It selects `U_Middle`, `Upper`, `MTK` and `Ek`. The mass and frictions illustrate the syntax. Assess relaxation, time-step error and cutoff safety for your own system before a production run.

| Setting | Meaning |
| --- | --- |
| `barostat.type` | Use `isotropic` to preserve the starting shape, including a tilted cell. Use `flexible` to change the shape. |
| `barostat.constraint` | For `flexible` only. Choose `Diag` for three independent lengths or `Upper` (default) for lengths and tilts. Supply a diagonal or upper triangular starting cell with positive diagonal as appropriate. |
| `barostat.measure` | For `Upper` only. `MTK` (default) and `QR` select [different shape distributions](../doc_develop/theory/classical-npt.md#rotation-and-the-qr-weight). `QR` changes the piston drive only. |
| `barostat.pin_type` | `Ek` (default) uses the instantaneous kinetic flux. `kT` uses the thermal flux and omits direct particle momentum rescaling. |
| `barostat.pressure`, `barostat.mass` | Supply a finite pressure and a positive scalar piston mass in atomic units of $m_e a_0^2$. A negative or zero load requires a system with a well-defined equilibrium under that load. |
| `thermostat` | Set `type` to `langevin` and provide `temperature` and `gamma`. |
| `barostat.thermostat` | Set `type` to `langevin` and provide its own `gamma`. Both baths use the particle temperature. Each bath accepts a positive integer `interval`, default 1, in NPT. |

Omitting `solver.integrator` in NPT selects `OACDB`. The other choices are `OABCD`, `OCDAB`, `ODABC`, `OADBC`, `OABDC`, `U_Middle`, `GROMACS_vv` and `GROMACS_vv_avek`. `U_BCOCB` is an alias for `U_Middle`. See the [operation table](../doc_design/solvers/npt.md#complete-steps) for the force counts and the [finite-step checks](../doc_proposals/solvers/flexible-sampling.md) before comparing pressure or cell-shape fluctuations. Repeat a run with smaller time steps at the same physical duration to check for sampling bias.

The model supplies the initial cell by default. To change it for NPT, give `initialization.cell` as nine row-major entries in bohr, with the lattice vectors in columns. Positions remain Cartesian and must already correspond to this cell. A fresh fixed-cell run requires the reference cell. For GeneralFF keep the shortest nonzero lattice vector strictly longer than twice `model.r_cutoff` throughout the run. For other fluids follow the [model-specific cutoff rules](builtins.md#convert-an-opendf-input). The solver stops on a violation, including a final cell update after the last force evaluation.

Check the published rows with h5py and NumPy.

```python
import h5py
import numpy as np

with h5py.File("chain-npt/trajectory_000000.h5", "r") as data:
    n = int(data.attrs["valid_sample_count"])
    assert data.attrs["format_version"] == 4 and n == 101
    h = data["cell"][:n].reshape(n, 3, 3)
    volume = data["volume"][:n]
    np.testing.assert_allclose(np.linalg.det(h), volume, rtol=1e-12)
    assert np.all(np.tril(h, -1) == 0)
    print(volume[0], volume[-1], data["pressure"][n - 1])
```

With the supplied seed the volume changes from about 53986.68 to 53991.43 bohr³. The instantaneous pressure is in hartree/bohr³ and can differ substantially from 1 bar. A new piston starts at rest. The first pressure uses the initial force and momenta. Later samples use the last piston kick. Depending on the integrator, the kinetic energy, potential and pressure can refer to different stages. Use the [stage fields](../doc_design/md-files.md#variable-cell-records) to interpret them.

## Units and isotopes

PIMD uses [CODATA 2022](../doc_design/units.md#codata-2022) for all external unit conversions. Trajectories and checkpoints record this choice in the HDF5 attribute `physical_constants`.

To run heavy water, replace the `system` section of the [water example](examples/water-md.json) with the following object. Keep `model.species` set to `#h2o`.

```json
{
    "reader": "smallmol",
    "isotopes": ["2H", "16O", "2H"]
}
```

For larger systems, put the labels in a text file. For example, replace `system` in the [two-water PIMD input](examples/qspcfw-pimd-npt.json) with this object to give the first molecule two deuterium atoms.

```json
{
    "reader": "water_spcfw",
    "isotope_file": "docs/modules/pimd/doc_guide/examples/fluids/isotopes.txt"
}
```

The [label file](examples/fluids/isotopes.txt) follows the [XYZ](examples/fluids/water.xyz) order. Here each molecule uses O, H, H. The isolated `smallmol` example above uses H, O, H.

```text
# One label per real atom in water.xyz order
16O 2H 2H
16O 1H 1H
```

Separate labels with whitespace. Blank lines and text from `#` to the end of a line are ignored. Supply one label per real atom in input order, once for the whole system regardless of bead count. Omit counts, virtual sites and numeric mass columns. Relative paths start in the working directory. Every MPI rank must see the same file during setup.

With `system.reader`, omit both isotope fields to keep the model's original masses, or set one of `isotopes` and `isotope_file`. An explicit system requires `dimension` and exactly one of `physical_mass`, `isotopes` and `isotope_file`. For example, `{"dimension": 3, "isotopes": ["2H", "O", "H"]}` replaces the first hydrogen of the isolated molecule. Supply any bonds required by the model.

Symbols accept either case. A bare symbol selects the historical non-averaged mass, which can differ from the reader's mass. A mass number selects the [explicit isotope table](../doc_design/units.md#mass-selection), which can differ slightly even for `H` and `1H`. Use `2H` and `3H` for deuterium and tritium. Unknown labels, leading zeros, incorrect counts and element mismatches fail during setup.

| JSON field | Accepted unit symbols |
| --- | --- |
| `solver.dt` | `au`, `fs`, `ps`, `ns` |
| `thermostat.gamma`, `barostat.thermostat.gamma` | `au^-1`, `fs^-1`, `ps^-1` |
| `initialization.temperature`, `thermostat.temperature` | `K` for temperature, or `au`, `eV`, `kJ/mol`, `kcal/mol`, `cm^-1` for thermal energy |
| `barostat.pressure` | `au`, `Pa`, `bar`, `atm`, `GPa` |
| `model.density` | `au`, `kg/m^3`, `g/cm^3` |
| `model.epsilon` | `au`, `hartree`, `eV`, `kJ/mol`, `kcal/mol`, `cm^-1` |
| `model.mass`, `system.physical_mass` | `au` (electron masses), `amu` |
| `initialization.position`, pair model lengths and cells, `model.box_length` | `au`, `bohr`, `angstrom`, `Å`, `nm` |

Unit symbols are case sensitive. Use one unit for the whole array. For example, these fields specify water with explicit masses and coordinates. Repeat each mass for x, y and z. Momentum and cell arrays retain their atomic units.

```json
{
    "system": {
        "dimension": 3,
        "physical_mass": {
            "unit": "amu",
            "values": [1.00782503207, 1.00782503207, 1.00782503207,
                       15.99491461956, 15.99491461956, 15.99491461956,
                       1.00782503207, 1.00782503207, 1.00782503207]
        }
    },
    "initialization": {
        "position": {
            "unit": "angstrom",
            "values": [0.9572, 0, 0, 0, 0, 0, -0.239987, 0.927297, 0]
        },
        "momentum": "thermal"
    }
}
```

## Choose output intervals

Set `control.ntraj` and `control.nstep` explicitly. Set `control.initial_sample` to true to sample at step zero. Choose a positive `control.sample_interval` for periodic energy measurements and list each requested estimator once. For energy samples choose among `potential_energy`, `kinetic_energy` and `total_energy`. In NPT, omitting `estimators` selects all three energies. NPT always adds the cell, volume, pressure, piston, virial and stage records on the same grid.

Each sample has a step and a time. Omit `output.frame_fields` or use `[]` to disable all frames, even if `frame_interval` is present.

Choose any subset of `position`, `momentum` and `gradient`. For example, to save positions and positive gradients every 100 steps while writing a full checkpoint every 1000 steps, use this entry.

```json
"output": {
  "frame_fields": ["position", "gradient"],
  "frame_interval": 100,
  "checkpoint_interval": 1000
}
```

All selected fields share one interval. It defaults to `control.sample_interval` and must be a positive multiple of that positive interval. Duplicate names, unknown fields and non-string entries fail during setup. The [water input](examples/water-md.json) explicitly enables all three fields.

Set `control.check_interval` to a positive number of full steps to check the complete state periodically. Zero disables these periodic checks. The solver still checks before each sample and checkpoint. By default, a transient nonfinite result can disappear before the next check, even within a step with two force calls. [Automatic recovery](startup.md#retry-a-numerical-failure) checks every force request and allows bounded retries on numerical failures. Invalid model settings and MPI partition failures stop the run immediately. See the [validation limits](../doc_design/solvers/md.md#validation-and-storage).

Every successful trajectory writes a final checkpoint, even when frames are disabled. A positive `output.checkpoint_interval` adds checkpoints at multiples of that interval. The default is zero. Each checkpoint replaces the previous one for the same global ID.

## Start from saved data

To run another 1 ps from the [water example](examples/water-md.json), copy the input to `restart.json` and replace `initialization` with

```json
"restart": {"file": "water", "restore_rng": true}
```

Run `./build/psipimd -p restart.json -d water-next`. Each trajectory starts at step zero with the saved positions and momenta. The new input sets the force field, masses, integrator and number of steps.

- A directory selects one checkpoint per trajectory ID. A single checkpoint supplies the same state to every trajectory, including the same stream if restored. A trajectory file supplies the last valid frame with both positions and momenta. This frame can precede the final step.
- `restore_rng` defaults to false. Set `random.seed` for a reproducible new stream or omit it for a generated seed. Use `true` to read the checkpoint stream. Trajectory frames have no random stream.
- Periodic runs use the imported cell. NPT uses its determinant as the volume. It reads piston momentum from version 4 files when available. Otherwise the piston starts at rest. NVE and NVT keep the cell fixed.

Each run recomputes the force and, in NPT, the initial pressure. Both baths start their intervals at zero. Restoring the stream alone need not reproduce uninterrupted NPT dynamics. See the [file contract](../doc_design/md-files.md#recovery).
