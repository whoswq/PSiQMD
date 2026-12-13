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

Set `model.species` to a key from the [atom order table](../doc_design/model/smallmol.md). Keep `system.reader` set to `smallmol` for built-in masses. You can also supply an explicit system with `dimension` set to 3 and either `physical_mass` or `isotopes`. Use an isolated molecule without a cell. The solver requires `md`, one Cartesian bead, the classical action and time evolution.

- Use `"position": "reference"` or a flat array in atom order, xyz per atom. Bare coordinates are in bohr. Momentum defaults to zero. Supply `"zero"`, an array of canonical momenta in atomic units or `"thermal"` for Maxwell draws.
- For NVT keep `BAOAB` and the Langevin thermostat. Thermal initialization uses the bath temperature unless `initialization.temperature` is supplied.
- For NVE set `solver.integrator` to `velocity_verlet` and remove `thermostat`. To retain thermal initialization, put `"temperature": "300 K"` in `initialization`. The [MD contract](../doc_design/solvers/md.md) specifies the momentum convention and kinetic energy.

Use positive values for step size, temperature and friction. Bare numbers mean atomic time, thermal energy in hartree and inverse atomic time respectively. Strings such as `"0.1 fs"`, `"300 K"` and `"0.01 fs^-1"` select the indicated units. Supply an unsigned 64-bit `random.seed`. Streams follow global trajectory IDs across group layouts.

## Units and isotopes

To run heavy water, replace the `system` section of the [water example](examples/water-md.json) with the following object. Keep `model.species` set to `#h2o`.

```json
{
    "reader": "smallmol",
    "isotopes": ["2H", "16O", "2H"]
}
```

For an explicit system, use `{"dimension": 3, "isotopes": ["2H", "O", "H"]}` to substitute only the first hydrogen. Specify one label per atom in model order. A bare symbol keeps the historical default mass. A mass number selects the [explicit isotope table](../doc_design/units.md#mass-selection), which can differ slightly even for `H` and `1H`. Symbols accept either case. Use `2H` and `3H` for deuterium and tritium. The reader rejects unknown labels, leading zeros and conflicts with supplied `atom_types`. Do not combine `physical_mass` with `isotopes` or a built-in reader.

| JSON field | Accepted unit symbols |
| --- | --- |
| `solver.dt` | `au`, `fs`, `ps`, `ns` |
| `thermostat.gamma` | `au^-1`, `fs^-1`, `ps^-1` |
| `initialization.temperature`, `thermostat.temperature` | `K` for temperature, or `au`, `eV`, `kJ/mol`, `kcal/mol`, `cm^-1` for thermal energy |
| `system.physical_mass` | `au` (electron masses), `amu` |
| `initialization.position` | `au`, `bohr`, `angstrom`, `Å`, `nm` |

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

For resume, keep the same normalized masses, labels and time parameters. Even a rounding difference can prevent exact equality. Use the original units and values when possible. Use [import](../doc_design/md-files.md#recovery) to change isotopes while keeping a saved geometry.

## Choose output intervals

Set `control.ntraj` and `control.nstep` explicitly. Set `control.initial_sample` to true to sample at step zero. Choose a positive `control.sample_interval` for periodic energy measurements and list each requested estimator once. Available names are `potential_energy`, `kinetic_energy` and `total_energy`.

By default the trajectory file contains the energy samples and their step and time columns. Omit `output.frame_fields` or use `[]` to disable all frames, even if `frame_interval` is present.

Choose any subset of `position`, `momentum` and `gradient`. For example, to save positions and positive gradients every 100 steps while writing a full checkpoint every 1000 steps, use this entry.

```json
"output": {
  "frame_fields": ["position", "gradient"],
  "frame_interval": 100,
  "checkpoint_interval": 1000
}
```

All selected fields share one interval. It defaults to `control.sample_interval` and must be a positive multiple of that positive interval. Duplicate names, unknown fields and non-string entries fail during setup. The [water input](examples/water-md.json) explicitly enables all three fields.

A positive `output.checkpoint_interval` saves the complete state on multiples of that interval, independently of sample and frame selection. The default is zero. There is no extra save at the terminal step.

## Resume or import

To extend the first run to 2 ps, save a copy of the input as `resume.json`, set `control.nstep` to 20000 and replace the entire `initialization` entry with the following entry.

```json
"restart": {"mode": "resume", "file": "water"}
```

Run `./build/psipimd -p resume.json -d water-continued`. Keep the source checkpoint and its matching trajectory file together. For each global ID the reader verifies the checkpoint and copies the valid history through that step. It restores the random stream and endpoint gradient. Keep the same estimators in the same order, the same frame field set and the same effective recording intervals. Only the terminal step, checkpoint interval and MPI layout may change. Use a compatible executable and numerical environment for exact replay.

To start a new segment with the same molecule, replace `initialization` in a fresh copy of the original input with the following entry and select a new seed.

```json
"restart": {"mode": "import", "file": "water", "momentum": true}
```

Import starts at step zero and evaluates the potential again. To draw new momenta instead, omit `restart.momentum` and supply an `initialization` object with only `momentum` and any required `temperature`. Without either selection the new momentum is zero.

A directory selects the checkpoint for each global ID. Import falls back to the matching trajectory file when the checkpoint is absent. Give an explicit trajectory file to select its last valid frame even if a checkpoint exists. For a single trajectory, resume also accepts the checkpoint path. A trajectory must contain a valid `position` frame and, if requested, `momentum`. A full checkpoint works even when frames were disabled. Both [recovery modes](../doc_design/md-files.md#recovery) require version 2. Earlier PSiQMD and opendf files are unsupported.
