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

Use positive values for step size, temperature and friction. Bare numbers mean atomic time, thermal energy in hartree and inverse atomic time respectively. Strings such as `"0.1 fs"`, `"300 K"` and `"0.01 fs^-1"` select the indicated units. For reproducible fresh streams supply an unsigned 64-bit `random.seed`. Otherwise WORLD rank zero generates one seed, broadcasts it and records it in `psipimd.INFO`. Streams follow global trajectory IDs across group layouts.

## Run a periodic system

From the repository root, run the [NVE input](examples/generalff-nve.json) or [NVT input](examples/generalff-nvt.json) with the same executable.

```sh
./build/psipimd -p docs/modules/pimd/doc_guide/examples/generalff-nve.json -d chain-nve
./build/psipimd -p docs/modules/pimd/doc_guide/examples/generalff-nvt.json -d chain-nvt
```

Both inputs run 100 steps of 0.25 fs in a 20 Å cubic box with an 8 Å cutoff. Both use direct Ewald with `ewald_kmax=14` and `ewald_alpha=0.5263009708598366` in inverse Å to [match the OpenMM reference](../doc_design/model/generalff-openmm.md). Each trajectory has 101 frames including step zero. NVE starts at rest. NVT draws thermal momenta at 300 K. Use `model.type` and `system.reader` set to `generalff` to read the topology, atom order and masses. The coordinates and fixed cell come from the coordinate file. Keep the topology and coordinate files accessible to every rank, including on restart. See [GeneralFF inputs](../doc_design/model/generalff.md#input-files) for file formats, units and electrostatics.

## Units and isotopes

PIMD uses [CODATA 2022](../doc_design/units.md#codata-2022) for all external unit conversions. Trajectories and checkpoints record this choice in the HDF5 attribute `physical_constants`.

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

Every successful trajectory writes a final checkpoint, even when frames are disabled. A positive `output.checkpoint_interval` adds checkpoints at multiples of that interval. The default is zero. Each checkpoint replaces the previous one for the same global ID.

## Start from saved data

To run another 1 ps, copy the [water input](examples/water-md.json) to `restart.json` and replace the entire `initialization` entry with the following entry.

```json
"restart": {"file": "water", "momentum": true, "restore_rng": true}
```

Run `./build/psipimd -p restart.json -d water-next`. The new run starts at step zero, recomputes energy and gradient and takes `control.nstep` new steps. Keep the source directory separate. The new files contain only the new segment. For an uninterrupted stochastic sequence keep the same dynamical parameters and a compatible numerical environment.

- A directory reads each global ID's checkpoint. To use a particular file, set `restart.file` to its path. A trajectory file supplies its last valid frame, which can precede the final step. It must contain position and any requested momentum.
- `restart.momentum` defaults to true. To keep only coordinates, set it to false. Momentum then defaults to zero. To draw new momenta, also supply `"initialization": {"momentum": "thermal"}` with a temperature if there is no bath.
- `restart.restore_rng` defaults to false. With this default, a supplied seed restarts its stream from the beginning. Omit the seed for a newly generated one. Setting the flag to true restores the checkpoint engine for the same global ID and overrides `random.seed`. A trajectory file has no engine state.
- Keep the same Cartesian layout and atom order. You may change masses, integrator, thermostat, recording intervals and MPI layout. Changing masses while retaining momentum changes the kinetic energy.

An older file without `physical_constants` supplies its stored atomic coordinates and momenta unchanged. A periodic cell converted with an older bohr radius can fail the fixed-cell check. For those runs, start from the original topology and coordinate files with the new conversions.

Use [version 3 files](../doc_design/md-files.md#recovery). Remove the old `restart.mode` field. Earlier formats and appending a previous history are unsupported.
