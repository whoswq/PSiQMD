# Classical trajectory files

Each group leader writes one trajectory and one independent checkpoint per global ID. MD and PIMD share [file names, format versions and unit labels](../../../../src/pimd/solver/io/TrajectoryFileFormat.h). Both classical files use the [MD header](../../../../src/pimd/solver/md/io/MdIO.cpp) with attributes `format_version`, `kind`, `trajectory_id`, `units`, `physical_constants` and `definition`. The JSON definition records effective masses and atom order, model parameters, integrator, optional thermostat, schedule, estimators, frame selection and random stream provenance. Scientific values use atomic units. The original spelling of units and [isotope labels](units.md#mass-selection) stays in the input snapshot.

Ordinary NVE and NVT files retain version 3. For [periodic GeneralFF](model/generalff.md) and [built-in periodic models](model/builtins.md), `definition.cell` holds the fixed cell. Fixed-cell propagation leaves positions unwrapped. Isolated files omit the cell. NPT and the fixed-cell runs derived from its cells use version 4 with `definition.cell_mode` equal to `npt` or `frozen`. Their `definition.cell` gives the actual starting cell of this trajectory. All cells are row-major in bohr with lattice vectors in columns. Restart uses the model files specified by the target run.

Versions 3, 4 and [5](solvers/pathintegral.md) store text attributes as scalar variable-length UTF-8 strings. This lets a JSON `definition` exceed 64 KiB. In tests with HDF5 1.14.3, repeated file opens for reading or writing these attributes retained memory after close, even when reusing one path. For frequent checkpoints or many trajectories, use a build such as serial HDF5 1.14.4-3, where memory stabilized in the same tests. The file format is unchanged.

## Record layout

[MdInput](../../../../src/pimd/solver/md/io/MdInput.h) resolves the column selection and capacities once per run. The [writer](../../../../src/pimd/solver/md/io/MdIO.cpp) uses these settings to bind the datasets once per trajectory. [AbstractSolver](../../../../src/pimd/core/control/AbstractSolver.cpp) supplies the step, the next sample row and the optional frame row. It advances the in-memory counts only after the writer flushes the data and then the progress attributes. Use only the first `valid_sample_count` and `valid_frame_count` rows. Each count has a corresponding `last_sample_step` or `last_frame_step` attribute, zero when empty. Steps, IDs and counts are unsigned 64-bit integers. Scientific data are binary64.

| Trajectory dataset | Dimensions | Interpretation |
| --- | --- | --- |
| `sample_step`, `time` | samples | Completed step and step multiplied by dt |
| `potential_energy`, `kinetic_energy`, `total_energy` | samples | Selected physical energies in hartree |
| `frame_step`, `frame_time` | frames | Subset of the sample grid |
| `position`, `momentum`, `gradient` | frames × D | Cartesian bohr, canonical momentum and positive gradient, atom then xyz |

The [input selection](../doc_guide/md.md#choose-output-intervals) appears in `definition.output.frame_fields` in table order. With no fields the frame interval is zero and the writer omits all frame datasets. If publication fails, discard the failed destination.

A checkpoint holds a committed `step` attribute, two vectors of length D named `position` and `momentum`, and `rng_state` with 624 unsigned 32-bit engine words and one cursor. Each run writes its final step once. A positive checkpoint interval adds periodic saves. The leader exclusively creates a temporary file in the destination directory, closes it, reopens it with the [read-only interface](../../../../src/pimd/core/io/hdf5_io.h), compares the physical arrays and engine, then replaces the checkpoint by atomic rename. This requires filesystem support for atomic rename. It cannot guarantee recovery after power loss or detect arbitrary finite corruption.

## Variable cell records

The [version 4 writer](../../../../src/pimd/solver/md/io/MdIO.cpp) records `cell` and `volume` for every trajectory. For NPT, the [shared pressure writer](../../../../src/pimd/solver/io/NptSampleWriter.h) records the remaining fields in the table. All use the sample grid even if no frames are requested. Each matrix occupies nine row-major entries. Pressure means the internal pressure at the most recent piston kick. No additional force or momentum update occurs during output.

| Trajectory dataset | Dimensions | Interpretation |
| --- | --- | --- |
| `cell`, `volume` | samples × 9, samples | End-of-step cell and its determinant in bohr³ |
| `piston_momentum` | samples × 1 or samples × 9 | Live strain momentum, with zeros in constrained entries |
| `pressure`, `pressure_tensor` | samples, samples × 9 | Scalar pressure and, for a flexible cell, its full unprojected tensor in hartree/bohr³ |
| `virial`, `force_cell` | samples × 9 each | Positive affine energy derivative in hartree and cell at the latest force evaluation |
| `pressure_cutoff_correction` | samples | Extra isotropic pressure in hartree/bohr³ at the last piston kick, present only when `definition.model.cutoff_pressure_coefficient` is nonzero |
| `pressure_virial`, `pressure_volume` | samples × 9, samples | Derivative and volume used in the recorded pressure |
| `force_stage`, `pressure_stage`, `pressure_force_stage` | samples each | Unsigned ordinals within the step of the latest force, latest piston kick and force used in that kick |

Both `pressure` and the diagonal of `pressure_tensor` include the [mechanical cutoff correction](model/builtins.md#pressure-at-a-hard-cutoff) once. Both virial records remain affine energy derivatives. The coefficient has units of hartree bohr³. For splits with two forces, the last `force_cell` can differ from the cell that supplied the correction. On import the target model and the imported cell determine the new correction.

Stage numbers start at zero on every run. Each completed NPT step has one or two force evaluations and two piston kicks. The last kick uses the first force. The [operation table](solvers/npt.md#complete-steps) specifies which records can refer to a different cell. For example, `OCDAB` uses the earlier derivative with the final volume, then updates the force record. `GROMACS_vv` changes the cell between its force evaluation and its last piston kick.

`definition.stages` records the estimator conventions, force count and cell timing. The selected `potential_energy` and any frame `gradient` use the latest force record. `kinetic_energy` uses final particle momenta. `total_energy` adds these terms and excludes piston and external work terms.

Version 4 checkpoints add `cell` (nine entries) to the particle and engine datasets. An NPT checkpoint also stores `piston_momentum` (one or nine entries). Volume follows from the determinant of the cell. Force and pressure records belong to trajectory samples.

## Recovery

[Starting from saved data](../doc_guide/md.md#start-from-saved-data) starts a new run at step zero. Use the new input for the model, masses, integrator, baths, time step, layout and schedule. The source remains read-only.

- A directory selects `checkpoint_NNNNNN.h5` by global trajectory ID. A direct path selects one checkpoint or the last valid trajectory frame. Both require `position` and `momentum`.
- For periodic systems, version 3 supplies `definition.cell`. Version 4 supplies `cell` from the checkpoint or the sample whose `sample_step` matches the selected `frame_step`. Fixed-cell runs keep that cell. NPT reads the corresponding piston momentum only from version 4 when present. The piston starts at rest for version 4 without that dataset and for all version 3 sources. Both readers ignore any extra `piston_momentum` dataset in version 3.
- `restore_rng` defaults to false. The new stream uses the run seed and global ID. With `true` the reader loads only the checkpoint engine from `rng_state`. The new `definition.random` records `restore_rng` and omits the unused seed. Trajectory frames have no engine.

The reader checks the file format, units, required array types and dimensions. The solver checks finite values and the geometry required by the target model and piston. The user supplies a consistent particle order. Atomic values are read as stored, including from version 3 files without a [conversion label](units.md#codata-2022). Changing masses at fixed momentum changes kinetic energy.

Every run starts with a force evaluation. [NPT initialization](solvers/npt.md#state-and-forces) computes volume and pressure and sets the propagation snapshot from the live piston. Prior stage records and bath counts are ignored. Restoring the engine alone need not reproduce an uninterrupted NPT trajectory.
