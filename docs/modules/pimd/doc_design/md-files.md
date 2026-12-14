# Classical trajectory files

Each group leader writes one trajectory and one independent checkpoint per global ID. Both use the [version 3 header](../../../../src/pimd/solver/md/io/MdIO.cpp) with attributes `format_version`, `kind`, `trajectory_id`, `units`, `physical_constants` and `definition`. The JSON definition records effective masses and atom order, model parameters, integrator, optional thermostat, schedule, estimators, frame selection and random stream provenance. Scientific values use atomic units. The original spelling of units and [isotope labels](units.md#mass-selection) stays in the input snapshot.

For [periodic GeneralFF](model/generalff.md), `definition.cell` stores the fixed 3 × 3 matrix once per file in row-major order and bohr. Positions remain unwrapped. Isolated files omit this field. Model parameters record the input paths and effective numerical settings. The topology and coordinates themselves remain external inputs.

## Record layout

The [writer](../../../../src/pimd/solver/md/io/MdIO.cpp) preallocates the scheduled rows and binds the selected datasets once. Use only the first `valid_sample_count` and `valid_frame_count` rows. Each count has a corresponding `last_sample_step` or `last_frame_step` attribute, zero when empty. Steps, IDs and counts are unsigned 64-bit integers. Scientific data are binary64.

| Trajectory dataset | Dimensions | Interpretation |
| --- | --- | --- |
| `sample_step`, `time` | samples | Completed step and step multiplied by dt |
| `potential_energy`, `kinetic_energy`, `total_energy` | samples | Selected physical energies in hartree |
| `frame_step`, `frame_time` | frames | Subset of the sample grid |
| `position`, `momentum`, `gradient` | frames × D | Cartesian bohr, canonical momentum and positive gradient, atom then xyz |

The [input selection](../doc_guide/md.md#choose-output-intervals) appears in `definition.output.frame_fields` in table order. With no fields the frame interval is zero and the writer omits all frame datasets. It flushes the sample and any frame before updating the progress attributes. If publication fails, discard the failed destination.

A checkpoint holds a committed `step` attribute, two vectors of length D named `position` and `momentum`, and `rng_state` with 624 unsigned 32-bit engine words and one cursor. Each run writes its final step once. A positive checkpoint interval adds periodic saves. The leader exclusively creates a temporary file in the destination directory, closes it, reopens it with the [read-only interface](../../../../src/pimd/core/io/hdf5_io.h), checks the step, state, seed and engine, then replaces the checkpoint by atomic rename. This requires filesystem support for atomic rename. It cannot guarantee recovery after power loss or detect arbitrary finite corruption.

## Recovery

[Starting from saved data](../doc_guide/md.md#start-from-saved-data) creates a new segment at step zero. The source remains read-only. The solver evaluates the current model again and starts fresh sample and frame counts. No history is copied. Version 2 and earlier files, legacy opendf files and the old `restart.mode` syntax are unsupported.

New version 3 files record `physical_constants = "CODATA 2022"` for [conversion provenance](units.md#codata-2022). The reader accepts earlier version 3 files without this attribute under the same compatibility checks. It imports atomic coordinates and momenta as stored. It neither rescales them nor selects old conversion factors. Repeating an input with external units can therefore give different atomic masses, time steps or cell lengths. For example, a 20 Å edge converted with the former bohr differs from the current result by about 2.23e−10 in relative terms. The fixed-cell check rejects this import.

The reader checks version, units, file kind, Cartesian layout, dimension, atom order, source step bounds and the requested datasets' types, sizes and finite values. The source and destination must agree on periodicity. Periodic imports also require matching ordered bond pairs and a matching fixed cell within eight machine epsilons relative to each reference component. Zero entries must match exactly. A mismatch stops import before propagation. The masses, model parameters, integrator, time step, output selection and MPI layout can change. Keeping canonical momentum while changing masses generally changes kinetic energy.

- A directory selects `checkpoint_NNNNNN.h5` by global ID. A checkpoint needs no trajectory file. A direct checkpoint path can supply another trajectory's initial data when the random stream is discarded.
- A direct trajectory path selects its last published frame. The frame count must equal the number of frames due through the last published sample. The reader checks the final frame step and time against the original grid and its corresponding sample. It reads only the selected boundary. Missing positions, missing requested momenta and empty frame histories fail.
- Restoring the engine requires a checkpoint with the same global ID and a valid serialized state. This takes precedence over an input seed. New thermal draws consume the restored stream.

The [file tests](../../../../tests/pimd/md/hdf5.cpp) check publication and incomplete files. The [program tests](../../../../tests/pimd/md/md.py) exercise parameter changes, corrupt boundaries and replay across MPI layouts.
