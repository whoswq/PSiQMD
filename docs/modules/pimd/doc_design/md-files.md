# Classical trajectory files

Each group leader owns one serial HDF5 file per global trajectory and writes a separate checkpoint when scheduled. The [file header](../../../../src/pimd/core/io/hdf5.cpp) has scalar attributes `format_version` (1), `kind`, `trajectory_id`, `units`, `fields` and `definition`. The [encoded definition](../../../../src/pimd/core/io/input.cpp) contains explicit physical masses and the effective scientific inputs in atomic units. It excludes initial data, MPI grouping and batch counts.

## Record layout

The [trajectory writer](../../../../src/pimd/core/io/trajectory.cpp) preallocates the scheduled row counts. Use only the first `valid_sample_count` and `valid_frame_count` rows. Each count has a corresponding `last_sample_step` or `last_frame_step` attribute, zero when empty. Steps, IDs and counts are unsigned 64-bit integers. Scientific data are binary64 in atomic units.

| Dataset | Dimensions | Interpretation |
| --- | --- | --- |
| `sample_step`, `time` | samples | Complete step and step times dt |
| `potential_energy`, `kinetic_energy`, `total_energy` | samples | Selected physical energies in hartree |
| `frame_step`, `frame_time` | frames | Subset of the sample grid |
| `position`, `momentum`, `gradient` | frames × D | Cartesian bohr, canonical momentum and positive gradient, atom then xyz |

The writer flushes all fields before publishing progress. A write or verification failure fails the trajectory. Discard the failed destination. A checkpoint is an independent committed boundary, written to a same-directory temporary file, flushed, closed, reopened and verified before atomic replacement. This protocol assumes a filesystem supporting atomic rename. It provides no guarantee against power loss or arbitrary finite data corruption.

## Recovery

The [checkpoint codec](../../../../src/pimd/core/io/restart.cpp) saves the same header and progress, `next_step`, one position, momentum and gradient vector of length D, one potential energy and `rng_state` (625 unsigned 32-bit words including the MT cursor). When records exist, `last_sample` stores the most recent selected energies in estimator order and `last_frame` stores the most recent position, momentum and gradient in a 3 × D array. These observations let the reader reject mismatched histories even between recording steps. When the saved step itself was sampled, the reader also compares the observations with the restored state. Resume validates the definition, state, trajectory identity, time grid, dataset types, shapes and finite values. The source directory stays read-only. The new trajectory file receives only the prefix through the checkpoint, even when later samples exist. A failed copy leaves no valid prefix in the destination. Resume skips preparation and the initial sample. Only the terminal step, checkpoint interval and parallel layout may change for the same global ID.

Import reads position and optionally momentum from a checkpoint or the last valid frame. It uses new parameters, seed and global trajectory ID. The new segment refreshes energy and gradient at step zero. Import requires the same species and coordinate order, including when explicit masses omit labels. The masses may change. Missing selected fields, empty frame history or incompatible geometry fail. The [file test](../../../../tests/pimd/hdf5.cpp) exercises overlap with a newer history, an obstructed temporary file and a truncated checkpoint. Legacy opendf files are unsupported.
