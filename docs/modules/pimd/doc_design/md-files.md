# Classical trajectory files

Each group leader owns one serial HDF5 file per global trajectory and writes a separate checkpoint when scheduled. The [file header](../../../../src/pimd/solver/md/io/format.cpp) has scalar attributes `format_version` (2), `kind`, `trajectory_id`, `units`, `fields` and `definition`. The [encoded definition](../../../../src/pimd/solver/md/io/format.cpp) contains explicit physical masses and the effective scientific inputs in atomic units. It excludes initial data, MPI grouping and batch counts. Unit strings, array unit objects and [isotope labels](units.md#mass-selection) belong to the input snapshot. The file definition records numeric values and base element symbols for isotope inputs. Resume requires exact equality of the normalized masses, labels, step and thermostat even when the original units differ. Import can change masses while retaining the imported canonical momentum, so the kinetic energy can change.

The [serial HDF5 interface](../../../../src/pimd/core/io/hdf5_io.h) creates new files exclusively and opens sources read-only. Bind `ScalarSeries<T>` for one value per row and `VectorSeries` for a fixed width of real values. The caller releases all dataset and attribute handles before closing the file. The MD writer owns the file, binds the selected columns once and writes the existing state arrays without copying a full frame.

## Record layout

The [trajectory writer](../../../../src/pimd/solver/md/io/trajectory.cpp) preallocates the scheduled row counts. It binds energy columns in estimator order, keeps the progress attributes open until close and reuses the encoded definition for the trajectory and its checkpoints. Use only the first `valid_sample_count` and `valid_frame_count` rows. Each count has a corresponding `last_sample_step` or `last_frame_step` attribute, zero when empty. Steps, IDs and counts are unsigned 64-bit integers. Scientific data are binary64 in atomic units.

| Dataset | Dimensions | Interpretation |
| --- | --- | --- |
| `sample_step`, `time` | samples | Complete step and step times dt |
| `potential_energy`, `kinetic_energy`, `total_energy` | samples | Selected physical energies in hartree |
| `frame_step`, `frame_time` | frames | Subset of the sample grid |
| `position`, `momentum`, `gradient` | frames × D | Cartesian bohr, canonical momentum and positive gradient, atom then xyz |

The [input selection](../doc_guide/md.md#choose-output-intervals) is recorded in `definition.output.frame_fields` in the order `position`, `momentum`, `gradient`, skipping unselected fields. A missing or empty selection gives a zero effective frame interval, no vector or frame time datasets and zero valid frames. Energy samples retain their own schedule. The raw input snapshot preserves the original field order and omissions.

The writer flushes all fields before publishing progress. A write or verification failure fails the trajectory. Discard the failed destination. A checkpoint is an independent committed boundary, written to a same-directory temporary file, flushed, closed, reopened and verified before atomic replacement. This protocol assumes a filesystem supporting atomic rename. It provides no guarantee against power loss or arbitrary finite data corruption.

## Recovery

The [checkpoint codec](../../../../src/pimd/solver/md/io/checkpoint.cpp) borrows the committed state synchronously through verification. It saves the same header and progress, `next_step`, one position, momentum and gradient vector of length D, one potential energy and `rng_state` (625 unsigned 32-bit words including the MT cursor). This state is independent of frame selection. When samples exist, `last_sample` stores the most recent selected energies in estimator order. Only when frames exist, `last_frame` stores K × D values in the canonical order of the K selected fields. These observations let the reader reject mismatched histories even between recording steps. When the saved step itself was sampled, the reader also compares the observations with the restored state. Resume validates the definition, state, trajectory identity, time grid, dataset types, shapes and finite values. The source directory stays read-only. The new trajectory file receives only the prefix through the checkpoint, even when later samples exist. A failed copy leaves no valid prefix in the destination. Resume skips preparation and the initial sample. Only the terminal step, checkpoint interval and parallel layout may change for the same global ID.

Import reads position and optionally momentum from a checkpoint or the last valid frame. It uses new parameters, seed and global trajectory ID. The new segment refreshes energy and gradient at step zero. Import requires the same species and coordinate order, including when explicit masses omit labels. The masses may change. Missing selected fields, empty frame history or incompatible geometry fail. The [file test](../../../../tests/pimd/hdf5.cpp) exercises overlap with a newer history, an obstructed temporary file and a truncated checkpoint. Both import and resume reject PSiQMD version 1 and legacy opendf files.
