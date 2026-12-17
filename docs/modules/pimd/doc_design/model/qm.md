# Single-state QM potential

The [QM adapter](../../../../../src/pimd/model/qm/QmModel.cpp) supplies an isolated Cartesian potential for classical MD or closed-path PIMD. The solver requests one energy in hartree and, when needed, the positive gradient in hartree/bohr. A cell, pressure control, multiple electronic states and Hessians are unsupported. Each configuration launches a child process. The adapter has no embedded Python dependency.

## Prepare a calculation

Enable `PSIPIMD_ENABLE_QM` as described in the [external potential guide](../../doc_guide/external.md). Set `PSND_PYTHON` to the directory containing a trusted [QM.py](../../../../../scripts/QM.py). For the repository driver, run from the project root and set the script path for its imports as well.

```sh
export PSND_PYTHON="$PWD/scripts"
export PSND_SCRIPTS_PATH="$PSND_PYTHON"
```

Configure the program and Python dependencies required by the chosen driver. For MNDO, make the executable available to the driver through its input and environment, including `MNDO_DIR_QM` and `MNDO_EXE_QM`. Use the [short MD input procedure](../../doc_guide/external.md#run-a-native-model) with the following model and `system.reader="on-the-fly-QM"`.

```json
{
    "type": "on-the-fly-QM",
    "input_folder": "./init",
    "qm_input": "QM.in.MNDO",
    "qm_xyz": "init.xyz",
    "qm_type": "mndo",
    "try_level": 0
}
```

These are the defaults. The two file names must be distinct files directly in the template directory. Set the TOML entry `GEOM.read_xyz` to the same relative XYZ file as `qm_xyz`. Omit inline `GEOM.xyz`, which the [driver configuration](../../../../../scripts/psnd_config.py) would read in preference to the updated geometry. The template must request one state and a gradient. Use the atom count, comment line and one element symbol followed by three coordinates in Å per atom. Row order defines Cartesian order. The default masses are elemental averages. Optional `rdim` must match three times the atom count and `Ndim` must be three.

## Execution and recovery

Use a separate output directory outside the template. Each process creates a unique run directory under the simulation output when first asked for a result. The workspace layout is

```text
qm/rank_<world rank>/run_<unique>/trajectory_<id>/bead_<global index>/<purpose>/
    input/
    output/interface.ds
```

The purpose is `shared` for classical MD or `path`, `probe` or `measurement` for closed paths. The adapter recursively copies the template once per workspace. A link to a regular file becomes an independent copy. Linked directories are rejected. For every call it removes the previous result, writes the current geometry in Å and runs the configured Python interpreter in the local input directory using the following argument order.

```text
python QM.py -t <try_level> -d <absolute output directory> -i <qm_input> -qm <qm_type>
```

The child alone changes directory. A launch failure, signal, nonzero exit status or invalid result fails the entire evaluation. The driver must write a fresh `interface.ds`. Each block starts with a name, type and number of scalar entries. Real blocks accept `psnd_real` or `kids_real`. The optional status accepts `psnd_int` or `kids_int`.

| Block | Required contents |
| --- | --- |
| `interface.eig` | Exactly one finite energy |
| `interface.dE` | Exactly one finite value per Cartesian coordinate if a gradient is requested |
| `interface.stat` | One zero if the block is present |

Duplicate result blocks, incorrect lengths and truncated or nonfinite fields fail before publication. Unrelated electronic observables are ignored. The output tree remains available for diagnostics. Restart initializes fresh workspaces and reevaluates the imported coordinates. Checkpoints contain no electronic state. Use a reproducible single-state calculation independent of prior calls. The umbrella ensemble definition includes the driver and input text. It cannot compare executables, imported packages or auxiliary parameter files, which must be held fixed across windows.

## Verification

The [adapter test](../../../../../tests/pimd/qm/qm.cpp) uses a [harmonic test driver](../../../../../tests/pimd/qm/fixtures/QM.py) to check unit conversion, atom order, independent copies, geometry selection, failed launches, stale files, duplicate blocks and both result formats. This driver only tests the protocol. [Executable checks](../../../../../tests/pimd/runtime/external.py) compare serial and four-rank trajectories with three beads and PPI probes and inject a failure on a worker.

A separate single-point check used the 26-atom `test_qm/data1/init` input from opendf revision `5cb1cca7`, `qm_xyz="ts.xyz"` and MNDO 2020. Running the command above directly and comparing with the saved initial frame gave 0.08219157179286689 hartree. The absolute energy difference and maximum absolute difference over 78 gradient components were zero at double precision. The check tests transfer of the driver's energy and gradient. It does not validate the electronic structure method or the choice of root.
