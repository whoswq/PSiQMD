# Run umbrella sampling and reconstruct a PMF

[Build psipimd](startup.md#build-and-install) and run from the repository root. Choose fresh output directories. A single window uses the standard executable. The multiwindow commands also need Python 3.10 or newer, NumPy, h5py and SciPy on a POSIX system with file locking.

## Check one window

The [single-window input](examples/umbrella/nh3-single.json) samples the height of N above the oriented plane through the three H atoms. The initial reference structure puts all 16 beads at the same height. The sign depends on the order of the three H atoms.

```sh
./build/psipimd -p docs/modules/pimd/doc_guide/examples/umbrella/nh3-single.json -d nh3-one
python3 - <<'PY'
import h5py
with h5py.File("nh3-one/trajectory_000000.h5") as data:
    print(data.attrs["valid_sample_count"])
    print(data["reaction_coordinate_beads"][0, 0])
    print(data["umbrella_bias_energy"][0])
PY
```

Expect 11 samples, an initial height of 0.718374 bohr and a bias of 0.0001665702 hartree. The spring is 0.05 hartree/bohr² and its center is 0.8 bohr. Equal initial heights give an effective bead count of 16. This diagnostic measures the spread of insertion probabilities within a path.

Use the [ordinary PIMD settings](pimd.md) for fixed-cell NVT or isotropic NPT. Set `solver.method` to `pimd`, `action` to `trotter` and `ppi_estimator_mode` to `free_energy`. Use `nbead: 1` for the classical limit. Include the following object as `solver.umbrella` for a fixed insertion on the first bead.

```json
{
  "window_id": 0,
  "coordinate_layout": "cartesian_atoms",
  "reaction_coordinate": {"type": "signed_plane_distance", "atoms": [0, 1, 2, 3]},
  "bias": {"type": "harmonic", "center": "0.8 bohr", "force_constant": "0.05 hartree/bohr^2"},
  "placement": {"type": "single_bead_post_quantization", "bead_index": 0}
}
```

For the cyclic marginal use `{"type": "cyclic_single_insertion_marginal"}` as the entire placement. This averages over all possible positions of one insertion. The [CV reference](../doc_design/solvers/cv.md) gives coordinate types, sign conventions, allowed units and geometric limits. Numeric inputs use atomic units. For a pressure-controlled run select `barostat.type` equal to `isotropic` with a periodic model. Both `allmodes` and `reduced` coupling are supported. See [sampling and file semantics](../doc_design/solvers/umbrella.md) for the force stage, pressure and restart rules.

## Run neighboring windows

The [experiment](examples/umbrella/nh3.json) uses a [native input template](examples/umbrella/nh3-template.json) with two independent trajectory IDs. It supplies the window IDs and centers in order from +0.8 to −0.8 bohr. The template supplies the production length and the first initial state.

```sh
config=docs/modules/pimd/doc_guide/examples/umbrella/nh3.json
python3 -m scripts.pimd.umbrella prepare --config "$config" --workspace nh3-windows
python3 -m scripts.pimd.umbrella run     --config "$config" --workspace nh3-windows
python3 -m scripts.pimd.umbrella status  --config "$config" --workspace nh3-windows
python3 -m scripts.pimd.umbrella analyze --config "$config" --workspace nh3-windows
```

- `prepare` is optional. It writes the two JSON inputs beside the future output directories under each `window_0000`, `window_0001` and subsequent directory. The template and configured workspace paths are relative to the experiment file. Command-line paths, the executable and native input paths are relative to the working directory. Override the executable with `--binary`.
- `run` prepares inputs and launches each window's equilibration from its predecessor's equilibration checkpoint. Each production stage starts from its own equilibrated state. The first window accepts initialization or a restart with RNG restoration off. Stage seeds are the template seed plus twice the zero-based window ID plus 0 for equilibration or 1 for production, modulo 2⁶⁴. Trajectory IDs select the substreams.
- `status` lists both stages per window and exits nonzero if any are incomplete. Check the adjacent stage log for a failed process. After interruption use `python3 -m scripts.pimd.umbrella resume --config "$config" --workspace nh3-windows`. It preserves complete independent stages and moves invalidated results under `previous-*` before rerunning the affected stages from their starts. A failed equilibration invalidates its descendants. A failed production stage affects only itself. Use a fresh workspace if changing the simulation inputs.
- `analyze` reads only complete production stages. By default it runs MBAR and a trajectory jackknife. The example also requests WHAM. A repeat analysis goes under `analysis/attempt-*`. For a single trajectory choose a suitable block bootstrap or explicitly request `{"method": "none"}` for a central estimate only.

The [local runner](../../../../scripts/pimd/umbrella/run.py) starts at most `execution.max_parallel_windows` jobs at a time. It can overlap production with the next equilibration. Each job uses one OpenMP and MKL thread per rank. For MPI, select the [parallel mode](startup.md#choose-a-layout) with `execution.mode`, set `execution.mpi_ranks` per job and set `execution.launcher` to the MPI executable that matches the build. The launcher must accept `-n`. Only `hybrid_para` requires `parallel.ranks_per_trajectory` in the template. Reserve enough ranks for all concurrent jobs.

## Read the curves

The example uses 800 equilibration steps, then 4,000 production steps with one sample every ten steps and an initial sample. Removing the first 40 production samples per trajectory leaves 9 × 2 × 361 = 6,498 paths. In `nh3-windows/analysis/{mbar,wham}/` read `profile.csv` for the primitive and PPI PMFs and pointwise uncertainty. Check `state_overlap.csv` and `summary.json` for overlap, effective sample sizes and density diagnostics. The [analysis reference](../doc_design/umbrella-analysis.md) explains the estimators, thresholds and standalone commands.

This short [workflow test](../../../../tests/pimd/umbrella/workflow.py) checks data flow and recovery. Two trajectory groups give only one jackknife degree of freedom. For a barrier estimate increase independent sampling, check relaxation and compare bead counts, step sizes and histogram settings. Keep the [known NH₃ fit asymmetry](../doc_proposals/model/nh3-exchange.md) in mind when interpreting the curve.
