# Run closed-path PIMD

[Build psipimd](startup.md#build-and-install), then run these commands from the repository root with fresh output directories. The [isolated water input](examples/water-pimd.json) uses staging NVT. The [liquid q-SPC/Fw input](examples/qspcfw-pimd-npt.json) uses normal modes, a flexible cell and reduced coupling. Both use four beads and request all four PPI fields.

```sh
./build/psipimd -p docs/modules/pimd/doc_guide/examples/water-pimd.json -d water-path
launcher=$(sed -n 's/^MPIEXEC_EXECUTABLE:FILEPATH=//p' build/CMakeCache.txt)
"$launcher" -n 4 ./build/psipimd -p docs/modules/pimd/doc_guide/examples/qspcfw-pimd-npt.json -d liquid-path -para_flag=calc_para
```

Use the MPI launcher selected at configure time. A different MPI installation on PATH can start independent serial processes that compete for the same directory. Check for four MPI processes and four ranks per trajectory in `liquid-path/psipimd.INFO`.

Expect `PIMD completed.`, one trajectory and one checkpoint per run. The examples save step zero and four updates to test the installation. Use longer equilibrated runs and check time step and bead convergence separately before interpreting averages.

```python
import h5py
with h5py.File("water-path/trajectory_000000.h5") as f:
    n = int(f.attrs["valid_sample_count"])
    assert n == 5 and f["position"].shape == (5, 4, 9)
    print(f["kinetic_energy_centroid_virial"][:n], f["force_contraction"][:n])
```

## Choose the path and ensemble

Use structured JSON. Old `solver_parm` inputs only [check the layout](startup.md#check-an-opendf-input). Preserve the bead count when converting a path. Use the [MD units and isotope conventions](md.md#units-and-isotopes) and a single [physical model](../README.md#models) with positive Cartesian gradients.

| Field | Meaning |
| --- | --- |
| `solver.method`, `solver.nbead`, `solver.dt` | Use `pimd`, a positive integer and a positive time step. Numeric time is in atomic units. |
| `solver.representation` | `staging` by default, `normal_mode` or NVT-only `primitive`. These replace opendf `#stag`, `#norm` and `#prim`. |
| `solver.normal_mode_convention` | Normal modes default to `scaled`. Choose `legacy` for the unscaled Fourier convention. Other representations only accept `legacy`. |
| `thermostat` | Required Langevin bath with `temperature` and `gamma`. Row zero uses this friction. Internal rows use the [path frequencies](../doc_develop/theory/pathintegral.md). |
| `barostat` | Omit for NVT. For NPT use the [MD pressure fields](md.md#run-at-constant-pressure) on a compatible periodic 3D model. Set `mode_type` to `allmodes` (default) or `reduced` to couple only the staging anchor or normal centroid. Both `Ek` and `kT` pressure drives are available. |
| `control` | Use `time_evolution`, positive `ntraj` and `nstep`. The [sampling and frame intervals](md.md#choose-output-intervals) and [four MPI layouts](startup.md#choose-a-layout) follow the common scheduler. Each bath has its own positive `interval` starting at step 1, default 1. |
| `initialization` | Give `position` as `reference`, one flat D-vector replicated across beads, or a flat bead-major array of B × D values. Supply unwrapped paths. Optional `momentum` is `thermal` by default, `zero` or B × D Cartesian bead momenta. Only thermal draws accept a separate initial `temperature`. |

Here B is the bead count and D the number of Cartesian components per bead. NVT accepts `BAOAB` (default), `OBABO`, `BCOCB` and `OBCBO`. NPT accepts `OACDB` (default), `OABCD`, `OCDAB`, `ODABC`, `OADBC`, `OABDC`, `U_Middle`, `U_BCOCB`, `GROMACS_vv` and `GROMACS_vv_avek`. For finite differences at one common cell choose a split such as `U_BCOCB`. Four [split sequences](../doc_design/solvers/pathintegral.md#pressure-stages) retain an earlier force cell.

## Choose an action and estimators

`solver.action` defaults to `trotter`. Only Trotter supports `solver.ppi_estimator_mode`. Set it explicitly when converting opendf inputs that relied on full PPI by default.

| Mode | Additional sample fields | Cost per sample |
| --- | --- | --- |
| `off` (default) | None | No probes |
| `free_energy` | `force_contraction` | No probes. NVT and isotropic NPT only. |
| `full` | `force_contraction`, `force_contraction_drv`, `force_contraction_hess`, `hess_contraction` | Four additional gradient evaluations per bead |

These are raw [contractions](../doc_develop/theory/pathintegral.md#measurements). The solver does not combine them into corrected ensemble averages or a free energy. PPI does not change the propagation action. Use the [umbrella guide](umbrella.md) for biased windows with free energy measurements and offline PMF reconstruction.

NVT and isotropic NPT also accept the following actions with PPI off. Use the defaults unless testing a specific factorization.

- `ti` uses the Takahashi–Imada trace correction.
- `chin4a` needs an even bead count. `sc_a` defaults to 1/6.
- `g4t3v` needs staging or normal modes and a multiple of three beads. Defaults are `split_t=0.290886`, `split_v=0.2973755755022226`, `split_c=1`. The first fraction must be strictly between 0 and 0.5. The other two are in [0,1].

High-order runs always add `sc_grad_energy`, `sc_grad_virial`, `sc_grad_hess_contraction` and `sc_hess_contraction`. Their force correction uses `sc_fd_eps` (default 1e-4). High-order and full PPI measurements use positive `fd_eps1st` and `fd_eps2nd` (defaults 1e-5 and 1e-3 in bohr). Check step sensitivity near a cutoff.

## Read output and import a state

[Automatic recovery](startup.md#retry-a-numerical-failure) can retry a numerical failure within the current run, including a failed PPI probe. It works with `output.frame_fields` set to `[]`.

By default each sample contains `potential_energy`, `kinetic_energy_primitive`, `kinetic_energy_centroid_virial` and `kinetic_energy_raw`. The last is the auxiliary kinetic energy of the propagation variables. Select a subset with the top-level `estimators` array. The action, PPI and required NPT fields are added automatically. Select any of `position`, `momentum`, `gradient` and `sampling_gradient` in `output.frame_fields`. The default is no frames. **Stored momenta are in the propagation representation**, while positions and both gradients are Cartesian.

To start from the example checkpoint, remove `initialization`, add the following top-level section and use a new directory.

```json
"restart": {"file": "water-path/checkpoint_000000.h5", "restore_rng": true}
```

A directory selects checkpoints by trajectory ID. A trajectory file selects the last valid frame, which must include position and, for PIMD, momentum. Only a checkpoint can restore the random stream. A new run begins at local step zero with newly evaluated forces. See [file versions and conversion rules](../doc_design/solvers/pathintegral.md#files-and-import) before changing representations, importing classical MD or comparing segmented runs.
