# Python force fields and OpenMM

[psipimd](../../doc_guide/startup.md) can call a Python potential on a local batch of beads or evaluate a fixed-cell OpenMM system. Both use the [model factory](../../../../../src/pimd/model/ModelFactory.cpp) and the [rank-local adapter](../../../../../src/pimd/model/python/PythonModel.cpp). The two CMake options default to `OFF` and can be enabled independently.

## Build and run

Choose a Python 3 interpreter with matching development headers, library and NumPy. Install OpenMM in that environment for `pyopenmm` and PyTorch for the harmonic example. The Python callback adapter itself has no Torch dependency. The [build](../../../../../src/pimd/model/python/CMakeLists.txt) embeds the enabled bridges in the executable. The configured Python installation and selected model files must remain accessible on every rank.

Run from the repository root. Use a fresh directory for each calculation.

```sh
cmake -S . -B build -DBUILD_TESTS=ON -DPSIPIMD_ENABLE_PYTHON=ON -DPSIPIMD_ENABLE_PYOPENMM=ON \
    -DPython3_EXECUTABLE="$(command -v python3)"
cmake --build build --target psipimd test_pimd_python --parallel 4
ctest --test-dir build -R '^pimd_(python_|pyopenmm_)' --output-on-failure
examples=docs/modules/pimd/doc_guide/examples/python
./build/psipimd -p "$examples/torch-pimd.json" -d torch-pimd
./build/psipimd -p "$examples/openmm-md.json" -d openmm-md
```

The [four-bead input](../../doc_guide/examples/python/torch-pimd.json) runs three steps and writes four frames. For the [PyTorch potential](../../doc_guide/examples/python/torch_harmonic.py) each bead starts at $(1,2,3)$ bohr with energy 3.5 hartree and gradient $(0.5,1,1.5)$ hartree per bohr. The [OpenMM input](../../doc_guide/examples/python/openmm-md.json) writes three frames. The initial potential energy on the OpenMM 8.1.1 Reference platform is about 0.006491201765 hartree.

## Python callbacks

Use `model.type` equal to `BOpyff` for isolated coordinates or `NPTpyff` for an explicit cell. Set `system.reader` to the same name. The [bridge](../../../../../src/pimd/model/python/Python.py) loads the file named by `model.pymod_file` (default `py_force.py`) in a private module. The file is executable Python. Use a trusted script and dependencies.

- `rdim` is the positive number $D$ of coordinates. It must be divisible by the dimension $d$ given by `Ndim` (default 3). Periodic models accept $d=1$ for a fixed cell and $d=3$ for fixed or variable cells.
- `batch_mode` defaults to `#none` for scalar calls. With `#batch`, the [evaluation loop](../../../../../src/pimd/core/evaluation/Evaluation.cpp) sends the entire local bead partition to Python. An optional positive `batch_size` caps the number of beads per call. A shorter final chunk and a single bead both use the batch callback. Empty ranks skip the callback. No batch crosses a rank, trajectory, force stage or finite-difference probe.
- `ForceField_parm` receives the normalized model section as a JSON string once per rank-local model, including script-specific fields. Initialize reusable weights and choose the device here. Return `None` or zero on success. The example defaults to CPU. Set `model.device` to `"cuda:0"` for the first visible GPU and assign visible devices per rank at launch. The example fails if CUDA was requested but unavailable. Each batch makes one host-to-device position transfer. Finish the gradient and energy copies to host before returning.

All four callbacks must be callable. Their positional arguments follow opendf revision `5cb1cca7`.

```python
ForceField_parm(parameters)
ForceField_init(rdim, itraj)

# BOpyff
ForceField_npes(V, dV, ddV, R, flag, rdim)
ForceField_npes_batch(V, dV, ddV, R, flag, rdim, batch_size)

# NPTpyff
ForceField_npes(V, dV, ddV, Vir, dUdh, boxT, R, flag, rdim)
ForceField_npes_batch(V, dV, ddV, Vir, dUdh, boxT, R, flag, rdim, Npressure, batch_size)
```

The initialization callback returns `(R, P, M)` with a fourth scalar, the positive cubic box length in bohr, for `NPTpyff`. Each of the first three entries must be a finite numeric vector of length $D$. Positive masses are in electron masses. The callback supplies no element labels, so the reader cannot accept isotope overrides. Explicit system masses must equal `M`. The solver chooses the starting momenta according to [MD](../../doc_guide/md.md) or [PIMD](../../doc_guide/pimd.md) input. The bridge validates `P` and discards it.

Every rank calls `ForceField_init(D, 0)` once to determine the system and reference cell. For `initialization.position="reference"`, the trajectory leader requests one configuration per bead with the same global trajectory ID, reusing the initial result for trajectory zero, bead zero. Masses and the reference cell must remain unchanged. Explicit starting coordinates or a restart skip further initialization calls. The checkpoint does not store Python state. Keep the potential independent of call order and rank, including after probes. Ensure initialization is reproducible across the chosen process layouts.

## Callback array contract

Arrays are flat, C-contiguous NumPy `float64` buffers in atomic units. The bead index varies slowest and $B$ is the actual call width. The input arrays `R` and `boxT` are read-only. Overwrite results in place and return `None` or zero. Do not retain the arrays or resize them. Output workspaces are reused across requests.

| Field | Logical shape | Definition |
| --- | --- | --- |
| `R`, `dV` | $B\times D$ | Cartesian position in bohr and positive gradient in hartree per bohr |
| `V` | $B$ | Potential energy per bead in hartree |
| `ddV` | 0 | Empty placeholder. Hessians are unsupported. |
| `boxT` | $d\times d$ | Shared cell in bohr, row-major with lattice vectors in columns |
| `Vir` | $B\times d\times d$ | Complete affine strain derivative in hartree |
| `dUdh` | $B\times d\times d$ | Explicit cell derivative at fixed Cartesian position in hartree per bohr |

`flag=0` requires energy only. With `flag=1`, supply the gradient and, for periodic models, the derivative tensors. `Npressure` is $d$. The [pressure update](../../../../../src/pimd/solver/barostat/Pressure.cpp) uses the complete `Vir`. For $R_a$ the position of atom $a$ and $h$ the cell, the required derivative under $R_a\mapsto (I+\epsilon)R_a$ and $h\mapsto (I+\epsilon)h$ is

$$
\mathrm{Vir}_{ij} =
\sum_a \frac{\partial U}{\partial R_{ai}} R_{aj}
+ \sum_k \left.\frac{\partial U}{\partial h_{ik}}\right|_R h_{jk}.
$$

The solver does not add `dUdh` a second time. A legacy script that split off a scalar volume derivative must supply the full tensor in `Vir` before running NPT. Check the nine entries by joint coordinate and cell perturbations.

## OpenMM

The [OpenMM bridge](../../../../../src/pimd/model/python/PyOpenMM.py) keeps one Context per model. Set `system.reader` and `model.type` to `pyopenmm`. Use `input_type="#amber"` with `input_prmtop` and `input_inpcrd` (defaults `input.prmtop` and `input.inpcrd`), or `input_type="#pdb"` with `input_pdb` and a comma-separated `input_xml` string. The topology supplies atom order, bonds and masses. Optional `rdim` must match three times the particle count.

[Isotope labels](../../doc_guide/md.md#units-and-isotopes) select the masses propagated by PSiQMD. For this option supply `%FLAG ATOMIC_NUMBER` in the AMBER topology or valid element symbols in columns 77–78 of each PDB atom record in the first model. OpenMM may infer elements from names when those fields are missing. The bridge permits the original masses in that case and rejects isotope substitution.

`platform` defaults to `CPU`. `nbdMethod` accepts `NoCutoff`, `CutoffNonPeriodic`, `CutoffPeriodic`, `Ewald`, `PME` (default) or `LJPME`. The positive numeric `nbdCutoff` is in **nanometers** and defaults to 1.0. `minimize=true` minimizes the reference geometry during setup. The default is false. The bridge requests unconstrained flexible molecules and rejects constraints and virtual sites. It uses the actual periodicity of the constructed system and transposes OpenMM's lattice vectors to the PSiQMD column convention.

PSiQMD advances the trajectory. The Context evaluates the requested coordinates in nm, returning energy in kJ/mol and forces in kJ/mol/nm. The bridge converts these to hartree and positive Cartesian gradients with the [project unit constants](../units.md). This supports fixed-cell MD and closed-path NVT. NPT, cell changes, virials, Hessians and PythonFF batch options are unsupported.

## Lifetime and validation

One calling thread owns each process's interpreter. Library callers creating models sequentially may hold an [embedding session](../../../../../src/pimd/model/python/PythonModel.h) from `acquire_python_runtime()` across attempts. The last owner releases all Python objects before finalizing the interpreter. Reinitialization after shutdown and takeover of an external interpreter are rejected. The executable acquires and releases the session through its model.

The adapter validates all requested results before copying a chunk. An exception, nonzero status, missing value, wrong shape or nonfinite value fails the evaluation. The trajectory group discards failed results. Multi-window definitions include the selected script's source or the serialized OpenMM System. Independently imported Python modules and external weight files are outside this comparison. Keep these identical across windows.

- [Adapter tests](../../../../../tests/pimd/python/python.cpp) check the [quadratic potential](../../../../../tests/pimd/python/callbacks.py), strided input views, short batches, old signatures, incomplete output, failures and interpreter lifetime. Cartesian, fixed-position cell and affine derivatives use central differences at $10^{-5}$ and $5\times10^{-6}$ with tolerance $2\times10^{-9}(1+|x|)$. The Torch tests skip when the selected runtime or GPU is unavailable.
- [Executable tests](../../../../../tests/pimd/runtime/external.py) compare scalar and batched paths, exercise finite-difference probes and check MPI partitions, hybrid NPT groups and worker failure. A seven-bead staging run compares two continuous steps with a checkpoint import after step one. The final random stream must match exactly and the positions and momenta must agree within absolute and relative tolerances of $2\times10^{-13}$.
- [OpenMM tests](../../../../../tests/pimd/python/pyopenmm_cli.py) compare every saved AMBER energy and gradient against a separate Reference Context within $2\times10^{-13}+2\times10^{-12}|x|$ in atomic units. Two central differences bound a gradient component within $10^{-7}$ hartree per bohr. A PDB bond has an analytic energy of 0.32 kJ/mol and force magnitude of 16 kJ/mol/nm. Additional cases check minimization, a skew cell, four beads, missing platforms and NPT rejection. Without OpenMM the test checks the missing-package diagnostic and reports a skip.
