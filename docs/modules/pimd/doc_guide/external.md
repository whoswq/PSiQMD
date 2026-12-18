# External potentials in psipimd

Choose one model per calculation. All five build options default to `OFF`. Use structured [MD](md.md) or [PIMD](pimd.md) input with the same spelling for `system.reader` and `model.type`. An unavailable model reports the CMake option it needs. Old `solver_parm` inputs still perform a [layout check](startup.md#check-an-opendf-input).

| Model type | Enable with | Available calculations |
| --- | --- | --- |
| [`mbx`](../doc_design/model/mbx.md#mbx) | `PSIPIMD_ENABLE_MBX` | Isolated or periodic. Periodic systems support NPT. |
| [`pace`, `water_pace`](../doc_design/model/pace.md#pace) | `PSIPIMD_ENABLE_PACE` | Periodic ACE potentials, including NPT |
| [`BOpyff`, `NPTpyff`](../doc_design/model/python.md#python-callbacks) | `PSIPIMD_ENABLE_PYTHON` | Isolated or periodic Python callbacks. Both support batches. Three-dimensional `NPTpyff` supports variable cells. |
| [`pyopenmm`](../doc_design/model/python.md#openmm) | `PSIPIMD_ENABLE_PYOPENMM` | AMBER or PDB/XML with an isolated system or a fixed periodic cell |
| [`on-the-fly-QM`](../doc_design/model/qm.md) | `PSIPIMD_ENABLE_QM` | Isolated single-state energy and Cartesian gradient through `QM.py` |

## Build and check

Start with the [build prerequisites](startup.md#build-and-install). The following configuration enables all five. Omit unused options and their dependencies. Run from the repository root, with `MBX_PREFIX` pointing to an [installed MBX](../doc_design/model/mbx.md#build-options). PACE uses the bundled libpace by default. To use an installed package, add `-DPSIPIMD_USE_EXTERNAL_PACE=ON -Dpace_DIR=/prefix/lib/cmake/pace`.

```sh
cmake -S . -B build -DBUILD_TESTS=ON \
    -DPSIPIMD_ENABLE_MBX=ON -DCUSTOMIZED_MBX_DIR="$MBX_PREFIX" \
    -DPSIPIMD_ENABLE_PACE=ON -DPSIPIMD_ENABLE_QM=ON \
    -DPSIPIMD_ENABLE_PYTHON=ON -DPSIPIMD_ENABLE_PYOPENMM=ON \
    -DPython3_EXECUTABLE="$(command -v python3)"
cmake --build build --target pimd_tests --parallel 4
ctest --test-dir build -R '^pimd_(mbx|pace|python|pyopenmm|qm|evaluation|registry)' --output-on-failure
```

Use a Python installation with development files and NumPy for embedding. Install OpenMM and PyTorch in the same environment for the examples below. The QM option alone needs a Python interpreter, the toml11 submodule and a platform providing `posix_spawn_file_actions_addchdir_np`. Install the actual electronic structure program separately. Each rank needs access to its chosen library, scripts and data.

## Run a Python force field in batches

Run the [PyTorch example](examples/python/torch-pimd.json) first on CPU. With four beads, one evaluation request makes one call with four configurations in serial. On two ranks each process handles two configurations. Repeated requests, including finite-difference probes, each have their own calls.

```sh
examples=docs/modules/pimd/doc_guide/examples/python
build/psipimd -p "$examples/torch-pimd.json" -d torch-serial
mpiexec -n 2 build/psipimd -p "$examples/torch-pimd.json" -d torch-mpi -para_flag=calc_para
build/psipimd -p "$examples/openmm-md.json" -d openmm-md
```

To run a GPU potential, copy the [example script](examples/python/torch_harmonic.py) and load the network in `ForceField_parm`. Set `model.pymod_file` to that file and `model.batch_mode` to `"#batch"`. For the supplied example set `model.device` to `"cuda:0"` and make the desired GPU visible to each process. The script chooses the device. The boundary uses [contiguous NumPy arrays](../doc_design/model/python.md#callback-array-contract) on the host. Return energy and positive gradients before leaving the callback.

An optional positive `model.batch_size` limits device memory per call. With seven local beads and a limit of three the callback receives 3, 3 and 1. The default uses all local beads. Neither mode combines trajectories or ranks. Assigning more ranks per trajectory reduces the local batch width.

## Run MB-pol NPT PIMD on one GPU

Use the [batch-capable MBX-gpu plugin](../doc_design/model/mbx.md#native-cuda-batches-and-npt). From the repository root set `bundle` to its absolute runtime directory and choose a visible GPU. Input paths in the [NPT file](examples/mbx/npt.json) are relative to the example directory. Keep the [NRG coordinates](examples/mbx/input.nrg) and [CUDA settings](examples/mbx/cuda.json) there. The initial liquid coordinates come from the opendf 256-water q-SPC/Fw example. This run uses MB-pol for all force evaluations.

```sh
export OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES=0
export MBXGPU_LIBRARY="$bundle/libmbxgpu.so" MBXGPU_CUBIN="$bundle/water.cubin"
unset MBXGPU_CG_FP64 MBXGPU_CG_REFRESH MBXGPU_PCG_PRECOND
export MBXGPU_FFT=cufft MBXGPU_3B=int8
exe="$PWD/build/psipimd"
(cd docs/modules/pimd/doc_guide/examples/mbx && "$exe" -p npt.json -d water-npt -para_flag=no_para)
```

The example uses 32 normal-mode beads, Trotter, `U_BCOCB`, reduced coupling, 300 K, 1 bar and a 0.1 fs step. The 40 steps check setup and output. Choose equilibration and production lengths separately. Adjust `model.batch_size` to fit available memory. Setting it to zero runs scalar CUDA with the same [force-field parameters](examples/mbx/cpu.json) as the CPU reference. For independent edge lengths set `barostat.type="flexible"` and `barostat.constraint="Diag"`. CUDA excludes shear. To continue from a checkpoint follow the [PIMD import procedure](pimd.md#read-output-and-import-a-state).

## Run a native model

For single-GPU fixed-cell water, follow the [MBX-gpu setup and validation](../doc_design/model/mbx.md#cuda-force-evaluation).

The following short run uses two water molecules with MBX. For PACE, replace the model dictionary with the [PACE example](../doc_design/model/pace.md#pace). Supply a physical potential for production. The bundled test basis is synthetic.

```sh
python3 - <<'PY'
import json
from pathlib import Path

data = json.loads(Path("docs/modules/pimd/doc_guide/examples/water-md.json").read_text())
data["model"] = {"type": "mbx", "input_nrg": "tests/pimd/mbx/mbx_two_water.nrg",
                 "input_mbx": "tests/pimd/mbx/mbx.json"}
data["system"] = {"reader": data["model"]["type"]}
data["control"].update(ntraj=1, nstep=1, sample_interval=1)
data["output"].update(frame_interval=1, checkpoint_interval=1)
Path("native.json").write_text(json.dumps(data))
PY
build/psipimd -p native.json -d native-md
```

MBX, PACE, [PyOpenMM](../doc_design/model/python.md#openmm) and QM accept [`system.isotopes` or `system.isotope_file`](md.md#units-and-isotopes) in the real atom order of the input. For the MBX example above, set `data["system"]["isotope_file"] = "docs/modules/pimd/doc_guide/examples/fluids/isotopes.txt"` before writing the JSON to deuterate the first water molecule. For `BOpyff` and `NPTpyff`, supply masses in `ForceField_init`.

For real QM calculations use the [driver setup and template check](../doc_design/model/qm.md#prepare-a-calculation). All models use the solver's existing initialization, output and [restart rules](../doc_design/runtime.md#evaluation-service). Nested reference potentials are outside these interfaces.
