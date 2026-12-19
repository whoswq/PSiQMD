# Native MBX model

The [model factory](../../../../../src/pimd/model/ModelFactory.cpp) accepts `mbx` when the corresponding backend is enabled. Each rank owns its model. The [evaluation layer](../../../../../src/pimd/core/evaluation/Evaluation.cpp) supplies the current real-site coordinates and cell for a single configuration or a local batch sharing a cell. Select the same name in `system.reader` and `model.type`. Use `initialization.position="reference"` for the coordinates in the model input.

The adapter reports energy in hartree and positive gradients in hartree/bohr. A periodic call can request the affine derivative $W_{ab}$ in hartree for the simultaneous deformation $r_a\gets r_a+\epsilon r_b$ and $h_{aj}\gets h_{aj}+\epsilon h_{bj}$. This is the tensor consumed by the [pressure update](../solvers/npt.md). The model does not supply a Hessian or a separate cell derivative at fixed Cartesian coordinates. Invalid inputs, unsupported outputs and backend exceptions fail the evaluation. Discard all results from a failed call.

## Build options

The build options default to `OFF`. Use the [startup build procedure](../../doc_guide/startup.md#build-and-install) with the following additions.

| Option | Dependency |
| --- | --- |
| `-DPSIPIMD_ENABLE_MBX=ON -DCUSTOMIZED_MBX_DIR=/path/to/mbx-prefix` | Matching MBX headers and library under `include` and `lib` or `lib64`, double precision FFTW and C++ OpenMP. Build MBX with nlohmann/json 3.12.0 and compatible JSON ABI settings. |

The [MBX build](../../../../../src/pimd/model/mbx/CMakeLists.txt) checks the version in `include/json/json.hpp` against the [bundled header](../../../../../thirdpart/nlohmann_json/include/nlohmann/json.hpp) at configuration time. A mismatch stops configuration. The model and native calls compile together in [MbxModel.cpp](../../../../../src/pimd/model/mbx/MbxModel.cpp), which keeps the MBX and helPME headers private.

For the modified MBX 1.4.3 build, the [assembly script](../../../../../src/pimd/model/mbx/patches/assemble_mbx143.sh) extracts commit `6d6fe2c` from an existing MBX Git repository, schedules the polynomials and applies the [consolidated patch](../../../../../src/pimd/model/mbx/patches/mbx-1.4.3-modified.patch) in a new directory. Run the following from the repository root in an Intel oneAPI environment with FFTW. Set `MBX_SOURCE` to a repository containing this commit and `MBX_WORK` to a new absolute directory.

```sh
bash src/pimd/model/mbx/patches/assemble_mbx143.sh "$MBX_SOURCE" "$MBX_WORK"
(cd "$MBX_WORK" && bash build-psiqmd.sh)
```

Set `CUSTOMIZED_MBX_DIR` to `$MBX_WORK/psiqmd-avx2` for this build. CMake only links the installed library. The separate [host MPI ABI patch](../../../../../src/pimd/model/mbx/patches/mbx-1.4.3-host-mpi-abi.patch) is for MBX builds that need the host definition of `MPI_Comm` in their public headers. Always compile MBX and its consumers against matching headers. This adapter uses rank-local MBX evaluation. It does not use domain decomposition within MBX.

## MBX

Use the [NRG pair](../../../../../tests/pimd/mbx/mbx_two_water.nrg) with the [periodic settings](../../../../../tests/pimd/mbx/mbx.json) in the following model section.

```json
{
    "type": "mbx",
    "input_nrg": "tests/pimd/mbx/mbx_two_water.nrg",
    "input_mbx": "tests/pimd/mbx/mbx.json"
}
```

The adapter defaults to `input.nrg` and `mbx.json` in the working directory. Supply one NRG system in Å. The JSON file must exist. An empty object explicitly selects MBX defaults. The adapter passes the validated JSON object directly to `System::SetUpFromJson`, checks settings against the resolved configuration and reads any requested monomer, nonbonded and connectivity files at setup. The ensemble definition records resolved settings, monomer parameters, real-site order and molecule grouping. The system definition carries the actual masses.

Only real sites enter the trajectory in NRG order. The optional `rdim` must equal three times their count. Omit any old placeholder count. Default masses follow MBX, including the native mass of `D`. For substitutions use [`system.isotopes` or `system.isotope_file`](../../doc_guide/md.md#units-and-isotopes) with one label per real site. Move any previous `model.isotope_file` to `system`. Numbered labels such as `O1` retain the original NRG identity and use the element symbol for isotope matching.

Use [vacuum settings](../../../../../tests/pimd/mbx/vacuum.json) for a nonperiodic initial system. Periodic input takes MBX lattice vectors in rows in Å or three lengths and three angles in degrees. Supply a positive-diagonal upper triangular cell after transposition. For a rotated runtime cell $h=QR$, the adapter sends $Q^T r$ and the rows of $R^T$ to MBX, transforms the gradient by $Q$ and returns $-Q W_\mathrm{MBX} Q^T$ after conversion from kcal/mol. It sets real positions before updating periodic images, so MBX reconstructs whole monomers and virtual sites from the current geometry.

The [periodic settings](../../../../../tests/pimd/mbx/mbx.json) include `dipole_method`, `dipole_tolerance` and `dipole_max_it` for the internal MBX polarization solve. The adapter exposes energy, gradients and the periodic virial.

## CUDA force evaluation

Use the matching headers and static library from MBX-gpu for `CUSTOMIZED_MBX_DIR`. Build the CUDA plugin from the same sources and keep its companion libraries, water cubin and tuning files together. Set `MBXGPU_LIBRARY` to the absolute path of `libmbxgpu.so`. Add `"backend": "cuda", "device": 0` inside the existing `MBX` object in the file named by `input_mbx`. Device numbering follows `CUDA_VISIBLE_DEVICES`. A missing plugin or rejected backend setting fails the calculation.

The tested layout uses one trajectory, one rank and one visible GPU for orthorhombic MB-pol water. The CPU owns integration, MT19937 draws, checkpoints and trajectory output. The CUDA plugin evaluates the potential, including PME and polarization. MBX-gpu calls `SetPBC` inside `System::Energy` before CUDA dispatch. After setting real positions the adapter compares all nine transformed lattice entries in Å with the installed box. At exact equality the internal call alone reconstructs split monomers and virtual sites. A changed cell is installed explicitly, including when returning from a rejected cell. CPU and vacuum calls keep the explicit update. The CUDA plugin rejects skew cells.

The fused pure-water plugin retains one workspace per calling thread, including static polynomial data. The host reuses topology by ordered species. Geometry-dependent lists, stencils and polarization state are rebuilt at each evaluation. The mixed CG solve checks the FP64 residual earlier to limit errors in the search directions and still requires the configured tolerance in FP64. The original midpoint schedule exceeded the native gradient bound on two atoms in one 118-frame run. The revised schedule passed this test on an RTX 3090. This comparison covers the specified water input and trajectories.

### CUDA regression

Build the optional [CPU and CUDA comparison](../../../../../tests/pimd/mbx/cuda.cpp) with tests enabled. Set `bundle` to the absolute path of the built MBX-gpu runtime directory containing the frozen 2048-water inputs. Run from the PSiQMD root with one GPU visible.

```sh
cmake --build build --target test_pimd_mbx_cuda -j4
export MBXGPU_LIBRARY="$bundle/libmbxgpu.so" OMP_NUM_THREADS=1
unset MBXGPU_CG_FP64 MBXGPU_CG_REFRESH
python3 - "$bundle/2048_water.json" > build/mbx-cuda.json <<'PYTHON'
import json, sys
with open(sys.argv[1]) as source:
    settings = json.load(source)
settings["MBX"].update(backend="cuda", device=0)
json.dump(settings, sys.stdout)
PYTHON
build/test_pimd_mbx_cuda "$bundle/2048_water.nrg" "$bundle/2048_water.json" build/mbx-cuda.json
```

The test compares energy-only requests for a split water, a cell change and recovery after a rejected shear. It then compares the initial frame and 39 steps each of Verlet, BAOAB and OBABO at 0.25 fs with 300 K Maxwell momenta. Both models receive the same CPU-propagated coordinates. The test scales differences and norms back to kcal/mol for energy and virial and kcal/mol/Å for gradients. Each scalar energy, three-component atomic gradient and full nine-component tensor must satisfy $\lVert a-b\rVert \leq \max(10^{-9}\max(\lVert a\rVert,\lVert b\rVert),10^{-12})$. The output counts absolute-only passes in `abs_fallback` and requires `failed=0`.

### Native CUDA batches and NPT

With [automatic recovery](../../doc_guide/startup.md#retry-a-numerical-failure) enabled, the v1 adapter recognizes the exact plugin diagnostics `Non-finite CUDA batch energy`, `Non-finite CUDA batch gradient` and `Non-finite CUDA batch virial`. The ABI provides a common error code. Other plugin errors, including unknown messages and convergence failures, terminate the run.

The [256-water example](../../doc_guide/examples/mbx/npt.json) sets `model.batch_size=8`. Omission or zero retains scalar `System::Energy`. Integers from 1 to 32 select the versioned `mbx_gpu_water_batch_v1` entry point in the MBX-gpu plugin. Build the complete CUDA model bundle with CUTLASS. An older plugin without this entry point fails explicitly. Use the [launch instructions](../../doc_guide/external.md#run-mb-pol-npt-pimd-on-one-gpu).

- The batch path accepts 256 to 4096 built-in `h2o` monomers in O,H,H order. The limit is a kernel bound. Available device memory can require smaller batches. The regression case covers 256 waters. Both PME terms require a common automatic order-six mesh. Use the unmodified MB-pol interactions, mixed CG at tolerance 1e-16, cuFFT and the INT8 three-body projection. Leave `MBXGPU_CG_FP64`, `MBXGPU_CG_REFRESH` and `MBXGPU_PCG_PRECOND` unset.
- The [model](../../../../../src/pimd/model/mbx/MbxModel.cpp) converts the current cell and every real coordinate into the native frame. The plugin reconstructs whole waters and virtual sites on device. It returns energies, optional gradients and optional full virials in bead order. Each MBX virial is rotated, negated and converted as for the scalar path. The [action](../../../../../src/pimd/solver/pathintegral/Action.cpp) applies the bead weights once. Pressure stages, spring terms, thermostat draws and restart files retain the [solver contract](../solvers/pathintegral.md#pressure-stages).
- Both CUDA paths admit isotropic scaling and independent diagonal edges. A flexible `Upper` barostat requires shear support and fails at construction. At each force call all edges must exceed twice the largest configured cutoff. The plugin recalculates mesh dimensions from the current edges. At unchanged dimensions a change of lengths updates the frame and influence weights in place. A changed mesh invalidates both primary and remainder workspaces. Per-bead polarization starts from the current geometry on every call. Each bead must pass its own double-precision residual test. Failure of any bead fails the request.

Build and run the optional [model comparison](../../../../../tests/pimd/mbx/batch.cpp) and [NPT regression](../../../../../tests/pimd/mbx/npt_batch.py) with the CUDA environment set as in the launch instructions. The latter requires h5py and NumPy.

```sh
cmake --build build --target psipimd test_pimd_mbx_batch -j4
example=docs/modules/pimd/doc_guide/examples/mbx
build/test_pimd_mbx_batch "$example/input.nrg" "$example/cpu.json" "$example/cuda.json"
python3 tests/pimd/mbx/npt_batch.py build/psipimd "$example"
```

The model test compares 4+1 and 3+2 chunks, split waters, partial outputs, changed lengths, changes between 49³, 49×50×49 and 50³ meshes, and recovery after invalid input against CPU MBX with the native tolerances above. The independent pressure check compares the potential contribution to pressure times volume against a centered derivative with respect to log volume at two displacements. The integration test compares 40-step isotropic and diagonal trajectories with scalar CUDA, rejects shear and compares a 20+20-step checkpoint import with the continuous trajectory. It checks the final RNG state exactly. Short trajectories test the implementation and cannot establish equilibrium.

## Verification

```sh
cmake --build build --target psipimd test_pimd_mbx -j4
ctest --test-dir build -R '^pimd_mbx' --output-on-failure
```

- The [MBX tests](../../../../../tests/pimd/mbx/mbx.cpp) compare the adapter with [direct MBX calls](../../../../../tests/pimd/mbx/native.cpp) on water and mixed methane–water systems. The two-body cutoff must match the value MBX reads from the same file. Absolute tolerances are $10^{-11}$ hartree for energy and $10^{-10}$ in atomic units for gradients and affine derivatives. The tests also check vacuum, isotopes, NRG site order and molecule grouping, split monomers, rotation and recovery after an invalid geometry.
- For the two-water case, centered differences at $2\times10^{-5}$ and $10^{-5}$ use the opendf bounds of $5\times10^{-5}$ hartree/bohr for selected gradients and $5\times10^{-4}$ hartree for affine derivatives. Modified MBX 1.4.3 gives a maximum shear discrepancy of $1.51\times10^{-5}$ hartree, consistent with the upstream electrostatic discrepancy recorded in opendf `5cb1cca7`. The adapter preserves the native tensor. The direct comparison tests the conversion, while the finite difference exposes the accuracy limit.
- The [executable checks](../../../../../tests/pimd/runtime/external.py) compare the initial MD and two-bead NPT gradients and verify finite trajectory output. These short runs exercise the model boundary and file layout.
