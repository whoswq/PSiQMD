# Native MBX model

The [model factory](../../../../../src/pimd/model/ModelFactory.cpp) accepts `mbx` when the corresponding backend is enabled. Each rank owns its model. The [evaluation layer](../../../../../src/pimd/core/evaluation/Evaluation.cpp) supplies the current real-site coordinates and cell for one configuration at a time. Select the same name in `system.reader` and `model.type`. Use `initialization.position="reference"` for the coordinates in the model input.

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

## Verification

```sh
cmake --build build --target psipimd test_pimd_mbx -j4
ctest --test-dir build -R '^pimd_mbx' --output-on-failure
```

- The [MBX tests](../../../../../tests/pimd/mbx/mbx.cpp) compare the adapter with [direct MBX calls](../../../../../tests/pimd/mbx/native.cpp) on water and mixed methane–water systems. The two-body cutoff must match the value MBX reads from the same file. Absolute tolerances are $10^{-11}$ hartree for energy and $10^{-10}$ in atomic units for gradients and affine derivatives. The tests also check vacuum, isotopes, NRG site order and molecule grouping, split monomers, rotation and recovery after an invalid geometry.
- For the two-water case, centered differences at $2\times10^{-5}$ and $10^{-5}$ use the opendf bounds of $5\times10^{-5}$ hartree/bohr for selected gradients and $5\times10^{-4}$ hartree for affine derivatives. Modified MBX 1.4.3 gives a maximum shear discrepancy of $1.51\times10^{-5}$ hartree, consistent with the upstream electrostatic discrepancy recorded in opendf `5cb1cca7`. The adapter preserves the native tensor. The direct comparison tests the conversion, while the finite difference exposes the accuracy limit.
- The [executable checks](../../../../../tests/pimd/runtime/external.py) compare the initial MD and two-bead NPT gradients and verify finite trajectory output. These short runs exercise the model boundary and file layout.
