# Periodic ACE force fields with libpace

The [model factory](../../../../../src/pimd/model/ModelFactory.cpp) accepts `pace` and `water_pace` when the corresponding backend is enabled. Each rank owns its model. The [evaluation layer](../../../../../src/pimd/core/evaluation/Evaluation.cpp) supplies the current Cartesian coordinates and cell for one configuration at a time. Select the same name in `system.reader` and `model.type`. Use `initialization.position="reference"` for the coordinates in the model input.

The adapter reports energy in hartree and positive gradients in hartree/bohr. A periodic call can request the affine derivative $W_{ab}$ in hartree for the simultaneous deformation $r_a\gets r_a+\epsilon r_b$ and $h_{aj}\gets h_{aj}+\epsilon h_{bj}$. This is the tensor consumed by the [pressure update](../solvers/npt.md). The model does not supply a Hessian or a separate cell derivative at fixed Cartesian coordinates. Invalid inputs, unsupported outputs and backend exceptions fail the evaluation. Discard all results from a failed call.

## Build options

The build options default to `OFF`. Use the [startup build procedure](../../doc_guide/startup.md#build-and-install) with the following additions.

| Option | Dependency |
| --- | --- |
| `-DPSIPIMD_ENABLE_PACE=ON` | The [bundled CPU libpace](../../../../../thirdpart/libpace/CMakeLists.txt) with its yaml-cpp and cnpy sources, plus C++ OpenMP. This source snapshot follows opendf `5cb1cca7`, libpace `v.2025.12.4.p1`. |
| `-DPSIPIMD_USE_EXTERNAL_PACE=ON -Dpace_DIR=/path/to/lib/cmake/pace` | With PACE enabled, use the installed `pace::pace` CMake target and its dependencies. The package must provide the recursive C-tilde evaluator. |

## PACE

The [PACE adapter](../../../../../src/pimd/model/pace/PaceModel.cpp) treats every atom as an independent center. The alias `water_pace` retains the same unconstrained topology. The following section uses a [synthetic basis](../../../../../tests/pimd/pace/probe.yace) for interface tests only.

```json
{
    "type": "pace",
    "input_xyz": "tests/pimd/pace/water.xyz",
    "potential_file": "tests/pimd/pace/probe.yace",
    "neighbor_skin": "1 angstrom"
}
```

Supply one XYZ frame in Å with an element symbol and three coordinates per line. After `BOX=` on the comment line give nine row-major entries in Å with lattice vectors in columns. If the comment has no cell, supply `model.boxL` for a cubic box. Optional `rdim` must equal three times the atom count. The default masses use the element table's average column. The default neighbor skin is 1 Å. Numeric lengths in the model section use bohr.

Use a C-tilde `.ace` or `.yace` potential with energies in eV and lengths in Å. A [JSON wrapper](../../../../../tests/pimd/pace/probe.json) may select a basis relative to its own directory and add a nearest-oxygen correction for each H. With $t$ equal to the H–O distance scaled between `inner_A` and `outer_A` and clipped to $[0,1]$, the extra energy in eV is `core_eV` times $1-10t^3+15t^4-6t^5$. Its gradient and affine derivative use the same nearest image. The basis already contains the water energy offset. The ensemble definition includes the actual basis text and any active gate parameters.

The adapter caches a [Verlet list](../../../../../src/pimd/model/support/neighbor_list.h) per bead and evaluation purpose. It enumerates every image within the cutoff, including nonzero images of the center in short cells. Self-images contribute to the affine derivative and cancel in the Cartesian gradient. Each OpenMP worker owns a basis and derivative buffers. Set `OMP_NUM_THREADS` explicitly to parallelize centers. With no budget or inside a parallel region the adapter uses a single worker. A worker exception propagates after the team joins.

## Verification

Run these checks in a test build with PACE enabled. The two optional LAMMPS comparisons report a skip when their potential files are unavailable.

```sh
cmake --build build --target psipimd test_pimd_pace -j4
PSIQMD_PACE_WATER_MODEL=/path/to/H2O_pot.yace \
PSIQMD_PACE_CU_MODEL=/path/to/Cu-PBE-core-rep.ace \
ctest --test-dir build -R '^pimd_pace' --output-on-failure
```

- The [PACE tests](../../../../../tests/pimd/pace/pace.cpp) check gradients and all nine strain derivatives at two increments, the quintic correction, image multiplicity, cache reuse, failures and both factory names. The optional references are LAMMPS 22 Jul 2025 Update 4 `pair_style pace`, `units metal`, `run 0` from opendf `5cb1cca7`. The bounds are $10^{-10}$ eV for energy, $10^{-9}$ eV/Å for forces and $10^{-9}$ eV for affine derivatives. Both potential files passed with two OpenMP threads. The table gives the maximum absolute differences.
- The [executable checks](../../../../../tests/pimd/runtime/external.py) compare the initial MD and two-bead NPT gradients and verify finite trajectory output. These short runs exercise the model boundary and file layout.

| LAMMPS comparison | Energy (eV) | Force (eV/Å) | Affine derivative (eV) |
| --- | ---: | ---: | ---: |
| `H2O_pot.yace`, [water](../../../../../tests/pimd/pace/water.xyz) | 2.13e-14 | 4.61e-14 | 7.63e-14 |
| `Cu-PBE-core-rep.ace`, [copper](../../../../../tests/pimd/pace/cu.xyz) | 8.88e-15 | 8.22e-15 | 1.31e-14 |
