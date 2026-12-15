# Scalar collective variables

The [registry](../../../../../src/pimd/solver/cv/CvRegistry.cpp) reads `solver.umbrella.reaction_coordinate` once and validates it against `coordinate_layout`, the system dimension and the physical boundary conditions. The [coordinate](../../../../../src/pimd/solver/cv/ScalarCollectiveVariable.h) holds the immutable definition of a scalar function $\xi(\mathbf R,\mathbf h)$ on one bead. The [evaluation](../../../../../src/pimd/solver/cv/ScalarCollectiveVariable.cpp) fills a caller-owned workspace with the value, a sparse Jacobian $\mathbf J=\partial\xi/\partial\mathbf R$ and, where supported, the response to uniform dilation

$$a_\xi=\left.\frac{\mathrm d}{\mathrm d\lambda}\xi(\mathrm e^\lambda\mathbf R,\mathrm e^\lambda\mathbf h)\right|_{\lambda=0}.$$

The workspace combines repeated components of the Jacobian. Read its entries before the next evaluation and discard them on failure. The coordinate evaluation has no window, bead-placement or mass dependence. The [bias](../../../../../src/pimd/solver/bias/HarmonicSingleInsertionUmbrella.cpp) uses the physical masses when projecting the physical force.

## Definitions

The scalar definitions and stable type IDs follow opendf `5cb1cca7`. Atom and component indices start at zero. Set `coordinate_layout` to `cartesian_atoms` for three-dimensional atoms or `generalized_coordinates` for reduced coordinates. Only the Cartesian layout supports atom selections. Each entry in an `atoms` array must be distinct. The stored definition records the order of the selection, the resolved defaults and `implementation_version` 1 on every node.

| Type | ID | Selection and value | Uniform response |
| --- | --- | --- | --- |
| `distance_difference` | 0 | `atoms: [A,B,H]` gives the H–A distance minus the H–B distance | $\xi$ |
| `coordinate_component` | 1 | `coordinate_index` in the flat component array, with optional `value_kind` of `length` (default), `angle` or `dimensionless` | $\xi$ for Cartesian components, unsupported for generalized components |
| `distance` | 2 | `atoms: [A,B]` gives the A–B distance | $\xi$ |
| `angle` | 3 | `atoms: [A,B,C]` gives the internal angle at B, in radians | 0 |
| `dihedral` | 4 | `atoms: [A,B,C,D]` gives the oriented angle about B–C, periodic with period $2\pi$ | 0 |
| `linear_combination` | 5 | `offset` (default 0) plus the sum of `coefficient` times `coordinate` over nonempty `terms` | Weighted sum of child responses, excluding the offset |
| `signed_plane_distance` | 6 | `atoms: [P,A,B,C]` gives the signed height of P above the oriented plane ABC | $\xi$ |

A linear combination requires a common value kind and linear value domains for all terms. Children may nest to depth 16. A child without a defined uniform response precludes use with the isotropic piston. An absolute Cartesian component is undefined under periodic boundaries.

Values, offsets and window centers can be signed. Numbers use atomic units, with radians for angles. Strings accept length units such as `bohr` or `angstrom`, angles in `rad` or `deg`, and `1` for dimensionless values. The spring constant is nonnegative, in energy per squared coordinate unit, for example `10 kcal/mol/angstrom^2` or `1 hartree/rad^2`. A bare energy unit also applies to dimensionless values and angles in radians.

## Geometry and derivatives

In a periodic cell the columns of $\mathbf h$ are lattice vectors in bohr. The [lattice search](../../../../../src/pimd/core/math/PeriodicCell.cpp) uses the two nearest distinct translations of each bond for CVs. Given their squared distances $u\le v$, it rejects $v-u\le 10^{-12}(\lVert\mathbf h\rVert_\mathrm F^2+v)$ because a tie can make the Jacobian ambiguous. The force field retains its own deterministic tie rule. This test detects ties at the evaluated configuration only. Equal lengths of two different bonds are allowed.

Angles use two bonds from the common vertex. A dihedral uses three successive nearest-image bonds $\mathbf a,\mathbf b,\mathbf c$ from A to D. With $\mathbf n=\mathbf a\times\mathbf b$, $\mathbf m=\mathbf b\times\mathbf c$, the signed angle is

$$\xi=\operatorname{atan2}\left((\mathbf n\times\mathbf m)\cdot\mathbf b/|\mathbf b|,\mathbf n\cdot\mathbf m\right).$$

For a signed height the three displacements $\mathbf r,\mathbf u,\mathbf v$ point from A to P, B and C respectively. The height is $\mathbf r\cdot(\mathbf u\times\mathbf v)/|\mathbf u\times\mathbf v|$. Exchanging two plane atoms reverses the sign in vacuum. In periodic cells the first plane atom also determines the common image origin.

Every geometric coordinate accepts a positive `geometry_epsilon` (default $10^{-12}$ bohr). An internal angle, dihedral or plane height additionally accepts `sine_epsilon` in $(0,1)$ with default $10^{-12}$. The calculation fails if a defining bond length or a plane sine is at or below its threshold. The point whose height is measured can lie on the plane.

## Verification

The [pimd_cv test](../../../../../tests/pimd/cv/cv.cpp) checks analytic values and unit conversions within $10^{-12}(1+|x_\mathrm{ref}|)$. It checks the Cartesian Jacobians and isotropic responses by centered differences with increments $10^{-5}$ and $10^{-6}$ and tolerance $5\times10^{-9}(1+|x_\mathrm{ref}|)$. Tests include independent triclinic lattice translations, the dihedral sign, atom permutations, coincident distances, singular geometries, ambiguous images and invalid compositions.
