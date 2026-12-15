# Closed-path umbrella free energy

The [NH₃ example](../doc_guide/examples/umbrella/nh3.json) analyzes production windows with both [configuration MBAR](../../../../scripts/pimd/free_energy/mbar.py) and [histogram WHAM](../../../../scripts/pimd/free_energy/wham.py). The two estimators use independent free-energy solutions. Compare their profiles in a common coordinate range and with a common choice of energy zero. Differences can reflect the finite sample, histogram resolution or the projection used for cyclic windows.

The [analysis driver](../../../../scripts/pimd/free_energy/analysis.py) loads the same validated samples for either estimator. Each method solves for its own weights. The shared [histogram](../../../../scripts/pimd/free_energy/profile.py) accumulates the weighted observables and the [output writer](../../../../scripts/pimd/free_energy/output.py) publishes the profiles and diagnostics. The [window workflow](../doc_guide/umbrella.md#run-neighboring-windows) prepares the production input list and checks [stage status](../../../../scripts/pimd/umbrella/status.py) before analysis.

## Standalone analysis

Use Python 3.10 or later with NumPy, SciPy and h5py. Numba accelerates construction of the cyclic MBAR matrix when installed. Install threadpoolctl to limit nested BLAS pools. Run from the repository root. After the NH₃ workflow, the following commands analyze its production trajectories again in fresh output directories. Replace the workspace path if needed.

```sh
python3 -m scripts.pimd.free_energy.mbar --config nh3-windows/analysis/mbar.json --output results/mbar
python3 -m scripts.pimd.free_energy.wham --config nh3-windows/analysis/wham.json --output results/wham
```

For standalone calculations, save the following analysis JSON in the directory containing the nine window directories and use its path as `--config`. Paths in the file are relative to the JSON. A command-line `--output` is relative to the current directory.

```json
{
  "schema_version": 1,
  "input": {
    "parameter_glob": "window_*/production/input.json",
    "expected_windows": 9,
    "burn_frames": 40,
    "frame_stride": 1
  },
  "profile": {
    "bins": 200,
    "coordinate_range": [-1.6, 1.6],
    "report_range": [-0.85, 0.85],
    "qualification_range": [-0.95, 0.95],
    "bandwidth": 0.06
  },
  "uncertainty": {"method": "trajectory_jackknife", "retain_profiles": true},
  "resources": {"threads": 1, "memory_mib": 512},
  "output": {"directory": "results/mbar"}
}
```

[Configuration](../../../../scripts/pimd/free_energy/project.py) accepts exactly one of `input.parameter_glob` and `input.parameter_files`. The latter lists input snapshot paths. Window IDs start at zero and must be consecutive. Use `input.expected_windows` and `input.expected_trajectories` to specify the intended coverage. The [reader](../../../../scripts/pimd/free_energy/samples.py) takes each window's `trajectory_*.h5` from its snapshot directory and checks the trajectory IDs against `control.ntraj`. It validates the v5 header, raw window request and normalized definition, sample counts, steps, times, energy identities and cyclic diagnostics. Every trajectory must contain all scheduled samples. The workflow also checks successful completion and terminal checkpoints. A standalone trajectory alone cannot certify successful completion after the last scheduled sample.

Combine windows at a single temperature, with matching system, model, fixed cell or pressure settings, time step, sample interval, CV, placement and bead count. Use the same distinguished bead throughout a fixed campaign. Only Trotter paths with `free_energy` measurements are accepted. The data use Hartree atomic units with angles in radians. Sample records have their own time grid independent of optional Cartesian frames. The reader removes `burn_frames` samples and applies `frame_stride` within each trajectory. The retained interval is the product of the time step, `sample_interval` and `frame_stride`.

## Reweighting and density

The [MBAR solver](../../../../scripts/pimd/free_energy/mbar_core.py) uses one path per observation. Let $N=N_{\mathrm{bead}}$, $B_{k,s}$ be the harmonic bias at bead $s$ in window $k$ and $\beta$ the inverse thermal energy. Fixed insertion uses $b_k=\beta B_{k,s_0}$. Cyclic insertion uses $b_k=-\ln[N^{-1}\sum_s\exp(-\beta B_{k,s})]$. MBAR evaluates these reduced biases at every retained configuration for every window. The potential shared by all windows cancels. Given the unbiased weight of a path, use its distinguished bead for fixed windows or divide the weight equally among its beads for cyclic windows.

WHAM bins the distinguished coordinate directly for fixed windows. For a cyclic path sampled in window $k$, the contribution of bead $s$ to the histogram is $\omega_{k,s}=\exp(-\beta B_{k,s})/\sum_t\exp(-\beta B_{k,t})$. The identity $\exp(-b_k)\omega_{k,s}=\exp(-\beta B_{k,s})/N$ recovers the scalar harmonic window equation after summing over equivalent bead labels. Each path contributes one total count. WHAM uses harmonic biases at the bin centers and applies the resulting bin weights to all observable channels. Only complete paths enter the effective sample size (ESS). The local ESS diagnostic uses a conservative bound allowing perfect correlation of bead contributions.

The [density reconstruction](../../../../scripts/pimd/free_energy/profile.py) uses a common normalized Gaussian kernel $K$ for all channels. Let $p(x)=\langle K(x-\xi)\rangle$, $C$ denote the dimensionless [PPI force contraction](../doc_develop/theory/pathintegral.md#measurements) and $q=-\mathbf J\mathbf M^{-1}\nabla U$ denote the physical force projection. Brackets include the path and bead weights described above. In atomic units, the [PPI correction](../../../../scripts/pimd/free_energy/estimators.py) for $N>1$ is

$$p_{\mathrm{PPI}}(x)=p(x)+\langle C\rangle p(x)-\langle C K(x-\xi)\rangle+\frac{\beta^2}{12N^2}\frac{\mathrm d}{\mathrm dx}\langle q K(x-\xi)\rangle.$$

The derivative acts on the kernel at the grid point. The contraction and projection enter only after solving for the primitive weights. A single bead selects the classical profile with zero PPI correction. The profile grid uses the CV unit. The bandwidth must span at least two bins. Linear CVs use a padded grid, so samples outside the displayed range still contribute. Periodic CVs use wrapped displacements and a periodic kernel over exactly one period. The PMF is $-\beta^{-1}\ln p$ up to a constant. By default each central curve has a minimum of zero in the report range. A nonpositive density gives an undefined PMF recorded as NaN.

## Diagnostics and uncertainty

Default quality checks require connected overlap at a bidirectional threshold of $10^{-6}$, target ESS of at least 10, local ESS bound of at least 5 and positive PPI density throughout the qualification range. The qualification range contains the report range. Both default to the coordinate range. On the full working grid the default limits are 0.02 for raw normalization errors and boundary flux, 0.001 for the contraction identity and $10^{-5}$ for the integrated PPI identity. Failure of a requested check stops the analysis. These tests do not establish equilibrium. Check drift, trajectory length, equilibration cut, time step, bead count, window overlap, bandwidth and bin spacing before reporting a PMF.

The [resampling methods](../../../../scripts/pimd/free_energy/resampling.py) preserve trajectory boundaries and require matching IDs across windows. The workflow defaults to `trajectory_jackknife`. Each replicate drops one ID across all windows and re-solves the estimator. At least two independent trajectory groups are needed. The reported standard errors use the delete-one jackknife, with pointwise Student intervals. For `moving_block_bootstrap`, set `replicates` and `block_length_frames`. The bootstrap draws circular blocks separately in each trajectory, then recomputes weights and profiles for every replicate. Each trajectory must contain at least two blocks after cuts and stride. Choose a block longer than the correlation scale and check sensitivity to this choice. This method assumes trajectories from different windows can be resampled independently. Use the matched jackknife when windows inherit their initial states from neighbors.

Both methods use the central curve's additive shift for all replicates. The default confidence level is 0.95. Intervals are pointwise and require finite values in every replicate. Standalone analysis with no `uncertainty` section uses `none`, which gives a central estimate only.

The outputs are `profile.csv` (densities, PMFs in hartree and kcal/mol, local ESS and requested errors), `state_overlap.csv`, `states.csv`, `summary.json` and `run_history.json`. Set `uncertainty.retain_profiles` to keep replicate PMFs in `resampling_replicates.npz`. Each method should use a separate directory. Existing outputs are protected unless `--overwrite` explicitly requests replacement of known files. The [resource controls](../../../../scripts/pimd/free_energy/resources.py) support `--threads` and `--memory-mib` overrides. The latter is a working-array budget of at least 64 MiB. It controls chunk sizing and checks large grids. Runtime libraries and resident memory-mapped pages can raise process memory above this budget. Temporary disk arrays are removed on exit by default.

## Verification

Run `ctest --test-dir build -R '^pimd_free_energy_' --output-on-failure`. The numerical kernels and independent theory checks were adapted from opendf revision `5cb1cca7`.

- [Exact path counts](../../../../tests/pimd/free_energy/analysis.py) yield a uniform unbiased distribution over two sites at two beads. Both estimators and placements reproduce the directly summed discrete Gaussian density and its PPI correction within $2\times10^{-12}$. Further tests check a periodic branch cut, trajectory jackknife, moving blocks, a disconnected pair of windows, corrupted inputs and memory bounds.
- [Finite path enumeration](../../../../tests/pimd/free_energy/cyclic_reference.py) gives a fixed versus cyclic partition discrepancy of $2.0\times10^{-15}$ relative to a limit of $5\times10^{-14}$. The maximum gradient error is $1.42\times10^{-11}$ against a limit of $3\times10^{-10}$.
- [Two-bead quadrature](../../../../tests/pimd/free_energy/ppi_source.py) differentiates a source-dependent partition sum. The maximum relative density discrepancy is $2.06\times10^{-10}$ or less against a limit of $2\times10^{-8}$. The [double-well spectral test](../../../../tests/pimd/free_energy/double_well.py) gives fitted free-energy orders 1.98 and 4.19 for primitive and PPI approximations. This convergence result concerns the total partition function.
