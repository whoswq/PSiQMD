"""Fast common-histogram reconstruction of primitive and complete PPI PMFs."""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Any

import numpy as np
from scipy.ndimage import gaussian_filter1d

from .estimators import ppi_density as combine_density

from .resources import ResourceLimits
from .project import ProfileConfig, QualityConfig
from .samples import SampleStore


@dataclass(frozen=True)
class SpatialProfile:
    coordinate: np.ndarray
    primitive_density: np.ndarray
    ppi_density: np.ndarray
    contraction_density: np.ndarray
    force_density: np.ndarray
    flux_derivative: np.ndarray
    covariance_correction: np.ndarray
    primitive_pmf: np.ndarray
    ppi_pmf: np.ndarray
    local_frame_ess_lower_bound: np.ndarray
    diagnostics: dict[str, Any]


def _histogram_indices(
    values: np.ndarray,
    lower: float,
    width: float,
    bins: int,
) -> np.ndarray:
    indices = np.floor((values - lower) / width).astype(np.int64)
    on_upper_edge = (indices == bins) & np.isclose(
        values, lower + bins * width, rtol=0.0, atol=16.0 * np.finfo(float).eps
    )
    indices[on_upper_edge] = bins - 1
    invalid = (indices < 0) | (indices >= bins)
    if np.any(invalid):
        outside = values[invalid]
        raise ValueError(
            "reaction coordinate lies outside the working histogram domain; "
            f"observed [{float(np.min(outside)):.8g}, "
            f"{float(np.max(outside)):.8g}]."
        )
    return indices


def profile_working_grid(
    store: SampleStore, config: ProfileConfig, resources: ResourceLimits
) -> tuple[np.ndarray, np.ndarray, slice]:
    lower, upper = config.coordinate_range
    width = (upper - lower) / config.bins
    # Bound the common primitive, contraction, flux, ESS and convolution
    # arrays before building the grid, including padding for outlying CVs.
    if 8 * 32 * config.bins > resources.memory_bytes:
        raise MemoryError("histogram grid exceeds resources.memory_mib")
    if store.coordinate_topology == "periodic":
        if store.coordinate_period is None:
            raise RuntimeError("periodic CV is missing its period.")
        if not np.isclose(
            upper - lower,
            store.coordinate_period,
            rtol=1.0e-12,
            atol=1.0e-13,
        ):
            raise ValueError("periodic profile.coordinate_range must span exactly one CV period.")
        edges = np.linspace(lower, upper, config.bins + 1)
        centers = 0.5 * (edges[:-1] + edges[1:])
        return edges, centers, slice(0, config.bins)

    observed_min = float(np.min(store.coordinate))
    observed_max = float(np.max(store.coordinate))
    kernel_padding = config.kernel_truncate_sigma * config.bandwidth
    left_span = max(0.0, lower - observed_min) + kernel_padding
    right_span = max(0.0, observed_max - upper) + kernel_padding
    padding_bins = int(math.ceil(max(left_span, right_span) / width))
    working_bins = config.bins + 2 * padding_bins
    if 8 * 32 * working_bins > resources.memory_bytes:
        raise MemoryError("padded histogram grid exceeds resources.memory_mib")
    working_lower = lower - padding_bins * width
    edges = working_lower + width * np.arange(working_bins + 1)
    centers = 0.5 * (edges[:-1] + edges[1:])
    return (
        edges,
        centers,
        slice(padding_bins, padding_bins + config.bins),
    )


def _symmetrize(
    coordinate: np.ndarray,
    center: float,
    density: np.ndarray,
    contraction: np.ndarray,
    force: np.ndarray,
    derivative: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    reflected = 2.0 * center - coordinate[::-1]
    if not np.allclose(coordinate, reflected, rtol=0.0, atol=1.0e-12):
        raise ValueError("even symmetry projection requires a grid symmetric about its center.")
    return (
        0.5 * (density + density[::-1]),
        0.5 * (contraction + contraction[::-1]),
        0.5 * (force - force[::-1]),
        0.5 * (derivative + derivative[::-1]),
    )


def _minimum_shifted_pmf(
    density: np.ndarray,
    beta: float,
    report: np.ndarray,
    zero_reference: str,
) -> np.ndarray:
    result = np.full(density.shape, np.nan, dtype=np.float64)
    positive = density > 0.0
    result[positive] = -np.log(density[positive]) / beta
    if zero_reference == "minimum":
        if not np.any(np.isfinite(result[report])):
            raise ValueError("PMF report range contains no finite density.")
        result -= float(np.nanmin(result[report]))
    elif zero_reference != "none":
        raise RuntimeError(f"unsupported PMF zero reference {zero_reference!r}.")
    return result


def _finish_profile(
    store: SampleStore,
    profile_config: ProfileConfig,
    quality: QualityConfig,
    *,
    edges: np.ndarray,
    working_centers: np.ndarray,
    formal_slice: slice,
    mass: np.ndarray,
    contraction_mass: np.ndarray,
    force_mass: np.ndarray,
    squared_component_mass: np.ndarray,
    mean_contraction: float,
    outside_formal_mass: float,
    histogram_chunk_frames: int,
) -> SpatialProfile:
    """Apply the common Gaussian/PPI reconstruction to histogram moments."""
    width = float(edges[1] - edges[0])
    working_bins = working_centers.size
    beads = store.observable_bead_count
    periodic = store.coordinate_topology == "periodic"
    sigma_bins = profile_config.bandwidth / width
    mode = "wrap" if periodic else "constant"
    truncate = profile_config.kernel_truncate_sigma
    primitive_raw = gaussian_filter1d(
        mass / width,
        sigma_bins,
        mode=mode,
        truncate=truncate,
    )
    contraction_raw = gaussian_filter1d(
        contraction_mass / width,
        sigma_bins,
        mode=mode,
        truncate=truncate,
    )
    force_raw = gaussian_filter1d(
        force_mass / width,
        sigma_bins,
        mode=mode,
        truncate=truncate,
    )
    force_derivative_raw = (
        gaussian_filter1d(
            force_mass / width,
            sigma_bins,
            order=1,
            mode=mode,
            truncate=truncate,
        )
        / width
    )
    if profile_config.symmetry_type == "even":
        (
            primitive_raw,
            contraction_raw,
            force_raw,
            force_derivative_raw,
        ) = _symmetrize(
            working_centers,
            profile_config.symmetry_center,
            primitive_raw,
            contraction_raw,
            force_raw,
            force_derivative_raw,
        )
    primitive_integral = float(np.sum(primitive_raw) * width)
    contraction_integral = float(np.sum(contraction_raw) * width)
    flux_prefactor, covariance, flux_derivative, ppi_raw = combine_density(
        store.beta,
        store.bead_count,
        primitive_raw,
        contraction_raw,
        mean_contraction,
        force_derivative_raw,
    )
    ppi_integral = float(np.sum(ppi_raw) * width)
    derivative_integral = float(np.sum(flux_derivative) * width)
    boundary_flux = 0.0 if periodic else float(flux_prefactor * (force_raw[-1] - force_raw[0]))
    integral_identity = (
        primitive_integral
        + mean_contraction * primitive_integral
        - contraction_integral
        + boundary_flux
        if store.bead_count > 1
        else primitive_integral
    )
    integral_identity_residual = abs(ppi_integral - integral_identity)
    contraction_identity_residual = abs(
        contraction_integral - mean_contraction * primitive_integral
    )
    if primitive_integral <= 0.0 or ppi_integral <= 0.0:
        raise ValueError("primitive or PPI profile has nonpositive raw integral.")
    if abs(primitive_integral - 1.0) > quality.maximum_primitive_normalization_error:
        raise ValueError(
            "primitive raw normalization error exceeds the configured limit: "
            f"{abs(primitive_integral - 1.0):.8g}."
        )
    if store.bead_count > 1 and abs(ppi_integral - 1.0) > quality.maximum_ppi_normalization_error:
        raise ValueError(
            "PPI raw normalization error exceeds the configured limit: "
            f"{abs(ppi_integral - 1.0):.8g}."
        )
    if contraction_identity_residual > quality.maximum_contraction_identity_residual:
        raise ValueError(
            "contraction integral identity residual exceeds the configured "
            f"limit: {contraction_identity_residual:.8g}."
        )
    if abs(boundary_flux) > quality.maximum_boundary_flux:
        raise ValueError(
            "PPI boundary flux exceeds the configured limit: " f"{abs(boundary_flux):.8g}."
        )
    if integral_identity_residual > quality.maximum_integral_identity_residual:
        raise ValueError(
            "PPI integral identity residual exceeds the configured limit: "
            f"{integral_identity_residual:.8g}."
        )

    # Binned Cauchy bound: treating all beads in one path as maximally
    # correlated multiplies the component-level squared contribution by P.
    offsets = np.arange(
        -int(truncate * sigma_bins + 0.5),
        int(truncate * sigma_bins + 0.5) + 1,
        dtype=np.float64,
    )
    kernel_sum = float(np.sum(np.exp(-0.5 * np.square(offsets / sigma_bins))))
    squared_kernel_sum = float(np.sum(np.exp(-np.square(offsets / sigma_bins))))
    ess_numerator = gaussian_filter1d(mass, sigma_bins, mode=mode, truncate=truncate) * kernel_sum
    ess_denominator = (
        gaussian_filter1d(
            squared_component_mass,
            sigma_bins / math.sqrt(2.0),
            mode=mode,
            truncate=truncate * math.sqrt(2.0),
        )
        * squared_kernel_sum
        * beads
    )
    local_ess = np.zeros_like(ess_numerator)
    supported = ess_denominator > 0.0
    local_ess[supported] = np.square(ess_numerator[supported]) / ess_denominator[supported]

    coordinate = working_centers[formal_slice].copy()
    primitive_raw = primitive_raw[formal_slice].copy()
    contraction_raw = contraction_raw[formal_slice].copy()
    force_raw = force_raw[formal_slice].copy()
    flux_derivative = flux_derivative[formal_slice].copy()
    covariance = covariance[formal_slice].copy()
    ppi_raw = ppi_raw[formal_slice].copy()
    local_ess = local_ess[formal_slice].copy()
    primitive_density = primitive_raw / primitive_integral
    ppi_density = ppi_raw / ppi_integral
    qualification = (coordinate >= profile_config.qualification_range[0]) & (
        coordinate <= profile_config.qualification_range[1]
    )
    report = (coordinate >= profile_config.report_range[0]) & (
        coordinate <= profile_config.report_range[1]
    )
    if not np.any(qualification) or not np.any(report):
        raise ValueError("profile grid does not contain qualification/report points.")
    minimum_local_ess = float(np.min(local_ess[qualification]))
    if minimum_local_ess < quality.minimum_local_ess:
        raise ValueError(
            "conservative local complete-frame ESS lower bound is below the "
            f"configured minimum: {minimum_local_ess:.8g} < "
            f"{quality.minimum_local_ess:.8g}."
        )
    if quality.require_positive_ppi and np.any(ppi_density[qualification] <= 0.0):
        invalid = np.flatnonzero(qualification & (ppi_density <= 0.0))
        raise ValueError("PPI density is nonpositive in qualified bins " f"{invalid.tolist()}.")
    primitive_pmf = _minimum_shifted_pmf(
        primitive_density,
        store.beta,
        report,
        profile_config.zero_reference,
    )
    ppi_pmf = _minimum_shifted_pmf(
        ppi_density,
        store.beta,
        report,
        profile_config.zero_reference,
    )
    diagnostics: dict[str, Any] = {
        "histogram_bins": profile_config.bins,
        "working_histogram_bins": working_bins,
        "bin_width": width,
        "bandwidth": profile_config.bandwidth,
        "kernel_truncate_sigma": truncate,
        "histogram_chunk_frames": histogram_chunk_frames,
        "outside_formal_coordinate_mass": outside_formal_mass,
        "mean_contraction": mean_contraction,
        "flux_prefactor": flux_prefactor,
        "primitive_raw_integral": primitive_integral,
        "ppi_raw_integral": ppi_integral,
        "contraction_integral": contraction_integral,
        "derivative_integral": derivative_integral,
        "boundary_flux": boundary_flux,
        "contraction_integral_identity_residual": (contraction_identity_residual),
        "ppi_integral_identity_residual": integral_identity_residual,
        "minimum_ppi_density_qualification": float(np.min(ppi_density[qualification])),
        "minimum_local_frame_ess_lower_bound": minimum_local_ess,
        "local_ess_definition": ("binned_gaussian_cauchy_lower_bound_complete_frames"),
        "ppi_applied": store.bead_count > 1,
        "symmetry": profile_config.symmetry_type,
        "zero_reference": profile_config.zero_reference,
    }
    return SpatialProfile(
        coordinate=coordinate,
        primitive_density=primitive_density,
        ppi_density=ppi_density,
        contraction_density=contraction_raw / primitive_integral,
        force_density=force_raw / primitive_integral,
        flux_derivative=flux_derivative / primitive_integral,
        covariance_correction=covariance / primitive_integral,
        primitive_pmf=primitive_pmf,
        ppi_pmf=ppi_pmf,
        local_frame_ess_lower_bound=local_ess,
        diagnostics=diagnostics,
    )


class ProfileHistogram:
    """Accumulate weighted bead observables on one common grid for all channels."""

    def __init__(self, store: SampleStore, config: ProfileConfig, resources: ResourceLimits):
        self.store = store
        self.config = config
        self.edges, self.centers, self.formal = profile_working_grid(store, config, resources)
        self.mass, self.contraction, self.force, self.squared = np.zeros((4, self.centers.size))
        self.chunk = resources.chunk_size(
            bytes_per_sample=8 * (8 * store.observable_bead_count + 16),
            concurrent_tasks=1,
            maximum=250_000,
        )

    def blocks(self):
        for start in range(0, self.store.sample_count, self.chunk):
            yield slice(start, min(start + self.chunk, self.store.sample_count))

    def indices(self, rows: slice):
        coordinate = self.store.coordinate[rows]
        if self.store.coordinate_topology == "periodic":
            lower, upper = self.config.coordinate_range
            coordinate = (coordinate - lower) % (upper - lower) + lower
        return _histogram_indices(
            coordinate, self.edges[0], self.edges[1] - self.edges[0], self.centers.size
        )

    def add(self, rows: slice, indices: np.ndarray, weights: np.ndarray):
        weights = np.broadcast_to(weights, indices.shape)
        if not np.all(np.isfinite(weights)) or np.any(weights < 0):
            raise ValueError("target weights must be finite and nonnegative")

        def counts(values):
            return np.bincount(indices.ravel(), weights=values.ravel(), minlength=self.centers.size)

        self.mass += counts(weights)
        self.contraction += counts(weights * self.store.contraction[rows, None])
        self.force += counts(weights * self.store.force_projection[rows])
        self.squared += counts(weights**2)

    def finish(self, quality: QualityConfig) -> SpatialProfile:
        total = self.mass.sum()
        if not np.isclose(total, 1.0, rtol=0, atol=5e-10):
            raise ValueError(f"target weights must sum to one, got {total:.17g}")
        return _finish_profile(
            self.store,
            self.config,
            quality,
            edges=self.edges,
            working_centers=self.centers,
            formal_slice=self.formal,
            mass=self.mass,
            contraction_mass=self.contraction,
            force_mass=self.force,
            squared_component_mass=self.squared,
            mean_contraction=float(self.contraction.sum()),
            outside_formal_mass=float(total - self.mass[self.formal].sum()),
            histogram_chunk_frames=self.chunk,
        )
