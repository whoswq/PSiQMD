"""Explicit CPU-thread and working-memory controls for analysis kernels."""

from __future__ import annotations

from contextlib import contextmanager
from dataclasses import dataclass
import os
from pathlib import Path
import shutil
import tempfile
from typing import Any, Iterator


MIB = 1024 * 1024


def _available_cpu_count() -> int:
    if hasattr(os, "sched_getaffinity"):
        return max(1, len(os.sched_getaffinity(0)))
    return max(1, os.cpu_count() or 1)


@dataclass(frozen=True)
class ResourceLimits:
    """Bound concurrent workers and transient in-memory arrays.

    ``memory_mib`` is a working-set budget for explicitly allocated numerical
    temporaries. Memory-mapped sample and reduced-bias caches are excluded from
    this number because their resident pages are controlled by the operating
    system; all array kernels still process those caches in budgeted chunks.
    """

    threads: int
    memory_mib: int
    cache_directory: Path | None
    keep_cache: bool

    @property
    def memory_bytes(self) -> int:
        return self.memory_mib * MIB

    @classmethod
    def from_mapping(
        cls,
        value: Any,
        *,
        base_directory: Path,
        threads_override: int | None = None,
        memory_mib_override: int | None = None,
    ) -> "ResourceLimits":
        if value is None:
            mapping: dict[str, Any] = {}
        elif isinstance(value, dict):
            mapping = dict(value)
        else:
            raise ValueError("resources must be a JSON object.")
        allowed = {"threads", "memory_mib", "cache_directory", "keep_cache"}
        unknown = set(mapping).difference(allowed)
        if unknown:
            raise ValueError(f"resources contains unknown fields {sorted(unknown)}.")

        threads_raw = (
            threads_override
            if threads_override is not None
            else mapping.get("threads", min(4, _available_cpu_count()))
        )
        memory_raw = (
            memory_mib_override
            if memory_mib_override is not None
            else mapping.get("memory_mib", 2048)
        )
        if isinstance(threads_raw, bool) or not isinstance(threads_raw, int) or threads_raw <= 0:
            raise ValueError("resources.threads must be a positive integer.")
        available = _available_cpu_count()
        if threads_raw > available:
            raise ValueError(
                f"resources.threads={threads_raw} exceeds the {available} CPUs "
                "available to this process."
            )
        if isinstance(memory_raw, bool) or not isinstance(memory_raw, int) or memory_raw < 64:
            raise ValueError("resources.memory_mib must be an integer of at least 64 MiB.")

        cache_raw = mapping.get("cache_directory")
        cache_directory: Path | None
        if cache_raw is None:
            cache_directory = None
        elif isinstance(cache_raw, str) and cache_raw:
            candidate = Path(cache_raw)
            cache_directory = (
                candidate if candidate.is_absolute() else base_directory / candidate
            ).resolve()
        else:
            raise ValueError("resources.cache_directory must be a nonempty path string or null.")
        keep_cache = mapping.get("keep_cache", False)
        if not isinstance(keep_cache, bool):
            raise ValueError("resources.keep_cache must be boolean.")
        if keep_cache and cache_directory is None:
            raise ValueError("resources.keep_cache=true requires resources.cache_directory.")
        return cls(
            threads=int(threads_raw),
            memory_mib=int(memory_raw),
            cache_directory=cache_directory,
            keep_cache=keep_cache,
        )

    def chunk_size(
        self,
        *,
        bytes_per_sample: int,
        concurrent_tasks: int | None = None,
        maximum: int = 1_000_000,
    ) -> int:
        """Return a conservative per-task chunk size under this budget."""
        if bytes_per_sample <= 0:
            raise ValueError("bytes_per_sample must be positive.")
        tasks = self.threads if concurrent_tasks is None else concurrent_tasks
        if tasks <= 0:
            raise ValueError("concurrent_tasks must be positive.")
        usable = int(0.70 * self.memory_bytes)
        size = usable // (tasks * bytes_per_sample)
        if size < 1:
            raise MemoryError(
                "working-memory budget is too small for one numerical sample "
                f"({bytes_per_sample} bytes/sample across {tasks} tasks)."
            )
        return max(1, min(int(maximum), int(size)))

    def require_cache_space(self, workspace: Path, additional_bytes: int, label: str) -> None:
        """Fail before allocating a cache that cannot fit on its filesystem."""
        if additional_bytes < 0:
            raise ValueError("additional cache bytes must be nonnegative.")
        free = shutil.disk_usage(workspace).free
        reserve = max(64 * MIB, int(0.05 * additional_bytes))
        if additional_bytes + reserve > free:
            raise OSError(
                f"insufficient cache space for {label}: need "
                f"{additional_bytes / (1024**3):.3f} GiB plus "
                f"{reserve / (1024**3):.3f} GiB reserve, but only "
                f"{free / (1024**3):.3f} GiB is free in {workspace}."
            )

    @contextmanager
    def cache_workspace(self, prefix: str) -> Iterator[Path]:
        """Yield a unique cache directory and remove it unless retention is requested."""
        if self.cache_directory is not None:
            self.cache_directory.mkdir(parents=True, exist_ok=True)
            workspace = Path(tempfile.mkdtemp(prefix=f"{prefix}-", dir=self.cache_directory))
        else:
            workspace = Path(tempfile.mkdtemp(prefix=f"{prefix}-"))
        try:
            yield workspace
        finally:
            if not self.keep_cache:
                shutil.rmtree(workspace)

    @contextmanager
    def native_thread_scope(self, threads: int = 1) -> Iterator[None]:
        """Limit nested BLAS/OpenMP pools when outer chunk parallelism is active."""
        try:
            from threadpoolctl import threadpool_limits
        except ImportError:
            yield
            return
        with threadpool_limits(limits=threads):
            yield

    def configure_numba(self) -> bool:
        """Set Numba's worker count when it is installed."""
        try:
            import numba
        except ImportError:
            return False
        numba.set_num_threads(self.threads)
        return True
