"""Plotting helpers for genome, simulation, and benchmarking results."""

from __future__ import annotations

from pathlib import Path
from typing import Any


def plot_gc_skew(positions: Any, skew_values: Any, output_path: Path | str) -> Path:
    """Save a sliding-window GC skew plot (Phase 1)."""
    raise NotImplementedError("Phase 1 plotting is scheduled for implementation.")


def plot_knockout_growth_distribution(results: Any, output_path: Path | str) -> Path:
    """Save a distribution plot of predicted relative knockout growth (Phase 3)."""
    raise NotImplementedError("Phase 3 plotting is scheduled for implementation.")


def plot_benchmark_comparison(metrics_table: Any, output_path: Path | str) -> Path:
    """Save a condition-wise comparison plot of FBA vs. GPR baseline (Phase 4)."""
    raise NotImplementedError("Phase 4 plotting is scheduled for implementation.")
