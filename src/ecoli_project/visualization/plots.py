"""Plotting helpers for genome, simulation, and benchmarking results."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Sequence


def _ensure_parent_dir(output_path: Path | str) -> Path:
    """Resolve output path and create parent directories if needed."""
    path = Path(output_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    return path


def plot_gc_skew(
    positions: Sequence[int | float],
    skew_values: Sequence[float],
    output_path: Path | str,
    cumulative_skew: Sequence[float] | None = None,
    title: str = "Sliding-Window GC Skew (E. coli K-12 MG1655, NC_000913.3)",
) -> Path:
    """Save a sliding-window GC skew plot (and optional cumulative GC skew panel)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if len(positions) != len(skew_values) or len(positions) == 0:
        raise ValueError("positions and skew_values must be non-empty sequences of equal length.")

    out_path = _ensure_parent_dir(output_path)
    pos_mb = [float(p) / 1_000_000.0 for p in positions]

    if cumulative_skew is not None:
        if len(cumulative_skew) != len(positions):
            raise ValueError("cumulative_skew must match the length of positions.")
        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 7), sharex=True, constrained_layout=True)
        ax1.plot(pos_mb, skew_values, linewidth=0.9, color="#1f77b4", label="Window GC skew")
        ax1.axhline(0.0, color="#444444", linestyle="--", linewidth=0.8)
        ax1.set_ylabel("GC skew (G - C) / (G + C)")
        ax1.set_title(title)
        ax1.grid(alpha=0.25)

        ax2.plot(pos_mb, cumulative_skew, linewidth=1.3, color="#d62728", label="Cumulative GC skew")
        ax2.set_xlabel("Genomic Position (Mb)")
        ax2.set_ylabel("Cumulative GC skew")
        ax2.grid(alpha=0.25)
    else:
        fig, ax1 = plt.subplots(figsize=(11, 4.2), constrained_layout=True)
        ax1.plot(pos_mb, skew_values, linewidth=0.9, color="#1f77b4")
        ax1.axhline(0.0, color="#444444", linestyle="--", linewidth=0.8)
        ax1.set_xlabel("Genomic Position (Mb)")
        ax1.set_ylabel("GC skew (G - C) / (G + C)")
        ax1.set_title(title)
        ax1.grid(alpha=0.25)

    fig.savefig(out_path, dpi=200)
    plt.close(fig)
    return out_path


def plot_kmer_distribution(
    kmer_frequencies: dict[str, float],
    output_path: Path | str,
    title: str = "Trinucleotide (k=3) Frequency Distribution (NC_000913.3)",
) -> Path:
    """Save a bar chart of k-mer frequencies sorted alphabetically."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if not kmer_frequencies:
        raise ValueError("kmer_frequencies must not be empty.")

    out_path = _ensure_parent_dir(output_path)
    kmers = sorted(kmer_frequencies.keys())
    percentages = [float(kmer_frequencies[k]) * 100.0 for k in kmers]

    fig, ax = plt.subplots(figsize=(14, 5), constrained_layout=True)
    ax.bar(kmers, percentages, color="#2a7b88", edgecolor="#1b4d55", linewidth=0.5)
    ax.set_xlabel("k-mer")
    ax.set_ylabel("Frequency (%)")
    ax.set_title(title)
    ax.tick_params(axis="x", rotation=90, labelsize=8)
    ax.grid(axis="y", alpha=0.25)

    fig.savefig(out_path, dpi=200)
    plt.close(fig)
    return out_path


def plot_knockout_growth_distribution(results: Any, output_path: Path | str) -> Path:
    """Save a distribution plot of predicted relative knockout growth (Phase 3)."""
    raise NotImplementedError("Phase 3 plotting is scheduled for implementation.")


def plot_benchmark_comparison(metrics_table: Any, output_path: Path | str) -> Path:
    """Save a condition-wise comparison plot of FBA vs. GPR baseline (Phase 4)."""
    raise NotImplementedError("Phase 4 plotting is scheduled for implementation.")
