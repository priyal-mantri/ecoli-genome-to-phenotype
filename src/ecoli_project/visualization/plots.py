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


def plot_gpr_breakdown(
    gpr_metrics: dict[str, Any],
    output_path: Path | str,
    title: str = "iML1515 Gene-Protein-Reaction (GPR) Rule Classification",
) -> Path:
    """Save a bar chart summarizing reaction GPR Boolean rule categories (Phase 2)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out_path = _ensure_parent_dir(output_path)
    categories = [
        ("Single gene", int(gpr_metrics.get("gpr_single_gene", 0))),
        ("Complex (AND only)", int(gpr_metrics.get("gpr_only_and", 0))),
        ("Isoenzymes (OR only)", int(gpr_metrics.get("gpr_only_or", 0))),
        ("Combined (AND + OR)", int(gpr_metrics.get("gpr_combined_and_or", 0))),
        ("No GPR rule", int(gpr_metrics.get("reactions_without_gpr", 0))),
    ]
    labels = [c[0] for c in categories]
    counts = [c[1] for c in categories]
    colors = ["#2b6cb0", "#319795", "#d69e2e", "#c53030", "#718096"]

    fig, ax = plt.subplots(figsize=(9, 4.8), constrained_layout=True)
    bars = ax.bar(labels, counts, color=colors, edgecolor="#1a202c", linewidth=0.6)
    for bar, count in zip(bars, counts):
        ax.text(
            bar.get_x() + bar.get_width() / 2.0,
            bar.get_height() + max(counts, default=1) * 0.015,
            f"{count:,}",
            ha="center",
            va="bottom",
            fontsize=9,
        )
    ax.set_ylabel("Number of Reactions")
    ax.set_title(title)
    ax.set_ylim(0, max(counts, default=1) * 1.12)
    ax.tick_params(axis="x", rotation=15)
    ax.grid(axis="y", alpha=0.25)

    fig.savefig(out_path, dpi=200)
    plt.close(fig)
    return out_path


def plot_functional_subsystems(
    subsystem_rows: list[dict[str, Any]],
    output_path: Path | str,
    top_n: int = 20,
    title: str = "Top Metabolic Subsystems in iML1515 (Reaction Counts)",
) -> Path:
    """Save a horizontal bar chart of the top ``top_n`` subsystems by reaction count (Phase 2)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if not subsystem_rows:
        raise ValueError("subsystem_rows must not be empty.")

    out_path = _ensure_parent_dir(output_path)
    top_rows = subsystem_rows[:top_n][::-1]
    labels = [str(r["subsystem"]) for r in top_rows]
    with_gpr = [int(r["reactions_with_gpr"]) for r in top_rows]
    without_gpr = [int(r["reactions_without_gpr"]) for r in top_rows]

    fig, ax = plt.subplots(figsize=(10.5, 7.5), constrained_layout=True)
    ax.barh(labels, with_gpr, color="#2a7b88", label="With GPR rule")
    ax.barh(labels, without_gpr, left=with_gpr, color="#a0aec0", label="Without GPR rule")
    ax.set_xlabel("Number of Reactions")
    ax.set_title(title)
    ax.legend(loc="lower right")
    ax.grid(axis="x", alpha=0.25)

    fig.savefig(out_path, dpi=200)
    plt.close(fig)
    return out_path


def plot_genome_model_coverage(
    mapping_stats: dict[str, Any],
    output_path: Path | str,
    title: str = "NC_000913.3 Reference Genome vs. iML1515 Gene Coverage",
) -> Path:
    """Save a two-panel summary of genome coverage and model gene matching (Phase 2)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out_path = _ensure_parent_dir(output_path)
    matched = int(mapping_stats["matched_genes"])
    genome_only = int(mapping_stats["reference_genes_absent_from_model"])
    model_only = int(mapping_stats["unmatched_model_genes"])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5), constrained_layout=True)

    bars1 = ax1.bar(
        ["Matched in iML1515", "Not in iML1515"],
        [matched, genome_only],
        color=["#2f855a", "#cbd5e0"],
        edgecolor="#1a202c",
        linewidth=0.6,
    )
    max1 = max(matched, genome_only, 1)
    ax1.set_title("NC_000913.3 Locus Coverage")
    ax1.set_ylabel("Reference Genome Loci")
    ax1.set_ylim(0, max1 * 1.15)
    for bar, val in zip(bars1, [matched, genome_only]):
        ax1.text(
            bar.get_x() + bar.get_width() / 2.0,
            val + max1 * 0.02,
            f"{val:,}",
            ha="center",
            fontsize=9,
        )
    ax1.grid(axis="y", alpha=0.25)

    bars2 = ax2.bar(
        ["Matched to NC_000913.3", "Model-only"],
        [matched, model_only],
        color=["#2b6cb0", "#dd6b20"],
        edgecolor="#1a202c",
        linewidth=0.6,
    )
    max2 = max(matched, model_only, 1)
    ax2.set_title("iML1515 Gene Mapping")
    ax2.set_ylabel("Model Gene Entries")
    ax2.set_ylim(0, max2 * 1.15)
    for bar, val in zip(bars2, [matched, model_only]):
        ax2.text(
            bar.get_x() + bar.get_width() / 2.0,
            val + max2 * 0.02,
            f"{val:,}",
            ha="center",
            fontsize=9,
        )
    ax2.grid(axis="y", alpha=0.25)

    fig.suptitle(title, fontsize=12)
    fig.savefig(out_path, dpi=200)
    plt.close(fig)
    return out_path


def plot_knockout_growth_distribution(results: Any, output_path: Path | str) -> Path:
    """Save a distribution plot of predicted relative knockout growth (Phase 3)."""
    raise NotImplementedError("Phase 3 plotting is scheduled for implementation.")


def plot_benchmark_comparison(metrics_table: Any, output_path: Path | str) -> Path:
    """Save a condition-wise comparison plot of FBA vs. GPR baseline (Phase 4)."""
    raise NotImplementedError("Phase 4 plotting is scheduled for implementation.")
