"""RNA secondary-structure comparison plots (Stage 7)."""

from __future__ import annotations

from pathlib import Path
from typing import Iterable

import matplotlib

matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np

from ecoli_project.rna.folding import (
    RNAMutationComparison,
    RNAFoldResult,
    ReferenceRNA,
)


def _draw_arc(
    ax: plt.Axes,
    i: int,
    j: int,
    *,
    color: str,
    linestyle: str = "-",
    linewidth: float = 1.2,
    alpha: float = 0.85,
    upward: bool = True,
) -> None:
    center = 0.5 * (i + j)
    width = float(j - i)
    height = width * 0.85
    theta1, theta2 = (0.0, 180.0) if upward else (180.0, 360.0)
    arc = mpatches.Arc(
        (center, 0.0),
        width=width,
        height=height,
        angle=0.0,
        theta1=theta1,
        theta2=theta2,
        color=color,
        linestyle=linestyle,
        linewidth=linewidth,
        alpha=alpha,
    )
    ax.add_patch(arc)


def plot_rna_structure_comparison(
    ref_rna: ReferenceRNA,
    ref_fold: RNAFoldResult,
    comparisons: Iterable[RNAMutationComparison],
    specs_positions_by_variant: dict[str, tuple[int, ...]],
    output_path: Path | str,
) -> Path:
    """Plot base-pair arc diagrams (WT vs. variants) and pairing-probability profiles."""
    comp_list = list(comparisons)
    if not comp_list:
        raise ValueError("comparisons must not be empty.")

    n = ref_rna.length_nt
    n_panels = 1 + len(comp_list) + 1  # WT + N variants + BPP curve
    fig, axes = plt.subplots(
        n_panels,
        1,
        figsize=(11.5, 2.15 * n_panels),
        sharex=True,
        gridspec_kw={"height_ratios": [1.0] * (1 + len(comp_list)) + [1.15]},
    )

    max_span = max((j - i for i, j in ref_fold.base_pairs), default=10)
    for c in comp_list:
        for i, j in c.mut_fold.base_pairs:
            max_span = max(max_span, j - i)
    y_top = max(6.0, max_span * 0.48)

    # Panel 0: Reference WT arc diagram
    ax0 = axes[0]
    for i, j in ref_fold.base_pairs:
        _draw_arc(ax0, i, j, color="#1f4e78", linewidth=1.35, alpha=0.9, upward=True)
    ax0.axhline(0.0, color="#444444", linewidth=0.8)
    ax0.set_ylim(-2.5, y_top)
    ax0.set_yticks([])
    ax0.set_title(
        f"Reference WT {ref_rna.gene_symbol} ({ref_rna.locus_tag}, strand {ref_rna.strand}, "
        f"{n} nt) — MFE = {ref_fold.mfe_kcal_mol:.2f} kcal/mol, pairs = {len(ref_fold.base_pairs)}",
        loc="left",
        fontsize=10,
        fontweight="bold",
    )

    # Variant arc panels
    variant_colors = ["#d95f02", "#7570b3", "#1b9e77", "#e7298a"]
    for idx, comp in enumerate(comp_list, start=1):
        ax = axes[idx]
        ref_set = set(ref_fold.base_pairs)
        mut_set = set(comp.mut_fold.base_pairs)

        for i, j in sorted(ref_set & mut_set):
            _draw_arc(ax, i, j, color="#1f4e78", linewidth=1.3, alpha=0.85, upward=True)
        for i, j in sorted(mut_set - ref_set):
            _draw_arc(ax, i, j, color="#d95f02", linewidth=1.45, alpha=0.92, upward=True)
        for i, j in sorted(ref_set - mut_set):
            _draw_arc(ax, i, j, color="#888888", linestyle="--", linewidth=1.0, alpha=0.7, upward=False)

        ax.axhline(0.0, color="#444444", linewidth=0.8)
        mut_positions = specs_positions_by_variant.get(comp.variant_id, ())
        for p in mut_positions:
            ax.axvline(p, color="#b2182b", linestyle=":", linewidth=1.2, alpha=0.85)
            ax.plot(p, 0.0, marker="^", color="#b2182b", markersize=6, zorder=5)

        ax.set_ylim(-y_top * 0.72, y_top)
        ax.set_yticks([])
        ax.set_title(
            f"{comp.variant_id} [{comp.mutation_notation}] — MFE = {comp.mut_mfe_kcal_mol:.2f} kcal/mol "
            f"(Δ = {comp.mfe_diff_kcal_mol:+.2f}), bp_dist = {comp.bp_distance} ({comp.structural_effect})",
            loc="left",
            fontsize=9.5,
        )

    # Legend on first variant panel
    legend_handles = [
        mpatches.Patch(color="#1f4e78", label="Conserved WT base pair (upper)"),
        mpatches.Patch(color="#d95f02", label="Newly gained pair (upper)"),
        mpatches.Patch(color="#888888", label="Lost WT pair (lower dashed)"),
    ]
    axes[1].legend(handles=legend_handles, loc="upper right", fontsize=8, frameon=True, ncol=3)

    # Bottom panel: Positional base-pairing probability profile
    ax_bpp = axes[-1]
    x_pos = np.arange(1, n + 1)
    ax_bpp.plot(
        x_pos,
        ref_fold.positional_pairing_prob,
        color="#111111",
        linewidth=2.0,
        label=f"WT {ref_rna.gene_symbol}",
    )
    for idx, comp in enumerate(comp_list):
        c_col = variant_colors[idx % len(variant_colors)]
        ls = "--" if comp.bp_distance == 0 else "-"
        ax_bpp.plot(
            x_pos,
            comp.mut_fold.positional_pairing_prob,
            color=c_col,
            linestyle=ls,
            linewidth=1.35,
            alpha=0.88,
            label=comp.variant_id,
        )
    ax_bpp.set_xlim(0.5, n + 0.5)
    ax_bpp.set_ylim(-0.05, 1.08)
    ax_bpp.set_ylabel("P(paired)", fontsize=9)
    ax_bpp.set_xlabel(f"5' -> 3' RNA nucleotide coordinate ({ref_rna.gene_symbol})", fontsize=10)
    ax_bpp.grid(alpha=0.25)
    ax_bpp.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.24),
        fontsize=8,
        ncol=3,
        frameon=True,
    )

    fig.suptitle(
        f"ViennaRNA {ref_fold.viennarna_version} Secondary-Structure Comparison: {ref_rna.gene_symbol} ({ref_rna.locus_tag})",
        fontsize=12,
        fontweight="bold",
        y=0.995,
    )
    fig.tight_layout(rect=[0, 0.03, 1, 0.985])

    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=180)
    plt.close(fig)
    return out
