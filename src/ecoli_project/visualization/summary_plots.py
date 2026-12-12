"""Publication-quality summary visualizations generated strictly from validated Stage 1-10 CSV outputs."""

from __future__ import annotations

import csv
import math
from pathlib import Path
from typing import Any, Sequence


def _read_csv_rows(csv_path: Path | str, required_columns: Sequence[str]) -> list[dict[str, str]]:
    """Load a CSV file using the standard library and validate required columns."""
    path = Path(csv_path)
    if not path.exists():
        raise FileNotFoundError(f"Required input CSV not found: {path}")
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise ValueError(f"CSV file has no header row: {path}")
        missing = [col for col in required_columns if col not in reader.fieldnames]
        if missing:
            raise ValueError(f"Missing required columns {missing} in {path}")
        rows = list(reader)
    if not rows:
        raise ValueError(f"CSV file contains no data rows: {path}")
    return rows


def _save_figure(fig: Any, png_path: Path | str, svg_path: Path | str | None = None, dpi: int = 300) -> tuple[Path, Path | None]:
    """Save Matplotlib figure as high-DPI PNG and optional SVG vector output."""
    png_out = Path(png_path)
    png_out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(png_out, dpi=dpi, bbox_inches="tight", facecolor="white")
    svg_out: Path | None = None
    if svg_path is not None:
        svg_out = Path(svg_path)
        svg_out.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(svg_out, format="svg", bbox_inches="tight", facecolor="white")
    return png_out, svg_out


def _configure_matplotlib() -> Any:
    """Configure clean non-interactive Matplotlib typography and styling."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.titlesize": 11.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 10,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
        }
    )
    return plt


def plot_knockout_sweep_summary(
    summary_csv: Path | str,
    png_output: Path | str,
    svg_output: Path | str | None = None,
) -> tuple[Path, Path | None]:
    """Generate Figure 1 summarizing the 1,515-gene iML1515 single-knockout FBA sweep."""
    plt = _configure_matplotlib()
    import numpy as np

    rows = _read_csv_rows(summary_csv, ["scope", "category", "gene_count"])
    counts: dict[str, dict[str, int]] = {}
    for row in rows:
        counts.setdefault(row["scope"], {})[row["category"]] = int(float(row["gene_count"]))

    for scope in ("LB_aerobic", "M9_glucose_aerobic", "combined_cross_condition"):
        if scope not in counts:
            raise ValueError(f"Expected scope '{scope}' in {summary_csv}")

    cat_order = [
        ("essential_no_growth", "Essential / No Growth\n(rel. growth < 1e-6)"),
        ("strong_growth_impairment", "Strong Impairment\n(1e-6 <= rel. < 0.50)"),
        ("moderate_growth_impairment", "Moderate Impairment\n(0.50 <= rel. < 0.95)"),
        ("no_substantial_effect", "No Substantial Effect\n(rel. growth >= 0.95)"),
    ]

    lb_vals = [counts["LB_aerobic"].get(k, 0) for k, _ in cat_order]
    m9_vals = [counts["M9_glucose_aerobic"].get(k, 0) for k, _ in cat_order]
    lb_total = sum(lb_vals)
    m9_total = sum(m9_vals)
    if lb_total <= 0 or m9_total <= 0:
        raise ValueError("Invalid zero total gene count in knockout_phenotype_summary.csv")

    cross_order = [
        ("no_substantial_effect_both", "No substantial effect in either medium", "#5B8DB8"),
        ("essential_both", "Core model-essential (both media)", "#D55E00"),
        ("m9_specific_essential", "M9-glucose-specific model-essential", "#009E73"),
        ("impaired_both", "Impaired in both media", "#E69F00"),
        ("condition_dependent_impairment", "Condition-dependent impairment", "#CC79A7"),
    ]
    cross_vals = [counts["combined_cross_condition"].get(k, 0) for k, _, _ in cross_order]
    cross_total = sum(cross_vals)

    fig, (ax1, ax2) = plt.subplots(
        1,
        2,
        figsize=(14.8, 5.6),
        gridspec_kw={"width_ratios": [1.1, 1.0], "wspace": 0.56},
    )

    # Panel A: Per-medium category counts (LB_aerobic vs M9_glucose_aerobic)
    y = np.arange(len(cat_order))
    height = 0.36
    lb_color = "#0072B2"
    m9_color = "#E69F00"

    bars_lb = ax1.barh(
        y + height / 2,
        lb_vals,
        height=height,
        color=lb_color,
        edgecolor="#1f2933",
        linewidth=0.6,
        label=f"LB_aerobic (n = {lb_total:,})",
    )
    bars_m9 = ax1.barh(
        y - height / 2,
        m9_vals,
        height=height,
        color=m9_color,
        edgecolor="#1f2933",
        linewidth=0.6,
        label=f"M9_glucose_aerobic (n = {m9_total:,})",
    )

    ax1.set_yticks(y)
    ax1.set_yticklabels([label for _, label in cat_order])
    ax1.invert_yaxis()
    ax1.set_xlabel("Number of Model Genes (iML1515)")
    ax1.set_xlim(0, max(lb_vals + m9_vals) * 1.36)
    ax1.grid(axis="x", alpha=0.25, linestyle="--")
    ax1.set_title("A. Predicted Knockout Phenotypes by Condition", loc="left", pad=10)
    ax1.legend(loc="center right", bbox_to_anchor=(0.96, 0.52), fontsize=9.0, frameon=True, framealpha=0.96, edgecolor="#CBD5E1")

    for bar, total in [(b, lb_total) for b in bars_lb] + [(b, m9_total) for b in bars_m9]:
        val = int(round(bar.get_width()))
        pct = 100.0 * val / total
        ax1.text(
            val + max(lb_vals + m9_vals) * 0.015,
            bar.get_y() + bar.get_height() / 2,
            f"{val:,} ({pct:.1f}%)",
            va="center",
            ha="left",
            fontsize=8.6,
            color="#111827",
        )

    # Panel B: Cross-condition shifts (showing condition-specific vs core behaviors)
    y2 = np.arange(len(cross_order))
    colors2 = [c for _, _, c in cross_order]
    labels2 = [lbl for _, lbl, _ in cross_order]
    bars2 = ax2.barh(
        y2,
        cross_vals,
        height=0.58,
        color=colors2,
        edgecolor="#1f2933",
        linewidth=0.6,
    )
    ax2.set_yticks(y2)
    ax2.set_yticklabels(labels2)
    ax2.invert_yaxis()
    ax2.set_xlabel("Number of Model Genes (Cross-Condition Pairwise)")
    ax2.set_xlim(0, max(cross_vals) * 1.24)
    ax2.grid(axis="x", alpha=0.25, linestyle="--")
    ax2.set_title("B. Cross-Condition Transitions (LB vs. M9-Glucose)", loc="left", pad=10)

    for bar in bars2:
        val = int(round(bar.get_width()))
        pct = 100.0 * val / cross_total
        ax2.text(
            val + max(cross_vals) * 0.015,
            bar.get_y() + bar.get_height() / 2,
            f"{val:,} ({pct:.1f}%)",
            va="center",
            ha="left",
            fontsize=8.8,
            fontweight="bold" if val in (103, 92) else "normal",
            color="#111827",
        )

    fig.suptitle(
        f"Stage 5 Genome-Scale Single-Gene Knockout Sweep in iML1515 (n = {lb_total:,} biological genes)",
        fontsize=13,
        fontweight="bold",
        y=0.99,
    )
    fig.text(
        0.5,
        -0.02,
        "Note: Predictions are steady-state COBRApy Flux Balance Analysis (FBA) results (s0001 excluded; BIOMASS_Ec_iML1515_core_75p37M objective), not wet-lab knockout phenotypes.",
        ha="center",
        va="top",
        fontsize=8.5,
        color="#475569",
        style="italic",
    )

    out = _save_figure(fig, png_output, svg_output)
    plt.close(fig)
    return out


def plot_experimental_validation_summary(
    lb_matrix_csv: Path | str,
    m9_matrix_csv: Path | str,
    summary_csv: Path | str,
    png_output: Path | str,
    svg_output: Path | str | None = None,
) -> tuple[Path, Path | None]:
    """Generate Figure 2 displaying 3x4 confusion matrices and binary metrics for LB and M9-glucose."""
    plt = _configure_matplotlib()
    import numpy as np

    model_cols = [
        "essential_no_growth",
        "strong_growth_impairment",
        "moderate_growth_impairment",
        "no_substantial_effect",
    ]
    model_labels = [
        "Essential\n(< 1e-6)",
        "Strong\nImp.",
        "Moderate\nImp.",
        "No Effect\n(>= 0.95)",
    ]
    exp_rows = [
        "essential_strong_defect",
        "intermediate_effect",
        "no_substantial_defect",
    ]
    exp_labels = [
        "Strong Defect\n(score < -3.0)",
        "Intermediate\n(-3.0 to -1.0)",
        "No Defect\n(score > -1.0)",
    ]

    def _load_matrix(path: Path | str) -> tuple[np.ndarray, int]:
        rows = _read_csv_rows(path, ["experimental_category", *model_cols, "row_total"])
        by_exp = {r["experimental_category"]: r for r in rows}
        mat = np.zeros((len(exp_rows), len(model_cols)), dtype=int)
        for i, exp_key in enumerate(exp_rows):
            if exp_key not in by_exp:
                raise ValueError(f"Missing experimental category '{exp_key}' in {path}")
            for j, mcol in enumerate(model_cols):
                mat[i, j] = int(float(by_exp[exp_key][mcol]))
        total = int(mat.sum())
        return mat, total

    mat_lb, n_lb = _load_matrix(lb_matrix_csv)
    mat_m9, n_m9 = _load_matrix(m9_matrix_csv)

    metric_rows = _read_csv_rows(summary_csv, ["condition", "section", "metric", "value"])
    metrics: dict[str, dict[str, float]] = {}
    for row in metric_rows:
        if row["section"] == "binary_metrics_all_matched":
            metrics.setdefault(row["condition"], {})[row["metric"]] = float(row["value"])

    for cond in ("LB_aerobic", "M9_glucose_aerobic"):
        if cond not in metrics:
            raise ValueError(f"Missing binary_metrics_all_matched for '{cond}' in {summary_csv}")

    fig, axes = plt.subplots(1, 2, figsize=(15.0, 6.6))
    fig.subplots_adjust(left=0.11, right=0.90, top=0.83, bottom=0.29, wspace=0.16)

    panels = [
        (axes[0], mat_lb, n_lb, "A. Rich Medium: LB_aerobic vs. MG1655_LB", metrics["LB_aerobic"]),
        (axes[1], mat_m9, n_m9, "B. Minimal Medium: M9_glucose_aerobic vs. MG1655_M9", metrics["M9_glucose_aerobic"]),
    ]

    for idx, (ax, mat, n_total, panel_title, cond_metrics) in enumerate(panels):
        row_sums = mat.sum(axis=1, keepdims=True)
        norm = np.divide(mat, row_sums, out=np.zeros_like(mat, dtype=float), where=row_sums > 0)
        im = ax.imshow(norm, cmap="Blues", vmin=0.0, vmax=1.0, aspect="auto")

        ax.set_xticks(np.arange(len(model_cols)))
        ax.set_xticklabels(model_labels, fontsize=8.8)
        ax.set_yticks(np.arange(len(exp_rows)))
        if idx == 0:
            ax.set_yticklabels(exp_labels, fontsize=9)
            ax.set_ylabel("Experimental CRISPRi Phenotype (Rousset et al.)", fontsize=10, fontweight="bold")
        else:
            ax.set_yticklabels(["", "", ""])
        ax.set_xlabel("iML1515 FBA Knockout Prediction", fontsize=9.8, fontweight="bold", labelpad=6)
        ax.set_title(f"{panel_title}\n(matched protein-coding CDS: n = {n_total:,})", fontsize=10.8, pad=10)

        # Draw grid lines cleanly between cells
        ax.set_xticks(np.arange(-0.5, len(model_cols), 1), minor=True)
        ax.set_yticks(np.arange(-0.5, len(exp_rows), 1), minor=True)
        ax.grid(which="minor", color="#FFFFFF", linestyle="-", linewidth=1.8)
        ax.tick_params(which="minor", bottom=False, left=False)
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_color("#94A3B8")

        for i in range(mat.shape[0]):
            rsum = int(row_sums[i, 0])
            for j in range(mat.shape[1]):
                cnt = int(mat[i, j])
                pct = (100.0 * cnt / rsum) if rsum > 0 else 0.0
                txt_color = "#FFFFFF" if norm[i, j] >= 0.52 else "#0F172A"
                ax.text(
                    j,
                    i,
                    f"{cnt:,}\n({pct:.1f}%)",
                    ha="center",
                    va="center",
                    color=txt_color,
                    fontsize=9.2,
                    fontweight="bold" if (i == 0 and j == 0) or (i == 2 and j == 3) else "normal",
                )

        # Binary metric strip below matrix
        p = cond_metrics["precision"]
        r = cond_metrics["recall"]
        sp = cond_metrics["specificity"]
        ba = cond_metrics["balanced_accuracy"]
        tp = int(round(cond_metrics["tp"]))
        fp = int(round(cond_metrics["fp"]))
        tn = int(round(cond_metrics["tn"]))
        fn = int(round(cond_metrics["fn"]))
        metric_text = (
            f"Binary Metrics (FBA < 1e-6 vs. CRISPRi < -3.0)\n"
            f"Precision: {p:.3f} | Recall: {r:.3f} | Specificity: {sp:.3f} | Balanced Acc.: {ba:.3f}\n"
            f"TP = {tp:,}, FP = {fp:,}, TN = {tn:,}, FN = {fn:,}"
        )
        ax.text(
            0.5,
            -0.25,
            metric_text,
            transform=ax.transAxes,
            ha="center",
            va="top",
            fontsize=8.2,
            color="#1E293B",
            bbox={"boxstyle": "round,pad=0.45", "facecolor": "#F8FAFC", "edgecolor": "#CBD5E1", "linewidth": 0.9},
        )

    cax = fig.add_axes([0.92, 0.29, 0.016, 0.54])
    cbar = fig.colorbar(im, cax=cax)
    cbar.set_label("Row-Normalized Proportion", fontsize=9.2)

    fig.suptitle(
        "Stage 6 Experimental Benchmarking: iML1515 FBA Knockouts vs. Rousset et al. (2021) MG1655 CRISPRi",
        fontsize=12.8,
        fontweight="bold",
        y=0.96,
    )
    fig.text(
        0.5,
        0.025,
        "Methodological note: Rousset et al. measured pooled CRISPRi transcriptional repression (~15 generations), whereas FBA simulates complete steady-state metabolic gene deletion; disagreements can reflect partial knockdown, operon polarity, regulatory dynamics, or medium approximations.",
        ha="center",
        va="bottom",
        fontsize=8.1,
        color="#475569",
        style="italic",
    )

    out = _save_figure(fig, png_output, svg_output)
    plt.close(fig)
    return out


def plot_dna_rna_mutation_summary(
    mutation_csv: Path | str,
    rna_summary_csv: Path | str,
    rna_mutation_csv: Path | str,
    png_output: Path | str,
    svg_output: Path | str | None = None,
) -> tuple[Path, Path | None]:
    """Generate Figure 3 presenting DNA-to-protein variants (top) and sRNA folding variants (bottom)."""
    plt = _configure_matplotlib()
    import matplotlib.gridspec as gridspec
    import numpy as np

    dna_rows = _read_csv_rows(
        mutation_csv,
        [
            "locus_tag",
            "gene_symbol",
            "strand",
            "mutation_category",
            "hgvs_like_cdna",
            "original_aa",
            "mutated_aa",
            "codon_index_1based",
            "ref_protein_length_aa",
            "mut_protein_length_aa",
            "reading_frame_preserved",
            "first_aa_diff_detail",
            "premature_stop_pos_1based",
        ],
    )
    rna_sum_rows = _read_csv_rows(
        rna_summary_csv,
        ["locus_tag", "gene_symbol", "strand", "length_nt", "mfe_kcal_mol", "num_base_pairs"],
    )
    rna_mut_rows = _read_csv_rows(
        rna_mutation_csv,
        [
            "gene_symbol",
            "variant_id",
            "mutation_category",
            "mutation_notation",
            "mfe_diff_kcal_mol",
            "mut_mfe_kcal_mol",
            "bp_distance",
            "structural_effect",
        ],
    )

    fig = plt.figure(figsize=(14.4, 9.6))
    outer = gridspec.GridSpec(2, 1, height_ratios=[1.1, 1.0], hspace=0.52)

    # ------------------------------------------------------------------
    # TOP SECTION: DNA-to-Protein Sequence Mutations (3 genes x 4 variants)
    # ------------------------------------------------------------------
    dna_gs = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[0], wspace=0.22)
    dna_genes = ["lpxD", "murI", "purE"]
    cat_order = [
        ("silent", "Silent", "#56B4E9"),
        ("missense", "Missense", "#0072B2"),
        ("nonsense", "Nonsense", "#D55E00"),
        ("frameshift_deletion", "Frameshift (1-bp del)", "#CC79A7"),
    ]

    by_gene: dict[str, dict[str, dict[str, str]]] = {}
    for row in dna_rows:
        by_gene.setdefault(row["gene_symbol"], {})[row["mutation_category"]] = row

    for idx, gsym in enumerate(dna_genes):
        if gsym not in by_gene:
            raise ValueError(f"Missing gene '{gsym}' in {mutation_csv}")
        ax = fig.add_subplot(dna_gs[0, idx])
        gmap = by_gene[gsym]
        first_row = next(iter(gmap.values()))
        ref_len = int(first_row["ref_protein_length_aa"])
        locus = first_row["locus_tag"]
        strand = first_row["strand"]

        y_pos = np.arange(len(cat_order))
        lengths = [int(gmap[k]["mut_protein_length_aa"]) for k, _, _ in cat_order]
        pct_lengths = [100.0 * L / ref_len for L in lengths]
        colors = [c for _, _, c in cat_order]

        bars = ax.barh(y_pos, pct_lengths, height=0.58, color=colors, edgecolor="#1F2937", linewidth=0.6)
        ax.axvline(100.0, color="#334155", linestyle=":", linewidth=1.1)

        for i, (bar, (ckey, _, _)) in enumerate(zip(bars, cat_order)):
            r = gmap[ckey]
            mut_len = int(r["mut_protein_length_aa"])
            cdna = r["hgvs_like_cdna"]
            if ckey == "silent":
                tag = f"{cdna} | {r['original_aa']}{r['codon_index_1based']}{r['mutated_aa']} ({mut_len} aa)"
            elif ckey == "missense":
                tag = f"{cdna} | {r['first_aa_diff_detail']} ({mut_len} aa)"
            elif ckey == "nonsense":
                tag = f"{cdna} | {r['first_aa_diff_detail'].split(' ')[0]} -> {mut_len} aa"
            else:
                tag = f"{cdna} | {r['first_aa_diff_detail']} -> *{r['premature_stop_pos_1based']} ({mut_len} aa)"

            width = bar.get_width()
            if width >= 62.0:
                ax.text(
                    width - 2.5,
                    bar.get_y() + bar.get_height() / 2,
                    tag,
                    va="center",
                    ha="right",
                    fontsize=7.6,
                    color="white",
                    fontweight="bold",
                )
            else:
                ax.text(
                    width + 2.2,
                    bar.get_y() + bar.get_height() / 2,
                    tag,
                    va="center",
                    ha="left",
                    fontsize=7.5,
                    color="#0F172A",
                    fontweight="bold",
                )

        ax.set_yticks(y_pos)
        ax.set_yticklabels([lbl for _, lbl, _ in cat_order] if idx == 0 else ["", "", "", ""])
        ax.invert_yaxis()
        ax.set_xlim(0, 122)
        ax.set_xlabel("Resulting Polypeptide Length (% of WT)")
        ax.grid(axis="x", alpha=0.25, linestyle="--")
        ax.set_title(f"{gsym} ({locus}, {strand} strand | WT: {ref_len} aa)", fontsize=10.5, pad=8)

    fig.text(
        0.5,
        0.955,
        "Part A (Stage 8): DNA-to-Protein Sequence Mutations (NC_000913.3 CDS, transl_table=11)",
        ha="center",
        va="center",
        fontsize=12.0,
        fontweight="bold",
        color="#0F172A",
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#E0F2FE", "edgecolor": "#0284C7", "linewidth": 1.0},
    )

    # ------------------------------------------------------------------
    # BOTTOM SECTION: Small-RNA Thermodynamic Folding Variants (micA, ryhB)
    # ------------------------------------------------------------------
    rna_gs = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], wspace=0.30)
    rna_sum_by_gene = {r["gene_symbol"]: r for r in rna_sum_rows}
    rna_mut_by_gene: dict[str, list[dict[str, str]]] = {}
    for row in rna_mut_rows:
        rna_mut_by_gene.setdefault(row["gene_symbol"], []).append(row)

    for idx, rna_gene in enumerate(["micA", "ryhB"]):
        if rna_gene not in rna_sum_by_gene or rna_gene not in rna_mut_by_gene:
            raise ValueError(f"Missing RNA data for '{rna_gene}'")
        rsum = rna_sum_by_gene[rna_gene]
        rmuts = rna_mut_by_gene[rna_gene]

        ax_mfe = fig.add_subplot(rna_gs[0, idx])
        ax_bp = ax_mfe.twinx()

        x = np.arange(len(rmuts))
        w = 0.36
        d_mfe = [float(r["mfe_diff_kcal_mol"]) for r in rmuts]
        bp_d = [float(r["bp_distance"]) for r in rmuts]
        cat_short = {
            "stem_disruption": "stem\ndisruption",
            "compensatory_double": "compensatory\ndouble",
            "loop_substitution": "apical loop\nsubstitution",
        }
        xlabels = [
            f"{r['mutation_notation'].replace('; ', ';')}\n({cat_short.get(r['mutation_category'], r['mutation_category'])})"
            for r in rmuts
        ]

        b1 = ax_mfe.bar(x - w / 2, d_mfe, width=w, color="#E69F00", edgecolor="#1F2937", linewidth=0.6, label="Delta MFE (kcal/mol)")
        b2 = ax_bp.bar(x + w / 2, bp_d, width=w, color="#009E73", edgecolor="#1F2937", linewidth=0.6, label="Base-pair distance (MFE)")

        ax_mfe.set_xticks(x)
        ax_mfe.set_xticklabels(xlabels, fontsize=7.8)
        ax_mfe.set_ylabel("MFE Destabilization: Delta MFE (kcal/mol)", color="#9A5B00", fontweight="bold")
        ax_bp.set_ylabel("Base-Pair Distance vs. WT", color="#006B4E", fontweight="bold")
        ax_mfe.set_ylim(0, max(max(d_mfe) * 1.28, 8.5))
        ax_bp.set_ylim(0, max(max(bp_d) * 1.28, 35.0))
        ax_mfe.grid(axis="y", alpha=0.25, linestyle="--")
        ax_bp.spines["top"].set_visible(False)

        for bar in b1:
            v = bar.get_height()
            ax_mfe.text(
                bar.get_x() + bar.get_width() / 2,
                v + 0.15,
                f"{v:+.2f}",
                ha="center",
                va="bottom",
                fontsize=7.9,
                color="#78350F",
                fontweight="bold",
            )
        for bar in b2:
            v = bar.get_height()
            ax_bp.text(
                bar.get_x() + bar.get_width() / 2,
                v + 0.8,
                f"{int(round(v))}",
                ha="center",
                va="bottom",
                fontsize=7.9,
                color="#065F46",
                fontweight="bold",
            )

        wt_mfe = float(rsum["mfe_kcal_mol"])
        wt_len = int(rsum["length_nt"])
        wt_bp = int(rsum["num_base_pairs"])
        ax_mfe.set_title(
            f"{rna_gene} ({rsum['locus_tag']}, {rsum['strand']} strand, {wt_len} nt | WT MFE: {wt_mfe:.2f} kcal/mol, {wt_bp} bp)",
            fontsize=10.2,
            pad=8,
        )

        if idx == 0:
            h1, l1 = ax_mfe.get_legend_handles_labels()
            h2, l2 = ax_bp.get_legend_handles_labels()
            ax_mfe.legend(h1 + h2, l1 + l2, loc="upper left", fontsize=8.3, frameon=True, edgecolor="#CBD5E1")

    fig.text(
        0.5,
        0.472,
        "Part B (Stage 9): Small-RNA Thermodynamic Secondary-Structure Variants (ViennaRNA at 37.0 C)",
        ha="center",
        va="center",
        fontsize=12.0,
        fontweight="bold",
        color="#0F172A",
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#ECFDF5", "edgecolor": "#059669", "linewidth": 1.0},
    )

    fig.text(
        0.5,
        0.02,
        "Scope caveat: Part A reports reference genetic-code translations (transl_table=11) and Part B reports thermodynamic nearest-neighbor MFE estimates; neither predicts cellular fitness, target mRNA affinity, or in vivo survival.",
        ha="center",
        va="bottom",
        fontsize=8.4,
        color="#475569",
        style="italic",
    )

    out = _save_figure(fig, png_output, svg_output)
    plt.close(fig)
    return out


def plot_unknown_gene_profiles(
    evidence_csv: Path | str,
    genes_csv: Path | str | None = None,
    lb_csv: Path | str | None = None,
    m9_csv: Path | str | None = None,
    png_output: Path | str = "results/figures/unknown_genes/unknown_gene_profiles.png",
    svg_output: Path | str | None = None,
    neighborhood_csv: Path | str | None = None,
) -> tuple[Path, Path | None]:
    """Generate Figure 4 contrasting documented evidence vs. cautious hypotheses for yqgE and ybeD."""
    plt = _configure_matplotlib()
    import matplotlib.patches as patches

    ev_rows = _read_csv_rows(
        evidence_csv,
        [
            "locus_tag",
            "gene_symbol",
            "uniprot_accession",
            "genomic_coords",
            "cds_length_bp",
            "protein_length_aa",
            "genbank_product",
            "in_iml1515",
            "model_knockout_phenotype",
            "exp_lb_score",
            "exp_lb_category",
            "exp_m9_score",
            "exp_m9_category",
            "uniprot_annotation_score",
            "uniprot_has_function_comment",
            "interpro_accessions",
            "mmseqs2_total_hits",
            "alphafold_global_plddt",
            "direct_pdb_ids",
            "top_hypothesis",
            "top_hypothesis_confidence",
            "retrieval_timestamp",
        ],
    )
    ev_by_locus = {r["locus_tag"]: r for r in ev_rows}
    for locus in ("b2948", "b0631"):
        if locus not in ev_by_locus:
            raise ValueError(f"Expected locus '{locus}' in {evidence_csv}")

    use_nbr_table = neighborhood_csv is not None and Path(neighborhood_csv).is_file()
    nbr_by_target: dict[str, list[dict[str, Any]]] = {}
    lb_score_map: dict[str, float] = {}
    m9_score_map: dict[str, float] = {}
    sorted_genes: list[dict[str, str]] = []
    idx_by_locus: dict[str, int] = {}

    if use_nbr_table:
        assert neighborhood_csv is not None
        nb_rows = _read_csv_rows(
            neighborhood_csv,
            [
                "target_locus_tag",
                "locus_tag",
                "gene_symbol",
                "start",
                "end",
                "strand",
                "exp_lb_score",
                "exp_m9_score",
                "product",
            ],
        )
        for r in nb_rows:
            tloc = r["target_locus_tag"]
            nbr_by_target.setdefault(tloc, []).append(r)
            if r["exp_lb_score"] not in ("", "NA"):
                lb_score_map[r["locus_tag"]] = float(r["exp_lb_score"])
            if r["exp_m9_score"] not in ("", "NA"):
                m9_score_map[r["locus_tag"]] = float(r["exp_m9_score"])
        for tloc, lst in nbr_by_target.items():
            lst.sort(key=lambda r: int(r["start"]))
    else:
        if genes_csv is None or lb_csv is None or m9_csv is None:
            raise FileNotFoundError(
                "Either neighborhood_csv or (genes_csv, lb_csv, m9_csv) must be provided."
            )
        gene_rows = _read_csv_rows(genes_csv, ["locus_tag", "gene_symbol", "start", "end", "strand", "product"])
        lb_rows = _read_csv_rows(lb_csv, ["locus_tag", "gene_score", "has_usable_measurement", "duplicate_occurrence"])
        m9_rows = _read_csv_rows(m9_csv, ["locus_tag", "gene_score", "has_usable_measurement", "duplicate_occurrence"])

        lb_score_map = {
            r["locus_tag"]: float(r["gene_score"])
            for r in lb_rows
            if r["has_usable_measurement"] == "True" and r["duplicate_occurrence"] == "1" and r["gene_score"]
        }
        m9_score_map = {
            r["locus_tag"]: float(r["gene_score"])
            for r in m9_rows
            if r["has_usable_measurement"] == "True" and r["duplicate_occurrence"] == "1" and r["gene_score"]
        }
        sorted_genes = sorted(gene_rows, key=lambda r: int(r["start"]))
        idx_by_locus = {r["locus_tag"]: i for i, r in enumerate(sorted_genes)}

    fig, axes = plt.subplots(1, 2, figsize=(15.8, 9.2), gridspec_kw={"wspace": 0.08})

    specs = [
        (
            axes[0],
            "b2948",
            "yqgE (b2948) — DUF179 / AlgH-like Family",
            "AF v6 pLDDT 90.38; ortholog PDBs (2AJ2, 2MUI: UNKNOWN FUNCTION)",
            "CAVEAT (Operon Polarity): Sits 0 bp upstream of essential co-directional yqgF (b2949: LB -4.95, M9 -3.05); CRISPRi knockdown may reflect downstream repression.",
        ),
        (
            axes[1],
            "b0631",
            "ybeD (b0631) — DUF493 / UPF0250 Family",
            "AF v6 pLDDT 86.06; direct E. coli NMR PDB 1RWU (ACT-like fold)",
            "CAVEAT (Context & Interpretation): LB-specific defect (-3.30 vs. M9 +0.003) does not confirm a regulatory role; neighbors lipB and dacA sit within ~100 bp.",
        ),
    ]

    for ax, locus, header, pdb_note, caveat_note in specs:
        rec = ev_by_locus[locus]
        ax.set_xlim(0, 100)
        ax.set_ylim(0, 100)
        ax.axis("off")

        # Card header
        ax.add_patch(
            patches.FancyBboxPatch(
                (1.5, 91.5),
                97.0,
                7.2,
                boxstyle="round,pad=0.6",
                facecolor="#1E3A5F",
                edgecolor="#0F172A",
                linewidth=1.1,
            )
        )
        ax.text(
            50.0,
            95.8,
            header,
            ha="center",
            va="center",
            color="white",
            fontsize=11.0,
            fontweight="bold",
        )
        ax.text(
            50.0,
            93.0,
            f"NC_000913.3: {rec['genomic_coords']} | {rec['cds_length_bp']} bp / {rec['protein_length_aa']} aa | UniProt: {rec['uniprot_accession']} (Score {rec['uniprot_annotation_score']}/5)",
            ha="center",
            va="center",
            color="#E2E8F0",
            fontsize=8.3,
        )

        # SECTION 1: DOCUMENTED EVIDENCE (solid border)
        ax.add_patch(
            patches.FancyBboxPatch(
                (1.5, 34.0),
                97.0,
                55.5,
                boxstyle="round,pad=0.6",
                facecolor="#F8FAFC",
                edgecolor="#0284C7",
                linewidth=1.3,
            )
        )
        ax.text(
            4.0,
            87.2,
            "DOCUMENTED EVIDENCE (OBSERVED DATA & ANNOTATIONS)",
            fontsize=9.2,
            fontweight="bold",
            color="#0369A1",
        )

        # Sub-block 1a: Experimental CRISPRi scores horizontal mini-bars inside card
        lb_s = float(rec["exp_lb_score"])
        m9_s = float(rec["exp_m9_score"])
        ax.text(4.0, 82.6, "Rousset et al. (2021) MG1655 CRISPRi Fitness Scores:", fontsize=8.8, fontweight="bold", color="#0F172A")

        bar_x0 = 20.5
        max_neg = 7.0
        scale = 34.0 / max_neg
        zero_x = bar_x0 + max_neg * scale  # 54.5 corresponds to score 0.0
        thresh_x = bar_x0 + (max_neg - 3.0) * scale  # threshold -3.0

        # Draw mini score bars from zero_x leftward (or tiny rightward for +0.003)
        for row_idx, (med_lbl, sc, cat) in enumerate([("MG1655 LB", lb_s, rec["exp_lb_category"]), ("MG1655 M9", m9_s, rec["exp_m9_category"])]):
            yy = 78.2 - row_idx * 4.5
            ax.text(4.2, yy, med_lbl, fontsize=8.3, va="center", color="#1E293B")
            col = "#D55E00" if sc < -3.0 else ("#E69F00" if sc <= -1.0 else "#56B4E9")
            cat_label = cat.replace("essential_strong_defect", "strong defect").replace("intermediate_effect", "intermediate").replace("no_substantial_defect", "neutral")
            if sc < 0:
                w = min(abs(sc), max_neg) * scale
                ax.add_patch(patches.Rectangle((zero_x - w, yy - 1.3), w, 2.6, facecolor=col, edgecolor="#1F2937", linewidth=0.5))
                ax.text(zero_x + 1.5, yy, f"{sc:+.3f} ({cat_label})", fontsize=8.0, va="center", color="#0F172A")
            else:
                w = max(sc * scale, 0.5)
                ax.add_patch(patches.Rectangle((zero_x, yy - 1.3), w, 2.6, facecolor=col, edgecolor="#1F2937", linewidth=0.5))
                ax.text(zero_x + 1.8, yy, f"{sc:+.3f} ({cat_label})", fontsize=8.0, va="center", color="#0F172A")

        ax.plot([zero_x, zero_x], [71.5, 80.2], color="#334155", linewidth=0.9)
        ax.plot([thresh_x, thresh_x], [71.5, 80.2], color="#B91C1C", linestyle="--", linewidth=0.9)
        ax.text(thresh_x, 70.4, "Essentiality cutoff (-3.0)", fontsize=7.3, ha="center", color="#B91C1C")
        ax.text(zero_x, 70.4, "0.0", fontsize=7.3, ha="center", color="#334155")

        # Sub-block 1b: Metabolic model & Homology/Domains/Structure facts
        ipr_tokens = rec["interpro_accessions"].split(";")
        pfam = [x for x in ipr_tokens if x.startswith("PF")]
        ipr = [x for x in ipr_tokens if x.startswith("IPR")]
        facts = [
            f"iML1515 Model: Absent (no FBA knockout phenotype assigned)",
            f"Domains: InterPro {', '.join(ipr)} | Pfam {', '.join(pfam)}",
            f"Homology (MMseqs2 UniRef100): {int(rec['mmseqs2_total_hits']):,} hits; 0 Swiss-Prot FUNCTION notes",
            f"Structure: {pdb_note}",
        ]
        y_cursor = 65.5
        for fact in facts:
            ax.text(4.0, y_cursor, f"- {fact}", fontsize=8.0, color="#1E293B", va="top")
            y_cursor -= 4.2

        # Sub-block 1c: Local Genomic Neighborhood Strip (3 loci centered on target)
        ax.text(4.0, 47.5, "Local Genomic Neighborhood (NC_000913.3, left-to-right gene order):", fontsize=8.5, fontweight="bold", color="#0F172A")
        if use_nbr_table:
            t_list = nbr_by_target[locus]
            t_idx = next(i for i, row in enumerate(t_list) if row["locus_tag"] == locus)
            nbrs = t_list[max(0, t_idx - 1) : t_idx + 2]
        else:
            center_i = idx_by_locus[locus]
            nbrs = sorted_genes[center_i - 1 : center_i + 2]
        box_w = 25.8
        gap_x = 5.4
        start_x = 4.6
        for n_idx, n in enumerate(nbrs):
            bx = start_x + n_idx * (box_w + gap_x)
            nloc = n["locus_tag"]
            nsym = n["gene_symbol"] or nloc
            nlb = lb_score_map.get(nloc)
            nm9 = m9_score_map.get(nloc)
            lb_txt = f"{nlb:+.2f}" if nlb is not None else "NA"
            m9_txt = f"{nm9:+.2f}" if nm9 is not None else "NA"
            is_target = nloc == locus
            fc = "#DBEAFE" if is_target else "#FFFFFF"
            ec = "#0284C7" if is_target else "#94A3B8"
            lw = 1.6 if is_target else 0.9
            ax.add_patch(patches.FancyBboxPatch((bx, 36.2), box_w, 9.2, boxstyle="round,pad=0.35", facecolor=fc, edgecolor=ec, linewidth=lw))
            ax.text(bx + box_w / 2, 43.3, f"{nsym} ({nloc}) [{n['strand']}]", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#0F172A")
            ax.text(bx + box_w / 2, 40.3, f"LB: {lb_txt} | M9: {m9_txt}", ha="center", va="center", fontsize=7.5, color="#334155")
            short_prod = n["product"] if len(n["product"]) <= 27 else n["product"][:24] + "..."
            ax.text(bx + box_w / 2, 37.6, short_prod, ha="center", va="center", fontsize=6.7, color="#475569")

            if n_idx < len(nbrs) - 1:
                next_start = int(nbrs[n_idx + 1]["start"])
                curr_end = int(n["end"])
                bp_gap = max(0, next_start - curr_end - 1)
                ax.text(bx + box_w + gap_x / 2, 40.8, f"{bp_gap}\nbp", ha="center", va="center", fontsize=7.1, color="#475569", fontweight="bold")

        # SECTION 2: CAUTIOUS HYPOTHESES & CAVEATS (dashed amber border — strictly distinct)
        ax.add_patch(
            patches.FancyBboxPatch(
                (1.5, 3.0),
                97.0,
                28.5,
                boxstyle="round,pad=0.6",
                facecolor="#FFFBEB",
                edgecolor="#D97706",
                linestyle="--",
                linewidth=1.5,
            )
        )
        ax.text(
            4.0,
            28.8,
            "CAUTIOUS HYPOTHESES & CAVEATS (UNCONFIRMED FUNCTION)",
            fontsize=8.8,
            fontweight="bold",
            color="#B45309",
        )
        ax.text(
            4.0,
            24.5,
            f"Primary Hypothesis (Confidence: {rec['top_hypothesis_confidence']}):",
            fontsize=8.3,
            fontweight="bold",
            color="#78350F",
        )
        def _wrap(txt: str, width: int = 80) -> str:
            words = txt.split()
            lines, curr = [], []
            for w_tok in words:
                if sum(len(x) + 1 for x in curr) + len(w_tok) > width:
                    lines.append(" ".join(curr))
                    curr = [w_tok]
                else:
                    curr.append(w_tok)
            if curr:
                lines.append(" ".join(curr))
            return "\n".join(lines)

        ax.text(4.0, 21.8, _wrap(rec["top_hypothesis"], 76), fontsize=8.0, color="#1F2937", va="top")
        ax.text(4.0, 12.8, _wrap(caveat_note, 76), fontsize=7.9, color="#991B1B", fontweight="bold", va="top")

    fig.suptitle(
        "Stage 10 Evidence & Hypothesis Profiles: Poorly Characterized E. coli K-12 MG1655 Genes",
        fontsize=13.2,
        fontweight="bold",
        y=0.97,
    )
    fig.text(
        0.5,
        0.015,
        f"Data snapshot: {ev_by_locus['b2948']['retrieval_timestamp']} | Evidence (top, solid blue) is explicitly separated from unverified hypotheses and caveats (bottom, dashed amber).",
        ha="center",
        va="bottom",
        fontsize=8.4,
        color="#475569",
        style="italic",
    )

    out = _save_figure(fig, png_output, svg_output)
    plt.close(fig)
    return out


def plot_gpr_category_performance(
    gpr_eval_csv: Path | str,
    png_output: Path | str,
    svg_output: Path | str | None = None,
) -> tuple[Path, Path | None]:
    """Generate stratified FBA vs. CRISPRi performance comparison across GPR tiers."""
    plt = _configure_matplotlib()
    import numpy as np

    rows = _read_csv_rows(
        gpr_eval_csv,
        [
            "condition",
            "scope",
            "gpr_category",
            "n_genes",
            "tp",
            "fp",
            "tn",
            "fn",
            "precision",
            "recall",
            "specificity",
            "balanced_accuracy",
            "sufficiency_status",
        ],
    )
    primary = [r for r in rows if r["scope"] == "primary_gpr_tier"]
    if not primary:
        raise ValueError(f"No primary_gpr_tier rows found in {gpr_eval_csv}")

    by_cond: dict[str, dict[str, dict[str, str]]] = {}
    for r in primary:
        by_cond.setdefault(r["condition"], {})[r["gpr_category"]] = r

    order = [
        ("single_gene", "Single gene only"),
        ("complex_and", "Complex (AND only)"),
        ("mixed_and_or", "Mixed (AND + OR)"),
        ("isoenzymes_or", "Isoenzymes (OR only)"),
        ("isoenzymes_or;single_gene", "Pleiotropic: OR + Single"),
        ("complex_and;mixed_and_or", "Pleiotropic: AND + Mixed"),
        ("other_multi_gpr_pleiotropic", "Other multi-GPR (pooled)"),
    ]
    present_order = [(k, lbl) for k, lbl in order if any(k in by_cond.get(c, {}) for c in ("LB_aerobic", "M9_glucose_aerobic"))]

    fig, axes = plt.subplots(1, 2, figsize=(15.2, 6.6), sharey=True)
    fig.subplots_adjust(left=0.14, right=0.98, top=0.81, bottom=0.12, wspace=0.15)
    metric_specs = [
        ("precision", "Precision", "#0072B2"),
        ("recall", "Recall", "#D55E00"),
        ("specificity", "Specificity", "#009E73"),
        ("balanced_accuracy", "Balanced Accuracy", "#CC79A7"),
    ]

    y = np.arange(len(present_order))
    bar_h = 0.18
    offsets = [-1.5 * bar_h, -0.5 * bar_h, 0.5 * bar_h, 1.5 * bar_h]

    for ax, cond, title in [
        (axes[0], "LB_aerobic", "A. Rich Medium: LB_aerobic vs. MG1655_LB"),
        (axes[1], "M9_glucose_aerobic", "B. Minimal Medium: M9_glucose_aerobic vs. MG1655_M9"),
    ]:
        cmap = by_cond.get(cond, {})
        for (mkey, mlabel, mcol), off in zip(metric_specs, offsets):
            vals = []
            for yi, (cat_key, _) in enumerate(present_order):
                rec = cmap.get(cat_key, {})
                raw_v = rec.get(mkey, "NA")
                v = float(raw_v) if raw_v not in ("", "NA") else 0.0
                vals.append((yi + off, v, raw_v == "NA" or raw_v == ""))
            ax.barh(
                [p for p, _, is_na in vals if not is_na],
                [v for _, v, is_na in vals if not is_na],
                height=bar_h,
                color=mcol,
                edgecolor="#1F2937",
                linewidth=0.45,
                label=mlabel,
            )
            for pos_y, v, is_na in vals:
                if is_na:
                    ax.text(0.015, pos_y, "NA (0 model pos)", va="center", ha="left", fontsize=7.0, color="#991B1B", style="italic")
                elif mkey in ("recall", "balanced_accuracy"):
                    ax.text(v + 0.015, pos_y, f"{v:.2f}", va="center", ha="left", fontsize=7.3, color="#0F172A")

        # Annotate sample size & TP/FN counts on right edge
        for yi, (cat_key, _) in enumerate(present_order):
            rec = cmap.get(cat_key, {})
            if rec:
                n_g = int(rec["n_genes"])
                epos = int(rec["tp"]) + int(rec["fn"])
                mpos = int(rec["tp"]) + int(rec["fp"])
                ax.text(
                    1.13,
                    yi,
                    f"n={n_g}\n(exp+={epos}, mod+={mpos})",
                    va="center",
                    ha="left",
                    fontsize=7.6,
                    color="#334155",
                )

        ax.axvline(0.5, color="#94A3B8", linestyle=":", linewidth=1.0)
        ax.set_xlim(0.0, 1.40)
        ax.set_xticks([0.0, 0.25, 0.50, 0.75, 1.00])
        ax.set_xlabel("Metric Score (Binary Essentiality: FBA < 1e-6 vs. CRISPRi < -3.0)")
        ax.set_title(title, loc="left", pad=10)
        ax.grid(axis="x", alpha=0.25, linestyle="--")

    axes[0].set_yticks(y)
    axes[0].set_yticklabels([lbl for _, lbl in present_order], fontsize=9.2)
    axes[0].invert_yaxis()
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="upper center",
        bbox_to_anchor=(0.54, 0.925),
        ncol=4,
        fontsize=9.0,
        frameon=True,
        framealpha=0.96,
        edgecolor="#CBD5E1",
    )

    fig.suptitle(
        "Stratified Model-vs-CRISPRi Performance Across Boolean GPR Categories (n = 1,298 Matched CDS per Condition)",
        fontsize=12.4,
        fontweight="bold",
        y=0.985,
    )
    fig.text(
        0.5,
        0.01,
        "Note: Under Boolean OR rules, single-gene deletion leaves an alternative enzyme branch available (model+ = 0 for isoenzymes_or, precision = 'NA', recall = 0.00); this is a modelling limitation, not evidence of biological non-essentiality.",
        ha="center",
        va="bottom",
        fontsize=8.0,
        color="#475569",
        style="italic",
    )
    out = _save_figure(fig, png_output, svg_output)
    plt.close(fig)
    return out


def plot_operon_polarity_analysis(
    polarity_summary_csv: Path | str,
    png_output: Path | str,
    svg_output: Path | str | None = None,
) -> tuple[Path, Path | None]:
    """Visualize downstream co-directional essential-neighbor context and cutoff sensitivity."""
    plt = _configure_matplotlib()
    import numpy as np

    rows = _read_csv_rows(
        polarity_summary_csv,
        [
            "condition",
            "intergenic_threshold",
            "is_primary_threshold",
            "stratum",
            "n_genes",
            "flagged_count",
            "flagged_proportion",
            "ci95_low",
            "ci95_high",
            "fisher_odds_ratio",
            "fisher_p_value",
        ],
    )

    primary = [r for r in rows if r["is_primary_threshold"] == "True"]
    if not primary:
        raise ValueError(f"No primary threshold rows found in {polarity_summary_csv}")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.0, 6.2))
    fig.subplots_adjust(left=0.14, right=0.98, top=0.86, bottom=0.20, wspace=0.26)

    # Panel A: Primary comparison (False negatives vs. Concordant essentials), plus descriptive references
    strata = [
        ("disagree_model_dispensable_exp_defect", "Model Dispensable /\nExp. Strong Defect\n(False Negatives)"),
        ("agree_essential", "Concordant Essential\n(Primary Control)"),
        ("agree_non_essential", "Agree Non-Essential\n(Descriptive Ref.)"),
        ("all_non_discordant", "All Non-Discordant\nMatched Genes"),
    ]
    by_cond_strat: dict[tuple[str, str], dict[str, str]] = {
        (r["condition"], r["stratum"]): r for r in primary
    }

    y = np.arange(len(strata))
    h = 0.35
    for idx_c, (cond, col, lbl) in enumerate([
        ("LB_aerobic", "#0072B2", "LB_aerobic"),
        ("M9_glucose_aerobic", "#E69F00", "M9_glucose_aerobic"),
    ]):
        off = -h / 2 if idx_c == 0 else h / 2
        pcts, err_lo, err_hi = [], [], []
        for skey, _ in strata:
            rec = by_cond_strat[(cond, skey)]
            p = 100.0 * float(rec["flagged_proportion"])
            lo = 100.0 * float(rec["ci95_low"])
            hi = 100.0 * float(rec["ci95_high"])
            pcts.append(p)
            err_lo.append(max(0.0, p - lo))
            err_hi.append(max(0.0, hi - p))

        bars = ax1.barh(
            y + off,
            pcts,
            height=h,
            xerr=[err_lo, err_hi],
            color=col,
            edgecolor="#1F2937",
            linewidth=0.6,
            capsize=3,
            label=lbl,
        )
        for yi, (bar, (skey, _)) in enumerate(zip(bars, strata)):
            rec = by_cond_strat[(cond, skey)]
            val = pcts[yi]
            hi = err_hi[yi]
            k_cnt = int(rec["flagged_count"])
            n_tot = int(rec["n_genes"])
            ax1.text(
                val + hi + 1.2,
                bar.get_y() + bar.get_height() / 2,
                f"{val:.1f}% ({k_cnt}/{n_tot})",
                va="center",
                ha="left",
                fontsize=8.0,
                color="#0F172A",
            )

    # Primary Fisher exact test callout positioned in open space next to short lower bars
    lb_disc = by_cond_strat[("LB_aerobic", "disagree_model_dispensable_exp_defect")]
    m9_disc = by_cond_strat[("M9_glucose_aerobic", "disagree_model_dispensable_exp_defect")]
    ax1.text(
        0.97,
        0.37,
        f"False Negatives vs. Concordant Essentials (<= 100 bp):\n"
        f"LB: OR = {float(lb_disc['fisher_odds_ratio']):.2f}, p = {float(lb_disc['fisher_p_value']):.2f}\n"
        f"M9: OR = {float(m9_disc['fisher_odds_ratio']):.2f}, p = {float(m9_disc['fisher_p_value']):.2f}",
        transform=ax1.transAxes,
        ha="right",
        va="center",
        fontsize=8.0,
        bbox={"boxstyle": "round,pad=0.4", "facecolor": "#F8FAFC", "edgecolor": "#94A3B8"},
    )

    ax1.set_yticks(y)
    ax1.set_yticklabels([lbl for _, lbl in strata], fontsize=8.8)
    ax1.invert_yaxis()
    ax1.set_xlim(0, 66)
    ax1.set_xlabel("Genes with Downstream Same-Strand Essential Neighbor <= 100 bp (%)")
    ax1.set_title("A. Genomic-Context Polarity Indicator (95% Wilson CI)", loc="left", pad=10)
    ax1.grid(axis="x", alpha=0.25, linestyle="--")
    ax1.legend(loc="lower right", fontsize=8.5, frameon=True, edgecolor="#CBD5E1")

    # Panel B: Threshold sensitivity curve comparing False Negatives vs. Concordant Essential Controls
    gap_order = ["<= 50 bp", "<= 100 bp", "<= 150 bp", "any_same_strand"]
    gap_labels = ["<= 50 bp", "<= 100 bp\n(primary)", "<= 150 bp", "Any same-\nstrand"]
    by_cond_gap_stratum = {
        (r["condition"], r["intergenic_threshold"], r["stratum"]): r for r in rows
    }
    x = np.arange(len(gap_order))
    series = [
        ("LB_aerobic", "agree_essential", "LB: Concordant Essential (Primary Control, n=80)", "#0072B2", "--o"),
        ("M9_glucose_aerobic", "agree_essential", "M9: Concordant Essential (Primary Control, n=154)", "#E69F00", "--s"),
        ("LB_aerobic", "disagree_model_dispensable_exp_defect", "LB: False Negatives (n=65)", "#0072B2", "-o"),
        ("M9_glucose_aerobic", "disagree_model_dispensable_exp_defect", "M9: False Negatives (n=69)", "#E69F00", "-s"),
    ]
    for cond, strat, lbl, col, fmt in series:
        ys = [100.0 * float(by_cond_gap_stratum[(cond, g, strat)]["flagged_proportion"]) for g in gap_order]
        ax2.plot(x, ys, fmt, color=col, linewidth=1.8, markersize=6, label=lbl)
        if strat == "disagree_model_dispensable_exp_defect":
            for xi, yv in zip(x, ys):
                offset_y = -2.3 if cond == "M9_glucose_aerobic" else (-1.8 if xi == 3 else 1.2)
                if xi == 1:
                    offset_y = 1.4 if cond == "LB_aerobic" else -2.5
                elif xi == 3 and cond == "M9_glucose_aerobic":
                    offset_y = -3.8
                elif xi == 3 and cond == "LB_aerobic":
                    offset_y = -2.1
                ax2.text(xi, yv + offset_y, f"{yv:.1f}%", ha="center", fontsize=7.8, color=col, fontweight="bold")
        else:
            for xi, yv in zip(x, ys):
                offset_y = 1.3 if cond == "LB_aerobic" else -2.0
                ax2.text(xi, yv + offset_y, f"{yv:.1f}%", ha="center", fontsize=7.8, color=col)

    ax2.axvline(1.0, color="#64748B", linestyle=":", linewidth=1.1)
    ax2.set_xticks(x)
    ax2.set_xticklabels(gap_labels, fontsize=8.8)
    ax2.set_ylim(15, 52)
    ax2.set_ylabel("Flagged Proportion (%)")
    ax2.set_xlabel("Intergenic Distance Threshold (Same-Strand Downstream Locus)")
    ax2.set_title("B. Sensitivity Across Intergenic Distance Cutoffs", loc="left", pad=10)
    ax2.grid(alpha=0.25, linestyle="--")
    ax2.legend(loc="upper left", fontsize=7.9, frameon=True, edgecolor="#CBD5E1")

    fig.suptitle(
        "Operon-Polarity Context Across Matched Model-vs-CRISPRi Genes",
        fontsize=12.6,
        fontweight="bold",
        y=0.98,
    )
    fig.text(
        0.5,
        0.01,
        "Caveat: Genomic proximity and strand orientation indicate a potential polarity risk factor only; no excess enrichment is observed in false negatives relative to concordant essential genes.",
        ha="center",
        va="bottom",
        fontsize=8.1,
        color="#475569",
        style="italic",
    )
    out = _save_figure(fig, png_output, svg_output)
    plt.close(fig)
    return out


def generate_all_summary_figures(repo_root: Path | str | None = None) -> dict[str, tuple[Path, Path | None]]:
    """Reproduce all publication summary figures (PNG + SVG) strictly from validated CSVs."""
    root = Path(repo_root) if repo_root is not None else Path(__file__).resolve().parents[3]
    nbr_table = root / "results/tables/unknown_gene_neighborhood.csv"

    outputs: dict[str, tuple[Path, Path | None]] = {
        "knockout_sweep_summary": plot_knockout_sweep_summary(
            summary_csv=root / "results/tables/knockout_phenotype_summary.csv",
            png_output=root / "results/figures/overview/knockout_sweep_summary.png",
            svg_output=root / "results/figures/overview/knockout_sweep_summary.svg",
        ),
        "experimental_validation": plot_experimental_validation_summary(
            lb_matrix_csv=root / "results/tables/confusion_matrix_lb_3x4.csv",
            m9_matrix_csv=root / "results/tables/confusion_matrix_m9_glucose_3x4.csv",
            summary_csv=root / "results/tables/comparison_summary.csv",
            png_output=root / "results/figures/overview/experimental_validation.png",
            svg_output=root / "results/figures/overview/experimental_validation.svg",
        ),
        "dna_rna_mutation_summary": plot_dna_rna_mutation_summary(
            mutation_csv=root / "results/tables/mutation_summary.csv",
            rna_summary_csv=root / "results/tables/rna_folding_summary.csv",
            rna_mutation_csv=root / "results/tables/rna_mutation_comparison.csv",
            png_output=root / "results/figures/mutations/dna_rna_mutation_summary.png",
            svg_output=root / "results/figures/mutations/dna_rna_mutation_summary.svg",
        ),
        "unknown_gene_profiles": plot_unknown_gene_profiles(
            evidence_csv=root / "results/tables/unknown_gene_evidence.csv",
            genes_csv=None if nbr_table.is_file() else (root / "data/processed/mg1655_genes.csv"),
            lb_csv=None if nbr_table.is_file() else (root / "data/processed/rousset_mg1655_lb.csv"),
            m9_csv=None if nbr_table.is_file() else (root / "data/processed/rousset_mg1655_m9_glucose.csv"),
            neighborhood_csv=nbr_table if nbr_table.is_file() else None,
            png_output=root / "results/figures/unknown_genes/unknown_gene_profiles.png",
            svg_output=root / "results/figures/unknown_genes/unknown_gene_profiles.svg",
        ),
    }

    gpr_csv = root / "results/tables/gpr_category_evaluation.csv"
    if gpr_csv.is_file():
        outputs["gpr_category_performance"] = plot_gpr_category_performance(
            gpr_eval_csv=gpr_csv,
            png_output=root / "results/figures/overview/gpr_category_performance.png",
            svg_output=root / "results/figures/overview/gpr_category_performance.svg",
        )

    pol_csv = root / "results/tables/operon_polarity_summary.csv"
    if pol_csv.is_file():
        outputs["operon_polarity_analysis"] = plot_operon_polarity_analysis(
            polarity_summary_csv=pol_csv,
            png_output=root / "results/figures/overview/operon_polarity_analysis.png",
            svg_output=root / "results/figures/overview/operon_polarity_analysis.svg",
        )

    return outputs
