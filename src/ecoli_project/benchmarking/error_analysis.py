"""Agreement, disagreement, and condition-dependence analysis (Stage 4)."""

from __future__ import annotations

from collections import Counter
import csv
import math
from pathlib import Path
from typing import Any, Sequence

from scipy.stats import fisher_exact


def classify_agreement(exp_category: str, model_category: str) -> str:
    """Classify relationship between experimental CRISPRi category and model FBA category."""
    if exp_category == "essential_strong_defect" and model_category == "essential_no_growth":
        return "agree_essential"
    if exp_category == "no_substantial_defect" and model_category == "no_substantial_effect":
        return "agree_non_essential"
    if (
        exp_category in {"essential_strong_defect", "intermediate_effect"}
        and model_category in {"strong_growth_impairment", "moderate_growth_impairment"}
    ) or (
        exp_category == "intermediate_effect" and model_category == "essential_no_growth"
    ):
        return "partial_impairment_agreement"
    if exp_category == "essential_strong_defect" and model_category == "no_substantial_effect":
        return "disagree_model_dispensable_exp_defect"
    if exp_category == "no_substantial_defect" and model_category == "essential_no_growth":
        return "disagree_model_essential_exp_no_defect"
    return "intermediate_or_graded_mismatch"


def categorize_prediction_errors(
    matched_records: list[dict[str, Any]],
    gpr_summary: dict[str, list[dict[str, Any]]] | Path | str | None = None,
) -> list[dict[str, Any]]:
    """Annotate every matched record with agreement status and structural GPR context."""
    gpr_by_gene: dict[str, list[dict[str, Any]]] = {}
    if isinstance(gpr_summary, (str, Path)):
        p = Path(gpr_summary)
        if p.is_file():
            with p.open("r", encoding="utf-8", newline="") as handle:
                for row in csv.DictReader(handle):
                    for gid in (row.get("gene_ids") or "").split(";"):
                        gid = gid.strip()
                        if gid:
                            gpr_by_gene.setdefault(gid, []).append(row)
    elif isinstance(gpr_summary, dict):
        gpr_by_gene = gpr_summary

    annotated: list[dict[str, Any]] = []
    for row in matched_records:
        exp_cat = str(row["exp_phenotype_category"])
        mod_cat = str(row["predicted_phenotype_category"])
        agreement = classify_agreement(exp_cat, mod_cat)

        gid = str(row["gene_id"])
        linked_rxns = gpr_by_gene.get(gid, [])
        gpr_cats = sorted({str(r.get("gpr_category", "")) for r in linked_rxns if r.get("gpr_category")})
        subsystems = sorted({str(r.get("subsystem", "")) for r in linked_rxns if r.get("subsystem")})

        annotated.append(
            {
                **row,
                "agreement_category": agreement,
                "num_model_reactions": len(linked_rxns),
                "gpr_categories": ";".join(gpr_cats),
                "subsystems": ";".join(subsystems),
            }
        )
    return annotated


def summarize_agreement_counts(annotated_rows: list[dict[str, Any]]) -> dict[str, int]:
    """Return counts per agreement/disagreement category."""
    return dict(Counter(r["agreement_category"] for r in annotated_rows))


def analyze_condition_dependent_effects(
    lb_rows: list[dict[str, Any]],
    m9_rows: list[dict[str, Any]],
) -> list[dict[str, Any]]:
    """Compare LB vs. M9-glucose outcomes per matched gene to identify condition shifts."""
    lb_by_id = {r["gene_id"]: r for r in lb_rows}
    m9_by_id = {r["gene_id"]: r for r in m9_rows}
    common_ids = sorted(set(lb_by_id) & set(m9_by_id))

    cond_rows: list[dict[str, Any]] = []
    for gid in common_ids:
        lb = lb_by_id[gid]
        m9 = m9_by_id[gid]

        exp_lb = lb["exp_phenotype_category"]
        exp_m9 = m9["exp_phenotype_category"]
        mod_lb = lb["predicted_phenotype_category"]
        mod_m9 = m9["predicted_phenotype_category"]

        exp_shift = exp_lb != exp_m9
        mod_shift = mod_lb != mod_m9
        if not (exp_shift or mod_shift):
            continue

        exp_score_diff = float(m9["exp_gene_score"]) - float(lb["exp_gene_score"])
        mod_rel_diff = float(m9["relative_growth"]) - float(lb["relative_growth"])

        if exp_m9 == "essential_strong_defect" and exp_lb == "no_substantial_defect" and mod_m9 == "essential_no_growth" and mod_lb == "no_substantial_effect":
            shift_class = "concordant_m9_specific_essential"
        elif exp_shift and mod_shift:
            shift_class = "both_condition_dependent"
        elif mod_shift and not exp_shift:
            shift_class = "model_only_condition_shift"
        else:
            shift_class = "experimental_only_condition_shift"

        cond_rows.append(
            {
                "gene_id": gid,
                "locus_tag": lb["locus_tag"],
                "gene_symbol": lb["gene_symbol"],
                "exp_lb_score": lb["exp_gene_score"],
                "exp_m9_score": m9["exp_gene_score"],
                "exp_score_m9_minus_lb": round(exp_score_diff, 6),
                "exp_lb_category": exp_lb,
                "exp_m9_category": exp_m9,
                "model_lb_relative_growth": lb["relative_growth"],
                "model_m9_relative_growth": m9["relative_growth"],
                "model_rel_m9_minus_lb": round(mod_rel_diff, 6),
                "model_lb_category": mod_lb,
                "model_m9_category": mod_m9,
                "condition_shift_pattern": shift_class,
                "subsystems": lb.get("subsystems", ""),
            }
        )
    return cond_rows


def wilson_confidence_interval(successes: int, total: int, z: float = 1.959963984540054) -> tuple[float, float]:
    """Return 95% Wilson score confidence bounds ``(low, high)`` for proportion ``successes / total``."""
    if total <= 0:
        return (0.0, 0.0)
    p = successes / total
    denom = 1.0 + (z * z) / total
    center = (p + (z * z) / (2.0 * total)) / denom
    half_width = (z * math.sqrt((p * (1.0 - p) + (z * z) / (4.0 * total)) / total)) / denom
    return (max(0.0, center - half_width), min(1.0, center + half_width))


def _locate_downstream_same_strand_neighbor(
    sorted_genes: list[dict[str, str]],
    idx_by_locus: dict[str, int],
    locus_tag: str,
) -> dict[str, Any]:
    """Identify the immediate physical downstream gene if on the same strand."""
    idx = idx_by_locus.get(locus_tag)
    if idx is None:
        return {
            "has_same_strand_downstream": False,
            "downstream_locus_tag": "",
            "downstream_gene_symbol": "",
            "downstream_product": "",
            "intergenic_gap_bp": None,
        }
    gene = sorted_genes[idx]
    strand = gene.get("strand", "")
    if strand == "+":
        nb_idx = idx + 1
        if nb_idx >= len(sorted_genes):
            return {
                "has_same_strand_downstream": False,
                "downstream_locus_tag": "",
                "downstream_gene_symbol": "",
                "downstream_product": "",
                "intergenic_gap_bp": None,
            }
        nb = sorted_genes[nb_idx]
        if nb.get("strand", "") != "+":
            return {
                "has_same_strand_downstream": False,
                "downstream_locus_tag": "",
                "downstream_gene_symbol": "",
                "downstream_product": "",
                "intergenic_gap_bp": None,
            }
        gap_bp = int(nb["start"]) - int(gene["end"]) - 1
    elif strand == "-":
        nb_idx = idx - 1
        if nb_idx < 0:
            return {
                "has_same_strand_downstream": False,
                "downstream_locus_tag": "",
                "downstream_gene_symbol": "",
                "downstream_product": "",
                "intergenic_gap_bp": None,
            }
        nb = sorted_genes[nb_idx]
        if nb.get("strand", "") != "-":
            return {
                "has_same_strand_downstream": False,
                "downstream_locus_tag": "",
                "downstream_gene_symbol": "",
                "downstream_product": "",
                "intergenic_gap_bp": None,
            }
        gap_bp = int(gene["start"]) - int(nb["end"]) - 1
    else:
        return {
            "has_same_strand_downstream": False,
            "downstream_locus_tag": "",
            "downstream_gene_symbol": "",
            "downstream_product": "",
            "intergenic_gap_bp": None,
        }

    return {
        "has_same_strand_downstream": True,
        "downstream_locus_tag": nb["locus_tag"],
        "downstream_gene_symbol": nb.get("gene_symbol", ""),
        "downstream_product": nb.get("product", ""),
        "intergenic_gap_bp": gap_bp,
    }


def analyze_operon_polarity_risk(
    matched_rows: list[dict[str, Any]],
    mg1655_genes: list[dict[str, str]],
    exp_by_locus: dict[str, dict[str, str]],
    condition_label: str,
    *,
    max_intergenic_bp: int | None = 100,
    sensitivity_gaps: Sequence[int | None] = (50, 100, 150, None),
) -> dict[str, Any]:
    """Quantify potential downstream CRISPRi operon-polarity indicators across matched genes.

    Operational genomic-context definition of ``potential_polarity_flag``:
    1. The immediate physical downstream locus in ``NC_000913.3`` lies on the same strand.
    2. The intergenic spacing satisfies ``gap_bp <= max_intergenic_bp`` (unless ``None``).
    3. That downstream locus has a usable non-duplicate CRISPRi measurement in the matched
       condition with ``score_category == 'essential_strong_defect'`` (``gene_score < -3.0``).

    This flag identifies genomic-context candidates for possible polarity; it does not prove
    co-transcription into an operon or causal CRISPRi polarity.
    """
    if not matched_rows:
        raise ValueError("matched_rows must not be empty.")
    if not mg1655_genes:
        raise ValueError("mg1655_genes must not be empty.")

    sorted_genes = sorted(mg1655_genes, key=lambda g: (int(g["start"]), int(g["end"])))
    idx_by_locus = {g["locus_tag"]: i for i, g in enumerate(sorted_genes)}

    annotated_records: list[dict[str, Any]] = []
    for row in matched_rows:
        lt = str(row["locus_tag"])
        nb_info = _locate_downstream_same_strand_neighbor(sorted_genes, idx_by_locus, lt)
        ds_lt = nb_info["downstream_locus_tag"]
        ds_exp = exp_by_locus.get(ds_lt, {}) if ds_lt else {}
        ds_usable = (ds_exp.get("has_usable_measurement") or "") == "True"
        ds_score: float | None = float(ds_exp["gene_score"]) if ds_usable and ds_exp.get("gene_score") not in (None, "") else None
        ds_cat = ds_exp.get("score_category", "") if ds_usable else "not_measured"
        ds_strong_defect = bool(ds_usable and ds_cat == "essential_strong_defect")

        gap_bp = nb_info["intergenic_gap_bp"]
        within_gap = bool(
            nb_info["has_same_strand_downstream"]
            and gap_bp is not None
            and (max_intergenic_bp is None or gap_bp <= max_intergenic_bp)
        )
        flagged = bool(within_gap and ds_strong_defect)

        annotated_records.append(
            {
                **row,
                "has_same_strand_downstream": nb_info["has_same_strand_downstream"],
                "downstream_locus_tag": ds_lt,
                "downstream_gene_symbol": nb_info["downstream_gene_symbol"],
                "downstream_product": nb_info["downstream_product"],
                "intergenic_gap_bp": gap_bp if gap_bp is not None else "",
                "downstream_exp_usable": ds_usable,
                "downstream_exp_score": round(ds_score, 6) if ds_score is not None else "",
                "downstream_exp_category": ds_cat,
                "downstream_strong_defect": ds_strong_defect,
                "potential_polarity_flag": flagged,
            }
        )

    def _summarize_group(group_name: str, subset: list[dict[str, Any]], gap_limit: int | None) -> dict[str, Any]:
        total = len(subset)
        flagged_n = sum(
            1
            for rec in subset
            if rec["has_same_strand_downstream"]
            and rec["intergenic_gap_bp"] != ""
            and (gap_limit is None or int(rec["intergenic_gap_bp"]) <= gap_limit)
            and rec["downstream_strong_defect"]
        )
        prop = flagged_n / total if total > 0 else 0.0
        ci_low, ci_high = wilson_confidence_interval(flagged_n, total)
        return {
            "total": total,
            "flagged": flagged_n,
            "unflagged": total - flagged_n,
            "proportion": prop,
            "ci95_low": ci_low,
            "ci95_high": ci_high,
        }

    summary_rows: list[dict[str, Any]] = []
    threshold_values = list(dict.fromkeys([*sensitivity_gaps, max_intergenic_bp]))
    for gap_limit in threshold_values:
        gap_label = "any_same_strand" if gap_limit is None else f"<= {gap_limit} bp"
        is_primary = gap_limit == max_intergenic_bp

        disc_rows = [r for r in annotated_records if r["agreement_category"] == "disagree_model_dispensable_exp_defect"]
        agree_ess_rows = [r for r in annotated_records if r["agreement_category"] == "agree_essential"]
        agree_non_ess_rows = [r for r in annotated_records if r["agreement_category"] == "agree_non_essential"]
        non_disc_rows = [r for r in annotated_records if r["agreement_category"] != "disagree_model_dispensable_exp_defect"]

        disc_stats = _summarize_group("disagree_model_dispensable_exp_defect", disc_rows, gap_limit)
        ess_stats = _summarize_group("agree_essential", agree_ess_rows, gap_limit)

        or_vs_ess, p_vs_ess = fisher_exact(
            [
                [disc_stats["flagged"], disc_stats["unflagged"]],
                [ess_stats["flagged"], ess_stats["unflagged"]],
            ],
            alternative="two-sided",
        )

        # Primary comparison: false negatives vs. concordant essential genes (same experimental class).
        # Agree non-essential and pooled non-discordant strata are retained only as descriptive observations.
        for stratum, subset, comp_label, odds_r, p_val in (
            ("disagree_model_dispensable_exp_defect", disc_rows, "vs_agree_essential", or_vs_ess, p_vs_ess),
            ("agree_essential", agree_ess_rows, "primary_control_concordant_essential", "", ""),
            ("agree_non_essential", agree_non_ess_rows, "descriptive_non_essential_reference", "", ""),
            ("all_non_discordant", non_disc_rows, "descriptive_all_non_discordant_summary", "", ""),
        ):
            st = _summarize_group(stratum, subset, gap_limit)
            p_formatted = ""
            if p_val != "":
                p_num = float(p_val)
                p_formatted = f"{p_num:.4f}" if p_num >= 0.001 else f"{p_num:.3e}"
            summary_rows.append(
                {
                    "condition": condition_label,
                    "intergenic_threshold": gap_label,
                    "is_primary_threshold": is_primary,
                    "stratum": stratum,
                    "n_genes": st["total"],
                    "flagged_count": st["flagged"],
                    "unflagged_count": st["unflagged"],
                    "flagged_proportion": round(st["proportion"], 6),
                    "ci95_low": round(st["ci95_low"], 6),
                    "ci95_high": round(st["ci95_high"], 6),
                    "comparison_group": comp_label,
                    "fisher_odds_ratio": round(float(odds_r), 4) if odds_r != "" else "",
                    "fisher_p_value": p_formatted,
                }
            )

        # Under primary threshold, also break down all remaining agreement strata
        if is_primary:
            for extra_cat in (
                "partial_impairment_agreement",
                "disagree_model_essential_exp_no_defect",
                "intermediate_or_graded_mismatch",
            ):
                extra_rows = [r for r in annotated_records if r["agreement_category"] == extra_cat]
                st = _summarize_group(extra_cat, extra_rows, gap_limit)
                summary_rows.append(
                    {
                        "condition": condition_label,
                        "intergenic_threshold": gap_label,
                        "is_primary_threshold": True,
                        "stratum": extra_cat,
                        "n_genes": st["total"],
                        "flagged_count": st["flagged"],
                        "unflagged_count": st["unflagged"],
                        "flagged_proportion": round(st["proportion"], 6),
                        "ci95_low": round(st["ci95_low"], 6),
                        "ci95_high": round(st["ci95_high"], 6),
                        "comparison_group": "additional_agreement_stratum",
                        "fisher_odds_ratio": "",
                        "fisher_p_value": "",
                    }
                )

    discordant_cases = [
        {
            "condition": condition_label,
            "gene_id": r["gene_id"],
            "locus_tag": r["locus_tag"],
            "gene_symbol": r["gene_symbol"],
            "exp_gene_score": r["exp_gene_score"],
            "relative_growth": r["relative_growth"],
            "gpr_categories": r["gpr_categories"],
            "subsystems": r["subsystems"],
            "has_same_strand_downstream": r["has_same_strand_downstream"],
            "downstream_locus_tag": r["downstream_locus_tag"],
            "downstream_gene_symbol": r["downstream_gene_symbol"],
            "downstream_product": r["downstream_product"],
            "intergenic_gap_bp": r["intergenic_gap_bp"],
            "downstream_exp_usable": r["downstream_exp_usable"],
            "downstream_exp_score": r["downstream_exp_score"],
            "downstream_exp_category": r["downstream_exp_category"],
            "potential_polarity_flag": r["potential_polarity_flag"],
            "interpretation_note": (
                "Co-directional downstream essential neighbor within threshold (genomic-context polarity indicator; experimental verification needed)"
                if r["potential_polarity_flag"]
                else (
                    "Co-directional downstream essential neighbor beyond primary gap threshold"
                    if r["downstream_strong_defect"]
                    else "No immediate same-strand downstream strong CRISPRi defect observed"
                )
            ),
        }
        for r in annotated_records
        if r["agreement_category"] == "disagree_model_dispensable_exp_defect"
    ]
    discordant_cases.sort(key=lambda x: (not bool(x["potential_polarity_flag"]), float(x["exp_gene_score"])))

    return {
        "annotated_records": annotated_records,
        "summary_rows": summary_rows,
        "discordant_cases": discordant_cases,
    }
