"""Agreement, disagreement, and condition-dependence analysis (Stage 4)."""

from __future__ import annotations

from collections import Counter
import csv
from pathlib import Path
from typing import Any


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
