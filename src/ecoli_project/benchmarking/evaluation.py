"""Evaluation metrics and confusion matrices for Stage 4 model-experiment comparison."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from typing import Any, Sequence

EXP_CATEGORIES: tuple[str, ...] = (
    "essential_strong_defect",
    "intermediate_effect",
    "no_substantial_defect",
)

MODEL_CATEGORIES: tuple[str, ...] = (
    "essential_no_growth",
    "strong_growth_impairment",
    "moderate_growth_impairment",
    "no_substantial_effect",
)


@dataclass(frozen=True)
class ClassificationMetrics:
    """Condition-specific binary classification metrics for knockout predictions."""

    tp: int
    fp: int
    tn: int
    fn: int
    precision: float
    recall: float
    specificity: float
    balanced_accuracy: float


def compute_classification_metrics(
    y_true: Sequence[bool],
    y_pred: Sequence[bool],
) -> ClassificationMetrics:
    """Compute confusion counts, precision, recall, specificity, and balanced accuracy."""
    if len(y_true) != len(y_pred):
        raise ValueError("y_true and y_pred must have the same length.")
    if len(y_true) == 0:
        raise ValueError("y_true and y_pred must not be empty.")

    tp = sum(1 for yt, yp in zip(y_true, y_pred) if yt and yp)
    fp = sum(1 for yt, yp in zip(y_true, y_pred) if (not yt) and yp)
    tn = sum(1 for yt, yp in zip(y_true, y_pred) if (not yt) and (not yp))
    fn = sum(1 for yt, yp in zip(y_true, y_pred) if yt and (not yp))

    precision = tp / (tp + fp) if (tp + fp) > 0 else 0.0
    recall = tp / (tp + fn) if (tp + fn) > 0 else 0.0
    specificity = tn / (tn + fp) if (tn + fp) > 0 else 0.0
    balanced_accuracy = 0.5 * (recall + specificity)

    return ClassificationMetrics(
        tp=tp,
        fp=fp,
        tn=tn,
        fn=fn,
        precision=precision,
        recall=recall,
        specificity=specificity,
        balanced_accuracy=balanced_accuracy,
    )


def build_category_confusion_matrix(
    matched_rows: list[dict[str, Any]],
) -> list[dict[str, Any]]:
    """Build a 3x4 confusion matrix of experimental vs. model phenotype categories."""
    pair_counts = Counter(
        (r["exp_phenotype_category"], r["predicted_phenotype_category"]) for r in matched_rows
    )
    matrix_rows: list[dict[str, Any]] = []
    for exp_cat in EXP_CATEGORIES:
        row: dict[str, Any] = {"experimental_category": exp_cat}
        row_total = 0
        for mod_cat in MODEL_CATEGORIES:
            cnt = pair_counts.get((exp_cat, mod_cat), 0)
            row[mod_cat] = cnt
            row_total += cnt
        row["row_total"] = row_total
        matrix_rows.append(row)

    col_totals: dict[str, Any] = {"experimental_category": "column_total"}
    grand_total = 0
    for mod_cat in MODEL_CATEGORIES:
        col_sum = sum(r[mod_cat] for r in matrix_rows)
        col_totals[mod_cat] = col_sum
        grand_total += col_sum
    col_totals["row_total"] = grand_total
    matrix_rows.append(col_totals)
    return matrix_rows


def build_binary_essentiality_evaluation(
    matched_rows: list[dict[str, Any]],
) -> dict[str, Any]:
    """Compute binary 2x2 essentiality confusion matrix and metrics.

    Primary definition:
    - Experimental positive: ``essential_strong_defect`` (CRISPRi ``gene_score < -3``)
    - Model positive: ``essential_no_growth`` (relative growth <= 1e-6)
    """
    y_true = [r["exp_phenotype_category"] == "essential_strong_defect" for r in matched_rows]
    y_pred = [r["predicted_phenotype_category"] == "essential_no_growth" for r in matched_rows]
    metrics = compute_classification_metrics(y_true, y_pred)

    matrix_2x2 = [
        {
            "experimental_binary": "essential_strong_defect (score < -3)",
            "model_essential_no_growth": metrics.tp,
            "model_viable_or_non_essential": metrics.fn,
            "row_total": metrics.tp + metrics.fn,
        },
        {
            "experimental_binary": "non_essential_or_intermediate (score >= -3)",
            "model_essential_no_growth": metrics.fp,
            "model_viable_or_non_essential": metrics.tn,
            "row_total": metrics.fp + metrics.tn,
        },
    ]

    # Sensitivity check excluding experimental intermediate genes (-3 <= score <= -1)
    strict_rows = [r for r in matched_rows if r["exp_phenotype_category"] != "intermediate_effect"]
    strict_metrics = compute_classification_metrics(
        [r["exp_phenotype_category"] == "essential_strong_defect" for r in strict_rows],
        [r["predicted_phenotype_category"] == "essential_no_growth" for r in strict_rows],
    )

    return {
        "metrics_all_matched": metrics,
        "metrics_excluding_intermediate": strict_metrics,
        "matrix_2x2": matrix_2x2,
    }


PRIMARY_PURE_GPR_CATEGORIES: frozenset[str] = frozenset(
    {"single_gene", "isoenzymes_or", "complex_and", "mixed_and_or"}
)


def _summarize_gpr_subset(
    rows: list[dict[str, Any]],
    *,
    condition_label: str,
    scope: str,
    gpr_category: str,
    min_group_size: int = 10,
) -> dict[str, Any]:
    """Compute binary essentiality metrics and sufficiency notes for one GPR subset."""
    y_true = [str(r["exp_phenotype_category"]) == "essential_strong_defect" for r in rows]
    y_pred = [str(r["predicted_phenotype_category"]) == "essential_no_growth" for r in rows]

    n_genes = len(rows)
    tp = sum(1 for yt, yp in zip(y_true, y_pred) if yt and yp)
    fp = sum(1 for yt, yp in zip(y_true, y_pred) if (not yt) and yp)
    tn = sum(1 for yt, yp in zip(y_true, y_pred) if (not yt) and (not yp))
    fn = sum(1 for yt, yp in zip(y_true, y_pred) if yt and (not yp))

    exp_pos = tp + fn
    exp_neg = tn + fp
    mod_pos = tp + fp

    precision: float | str = round(tp / mod_pos, 6) if mod_pos > 0 else "NA"
    recall: float | str = round(tp / exp_pos, 6) if exp_pos > 0 else "NA"
    specificity: float | str = round(tn / exp_neg, 6) if exp_neg > 0 else "NA"
    balanced_accuracy: float | str = (
        round(0.5 * ((tp / exp_pos) + (tn / exp_neg)), 6)
        if exp_pos > 0 and exp_neg > 0
        else "NA"
    )

    reasons: list[str] = []
    if n_genes < min_group_size:
        reasons.append(f"small sample size (n={n_genes} < {min_group_size})")
    if mod_pos == 0:
        reasons.append("zero model-positive predictions (precision undefined)")
    if exp_pos == 0:
        reasons.append("zero experimentally essential observations (recall undefined)")
    if exp_neg == 0:
        reasons.append("zero experimentally non-essential observations (specificity undefined)")

    if n_genes < min_group_size:
        sufficiency_status = "insufficient_small_sample"
    elif reasons:
        sufficiency_status = "degenerate_class_distribution"
    else:
        sufficiency_status = "sufficient"

    return {
        "condition": condition_label,
        "scope": scope,
        "gpr_category": gpr_category,
        "n_genes": n_genes,
        "exp_positive_count": exp_pos,
        "model_positive_count": mod_pos,
        "tp": tp,
        "fp": fp,
        "tn": tn,
        "fn": fn,
        "precision": precision,
        "recall": recall,
        "specificity": specificity,
        "balanced_accuracy": balanced_accuracy,
        "sufficiency_status": sufficiency_status,
        "limitation_note": "; ".join(reasons) if reasons else "All binary metrics defined.",
    }


def evaluate_by_gpr_category(
    matched_rows: list[dict[str, Any]],
    condition_label: str,
    *,
    min_group_size: int = 10,
    min_primary_tier_size: int = 20,
) -> list[dict[str, Any]]:
    """Evaluate binary FBA essentiality predictions stratified by gene-level GPR categories.

    Produces two complementary scopes:
    - ``exact_gpr_signature``: every unique ``gpr_categories`` string observed in ``matched_rows``.
    - ``primary_gpr_tier``: preserves well-populated signatures (``n >= min_primary_tier_size``
      or one of the 4 canonical reaction-rule types) and pools rarer multi-rule pleiotropic
      combinations into ``other_multi_gpr_pleiotropic``.
    """
    if not matched_rows:
        raise ValueError("matched_rows must not be empty.")

    exact_groups: dict[str, list[dict[str, Any]]] = {}
    for row in matched_rows:
        cat = str(row.get("gpr_categories") or "").strip() or "unannotated_gpr"
        exact_groups.setdefault(cat, []).append(row)

    results: list[dict[str, Any]] = []
    # 1. Consolidated primary tiers (ordered by sample size descending)
    primary_groups: dict[str, list[dict[str, Any]]] = {}
    for cat, grp in exact_groups.items():
        if cat in PRIMARY_PURE_GPR_CATEGORIES or len(grp) >= min_primary_tier_size:
            primary_groups.setdefault(cat, []).extend(grp)
        else:
            primary_groups.setdefault("other_multi_gpr_pleiotropic", []).extend(grp)

    for cat, grp in sorted(primary_groups.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        results.append(
            _summarize_gpr_subset(
                grp,
                condition_label=condition_label,
                scope="primary_gpr_tier",
                gpr_category=cat,
                min_group_size=min_group_size,
            )
        )

    # 2. All exact GPR category signatures verbatim
    for cat, grp in sorted(exact_groups.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        results.append(
            _summarize_gpr_subset(
                grp,
                condition_label=condition_label,
                scope="exact_gpr_signature",
                gpr_category=cat,
                min_group_size=min_group_size,
            )
        )

    return results
