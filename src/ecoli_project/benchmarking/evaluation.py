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
