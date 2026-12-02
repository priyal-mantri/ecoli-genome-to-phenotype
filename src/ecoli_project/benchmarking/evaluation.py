"""Binary phenotype evaluation metrics for knockout benchmarking (Phase 4)."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence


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
    """Compute confusion counts, precision, recall, specificity, and balanced accuracy.

    Parameters
    ----------
    y_true:
        Ground-truth boolean labels (e.g., ``True`` for essential / no-growth).
    y_pred:
        Predicted boolean labels matching ``y_true`` length.
    """
    if len(y_true) != len(y_pred):
        raise ValueError("y_true and y_pred must have the same length.")
    if len(y_true) == 0:
        raise ValueError("y_true and y_pred must not be empty.")
    raise NotImplementedError("Phase 4 evaluation metric computation is scheduled for implementation.")
