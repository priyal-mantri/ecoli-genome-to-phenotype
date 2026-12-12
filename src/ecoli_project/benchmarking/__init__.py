"""Phase 4 / Stage 1: Experimental dataset acquisition, matching, evaluation, and error analysis."""

from ecoli_project.benchmarking.data_matching import (
    ExperimentalDatasetSpec,
    load_experimental_dataset,
    match_predictions_to_observations,
)
from ecoli_project.benchmarking.error_analysis import categorize_prediction_errors
from ecoli_project.benchmarking.evaluation import ClassificationMetrics, compute_classification_metrics
from ecoli_project.benchmarking.rousset_data import (
    classify_crispri_score,
    extract_rousset_mg1655_datasets,
    inspect_rousset_workbook,
)

__all__ = [
    "ClassificationMetrics",
    "ExperimentalDatasetSpec",
    "categorize_prediction_errors",
    "classify_crispri_score",
    "compute_classification_metrics",
    "extract_rousset_mg1655_datasets",
    "inspect_rousset_workbook",
    "load_experimental_dataset",
    "match_predictions_to_observations",
]
