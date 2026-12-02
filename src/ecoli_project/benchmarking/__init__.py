"""Phase 4: Experimental data matching, evaluation metrics, and error analysis."""

from ecoli_project.benchmarking.data_matching import ExperimentalDatasetSpec, load_experimental_dataset, match_predictions_to_observations
from ecoli_project.benchmarking.error_analysis import categorize_prediction_errors
from ecoli_project.benchmarking.evaluation import ClassificationMetrics, compute_classification_metrics

__all__ = [
    "ClassificationMetrics",
    "ExperimentalDatasetSpec",
    "categorize_prediction_errors",
    "compute_classification_metrics",
    "load_experimental_dataset",
    "match_predictions_to_observations",
]
