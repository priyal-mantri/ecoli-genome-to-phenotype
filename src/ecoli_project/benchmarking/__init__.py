"""Phase 4 / Stage 1 & 4: Experimental data processing, matching, evaluation, and error analysis."""

from ecoli_project.benchmarking.data_matching import (
    ExperimentalDatasetSpec,
    load_experimental_dataset,
    match_knockouts_to_rousset,
    match_predictions_to_observations,
    prepare_rousset_cds_dataset,
)
from ecoli_project.benchmarking.error_analysis import (
    analyze_condition_dependent_effects,
    categorize_prediction_errors,
    classify_agreement,
    summarize_agreement_counts,
)
from ecoli_project.benchmarking.evaluation import (
    EXP_CATEGORIES,
    MODEL_CATEGORIES,
    ClassificationMetrics,
    build_binary_essentiality_evaluation,
    build_category_confusion_matrix,
    compute_classification_metrics,
)
from ecoli_project.benchmarking.rousset_data import (
    classify_crispri_score,
    extract_rousset_mg1655_datasets,
    inspect_rousset_workbook,
)

__all__ = [
    "EXP_CATEGORIES",
    "MODEL_CATEGORIES",
    "ClassificationMetrics",
    "ExperimentalDatasetSpec",
    "analyze_condition_dependent_effects",
    "build_binary_essentiality_evaluation",
    "build_category_confusion_matrix",
    "categorize_prediction_errors",
    "classify_agreement",
    "classify_crispri_score",
    "compute_classification_metrics",
    "extract_rousset_mg1655_datasets",
    "inspect_rousset_workbook",
    "load_experimental_dataset",
    "match_knockouts_to_rousset",
    "match_predictions_to_observations",
    "prepare_rousset_cds_dataset",
    "summarize_agreement_counts",
]
