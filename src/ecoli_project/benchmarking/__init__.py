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
    analyze_operon_polarity_risk,
    categorize_prediction_errors,
    classify_agreement,
    summarize_agreement_counts,
    wilson_confidence_interval,
)
from ecoli_project.benchmarking.evaluation import (
    EXP_CATEGORIES,
    MODEL_CATEGORIES,
    ClassificationMetrics,
    build_binary_essentiality_evaluation,
    build_category_confusion_matrix,
    compute_classification_metrics,
    evaluate_by_gpr_category,
)
from ecoli_project.benchmarking.rousset_data import (
    classify_crispri_score,
    extract_rousset_mg1655_datasets,
    inspect_rousset_workbook,
)
from ecoli_project.benchmarking.spotlight_selection import (
    CANDIDATE_CATEGORY_LABELS,
    DEFAULT_SPOTLIGHT_SPECS,
    PanelSelectionSpec,
    build_spotlight_panel,
    load_candidate_gene_records,
    screen_spotlight_candidates,
    verify_cds_suitability,
)

__all__ = [
    "CANDIDATE_CATEGORY_LABELS",
    "DEFAULT_SPOTLIGHT_SPECS",
    "EXP_CATEGORIES",
    "MODEL_CATEGORIES",
    "ClassificationMetrics",
    "ExperimentalDatasetSpec",
    "PanelSelectionSpec",
    "analyze_condition_dependent_effects",
    "analyze_operon_polarity_risk",
    "build_binary_essentiality_evaluation",
    "build_category_confusion_matrix",
    "build_spotlight_panel",
    "categorize_prediction_errors",
    "classify_agreement",
    "classify_crispri_score",
    "compute_classification_metrics",
    "evaluate_by_gpr_category",
    "extract_rousset_mg1655_datasets",
    "inspect_rousset_workbook",
    "load_candidate_gene_records",
    "load_experimental_dataset",
    "match_knockouts_to_rousset",
    "match_predictions_to_observations",
    "wilson_confidence_interval",
    "prepare_rousset_cds_dataset",
    "screen_spotlight_candidates",
    "summarize_agreement_counts",
    "verify_cds_suitability",
]
