"""Initial tests for Phase 4 benchmarking, evaluation, and visualization modules."""

from pathlib import Path

import pytest

from ecoli_project.benchmarking import (
    ClassificationMetrics,
    ExperimentalDatasetSpec,
    categorize_prediction_errors,
    compute_classification_metrics,
    load_experimental_dataset,
    match_predictions_to_observations,
)
from ecoli_project.visualization import (
    plot_benchmark_comparison,
    plot_gc_skew,
    plot_knockout_growth_distribution,
)


def test_benchmarking_and_visualization_imports() -> None:
    assert ClassificationMetrics is not None
    assert callable(match_predictions_to_observations)
    assert callable(categorize_prediction_errors)
    assert callable(plot_gc_skew)
    assert callable(plot_knockout_growth_distribution)
    assert callable(plot_benchmark_comparison)


def test_evaluation_input_validation() -> None:
    with pytest.raises(ValueError):
        compute_classification_metrics([True, False], [True])

    with pytest.raises(ValueError):
        compute_classification_metrics([], [])


def test_missing_experimental_dataset_raises_file_not_found(tmp_path: Path) -> None:
    spec = ExperimentalDatasetSpec(
        name="synthetic_dataset",
        strain="MG1655",
        medium="synthetic_medium",
        source="synthetic_unit_test",
        retrieval_date="2026-12-02",
        identifier_column="gene_id",
        phenotype_column="essential",
    )
    with pytest.raises(FileNotFoundError):
        load_experimental_dataset(tmp_path / "missing_dataset.csv", spec)
