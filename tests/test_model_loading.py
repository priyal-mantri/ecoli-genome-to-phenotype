"""Initial tests for Phase 2 metabolic model loading and GPR analysis modules."""

from pathlib import Path

import pytest

from ecoli_project.metabolic_model import (
    ModelSummary,
    classify_gpr_rule,
    load_metabolic_model,
    map_genome_to_model_genes,
    summarize_gpr_relationships,
    summarize_model,
)


def test_metabolic_model_module_imports() -> None:
    assert ModelSummary is not None
    assert callable(load_metabolic_model)
    assert callable(summarize_model)
    assert callable(classify_gpr_rule)
    assert callable(summarize_gpr_relationships)
    assert callable(map_genome_to_model_genes)


def test_missing_model_file_raises_file_not_found(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError):
        load_metabolic_model(tmp_path / "nonexistent_model.xml")


def test_unsupported_model_extension_raises_value_error(tmp_path: Path) -> None:
    # Small synthetic placeholder file for extension validation only
    bad_file = tmp_path / "synthetic_model.txt"
    bad_file.write_text("synthetic placeholder", encoding="utf-8")

    with pytest.raises(ValueError):
        load_metabolic_model(bad_file)


def test_classify_gpr_rule_type_validation() -> None:
    with pytest.raises(TypeError):
        classify_gpr_rule(123)  # type: ignore[arg-type]
