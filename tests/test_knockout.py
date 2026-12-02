"""Initial tests for Phase 3 FBA and single-gene knockout simulation modules."""

import pytest

from ecoli_project.simulation import (
    GrowthCondition,
    KnockoutResult,
    apply_growth_condition,
    predict_gpr_baseline_essentiality,
    run_fba,
    run_single_gene_knockouts,
)


def test_simulation_module_imports() -> None:
    assert callable(apply_growth_condition)
    assert callable(run_fba)
    assert callable(run_single_gene_knockouts)
    assert callable(predict_gpr_baseline_essentiality)


def test_growth_condition_and_knockout_result_dataclasses() -> None:
    # Synthetic configuration structure for unit testing dataclass fields only
    condition = GrowthCondition(
        name="synthetic_minimal_glucose",
        description="Synthetic test condition (not a biological simulation).",
        exchange_bounds={"EX_glc__D_e": (-10.0, 1000.0)},
    )
    result = KnockoutResult(
        gene_id="b0001",
        condition=condition.name,
        wildtype_growth=0.85,
        mutant_growth=0.0,
        relative_growth=0.0,
        solver_status="optimal",
    )
    assert condition.name == "synthetic_minimal_glucose"
    assert result.relative_growth == 0.0


def test_empty_condition_name_raises_value_error() -> None:
    invalid_condition = GrowthCondition(name="", description="invalid", exchange_bounds={})
    with pytest.raises(ValueError):
        apply_growth_condition(model=None, condition=invalid_condition)

    with pytest.raises(ValueError):
        run_single_gene_knockouts(model=None, condition=invalid_condition)
