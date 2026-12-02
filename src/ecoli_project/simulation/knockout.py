"""In-silico single-gene knockout simulations and GPR baseline (Phase 3)."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

from ecoli_project.simulation.fba import GrowthCondition


@dataclass(frozen=True)
class KnockoutResult:
    """Single-gene deletion outcome under a given environmental condition."""

    gene_id: str
    condition: str
    wildtype_growth: float
    mutant_growth: float
    relative_growth: float
    solver_status: str


def run_single_gene_knockouts(
    model: Any,
    condition: GrowthCondition,
    gene_ids: list[str] | None = None,
) -> list[KnockoutResult]:
    """Simulate switching off one gene at a time under a specified condition."""
    if not condition.name:
        raise ValueError("GrowthCondition.name must be non-empty.")
    raise NotImplementedError("Phase 3 single-gene knockout simulation is scheduled for implementation.")


def predict_gpr_baseline_essentiality(model: Any) -> dict[str, bool]:
    """Predict gene essentiality using a simple GPR-only baseline (without FBA).

    Used in Phase 4 to test whether stoichiometric FBA improves over local
    gene-reaction relationship heuristics.
    """
    raise NotImplementedError("Phase 3/4 GPR baseline predictor is scheduled for implementation.")
