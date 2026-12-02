"""Flux Balance Analysis (FBA) baseline setup and optimization (Phase 3).

Formulation:
    Maximize c^T v
    subject to S v = 0, l <= v <= u
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any


@dataclass(frozen=True)
class GrowthCondition:
    """Explicit definition of environmental exchange-reaction bounds."""

    name: str
    description: str
    exchange_bounds: dict[str, tuple[float, float]]


def apply_growth_condition(model: Any, condition: GrowthCondition) -> Any:
    """Return a model copy configured with exchange bounds for ``condition``."""
    if not condition.name:
        raise ValueError("GrowthCondition.name must be non-empty.")
    raise NotImplementedError("Phase 3 media configuration is scheduled for implementation.")


def run_fba(model: Any) -> dict[str, Any]:
    """Solve Flux Balance Analysis on a configured COBRApy model."""
    raise NotImplementedError("Phase 3 FBA execution is scheduled for implementation.")
