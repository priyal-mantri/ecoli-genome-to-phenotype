"""Metabolic model loading and structural inspection utilities (Phase 2)."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any


@dataclass(frozen=True)
class ModelSummary:
    """High-level structural summary of a COBRApy metabolic model."""

    model_id: str
    num_genes: int
    num_reactions: int
    num_metabolites: int
    compartments: tuple[str, ...]


def load_metabolic_model(model_path: Path | str) -> Any:
    """Load an SBML (``.xml``/``.sbml``) or JSON metabolic model via COBRApy.

    Parameters
    ----------
    model_path:
        Path to the local model file (e.g., iML1515).
    """
    path = Path(model_path)
    if not path.is_file():
        raise FileNotFoundError(f"Metabolic model file not found: {path}")

    suffix = path.suffix.lower()
    if suffix not in {".xml", ".sbml", ".json"}:
        raise ValueError(
            f"Unsupported model file extension '{suffix}'. Expected .xml, .sbml, or .json."
        )

    raise NotImplementedError("Phase 2 model loading is scheduled for implementation.")


def summarize_model(model: Any) -> ModelSummary:
    """Inspect basic counts and compartments of a loaded COBRApy model."""
    raise NotImplementedError("Phase 2 model inspection is scheduled for implementation.")
