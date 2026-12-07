"""Metabolic model loading and structural extraction utilities (Phase 2)."""

from __future__ import annotations

from dataclasses import dataclass
import json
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
    model_name: str = ""
    unique_genes: int = 0
    unique_reactions: int = 0
    unique_metabolites: int = 0


def _serialize_annotations(annotations: dict[str, Any] | None) -> str:
    """Serialize a COBRApy annotation dictionary deterministically as JSON."""
    if not annotations:
        return ""
    return json.dumps(annotations, sort_keys=True, default=str)


def _format_metabolite_terms(
    metabolites: dict[Any, float],
    sign_filter: int,
) -> str:
    """Format reactants (sign_filter=-1) or products (sign_filter=+1) with stoichiometry."""
    terms: list[str] = []
    for met, coeff in sorted(metabolites.items(), key=lambda item: item[0].id):
        if sign_filter < 0 and coeff < 0:
            terms.append(f"{abs(coeff):g} {met.id}")
        elif sign_filter > 0 and coeff > 0:
            terms.append(f"{coeff:g} {met.id}")
    return " + ".join(terms)


def _classify_bound_direction(lower_bound: float, upper_bound: float) -> str:
    """Classify reaction directionality strictly from lower/upper flux bounds."""
    if lower_bound == 0 and upper_bound == 0:
        return "blocked_zero"
    if lower_bound < 0 and upper_bound > 0:
        return "reversible"
    if lower_bound >= 0 and upper_bound > 0:
        return "forward_only"
    if lower_bound < 0 and upper_bound <= 0:
        return "reverse_only"
    return "invalid"


def load_metabolic_model(model_path: Path | str) -> Any:
    """Load an SBML (``.xml``/``.sbml``) or JSON metabolic model via COBRApy.

    Parameters
    ----------
    model_path:
        Path to the local model file (e.g., ``data/raw/iML1515.xml``).
    """
    import cobra

    path = Path(model_path)
    if not path.is_file():
        raise FileNotFoundError(f"Metabolic model file not found: {path}")

    if path.stat().st_size == 0:
        raise ValueError(f"Metabolic model file is empty: {path}")

    suffix = path.suffix.lower()
    if suffix not in {".xml", ".sbml", ".json"}:
        raise ValueError(
            f"Unsupported model file extension '{suffix}'. Expected .xml, .sbml, or .json."
        )

    try:
        if suffix == ".json":
            return cobra.io.load_json_model(str(path))
        return cobra.io.read_sbml_model(str(path))
    except Exception as exc:
        raise ValueError(f"Failed to parse metabolic model '{path}': {exc}") from exc


def summarize_model(model: Any) -> ModelSummary:
    """Extract programmatic counts, unique identifier counts, and compartments."""
    compartments = tuple(sorted((model.compartments or {}).keys()))
    gene_ids = [g.id for g in model.genes]
    rxn_ids = [r.id for r in model.reactions]
    met_ids = [m.id for m in model.metabolites]

    return ModelSummary(
        model_id=str(model.id or ""),
        model_name=str(model.name or ""),
        num_genes=len(gene_ids),
        num_reactions=len(rxn_ids),
        num_metabolites=len(met_ids),
        compartments=compartments,
        unique_genes=len(set(gene_ids)),
        unique_reactions=len(set(rxn_ids)),
        unique_metabolites=len(set(met_ids)),
    )


def extract_gene_table(model: Any) -> list[dict[str, Any]]:
    """Extract gene-level metadata, associated reactions, GPR rules, and annotations."""
    rows: list[dict[str, Any]] = []
    for gene in sorted(model.genes, key=lambda g: g.id):
        rxns = sorted(gene.reactions, key=lambda r: r.id)
        rows.append(
            {
                "gene_id": gene.id,
                "gene_name": gene.name or "",
                "functional": bool(getattr(gene, "functional", True)),
                "num_reactions": len(rxns),
                "reaction_ids": ";".join(r.id for r in rxns),
                "gpr_rules": " | ".join(f"{r.id}: {r.gene_reaction_rule}" for r in rxns),
                "annotations": _serialize_annotations(getattr(gene, "annotation", None)),
            }
        )
    return rows


def extract_reaction_table(model: Any) -> list[dict[str, Any]]:
    """Extract reaction stoichiometry, bounds, reversibility, GPR, and compartment metadata."""
    rows: list[dict[str, Any]] = []
    for rxn in sorted(model.reactions, key=lambda r: r.id):
        met_dict = rxn.metabolites
        sorted_mets = sorted(met_dict.keys(), key=lambda m: m.id)
        stoich = {m.id: float(met_dict[m]) for m in sorted_mets}
        compartments = sorted({str(m.compartment or "") for m in sorted_mets if m.compartment})
        genes = sorted(rxn.genes, key=lambda g: g.id)

        rows.append(
            {
                "reaction_id": rxn.id,
                "reaction_name": rxn.name or "",
                "reactants": _format_metabolite_terms(met_dict, sign_filter=-1),
                "products": _format_metabolite_terms(met_dict, sign_filter=1),
                "stoichiometry": json.dumps(stoich, sort_keys=True),
                "reaction_equation": rxn.reaction,
                "lower_bound": float(rxn.lower_bound),
                "upper_bound": float(rxn.upper_bound),
                "reversible": bool(rxn.reversibility),
                "direction": _classify_bound_direction(
                    float(rxn.lower_bound), float(rxn.upper_bound)
                ),
                "gpr_rule": rxn.gene_reaction_rule or "",
                "num_genes": len(genes),
                "gene_ids": ";".join(g.id for g in genes),
                "num_metabolites": len(sorted_mets),
                "metabolite_ids": ";".join(m.id for m in sorted_mets),
                "compartments": ";".join(compartments),
                "subsystem": rxn.subsystem or "",
                "annotations": _serialize_annotations(getattr(rxn, "annotation", None)),
            }
        )
    return rows


def extract_metabolite_table(model: Any) -> list[dict[str, Any]]:
    """Extract metabolite metadata, formula, charge, compartment, and reaction links."""
    rows: list[dict[str, Any]] = []
    for met in sorted(model.metabolites, key=lambda m: m.id):
        rxns = sorted(met.reactions, key=lambda r: r.id)
        charge_val = met.charge
        rows.append(
            {
                "metabolite_id": met.id,
                "metabolite_name": met.name or "",
                "formula": met.formula or "",
                "charge": "" if charge_val is None else charge_val,
                "compartment": met.compartment or "",
                "num_reactions": len(rxns),
                "reaction_ids": ";".join(r.id for r in rxns),
                "annotations": _serialize_annotations(getattr(met, "annotation", None)),
            }
        )
    return rows


def extract_compartment_table(model: Any) -> list[dict[str, Any]]:
    """Summarize metabolite and reaction counts for every compartment in ``model``."""
    comp_names = dict(model.compartments or {})
    met_counts: dict[str, int] = {}
    rxn_sets: dict[str, set[str]] = {}

    for comp_id in comp_names:
        met_counts[comp_id] = 0
        rxn_sets[comp_id] = set()

    for met in model.metabolites:
        comp_id = str(met.compartment or "")
        met_counts[comp_id] = met_counts.get(comp_id, 0) + 1
        rxn_sets.setdefault(comp_id, set()).update(r.id for r in met.reactions)

    rows: list[dict[str, Any]] = []
    for comp_id in sorted(set(comp_names.keys()) | set(met_counts.keys())):
        rows.append(
            {
                "compartment_id": comp_id,
                "compartment_name": comp_names.get(comp_id, ""),
                "metabolite_count": met_counts.get(comp_id, 0),
                "reaction_count": len(rxn_sets.get(comp_id, set())),
            }
        )
    return rows
