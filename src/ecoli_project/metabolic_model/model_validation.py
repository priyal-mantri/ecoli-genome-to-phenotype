"""Model quality checks, stoichiometric auditing, and baseline feasibility (Phase 2, Tasks 6 & 7)."""

from __future__ import annotations

from collections import Counter
import math
from typing import Any

from ecoli_project.metabolic_model.functional_analysis import is_transport_reaction


def run_structural_checks(model: Any) -> dict[str, Any]:
    """Perform structural integrity checks on ``model`` without modifying it."""
    gene_ids = [g.id for g in model.genes]
    rxn_ids = [r.id for r in model.reactions]
    met_ids = [m.id for m in model.metabolites]
    gene_id_set = set(gene_ids)

    dup_genes = sorted(gid for gid, cnt in Counter(gene_ids).items() if cnt > 1)
    dup_rxns = sorted(rid for rid, cnt in Counter(rxn_ids).items() if cnt > 1)
    dup_mets = sorted(mid for mid, cnt in Counter(met_ids).items() if cnt > 1)

    missing_gene_ids = sum(1 for g in model.genes if not (g.id or "").strip())
    missing_rxn_ids = sum(1 for r in model.reactions if not (r.id or "").strip())
    missing_met_ids = sum(1 for m in model.metabolites if not (m.id or "").strip())

    missing_rxn_names = sum(1 for r in model.reactions if not (r.name or "").strip())
    missing_met_names = sum(1 for m in model.metabolites if not (m.name or "").strip())
    missing_met_formulas = sum(1 for m in model.metabolites if not (m.formula or "").strip())
    missing_met_charges = sum(1 for m in model.metabolites if m.charge is None)
    missing_rxn_subsystems = sum(1 for r in model.reactions if not (r.subsystem or "").strip())
    missing_rxn_annotations = sum(1 for r in model.reactions if not getattr(r, "annotation", None))

    rxns_without_metabolites = [r.id for r in model.reactions if len(r.metabolites) == 0]
    rxns_invalid_stoich: list[str] = []
    rxns_invalid_bounds: list[str] = []
    missing_gpr_genes: dict[str, list[str]] = {}

    for rxn in model.reactions:
        for coeff in rxn.metabolites.values():
            if not math.isfinite(float(coeff)) or float(coeff) == 0.0:
                rxns_invalid_stoich.append(rxn.id)
                break

        lb = float(rxn.lower_bound)
        ub = float(rxn.upper_bound)
        if not (math.isfinite(lb) and math.isfinite(ub)) or lb > ub:
            rxns_invalid_bounds.append(rxn.id)

        gpr_genes = getattr(rxn, "gpr", None)
        if gpr_genes is not None and getattr(gpr_genes, "genes", None):
            missing = sorted(str(g) for g in gpr_genes.genes if str(g) not in gene_id_set)
            if missing:
                missing_gpr_genes[rxn.id] = missing

    orphan_genes = sorted(g.id for g in model.genes if len(g.reactions) == 0)
    orphan_metabolites = sorted(m.id for m in model.metabolites if len(m.reactions) == 0)

    return {
        "duplicate_gene_ids": dup_genes,
        "duplicate_reaction_ids": dup_rxns,
        "duplicate_metabolite_ids": dup_mets,
        "missing_gene_ids": missing_gene_ids,
        "missing_reaction_ids": missing_rxn_ids,
        "missing_metabolite_ids": missing_met_ids,
        "missing_reaction_names": missing_rxn_names,
        "missing_metabolite_names": missing_met_names,
        "missing_metabolite_formulas": missing_met_formulas,
        "missing_metabolite_charges": missing_met_charges,
        "missing_sbml_reaction_subsystems": missing_rxn_subsystems,
        "missing_reaction_annotations": missing_rxn_annotations,
        "reactions_without_metabolites": rxns_without_metabolites,
        "reactions_with_invalid_stoichiometry": rxns_invalid_stoich,
        "reactions_with_invalid_bounds": rxns_invalid_bounds,
        "gpr_references_missing_from_model": missing_gpr_genes,
        "orphan_genes_no_reactions": orphan_genes,
        "orphan_metabolites_no_reactions": orphan_metabolites,
    }


def _identify_biomass_reaction_ids(model: Any) -> set[str]:
    """Identify biomass reactions via SBO:0000629, objective coefficients, or ID pattern."""
    from cobra.util.solver import linear_reaction_coefficients

    obj_coeffs = linear_reaction_coefficients(model)
    bio_ids: set[str] = set()
    for rxn in model.reactions:
        sbo = str((getattr(rxn, "annotation", None) or {}).get("sbo", ""))
        if sbo == "SBO:0000629" or "BIOMASS" in rxn.id.upper() or rxn in obj_coeffs:
            bio_ids.add(rxn.id)
    return bio_ids


def audit_reaction_balance(model: Any) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Audit mass and charge balance for all reactions without modifying ``model``."""
    boundary_ids = {r.id for r in model.boundary}
    biomass_ids = _identify_biomass_reaction_ids(model)

    rows: list[dict[str, Any]] = []
    status_counts: Counter[str] = Counter()

    for rxn in sorted(model.reactions, key=lambda r: r.id):
        missing_formula_mets = sorted(
            m.id for m in rxn.metabolites if not (getattr(m, "formula", "") or "").strip()
        )
        missing_charge_mets = sorted(
            m.id for m in rxn.metabolites if getattr(m, "charge", None) is None
        )

        if rxn.id in boundary_ids:
            category = "boundary_exchange_or_demand"
            status = "intentionally_unbalanced_boundary"
            imbalance_str = ""
        elif rxn.id in biomass_ids:
            category = "biomass_objective"
            status = "intentionally_unbalanced_biomass"
            imbalance_str = ""
        else:
            category = "transport" if is_transport_reaction(rxn) else "metabolic"
            if missing_formula_mets or missing_charge_mets:
                status = "uncheckable_missing_formula_or_charge"
                imbalance_str = (
                    f"missing_formula={len(missing_formula_mets)}, "
                    f"missing_charge={len(missing_charge_mets)}"
                )
            else:
                imb = rxn.check_mass_balance()
                if imb:
                    status = "imbalanced"
                    imbalance_str = "; ".join(f"{k}: {v:g}" for k, v in sorted(imb.items()))
                else:
                    status = "balanced"
                    imbalance_str = ""

        status_counts[status] += 1
        rows.append(
            {
                "reaction_id": rxn.id,
                "reaction_name": rxn.name or "",
                "reaction_category": category,
                "balance_status": status,
                "imbalance_details": imbalance_str,
                "missing_formula_metabolites": ";".join(missing_formula_mets),
                "missing_charge_metabolites": ";".join(missing_charge_mets),
            }
        )

    checked_internal = (
        status_counts.get("balanced", 0) + status_counts.get("imbalanced", 0)
    )
    summary = {
        "total_reactions": len(rows),
        "checked_internal_reactions": checked_internal,
        "balanced_internal_reactions": status_counts.get("balanced", 0),
        "imbalanced_internal_reactions": status_counts.get("imbalanced", 0),
        "uncheckable_internal_reactions": status_counts.get(
            "uncheckable_missing_formula_or_charge", 0
        ),
        "boundary_reactions_excluded_from_balance": status_counts.get(
            "intentionally_unbalanced_boundary", 0
        ),
        "biomass_reactions_excluded_from_balance": status_counts.get(
            "intentionally_unbalanced_biomass", 0
        ),
        "imbalanced_reaction_ids": [r["reaction_id"] for r in rows if r["balance_status"] == "imbalanced"],
    }
    return rows, summary


def summarize_reaction_bounds(model: Any) -> dict[str, Any]:
    """Summarize reaction directionality and bounds across all, exchange, and transport reactions."""
    exchange_ids = {r.id for r in model.exchanges}
    boundary_ids = {r.id for r in model.boundary}

    def _bucket(rxn: Any) -> str:
        lb = float(rxn.lower_bound)
        ub = float(rxn.upper_bound)
        if not (math.isfinite(lb) and math.isfinite(ub)) or lb > ub:
            return "invalid"
        if lb == 0.0 and ub == 0.0:
            return "blocked_zero"
        if lb < 0.0 and ub > 0.0:
            return "reversible"
        if lb >= 0.0 and ub > 0.0:
            return "forward_only"
        return "reverse_only"

    all_counts: Counter[str] = Counter()
    exchange_counts: Counter[str] = Counter()
    transport_counts: Counter[str] = Counter()
    blocked_ids: list[str] = []
    reverse_only_ids: list[str] = []

    for rxn in model.reactions:
        b = _bucket(rxn)
        all_counts[b] += 1
        if b == "blocked_zero":
            blocked_ids.append(rxn.id)
        elif b == "reverse_only":
            reverse_only_ids.append(rxn.id)

        if rxn.id in exchange_ids:
            exchange_counts[b] += 1
        elif rxn.id not in boundary_ids and is_transport_reaction(rxn):
            transport_counts[b] += 1

    return {
        "total_reactions": len(model.reactions),
        "forward_only": all_counts.get("forward_only", 0),
        "reverse_only": all_counts.get("reverse_only", 0),
        "reversible": all_counts.get("reversible", 0),
        "blocked_zero_bounds": all_counts.get("blocked_zero", 0),
        "invalid_bounds": all_counts.get("invalid", 0),
        "blocked_reaction_ids": sorted(blocked_ids),
        "reverse_only_reaction_ids": sorted(reverse_only_ids),
        "exchange_total": len(exchange_ids),
        "exchange_bounds_breakdown": dict(exchange_counts),
        "transport_total": sum(transport_counts.values()),
        "transport_bounds_breakdown": dict(transport_counts),
    }


def inspect_biomass_objective(model: Any) -> dict[str, Any]:
    """Identify the active objective and biomass reactions without modifying ``model``."""
    from cobra.util.solver import linear_reaction_coefficients

    coeffs = linear_reaction_coefficients(model)
    objective_items = [
        {
            "reaction_id": rxn.id,
            "reaction_name": rxn.name or "",
            "objective_coefficient": float(coeff),
            "lower_bound": float(rxn.lower_bound),
            "upper_bound": float(rxn.upper_bound),
            "num_metabolites": len(rxn.metabolites),
            "num_substrates": sum(1 for v in rxn.metabolites.values() if v < 0),
            "num_products": sum(1 for v in rxn.metabolites.values() if v > 0),
            "stoichiometry": [
                {
                    "metabolite_id": met.id,
                    "metabolite_name": met.name or "",
                    "coefficient": float(val),
                    "role": "substrate" if val < 0 else "product",
                }
                for met, val in sorted(rxn.metabolites.items(), key=lambda item: (item[1], item[0].id))
            ],
        }
        for rxn, coeff in sorted(coeffs.items(), key=lambda item: item[0].id)
    ]

    all_biomass = sorted(
        r.id
        for r in model.reactions
        if "BIOMASS" in r.id.upper()
        or str((getattr(r, "annotation", None) or {}).get("sbo", "")) == "SBO:0000629"
    )

    return {
        "objective_direction": str(model.objective.direction),
        "objective_expression": str(model.objective.expression),
        "active_objective_reactions": objective_items,
        "all_biomass_reactions_in_model": all_biomass,
    }


def check_baseline_feasibility(model: Any) -> dict[str, Any]:
    """Run baseline wild-type FBA on an unmodified copy of ``model`` and record solver details."""
    import cobra
    import optlang
    import swiglpk

    # Copy so original model state/solution cache cannot be altered
    model_copy = model.copy()
    default_medium = {k: float(v) for k, v in sorted(model_copy.medium.items())}

    exchange_constraints = [
        {
            "reaction_id": rxn.id,
            "reaction_name": rxn.name or "",
            "lower_bound": float(rxn.lower_bound),
            "upper_bound": float(rxn.upper_bound),
            "is_uptake_open": float(rxn.lower_bound) < 0.0,
        }
        for rxn in sorted(model_copy.exchanges, key=lambda r: r.id)
    ]

    solution = model_copy.optimize()
    obj_val = float(solution.objective_value) if solution.objective_value is not None else float("nan")
    feasible = solution.status == "optimal" and math.isfinite(obj_val)
    supports_growth = feasible and obj_val > 1e-6

    return {
        "cobrapy_version": getattr(cobra, "__version__", "unknown"),
        "optlang_version": getattr(optlang, "__version__", "unknown"),
        "swiglpk_glpk_version": swiglpk.glp_version(),
        "solver_interface": model_copy.solver.interface.__name__,
        "objective_expression": str(model_copy.objective.expression),
        "optimization_status": str(solution.status),
        "objective_value": obj_val,
        "is_feasible": feasible,
        "supports_positive_biomass_growth": supports_growth,
        "default_medium_uptake_count": len(default_medium),
        "default_medium": default_medium,
        "open_uptake_exchanges": [e for e in exchange_constraints if e["is_uptake_open"]],
        "total_exchange_reactions": len(exchange_constraints),
    }
