"""In-silico single-gene knockout simulations using COBRApy and GPR logic (Stage 3)."""

from __future__ import annotations

from collections import Counter
from collections.abc import Set as AbstractSet
from dataclasses import dataclass
import math
from typing import Any

from ecoli_project.simulation.fba import (
    GrowthCondition,
    apply_growth_condition,
    get_standard_growth_conditions,
    run_fba,
)

# Model gene placeholder for spontaneous/non-enzymatic reactions (excluded from biological sweep)
EXCLUDED_MODEL_GENES: frozenset[str] = frozenset({"s0001"})

# Documented relative-growth thresholds for predicted knockout phenotype classification
ESSENTIAL_RELATIVE_GROWTH_THRESHOLD = 1e-6
STRONG_IMPAIRMENT_THRESHOLD = 0.50
MODERATE_IMPAIRMENT_THRESHOLD = 0.95


@dataclass(frozen=True)
class KnockoutResult:
    """Single-gene deletion outcome under a given environmental condition."""

    gene_id: str
    condition: str
    wildtype_growth: float
    mutant_growth: float
    relative_growth: float
    solver_status: str
    locus_tag: str = ""
    gene_symbol: str = ""
    knockout_status: str = "evaluated_optimal"
    pct_growth_reduction: float = 0.0
    predicted_phenotype: str = ""
    error_message: str = ""


def classify_knockout_phenotype(relative_growth: float, solver_status: str) -> str:
    """Classify predicted single-gene knockout impact from relative growth and solver status."""
    if solver_status == "infeasible":
        return "essential_no_growth"
    if solver_status != "optimal" or not math.isfinite(relative_growth):
        return "solver_error"
    if relative_growth <= ESSENTIAL_RELATIVE_GROWTH_THRESHOLD:
        return "essential_no_growth"
    if relative_growth < STRONG_IMPAIRMENT_THRESHOLD:
        return "strong_growth_impairment"
    if relative_growth < MODERATE_IMPAIRMENT_THRESHOLD:
        return "moderate_growth_impairment"
    return "no_substantial_effect"


def classify_cross_condition_phenotype(lb_phenotype: str, m9_phenotype: str) -> str:
    """Summarize combined predicted phenotype across LB and M9-glucose conditions."""
    if "solver_error" in {lb_phenotype, m9_phenotype}:
        return "solver_error"
    lb_ess = lb_phenotype == "essential_no_growth"
    m9_ess = m9_phenotype == "essential_no_growth"
    if lb_ess and m9_ess:
        return "essential_both"
    if m9_ess and not lb_ess:
        return "m9_specific_essential"
    if lb_ess and not m9_ess:
        return "lb_specific_essential"
    if lb_phenotype == "no_substantial_effect" and m9_phenotype == "no_substantial_effect":
        return "no_substantial_effect_both"
    if lb_phenotype != m9_phenotype:
        return "condition_dependent_impairment"
    return "impaired_both"


def select_biological_model_genes(
    model: Any,
    excluded_genes: AbstractSet[str] = EXCLUDED_MODEL_GENES,
) -> list[str]:
    """Return sorted model gene IDs excluding non-biological placeholders such as ``s0001``."""
    if model is None:
        raise ValueError("model must not be None.")
    return sorted(g.id for g in model.genes if g.id not in excluded_genes)


def run_single_gene_knockouts(
    model: Any,
    condition: GrowthCondition,
    gene_ids: list[str] | None = None,
    excluded_genes: AbstractSet[str] = EXCLUDED_MODEL_GENES,
) -> list[KnockoutResult]:
    """Simulate switching off one gene at a time under a specified condition.

    Uses COBRApy's context-managed ``gene.knock_out()`` so GPR Boolean rules
    (AND/OR) govern reaction availability and knockouts never accumulate across
    iterations. Verifies post-sweep model restoration and wild-type growth.
    """
    if not condition.name:
        raise ValueError("GrowthCondition.name must be non-empty.")
    if model is None:
        raise ValueError("model must not be None.")

    configured = apply_growth_condition(model, condition, close_other_exchanges=True)
    wt_fba = run_fba(configured)
    if not wt_fba["supports_positive_growth"]:
        raise ValueError(
            f"Wild-type baseline cannot grow in condition '{condition.name}' "
            f"(status={wt_fba['optimization_status']}, obj={wt_fba['objective_value']})."
        )

    wt_growth = float(wt_fba["objective_value"])
    baseline_bounds = {rxn.id: rxn.bounds for rxn in configured.reactions}
    available_gene_ids = {g.id for g in configured.genes}

    if gene_ids is None:
        target_genes = select_biological_model_genes(configured, excluded_genes=excluded_genes)
    else:
        missing = sorted(set(gene_ids) - available_gene_ids)
        if missing:
            raise ValueError(f"Requested gene_ids not found in model: {missing[:10]}")
        target_genes = list(gene_ids)

    results: list[KnockoutResult] = []
    for gid in target_genes:
        error_msg = ""
        try:
            with configured:
                gene = configured.genes.get_by_id(gid)
                gene_symbol = str(gene.name or "")
                gene.knock_out()
                raw_obj = float(configured.slim_optimize(error_value=float("nan")))
                solver_status = str(configured.solver.status)
        except Exception as exc:  # pragma: no cover - defensive guard
            results.append(
                KnockoutResult(
                    gene_id=gid,
                    condition=condition.name,
                    wildtype_growth=wt_growth,
                    mutant_growth=float("nan"),
                    relative_growth=float("nan"),
                    solver_status="error",
                    locus_tag=gid if gid.startswith("b") else "",
                    gene_symbol="",
                    knockout_status="error",
                    pct_growth_reduction=float("nan"),
                    predicted_phenotype="solver_error",
                    error_message=str(exc),
                )
            )
            continue

        if solver_status == "optimal" and math.isfinite(raw_obj):
            mutant_growth = 0.0 if -1e-9 < raw_obj < 0.0 else max(0.0, raw_obj)
            rel_growth = mutant_growth / wt_growth
            pct_red = (1.0 - rel_growth) * 100.0
            ko_status = "evaluated_optimal"
        elif solver_status == "infeasible":
            mutant_growth = 0.0
            rel_growth = 0.0
            pct_red = 100.0
            ko_status = "evaluated_infeasible_no_growth"
        else:
            mutant_growth = float("nan")
            rel_growth = float("nan")
            pct_red = float("nan")
            ko_status = "solver_non_optimal"
            error_msg = f"Unexpected solver status '{solver_status}' (obj={raw_obj})."

        phenotype = classify_knockout_phenotype(rel_growth, solver_status)
        results.append(
            KnockoutResult(
                gene_id=gid,
                condition=condition.name,
                wildtype_growth=wt_growth,
                mutant_growth=mutant_growth,
                relative_growth=rel_growth,
                solver_status=solver_status,
                locus_tag=gid if gid.startswith("b") else "",
                gene_symbol=gene_symbol,
                knockout_status=ko_status,
                pct_growth_reduction=pct_red,
                predicted_phenotype=phenotype,
                error_message=error_msg,
            )
        )

    # Verify model state was completely restored after the sweep
    non_functional = [g.id for g in configured.genes if not g.functional]
    changed_bounds = [
        rxn.id for rxn in configured.reactions if rxn.bounds != baseline_bounds[rxn.id]
    ]
    wt_after = run_fba(configured)
    if (
        non_functional
        or changed_bounds
        or abs(float(wt_after["objective_value"]) - wt_growth) > 1e-6
    ):
        raise RuntimeError(
            "Model state leaked after single-gene knockout sweep: "
            f"non_functional={non_functional[:5]}, changed_bounds={changed_bounds[:5]}, "
            f"wt_before={wt_growth}, wt_after={wt_after['objective_value']}."
        )

    return results


def run_dual_condition_knockout_sweep(
    model: Any,
    conditions: dict[str, GrowthCondition] | None = None,
    gene_ids: list[str] | None = None,
    excluded_genes: AbstractSet[str] = EXCLUDED_MODEL_GENES,
) -> dict[str, Any]:
    """Run independent single-gene knockout sweeps in M9-glucose and LB aerobic media."""
    cond_map = conditions if conditions is not None else get_standard_growth_conditions()
    if "M9_glucose_aerobic" not in cond_map or "LB_aerobic" not in cond_map:
        raise ValueError(
            "conditions must include 'M9_glucose_aerobic' and 'LB_aerobic'."
        )

    m9_results = run_single_gene_knockouts(
        model,
        cond_map["M9_glucose_aerobic"],
        gene_ids=gene_ids,
        excluded_genes=excluded_genes,
    )
    lb_results = run_single_gene_knockouts(
        model,
        cond_map["LB_aerobic"],
        gene_ids=gene_ids,
        excluded_genes=excluded_genes,
    )

    m9_by_id = {r.gene_id: r for r in m9_results}
    lb_by_id = {r.gene_id: r for r in lb_results}
    all_gene_ids = sorted(m9_by_id.keys())

    combined_rows: list[dict[str, Any]] = []
    for gid in all_gene_ids:
        lb_r = lb_by_id[gid]
        m9_r = m9_by_id[gid]
        combined_cat = classify_cross_condition_phenotype(
            lb_r.predicted_phenotype,
            m9_r.predicted_phenotype,
        )
        combined_rows.append(
            {
                "gene_id": gid,
                "locus_tag": lb_r.locus_tag or m9_r.locus_tag,
                "gene_symbol": lb_r.gene_symbol or m9_r.gene_symbol,
                "lb_wildtype_growth": round(lb_r.wildtype_growth, 8),
                "lb_mutant_growth": round(lb_r.mutant_growth, 8)
                if math.isfinite(lb_r.mutant_growth)
                else "",
                "lb_relative_growth": round(lb_r.relative_growth, 8)
                if math.isfinite(lb_r.relative_growth)
                else "",
                "lb_pct_growth_reduction": round(lb_r.pct_growth_reduction, 4)
                if math.isfinite(lb_r.pct_growth_reduction)
                else "",
                "lb_knockout_status": lb_r.knockout_status,
                "lb_solver_status": lb_r.solver_status,
                "lb_predicted_phenotype": lb_r.predicted_phenotype,
                "m9_wildtype_growth": round(m9_r.wildtype_growth, 8),
                "m9_mutant_growth": round(m9_r.mutant_growth, 8)
                if math.isfinite(m9_r.mutant_growth)
                else "",
                "m9_relative_growth": round(m9_r.relative_growth, 8)
                if math.isfinite(m9_r.relative_growth)
                else "",
                "m9_pct_growth_reduction": round(m9_r.pct_growth_reduction, 4)
                if math.isfinite(m9_r.pct_growth_reduction)
                else "",
                "m9_knockout_status": m9_r.knockout_status,
                "m9_solver_status": m9_r.solver_status,
                "m9_predicted_phenotype": m9_r.predicted_phenotype,
                "combined_phenotype_category": combined_cat,
            }
        )

    return {
        "lb_results": lb_results,
        "m9_results": m9_results,
        "combined_rows": combined_rows,
        "lb_category_counts": dict(Counter(r.predicted_phenotype for r in lb_results)),
        "m9_category_counts": dict(Counter(r.predicted_phenotype for r in m9_results)),
        "combined_category_counts": dict(
            Counter(row["combined_phenotype_category"] for row in combined_rows)
        ),
    }


def predict_gpr_baseline_essentiality(model: Any) -> dict[str, bool]:
    """Predict gene essentiality using a simple GPR-only baseline (without FBA).

    Deferred to Stage 4 / Phase 4 comparison.
    """
    raise NotImplementedError("Phase 4 GPR baseline predictor is scheduled for implementation.")
