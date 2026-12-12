"""Flux Balance Analysis (FBA) environment configuration and baseline simulation (Stage 2).

Formulation:
    Maximize c^T v
    subject to S v = 0, l <= v <= u
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Any

# Required inorganic salts, trace cofactors, water, protons, CO2, and oxygen
# matching iML1515's aerobic minimal medium requirements.
BASE_AEROBIC_INORGANIC_EXCHANGES: tuple[str, ...] = (
    "EX_ca2_e",
    "EX_cl_e",
    "EX_co2_e",
    "EX_cobalt2_e",
    "EX_cu2_e",
    "EX_fe2_e",
    "EX_fe3_e",
    "EX_h2o_e",
    "EX_h_e",
    "EX_k_e",
    "EX_mg2_e",
    "EX_mn2_e",
    "EX_mobd_e",
    "EX_na1_e",
    "EX_nh4_e",
    "EX_ni2_e",
    "EX_o2_e",
    "EX_pi_e",
    "EX_sel_e",
    "EX_slnt_e",
    "EX_so4_e",
    "EX_tungs_e",
    "EX_zn2_e",
)

# 20 proteinogenic L-amino acids present in casein peptone / tryptone & yeast extract
LB_AMINO_ACID_EXCHANGES: tuple[str, ...] = (
    "EX_ala__L_e",
    "EX_arg__L_e",
    "EX_asn__L_e",
    "EX_asp__L_e",
    "EX_cys__L_e",
    "EX_gln__L_e",
    "EX_glu__L_e",
    "EX_gly_e",
    "EX_his__L_e",
    "EX_ile__L_e",
    "EX_leu__L_e",
    "EX_lys__L_e",
    "EX_met__L_e",
    "EX_phe__L_e",
    "EX_pro__L_e",
    "EX_ser__L_e",
    "EX_thr__L_e",
    "EX_trp__L_e",
    "EX_tyr__L_e",
    "EX_val__L_e",
)

# Nucleobases and nucleosides present in yeast extract
LB_NUCLEOBASE_NUCLEOSIDE_EXCHANGES: tuple[str, ...] = (
    "EX_ade_e",
    "EX_adn_e",
    "EX_csn_e",
    "EX_cytd_e",
    "EX_gua_e",
    "EX_gsn_e",
    "EX_hxan_e",
    "EX_ins_e",
    "EX_thym_e",
    "EX_thymd_e",
    "EX_ura_e",
    "EX_uri_e",
    "EX_xan_e",
)

# Vitamins and cofactor precursors supplied by yeast extract
LB_VITAMIN_COFACTOR_EXCHANGES: tuple[str, ...] = (
    "EX_thm_e",
    "EX_nac_e",
    "EX_pnto__R_e",
    "EX_btn_e",
    "EX_pydxn_e",
    "EX_pydx_e",
    "EX_lipoate_e",
    "EX_4abzglu_e",
    "EX_adocbl_e",
    "EX_pheme_e",
)


@dataclass(frozen=True)
class GrowthCondition:
    """Explicit definition of environmental exchange-reaction bounds."""

    name: str
    description: str
    exchange_bounds: dict[str, tuple[float, float]]
    nutrient_categories: dict[str, str] | None = None
    assumptions: str = ""


def build_m9_glucose_condition(
    glucose_uptake: float = 10.0,
    oxygen_uptake: float = 1000.0,
) -> GrowthCondition:
    """Create a reproducible aerobic M9-glucose minimal medium configuration.

    Uses standard D-glucose uptake of 10 mmol/gDW/h and unconstrained aerobic
    oxygen (1000 mmol/gDW/h), matching iML1515's canonical minimal-medium bounds.
    """
    if glucose_uptake <= 0 or oxygen_uptake <= 0:
        raise ValueError("glucose_uptake and oxygen_uptake must be positive.")

    bounds: dict[str, tuple[float, float]] = {}
    categories: dict[str, str] = {}
    for ex_id in BASE_AEROBIC_INORGANIC_EXCHANGES:
        if ex_id == "EX_o2_e":
            bounds[ex_id] = (-float(oxygen_uptake), 1000.0)
            categories[ex_id] = "oxygen"
        else:
            bounds[ex_id] = (-1000.0, 1000.0)
            categories[ex_id] = "inorganic_salt_or_ion"

    bounds["EX_glc__D_e"] = (-float(glucose_uptake), 1000.0)
    categories["EX_glc__D_e"] = "carbon_source"

    return GrowthCondition(
        name="M9_glucose_aerobic",
        description=(
            f"Aerobic M9-glucose minimal medium approximation: D-glucose uptake <= {glucose_uptake:g} "
            f"mmol/gDW/h, O2 uptake <= {oxygen_uptake:g} mmol/gDW/h, and 22 essential inorganic salts/ions."
        ),
        exchange_bounds=bounds,
        nutrient_categories=categories,
        assumptions=(
            "Approximates defined M9 minimal medium with D-glucose as sole carbon/energy source. "
            "Thiamine is omitted because E. coli K-12 MG1655 is prototrophic in iML1515; all other "
            "307 organic exchange uptakes are closed (lb = 0.0)."
        ),
    )


def build_lb_condition(
    amino_acid_uptake: float = 2.0,
    nucleotide_vitamin_uptake: float = 0.5,
    oxygen_uptake: float = 1000.0,
) -> GrowthCondition:
    """Create a reproducible aerobic approximate LB (rich medium) configuration.

    Represents peptide/yeast-extract nutrients using bounded uptakes for the 20
    proteinogenic L-amino acids, 13 nucleobases/nucleosides, and 10 vitamins/cofactor
    precursors, plus base inorganic ions and aerobic O2, with D-glucose uptake closed.
    """
    if amino_acid_uptake <= 0 or nucleotide_vitamin_uptake <= 0 or oxygen_uptake <= 0:
        raise ValueError("All uptake bounds for LB must be positive.")

    bounds: dict[str, tuple[float, float]] = {}
    categories: dict[str, str] = {}

    for ex_id in BASE_AEROBIC_INORGANIC_EXCHANGES:
        if ex_id == "EX_o2_e":
            bounds[ex_id] = (-float(oxygen_uptake), 1000.0)
            categories[ex_id] = "oxygen"
        else:
            bounds[ex_id] = (-1000.0, 1000.0)
            categories[ex_id] = "inorganic_salt_or_ion"

    for ex_id in LB_AMINO_ACID_EXCHANGES:
        bounds[ex_id] = (-float(amino_acid_uptake), 1000.0)
        categories[ex_id] = "amino_acid"

    for ex_id in LB_NUCLEOBASE_NUCLEOSIDE_EXCHANGES:
        bounds[ex_id] = (-float(nucleotide_vitamin_uptake), 1000.0)
        categories[ex_id] = "nucleobase_or_nucleoside"

    for ex_id in LB_VITAMIN_COFACTOR_EXCHANGES:
        bounds[ex_id] = (-float(nucleotide_vitamin_uptake), 1000.0)
        categories[ex_id] = "vitamin_or_cofactor"

    return GrowthCondition(
        name="LB_aerobic",
        description=(
            "Approximate aerobic LB rich medium: 23 base inorganic exchanges + O2, "
            f"20 L-amino acids (<= {amino_acid_uptake:g} mmol/gDW/h each), 13 nucleobases/nucleosides, "
            f"and 10 vitamins/cofactors (<= {nucleotide_vitamin_uptake:g} mmol/gDW/h each); glucose closed."
        ),
        exchange_bounds=bounds,
        nutrient_categories=categories,
        assumptions=(
            "Model approximation of Miller's LB broth (casein peptone + yeast extract + NaCl), "
            "not an exact chemical reconstruction of complex oligopeptides or unmodeled media components. "
            "Finite organic uptake bounds prevent unphysical unbounded amino-acid oxidation while "
            "representing amino-acid/nucleoside/vitamin-rich growth without added glucose."
        ),
    )


def get_standard_growth_conditions() -> dict[str, GrowthCondition]:
    """Return the standard Stage 2 aerobic growth conditions (M9-glucose and LB)."""
    m9 = build_m9_glucose_condition()
    lb = build_lb_condition()
    return {m9.name: m9, lb.name: lb}


def apply_growth_condition(
    model: Any,
    condition: GrowthCondition,
    close_other_exchanges: bool = True,
) -> Any:
    """Return a fresh model copy configured with exchange bounds for ``condition``.

    Never mutates the input ``model`` in place.
    """
    if not condition.name:
        raise ValueError("GrowthCondition.name must be non-empty.")
    if model is None:
        raise ValueError("model must not be None.")

    configured = model.copy()
    rxn_by_id = {r.id: r for r in configured.reactions}

    for ex_id, (lb, ub) in condition.exchange_bounds.items():
        if ex_id not in rxn_by_id:
            raise ValueError(
                f"Exchange reaction '{ex_id}' in condition '{condition.name}' not found in model."
            )
        if not (math.isfinite(lb) and math.isfinite(ub)) or lb > ub:
            raise ValueError(
                f"Invalid bounds ({lb}, {ub}) for reaction '{ex_id}' in condition '{condition.name}'."
            )

    if close_other_exchanges:
        for rxn in configured.exchanges:
            if rxn.id not in condition.exchange_bounds:
                rxn.bounds = (0.0, max(0.0, float(rxn.upper_bound)))

    for ex_id, (lb, ub) in condition.exchange_bounds.items():
        rxn_by_id[ex_id].bounds = (float(lb), float(ub))

    return configured


def run_fba(model: Any) -> dict[str, Any]:
    """Solve Flux Balance Analysis on a configured COBRApy model without modifying it."""
    if model is None:
        raise ValueError("model must not be None.")

    model_copy = model.copy()
    solution = model_copy.optimize()
    obj_val = (
        float(solution.objective_value)
        if solution.objective_value is not None
        else float("nan")
    )
    feasible = solution.status == "optimal" and math.isfinite(obj_val)
    positive_growth = feasible and obj_val > 1e-6

    exchange_fluxes = {
        rxn.id: float(solution.fluxes.get(rxn.id, 0.0))
        for rxn in sorted(model_copy.exchanges, key=lambda r: r.id)
    }

    return {
        "solver_interface": model_copy.solver.interface.__name__,
        "objective_expression": str(model_copy.objective.expression),
        "optimization_status": str(solution.status),
        "objective_value": obj_val,
        "is_feasible": feasible,
        "supports_positive_growth": positive_growth,
        "exchange_fluxes": exchange_fluxes,
    }


def validate_baseline_growth_conditions(
    model: Any,
    conditions: dict[str, GrowthCondition] | None = None,
) -> dict[str, Any]:
    """Run wild-type baseline FBA validation across all configured growth environments."""
    cond_map = conditions if conditions is not None else get_standard_growth_conditions()
    results: dict[str, Any] = {}

    for cond_name, condition in cond_map.items():
        configured = apply_growth_condition(model, condition, close_other_exchanges=True)
        fba_res = run_fba(configured)

        # Record all exchanges and active uptakes for complete provenance
        exchange_rows = []
        for rxn in sorted(configured.exchanges, key=lambda r: r.id):
            flux = fba_res["exchange_fluxes"].get(rxn.id, 0.0)
            cat = (condition.nutrient_categories or {}).get(rxn.id, "closed_or_secretion_only")
            exchange_rows.append(
                {
                    "condition": cond_name,
                    "reaction_id": rxn.id,
                    "reaction_name": rxn.name or "",
                    "nutrient_category": cat,
                    "lower_bound": float(rxn.lower_bound),
                    "upper_bound": float(rxn.upper_bound),
                    "uptake_enabled": float(rxn.lower_bound) < 0.0,
                    "max_uptake_rate": abs(float(rxn.lower_bound)) if float(rxn.lower_bound) < 0.0 else 0.0,
                    "wildtype_fba_flux": round(flux, 8),
                }
            )

        obj_val = fba_res["objective_value"]
        doubling_min = (math.log(2.0) / obj_val * 60.0) if fba_res["supports_positive_growth"] else float("nan")
        o2_flux = fba_res["exchange_fluxes"].get("EX_o2_e", 0.0)
        glc_flux = fba_res["exchange_fluxes"].get("EX_glc__D_e", 0.0)

        results[cond_name] = {
            "condition": condition,
            "fba": {k: v for k, v in fba_res.items() if k != "exchange_fluxes"},
            "summary": {
                "condition": cond_name,
                "description": condition.description,
                "assumptions": condition.assumptions,
                "solver_interface": fba_res["solver_interface"],
                "objective_expression": fba_res["objective_expression"],
                "optimization_status": fba_res["optimization_status"],
                "wildtype_growth_rate_per_h": obj_val,
                "implied_doubling_time_min": doubling_min,
                "is_feasible": fba_res["is_feasible"],
                "supports_positive_growth": fba_res["supports_positive_growth"],
                "open_uptake_exchanges_count": sum(1 for r in exchange_rows if r["uptake_enabled"]),
                "total_exchange_reactions": len(exchange_rows),
                "o2_flux_mmol_gdw_h": o2_flux,
                "glucose_flux_mmol_gdw_h": glc_flux,
            },
            "exchange_rows": exchange_rows,
        }

    return results
