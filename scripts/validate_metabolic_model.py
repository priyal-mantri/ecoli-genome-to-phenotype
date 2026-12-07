"""CLI entrypoint for iML1515 quality checks, balance audit, and baseline feasibility (Phase 2, Tasks 6 & 7).

Run from the repository root:
    python3 scripts/validate_metabolic_model.py
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
from typing import Any

_SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if _SRC_DIR.is_dir() and str(_SRC_DIR) not in sys.path:
    sys.path.insert(0, str(_SRC_DIR))

from ecoli_project.config import MODEL_ID, get_project_paths
from ecoli_project.io_utils import write_csv_rows
from ecoli_project.metabolic_model import (
    audit_reaction_balance,
    check_baseline_feasibility,
    inspect_biomass_objective,
    load_metabolic_model,
    run_structural_checks,
    summarize_reaction_bounds,
)


def build_parser() -> argparse.ArgumentParser:
    """Create the CLI argument parser."""
    paths = get_project_paths()
    parser = argparse.ArgumentParser(
        description=f"Run structural, stoichiometric, biomass, and baseline feasibility checks on {MODEL_ID}."
    )
    parser.add_argument(
        "--model",
        type=Path,
        default=paths.data_raw / f"{MODEL_ID}.xml",
        help="Path to iML1515 SBML model file.",
    )
    parser.add_argument(
        "--tables-dir",
        type=Path,
        default=paths.results_tables,
        help="Directory for validation CSV tables.",
    )
    return parser


def run_model_validation(model: Any, tables_dir: Path) -> dict[str, Any]:
    """Execute Tasks 6 & 7 checks and write structured CSV outputs."""
    structural = run_structural_checks(model)
    balance_rows, balance_summary = audit_reaction_balance(model)
    bounds_summary = summarize_reaction_bounds(model)
    biomass = inspect_biomass_objective(model)
    feasibility = check_baseline_feasibility(model)

    structural_rows = [
        {
            "check_name": k,
            "count": len(v) if isinstance(v, (list, dict)) else int(v),
            "details": ";".join(v[:10]) if isinstance(v, list) else (json.dumps(v) if isinstance(v, dict) else ""),
        }
        for k, v in structural.items()
    ]
    structural_csv = write_csv_rows(tables_dir / "structural_checks_summary.csv", structural_rows)

    balance_audit_csv = write_csv_rows(tables_dir / "reaction_balance_audit.csv", balance_rows)
    balance_summary_csv = write_csv_rows(
        tables_dir / "reaction_balance_summary.csv",
        [
            {
                "metric": k,
                "value": ";".join(v) if isinstance(v, list) else v,
            }
            for k, v in balance_summary.items()
        ],
    )

    bounds_rows = [
        {"category": "all_reactions", "metric": k, "value": json.dumps(v) if isinstance(v, (dict, list)) else v}
        for k, v in bounds_summary.items()
    ]
    bounds_csv = write_csv_rows(tables_dir / "reaction_bounds_summary.csv", bounds_rows)

    biomass_rows: list[dict[str, Any]] = []
    for obj_rxn in biomass["active_objective_reactions"]:
        for comp in obj_rxn["stoichiometry"]:
            biomass_rows.append(
                {
                    "biomass_reaction_id": obj_rxn["reaction_id"],
                    "biomass_reaction_name": obj_rxn["reaction_name"],
                    "objective_coefficient": obj_rxn["objective_coefficient"],
                    "metabolite_id": comp["metabolite_id"],
                    "metabolite_name": comp["metabolite_name"],
                    "stoichiometric_coefficient": comp["coefficient"],
                    "role": comp["role"],
                }
            )
    biomass_csv = write_csv_rows(tables_dir / "biomass_objective_summary.csv", biomass_rows)

    feasibility_rows = [
        {"metric": "cobrapy_version", "value": feasibility["cobrapy_version"]},
        {"metric": "optlang_version", "value": feasibility["optlang_version"]},
        {"metric": "swiglpk_glpk_version", "value": feasibility["swiglpk_glpk_version"]},
        {"metric": "solver_interface", "value": feasibility["solver_interface"]},
        {"metric": "objective_expression", "value": feasibility["objective_expression"]},
        {"metric": "optimization_status", "value": feasibility["optimization_status"]},
        {"metric": "objective_value", "value": round(feasibility["objective_value"], 8)},
        {"metric": "is_feasible", "value": feasibility["is_feasible"]},
        {"metric": "supports_positive_biomass_growth", "value": feasibility["supports_positive_biomass_growth"]},
        {"metric": "default_medium_uptake_count", "value": feasibility["default_medium_uptake_count"]},
        {"metric": "total_exchange_reactions", "value": feasibility["total_exchange_reactions"]},
    ]
    feasibility_csv = write_csv_rows(tables_dir / "baseline_feasibility_summary.csv", feasibility_rows)
    medium_csv = write_csv_rows(
        tables_dir / "default_medium_exchanges.csv",
        [
            {"exchange_reaction_id": k, "max_uptake_rate": v}
            for k, v in feasibility["default_medium"].items()
        ],
    )

    return {
        "structural": structural,
        "balance_summary": balance_summary,
        "bounds_summary": bounds_summary,
        "biomass": biomass,
        "feasibility": {k: v for k, v in feasibility.items() if k != "open_uptake_exchanges"},
        "outputs": {
            "structural_checks_csv": str(structural_csv),
            "reaction_balance_audit_csv": str(balance_audit_csv),
            "reaction_balance_summary_csv": str(balance_summary_csv),
            "reaction_bounds_summary_csv": str(bounds_csv),
            "biomass_objective_summary_csv": str(biomass_csv),
            "baseline_feasibility_summary_csv": str(feasibility_csv),
            "default_medium_exchanges_csv": str(medium_csv),
        },
    }


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint."""
    args = build_parser().parse_args(argv)
    model = load_metabolic_model(args.model)
    result = run_model_validation(model=model, tables_dir=args.tables_dir)
    print(
        json.dumps(
            {
                "balance_summary": result["balance_summary"],
                "bounds_summary": result["bounds_summary"],
                "feasibility": result["feasibility"],
                "outputs": result["outputs"],
            },
            indent=2,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
