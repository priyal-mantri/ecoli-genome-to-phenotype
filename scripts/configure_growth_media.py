"""CLI entrypoint to configure and validate Stage 4 aerobic growth media on iML1515.

Generates:
- results/tables/media_exchange_bounds.csv
- results/tables/wildtype_baseline_growth.csv
- results/reports/stages/stage_04_growth_media_report.md

Run from the repository root:
    python3 scripts/configure_growth_media.py
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import sys
from typing import Any

_SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if _SRC_DIR.is_dir() and str(_SRC_DIR) not in sys.path:
    sys.path.insert(0, str(_SRC_DIR))

from ecoli_project.config import MODEL_ID, get_project_paths
from ecoli_project.io_utils import write_csv_rows
from ecoli_project.metabolic_model import load_metabolic_model
from ecoli_project.simulation import validate_baseline_growth_conditions


def build_parser() -> argparse.ArgumentParser:
    """Create the CLI argument parser."""
    paths = get_project_paths()
    parser = argparse.ArgumentParser(
        description=f"Configure M9-glucose and LB aerobic media and run baseline FBA on {MODEL_ID}."
    )
    parser.add_argument(
        "--model",
        type=Path,
        default=paths.data_raw / f"{MODEL_ID}.xml",
        help="Path to unmodified iML1515 SBML model file.",
    )
    parser.add_argument(
        "--tables-dir",
        type=Path,
        default=paths.results_tables,
        help="Directory for output summary tables.",
    )
    parser.add_argument(
        "--reports-dir",
        type=Path,
        default=paths.results_reports / "stages",
        help="Directory for Stage 4 markdown report.",
    )
    return parser


def _build_stage2_report(
    model_path: Path,
    validation_results: dict[str, Any],
) -> str:
    """Format the Stage 2 growth media and wild-type baseline FBA report."""
    generated_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    baseline_rows = "\n".join(
        f"| `{s['condition']}` | {s['open_uptake_exchanges_count']} / {s['total_exchange_reactions']} | "
        f"`{s['optimization_status']}` | {s['wildtype_growth_rate_per_h']:.6f} | "
        f"{s['implied_doubling_time_min']:.2f} | {s['o2_flux_mmol_gdw_h']:.3f} | {s['glucose_flux_mmol_gdw_h']:.3f} |"
        for s in (v["summary"] for v in validation_results.values())
    )

    sections: list[str] = []
    for cond_name, res in validation_results.items():
        s = res["summary"]
        open_rows = [r for r in res["exchange_rows"] if r["uptake_enabled"]]
        by_cat: dict[str, list[dict[str, Any]]] = {}
        for r in open_rows:
            by_cat.setdefault(r["nutrient_category"], []).append(r)

        cat_lines = "\n".join(
            f"- **{cat}** ({len(items)} exchanges, uptake <= {items[0]['max_uptake_rate']:g} mmol/gDW/h): "
            + ", ".join(f"`{it['reaction_id']}`" for it in items)
            for cat, items in sorted(by_cat.items())
        )
        sections.append(
            f"### `{cond_name}`\n\n"
            f"- **Description:** {s['description']}\n"
            f"- **Assumptions & Limitations:** {s['assumptions']}\n"
            f"- **Open uptake exchanges ({len(open_rows)}):**\n{cat_lines}\n"
        )

    return f"""# Stage 4 Growth Media & Wild-Type Baseline FBA Report — `{MODEL_ID}`

Generated (UTC): `{generated_utc}`

## 1. Purpose

Configure two reproducible aerobic growth environments (`M9_glucose_aerobic` and `LB_aerobic`) on unmodified `data/raw/{model_path.name}` and verify wild-type baseline biomass production prior to Stage 5 single-gene knockouts.

## 2. Wild-Type Baseline FBA Results

- **Objective:** Maximize `BIOMASS_Ec_iML1515_core_75p37M` (`c^T v` subject to `S v = 0`, `l <= v <= u`)

| Condition | Open Uptake Exchanges | Solver Status | Wild-Type Growth (h^-1) | Doubling Time (min) | O2 Flux (mmol/gDW/h) | Glucose Flux (mmol/gDW/h) |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
{baseline_rows}

## 3. Configured Media & Exchange Constraints

All exchange reactions not listed as open below are explicitly constrained to `lower_bound = 0.0` (no uptake; secretion allowed up to `upper_bound = 1000.0`). Full reaction-by-reaction bounds and wild-type fluxes are recorded in `results/tables/media_exchange_bounds.csv`.

{chr(10).join(sections)}
## 4. Scientific Limitations

- `LB_aerobic` is a stoichiometric approximation of rich medium using defined free amino acids, nucleobases/nucleosides, and vitamins/cofactors; it does not capture unmodeled oligopeptides, complex yeast-extract trace components, osmoregulation, or transcriptional regulation.
- Both environments share unconstrained aerobic oxygen (`EX_o2_e` lower bound `-1000.0`) so differences reflect nutrient composition rather than an arbitrary oxygen cap below M9's own demand (`~22.13` mmol/gDW/h).
- No gene knockouts were performed in Stage 4.
"""


def run_stage2_media_setup(
    model: Any,
    model_path: Path,
    tables_dir: Path,
    reports_dir: Path,
) -> dict[str, Any]:
    """Validate M9-glucose and LB configurations and write Stage 2 tables and report."""
    validation_results = validate_baseline_growth_conditions(model)

    all_exchange_rows = [
        row
        for res in validation_results.values()
        for row in res["exchange_rows"]
    ]
    baseline_summaries = [
        {
            k: round(v, 6) if isinstance(v, float) else v
            for k, v in res["summary"].items()
        }
        for res in validation_results.values()
    ]

    bounds_csv = write_csv_rows(tables_dir / "media_exchange_bounds.csv", all_exchange_rows)
    baseline_csv = write_csv_rows(tables_dir / "wildtype_baseline_growth.csv", baseline_summaries)

    reports_dir.mkdir(parents=True, exist_ok=True)
    report_md = reports_dir / "stage_04_growth_media_report.md"
    report_md.write_text(_build_stage2_report(model_path, validation_results), encoding="utf-8")

    return {
        "baselines": baseline_summaries,
        "outputs": {
            "media_exchange_bounds_csv": str(bounds_csv),
            "wildtype_baseline_growth_csv": str(baseline_csv),
            "stage2_report_md": str(report_md),
        },
    }


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint."""
    args = build_parser().parse_args(argv)
    model = load_metabolic_model(args.model)
    result = run_stage2_media_setup(
        model=model,
        model_path=args.model,
        tables_dir=args.tables_dir,
        reports_dir=args.reports_dir,
    )
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
