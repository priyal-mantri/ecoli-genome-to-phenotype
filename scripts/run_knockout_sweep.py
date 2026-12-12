"""CLI entrypoint to run the Stage 3 single-gene knockout sweep on iML1515.

Simulates all 1,515 biological genes (excluding ``s0001``) independently in
``LB_aerobic`` and ``M9_glucose_aerobic``, producing:
- data/processed/knockout_lb_aerobic.csv
- data/processed/knockout_m9_glucose_aerobic.csv
- data/processed/knockout_sweep_1515_genes.csv
- results/tables/knockout_phenotype_summary.csv
- results/reports/stage3_knockout_sweep_report.md

Run from the repository root:
    python3 scripts/run_knockout_sweep.py
"""

from __future__ import annotations

import argparse
from dataclasses import asdict
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import sys
from typing import Any

_SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if _SRC_DIR.is_dir() and str(_SRC_DIR) not in sys.path:
    sys.path.insert(0, str(_SRC_DIR))

from ecoli_project.config import MODEL_ID, get_project_paths
from ecoli_project.io_utils import write_csv_rows
from ecoli_project.metabolic_model import load_metabolic_model
from ecoli_project.simulation import (
    ESSENTIAL_RELATIVE_GROWTH_THRESHOLD,
    EXCLUDED_MODEL_GENES,
    MODERATE_IMPAIRMENT_THRESHOLD,
    STRONG_IMPAIRMENT_THRESHOLD,
    run_dual_condition_knockout_sweep,
    run_fba,
)


def build_parser() -> argparse.ArgumentParser:
    """Create the CLI argument parser."""
    paths = get_project_paths()
    parser = argparse.ArgumentParser(
        description=f"Run Stage 5 single-gene knockout sweep on {MODEL_ID} (excluding s0001)."
    )
    parser.add_argument(
        "--model",
        type=Path,
        default=paths.data_raw / f"{MODEL_ID}.xml",
        help="Path to unmodified iML1515 SBML model file.",
    )
    parser.add_argument(
        "--processed-dir",
        type=Path,
        default=paths.data_processed,
        help="Directory for knockout CSV tables.",
    )
    parser.add_argument(
        "--tables-dir",
        type=Path,
        default=paths.results_tables,
        help="Directory for summary CSV table.",
    )
    parser.add_argument(
        "--reports-dir",
        type=Path,
        default=paths.results_reports / "stages",
        help="Directory for Stage 5 markdown report.",
    )
    return parser


def _results_to_csv_rows(results: list[Any], model: Any) -> list[dict[str, Any]]:
    """Serialize ``KnockoutResult`` entries with gene reaction/annotation context."""
    rows: list[dict[str, Any]] = []
    for res in results:
        d = asdict(res)
        gene = model.genes.get_by_id(res.gene_id)
        rxns = sorted(gene.reactions, key=lambda r: r.id)
        d["num_associated_reactions"] = len(rxns)
        d["associated_reaction_ids"] = ";".join(r.id for r in rxns)
        d["wildtype_growth"] = round(res.wildtype_growth, 8)
        d["mutant_growth"] = (
            round(res.mutant_growth, 8) if math.isfinite(res.mutant_growth) else ""
        )
        d["relative_growth"] = (
            round(res.relative_growth, 8) if math.isfinite(res.relative_growth) else ""
        )
        d["pct_growth_reduction"] = (
            round(res.pct_growth_reduction, 4)
            if math.isfinite(res.pct_growth_reduction)
            else ""
        )
        rows.append(d)
    return rows


def _build_stage3_report(
    model_path: Path,
    sweep: dict[str, Any],
    wt_model_check: dict[str, Any],
) -> str:
    """Format the Stage 3 knockout sweep report strictly from observed simulation output."""
    generated_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    lb_res = sweep["lb_results"]
    m9_res = sweep["m9_results"]
    lb_counts = sweep["lb_category_counts"]
    m9_counts = sweep["m9_category_counts"]
    comb_counts = sweep["combined_category_counts"]

    lb_wt = lb_res[0].wildtype_growth if lb_res else 0.0
    m9_wt = m9_res[0].wildtype_growth if m9_res else 0.0
    lb_infeas = sum(1 for r in lb_res if r.solver_status == "infeasible")
    m9_infeas = sum(1 for r in m9_res if r.solver_status == "infeasible")
    lb_errors = sum(1 for r in lb_res if r.predicted_phenotype == "solver_error")
    m9_errors = sum(1 for r in m9_res if r.predicted_phenotype == "solver_error")

    comb_lines = "\n".join(
        f"| `{cat}` | {cnt:,} |"
        for cat, cnt in sorted(comb_counts.items(), key=lambda x: (-x[1], x[0]))
    )

    m9_spec_examples = [
        r for r in sweep["combined_rows"] if r["combined_phenotype_category"] == "m9_specific_essential"
    ][:8]
    m9_ex_str = ", ".join(
        f"`{r['gene_id']}` ({r['gene_symbol'] or 'no_symbol'})" for r in m9_spec_examples
    )

    return f"""# Stage 5 Single-Gene Knockout Sweep Report — `{MODEL_ID}`

Generated (UTC): `{generated_utc}`

## 1. Objective & Scope

Perform independent in-silico single-gene deletions across all **{len(lb_res):,} biological genes** in `data/raw/{model_path.name}` (explicitly excluding `{', '.join(sorted(EXCLUDED_MODEL_GENES))}`) under both Stage 4 aerobic environments (`LB_aerobic` and `M9_glucose_aerobic`). No Stage 6 experimental comparisons or Spotlight selections were performed in this stage.

## 2. Methods & Classification Thresholds

- **GPR Logic & State Isolation:** Each gene was knocked out individually inside a COBRApy context manager (`with model: gene.knock_out()`) using COBRApy's GPR Boolean evaluation (`AND`/`OR`). Context exit restored `gene.functional = True` and all reaction bounds before the next gene.
- **Optimization:** `slim_optimize()` maximizing `BIOMASS_Ec_iML1515_core_75p37M`. When a deletion prevented satisfying steady-state maintenance (`ATPM` lower bound `6.86` mmol/gDW/h), the LP became `infeasible` and was recorded explicitly as `knockout_status = evaluated_infeasible_no_growth`, `mutant_growth = 0.0`, and `predicted_phenotype = essential_no_growth`.
- **Phenotype Thresholds (on `relative_growth = mutant_growth / wildtype_growth`):**
  - `essential_no_growth`: `relative_growth <= {ESSENTIAL_RELATIVE_GROWTH_THRESHOLD}` or `solver_status == 'infeasible'`
  - `strong_growth_impairment`: `{ESSENTIAL_RELATIVE_GROWTH_THRESHOLD} < relative_growth < {STRONG_IMPAIRMENT_THRESHOLD:.2f}` (>50% reduction, nonzero growth)
  - `moderate_growth_impairment`: `{STRONG_IMPAIRMENT_THRESHOLD:.2f} <= relative_growth < {MODERATE_IMPAIRMENT_THRESHOLD:.2f}` (5%–50% reduction)
  - `no_substantial_effect`: `relative_growth >= {MODERATE_IMPAIRMENT_THRESHOLD:.2f}` (<5% reduction)

## 3. Baseline & Sweep Validation

- **Genes simulated per condition:** `{len(lb_res):,}` (`LB_aerobic`) and `{len(m9_res):,}` (`M9_glucose_aerobic`); `s0001` excluded.
- **Wild-type baselines:** `LB_aerobic` = `{lb_wt:.6f}` h^-1, `M9_glucose_aerobic` = `{m9_wt:.6f}` h^-1.
- **Original model state post-sweep:** `optimization_status = {wt_model_check['optimization_status']}`, `objective_value = {wt_model_check['objective_value']:.6f}` h^-1 (unchanged).
- **Solver infeasible counts (zero growth due to maintenance constraint):** `LB_aerobic` = `{lb_infeas}`, `M9_glucose_aerobic` = `{m9_infeas}`.
- **Unexpected solver errors:** `LB_aerobic` = `{lb_errors}`, `M9_glucose_aerobic` = `{m9_errors}`.

## 4. Per-Condition Predicted Phenotype Counts

| Predicted Category | `LB_aerobic` | `M9_glucose_aerobic` |
| --- | ---: | ---: |
| `essential_no_growth` | {lb_counts.get('essential_no_growth', 0):,} | {m9_counts.get('essential_no_growth', 0):,} |
| `strong_growth_impairment` | {lb_counts.get('strong_growth_impairment', 0):,} | {m9_counts.get('strong_growth_impairment', 0):,} |
| `moderate_growth_impairment` | {lb_counts.get('moderate_growth_impairment', 0):,} | {m9_counts.get('moderate_growth_impairment', 0):,} |
| `no_substantial_effect` | {lb_counts.get('no_substantial_effect', 0):,} | {m9_counts.get('no_substantial_effect', 0):,} |
| `solver_error` | {lb_counts.get('solver_error', 0):,} | {m9_counts.get('solver_error', 0):,} |
| **Total biological genes** | **{len(lb_res):,}** | **{len(m9_res):,}** |

## 5. Cross-Condition Comparison (`LB_aerobic` vs. `M9_glucose_aerobic`)

| Combined Phenotype Category | Gene Count |
| --- | ---: |
{comb_lines}

Sample `m9_specific_essential` genes (auxotrophic/minimal-medium essential in FBA): {m9_ex_str}.

## 6. Generated Files

- `data/processed/knockout_lb_aerobic.csv`
- `data/processed/knockout_m9_glucose_aerobic.csv`
- `data/processed/knockout_sweep_1515_genes.csv`
- `results/tables/knockout_phenotype_summary.csv`
- `results/reports/stages/stage_05_knockout_sweep_report.md`

## 7. Limitations

- Model-predicted essentiality reflects stoichiometric biomass feasibility under the Stage 4 `M9_glucose_aerobic` and approximate `LB_aerobic` bounds, **not** experimentally established essentiality.
- Static FBA assumes metabolic steady state and optimal biomass yield without transcriptional regulation, kinetics, or non-metabolic cellular processes.
"""


def run_stage3_sweep(
    model: Any,
    model_path: Path,
    processed_dir: Path,
    tables_dir: Path,
    reports_dir: Path,
) -> dict[str, Any]:
    """Run the complete Stage 3 dual-condition knockout sweep and write all outputs."""
    wt_before = run_fba(model)
    sweep = run_dual_condition_knockout_sweep(model)
    wt_after = run_fba(model)

    if abs(float(wt_after["objective_value"]) - float(wt_before["objective_value"])) > 1e-6:
        raise RuntimeError("Loaded original model objective changed during Stage 3 sweep.")

    lb_rows = _results_to_csv_rows(sweep["lb_results"], model)
    m9_rows = _results_to_csv_rows(sweep["m9_results"], model)

    lb_csv = write_csv_rows(processed_dir / "knockout_lb_aerobic.csv", lb_rows)
    m9_csv = write_csv_rows(processed_dir / "knockout_m9_glucose_aerobic.csv", m9_rows)
    combined_csv = write_csv_rows(
        processed_dir / "knockout_sweep_1515_genes.csv", sweep["combined_rows"]
    )

    summary_rows: list[dict[str, Any]] = []
    for scope, counts in (
        ("LB_aerobic", sweep["lb_category_counts"]),
        ("M9_glucose_aerobic", sweep["m9_category_counts"]),
        ("combined_cross_condition", sweep["combined_category_counts"]),
    ):
        for cat, cnt in sorted(counts.items()):
            summary_rows.append({"scope": scope, "category": cat, "gene_count": cnt})
    summary_csv = write_csv_rows(tables_dir / "knockout_phenotype_summary.csv", summary_rows)

    reports_dir.mkdir(parents=True, exist_ok=True)
    report_md = reports_dir / "stage_05_knockout_sweep_report.md"
    report_md.write_text(_build_stage3_report(model_path, sweep, wt_after), encoding="utf-8")

    return {
        "genes_simulated_lb": len(lb_rows),
        "genes_simulated_m9": len(m9_rows),
        "lb_category_counts": sweep["lb_category_counts"],
        "m9_category_counts": sweep["m9_category_counts"],
        "combined_category_counts": sweep["combined_category_counts"],
        "wt_original_model_after": {
            "status": wt_after["optimization_status"],
            "objective_value": round(float(wt_after["objective_value"]), 8),
        },
        "outputs": {
            "knockout_lb_csv": str(lb_csv),
            "knockout_m9_csv": str(m9_csv),
            "knockout_combined_csv": str(combined_csv),
            "knockout_summary_csv": str(summary_csv),
            "stage3_report_md": str(report_md),
        },
    }


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint."""
    args = build_parser().parse_args(argv)
    model = load_metabolic_model(args.model)
    result = run_stage3_sweep(
        model=model,
        model_path=args.model,
        processed_dir=args.processed_dir,
        tables_dir=args.tables_dir,
        reports_dir=args.reports_dir,
    )
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
