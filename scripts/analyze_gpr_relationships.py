"""CLI entrypoint to analyze Gene-Protein-Reaction (GPR) rules in iML1515 (Stage 2).

Run from the repository root:
    python3 scripts/analyze_gpr_relationships.py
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
from ecoli_project.metabolic_model import (
    compute_gpr_summary_metrics,
    load_metabolic_model,
    load_subsystem_map_from_bigg_json,
    summarize_gpr_relationships,
)
from ecoli_project.visualization.plots import plot_gpr_breakdown


def build_parser() -> argparse.ArgumentParser:
    """Create the CLI argument parser."""
    paths = get_project_paths()
    parser = argparse.ArgumentParser(
        description=f"Analyze GPR Boolean rules and gene-reaction links in {MODEL_ID}."
    )
    parser.add_argument(
        "--model",
        type=Path,
        default=paths.data_raw / f"{MODEL_ID}.xml",
        help="Path to iML1515 SBML model file.",
    )
    parser.add_argument(
        "--companion-json",
        type=Path,
        default=paths.data_raw / f"{MODEL_ID}.json",
        help="Optional BiGG JSON file for subsystem annotations.",
    )
    parser.add_argument(
        "--processed-dir",
        type=Path,
        default=paths.data_processed,
        help="Directory for reaction-level GPR CSV.",
    )
    parser.add_argument(
        "--tables-dir",
        type=Path,
        default=paths.results_tables,
        help="Directory for summary CSV tables.",
    )
    parser.add_argument(
        "--figures-dir",
        type=Path,
        default=paths.results_figures / "metabolism",
        help="Directory for GPR figures.",
    )
    parser.add_argument(
        "--reports-dir",
        type=Path,
        default=paths.results_reports / "stages",
        help="Directory for GPR explanatory report.",
    )
    return parser


def _build_gpr_report(metrics: dict[str, Any], gpr_rows: list[dict[str, Any]]) -> str:
    """Generate a concise explanatory markdown summary strictly from computed GPR metrics."""
    generated_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    top_multi_gene = sorted(
        (r for r in gpr_rows if r["num_genes"] > 1),
        key=lambda r: (-r["num_genes"], -r["ast_depth"], r["reaction_id"]),
    )[:8]
    sample_lines = "\n".join(
        f"| `{r['reaction_id']}` | {r['gpr_category']} | {r['num_genes']} | {r['ast_depth']} | `{r['gpr_rule'][:90]}{'...' if len(r['gpr_rule']) > 90 else ''}` |"
        for r in top_multi_gene
    )
    total_rxns = metrics["total_reactions"] or 1

    return f"""# GPR Relationship Analysis — `{MODEL_ID}`

Generated (UTC): `{generated_utc}`

## 1. Boolean Parsing Method

All reaction GPR rules were parsed using COBRApy's AST-based `GPR` parser (`cobra.core.gene.GPR`) rather than string matching, allowing exact inspection of `ast.And`, `ast.Or`, nested Boolean depth, and gene set membership.

## 2. Summary Statistics

| Metric | Count | Share |
| --- | ---: | ---: |
| Total reactions | {metrics['total_reactions']:,} | 100.0% |
| Reactions with GPR rules | {metrics['reactions_with_gpr']:,} | {metrics['reactions_with_gpr'] / total_rxns * 100:.2f}% |
| Reactions without GPR rules | {metrics['reactions_without_gpr']:,} | {metrics['reactions_without_gpr'] / total_rxns * 100:.2f}% |
| Single-gene GPR rules | {metrics['gpr_single_gene']:,} | {metrics['gpr_single_gene'] / total_rxns * 100:.2f}% |
| `AND`-only rules (protein complexes) | {metrics['gpr_only_and']:,} | {metrics['gpr_only_and'] / total_rxns * 100:.2f}% |
| `OR`-only rules (isoenzymes) | {metrics['gpr_only_or']:,} | {metrics['gpr_only_or'] / total_rxns * 100:.2f}% |
| Combined `AND` + `OR` rules | {metrics['gpr_combined_and_or']:,} | {metrics['gpr_combined_and_or'] / total_rxns * 100:.2f}% |
| All rules containing `AND` (pure + mixed) | {metrics['gpr_containing_and']:,} | — |
| All rules containing `OR` (pure + mixed) | {metrics['gpr_containing_or']:,} | — |
| Complex GPR expressions (mixed `AND`/`OR` or AST depth >= 2) | {metrics['gpr_complex_expressions_nested_or_mixed']:,} | — |
| Reactions associated with multiple genes (`num_genes > 1`) | {metrics['reactions_with_multiple_genes']:,} | — |
| Total model genes | {metrics['total_genes']:,} | 100.0% |
| Genes associated with >= 1 reaction | {metrics['genes_associated_with_reactions']:,} | — |
| Genes associated with > 1 reaction (pleiotropic) | {metrics['genes_associated_with_multiple_reactions']:,} | — |
| Genes with 0 reactions | {metrics['genes_without_reactions']:,} | — |

## 3. How GPR Rules Govern Reaction Availability Under Gene Deletion

- **Single-gene (`g1`):** Knocking out `g1` disables the reaction directly (`eval({{'g1'}}) == False`).
- **`AND` relationships (`g1 and g2`):** Represent obligate multi-subunit enzyme complexes. Knocking out *any* constituent subunit sets the Boolean expression to `False`, blocking the reaction.
- **`OR` relationships (`g1 or g2`):** Represent alternative isoenzymes or functionally redundant paralogs. Knocking out `g1` alone leaves the reaction available (`True`) as long as `g2` remains intact; the reaction is disabled only if all `OR` branches are knocked out simultaneously.
- **Combined `AND`/`OR` rules (`(g1 and g2) or g3`):** Reaction availability depends on whether the deleted gene is required by *all* active branches (a cut set) or buffered by an intact alternative complex/isoenzyme.
- **Reactions without GPR (`""`):** Boundary exchanges, demands, biomass reactions, and non-gene-associated/spontaneous reactions have no gene dependency in the Boolean layer and remain unconstrained during single-gene deletions.

## 4. Examples of Multi-Gene / Complex GPR Rules

| Reaction ID | Category | Genes | AST Depth | GPR Rule (truncated to 90 chars) |
| --- | --- | ---: | ---: | --- |
{sample_lines}
"""


def run_gpr_analysis(
    model: Any,
    processed_dir: Path,
    tables_dir: Path,
    figures_dir: Path,
    reports_dir: Path,
    subsystem_map: dict[str, str] | None = None,
) -> dict[str, Any]:
    """Run Task 3 GPR analysis and write CSVs, figure, and explanatory markdown report."""
    gpr_rows = summarize_gpr_relationships(model)
    if subsystem_map:
        for row in gpr_rows:
            if not row["subsystem"]:
                row["subsystem"] = subsystem_map.get(row["reaction_id"], "")

    metrics = compute_gpr_summary_metrics(model, gpr_rows=gpr_rows)

    gpr_csv = write_csv_rows(processed_dir / "iml1515_gpr_summary.csv", gpr_rows)
    metrics_rows = [{"metric": k, "value": v} for k, v in metrics.items()]
    metrics_csv = write_csv_rows(tables_dir / "gpr_metrics_summary.csv", metrics_rows)
    gpr_png = plot_gpr_breakdown(metrics, figures_dir / "gpr_breakdown.png")

    reports_dir.mkdir(parents=True, exist_ok=True)
    report_path = reports_dir / "stage_02_gpr_analysis_summary.md"
    report_path.write_text(_build_gpr_report(metrics, gpr_rows), encoding="utf-8")

    return {
        "metrics": metrics,
        "outputs": {
            "gpr_csv": str(gpr_csv),
            "gpr_metrics_csv": str(metrics_csv),
            "gpr_png": str(gpr_png),
            "gpr_report_md": str(report_path),
        },
    }


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint."""
    args = build_parser().parse_args(argv)
    model = load_metabolic_model(args.model)
    subsystem_map = (
        load_subsystem_map_from_bigg_json(args.companion_json)
        if args.companion_json and args.companion_json.is_file()
        else None
    )
    result = run_gpr_analysis(
        model=model,
        processed_dir=args.processed_dir,
        tables_dir=args.tables_dir,
        figures_dir=args.figures_dir,
        reports_dir=args.reports_dir,
        subsystem_map=subsystem_map,
    )
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
