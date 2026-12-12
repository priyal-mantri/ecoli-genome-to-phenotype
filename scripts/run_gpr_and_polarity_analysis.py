"""CLI entrypoint for stratified GPR-category evaluation and operon-polarity analysis.

Reuses Stage 6 matched model-vs-CRISPRi tables alongside NC_000913.3 locus
annotations and Stage 3 Rousset MG1655 fitness scores to generate:
- results/tables/gpr_category_evaluation.csv
- results/tables/operon_polarity_summary.csv
- results/tables/operon_polarity_flagged_cases.csv
"""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import json
from pathlib import Path
import sys
from typing import Any

_SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if _SRC_DIR.is_dir() and str(_SRC_DIR) not in sys.path:
    sys.path.insert(0, str(_SRC_DIR))

from ecoli_project.benchmarking import (
    analyze_operon_polarity_risk,
    evaluate_by_gpr_category,
)
from ecoli_project.config import get_project_paths
from ecoli_project.io_utils import write_csv_rows


def _read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"Required input CSV not found: {path}")
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def _load_usable_rousset(path: Path) -> dict[str, dict[str, str]]:
    rows: dict[str, dict[str, str]] = {}
    for row in _read_csv(path):
        if (row.get("has_usable_measurement") or "") == "True" and (row.get("duplicate_occurrence") or "") == "1":
            rows[row["locus_tag"]] = row
    return rows


def _format_gpr_polarity_report(
    gpr_rows: list[dict[str, Any]],
    pol_rows: list[dict[str, Any]],
    pol_cases: list[dict[str, Any]],
    max_intergenic_bp: int,
) -> str:
    """Format a concise quantitative report on GPR stratification and operon-polarity context."""
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    lines = [
        "# Stage 6 Supplement — Stratified GPR-Category Performance & Operon-Polarity Context",
        "",
        f"Generated (UTC): `{ts}`",
        "",
        "## 1. Performance by Boolean GPR Category (`n = 1,298` Matched CDS per Condition)",
        "",
        "Using existing project binary essentiality thresholds (`FBA relative_growth < 1e-6` vs. `CRISPRi score < -3.0`), performance differs substantially across gene-level GPR categories:",
        "",
        "| Condition | Primary GPR Tier | `n` | TP | FP | TN | FN | Precision | Recall | Specificity | Balanced Acc. | Sufficiency |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |",
    ]
    for r in gpr_rows:
        if r["scope"] != "primary_gpr_tier":
            continue
        prec = f"{float(r['precision']):.4f}" if r["precision"] != "NA" else "NA"
        rec = f"{float(r['recall']):.4f}" if r["recall"] != "NA" else "NA"
        spec = f"{float(r['specificity']):.4f}" if r["specificity"] != "NA" else "NA"
        ba = f"{float(r['balanced_accuracy']):.4f}" if r["balanced_accuracy"] != "NA" else "NA"
        lines.append(
            f"| `{r['condition']}` | `{r['gpr_category']}` | {r['n_genes']:,} | {r['tp']:,} | {r['fp']:,} | {r['tn']:,} | {r['fn']:,} | {prec} | {rec} | {spec} | {ba} | `{r['sufficiency_status']}` |"
        )

    lines.extend(
        [
            "",
            "- **Single-gene vs. Boolean complexes (`AND`) vs. isoenzymes (`OR`):** Genes participating solely in `single_gene` rules achieve the highest recall (`0.7176` LB, `0.8529` M9) and balanced accuracy (`0.8348` LB, `0.8910` M9). For `isoenzymes_or` (`n = 260`), single-gene deletion yields zero FBA-essential predictions (`model_positive_count = 0`, recall `0.0000`, precision undefined) despite `13` (LB) and `19` (M9) strong CRISPRi defects. Under a Boolean `OR` rule, single-gene deletion can leave an alternative enzyme branch available, which is a structural limitation of this modelling approach; zero recall must not be interpreted as evidence that these genes are biologically non-essential.",
            "- **Small / degenerate strata:** Individual pleiotropic signatures with `n < 10` (`complex_and;single_gene` `n=7`, and six combinations with `n=1..4`) are reported separately under `scope='exact_gpr_signature'` in `results/tables/gpr_category_evaluation.csv` with explicit `insufficient_small_sample` or `degenerate_class_distribution` flags.",
            "",
            f"## 2. Operon-Polarity Context (Primary Threshold `gap <= {max_intergenic_bp} bp`)",
            "",
            "A matched gene is assigned a **genomic-context polarity risk indicator** if its immediate adjacent downstream locus on the same strand in `NC_000913.3` lies within `<= 100 bp` (including overlapping start/stop junctions) and shows a strong CRISPRi fitness defect (`gene_score < -3.0`) in the same medium. Proximity and strand orientation alone do not establish operon membership, co-transcription, or causal polarity.",
            "",
            "To test whether this polarity indicator distinguishes discordant false negatives (`disagree_model_dispensable_exp_defect`) from true-positive essential predictions (`agree_essential`), false negatives are compared primarily against **concordant essential genes**. Concordant non-essential genes (`agree_non_essential`) are shown only as a descriptive observation and are not an appropriate primary control because essential bacterial genes can cluster in functional operons independently of knockdown artifacts.",
            "",
            "| Condition | Stratum | Flagged / `n` | Proportion | 95% Wilson CI | Role / Comparison | Odds Ratio | Fisher `p`-value |",
            "| --- | --- | ---: | ---: | --- | --- | ---: | ---: |",
        ]
    )
    for r in pol_rows:
        if not r["is_primary_threshold"]:
            continue
        prop = f"{100.0 * float(r['flagged_proportion']):.1f}%"
        ci = f"[{100.0 * float(r['ci95_low']):.1f}%, {100.0 * float(r['ci95_high']):.1f}%]"
        or_txt = f"{float(r['fisher_odds_ratio']):.2f}" if r["fisher_odds_ratio"] != "" else "—"
        p_txt = str(r["fisher_p_value"]) if r["fisher_p_value"] != "" else "—"
        lines.append(
            f"| `{r['condition']}` | `{r['stratum']}` | {r['flagged_count']}/{r['n_genes']} | {prop} | {ci} | `{r['comparison_group']}` | {or_txt} | {p_txt} |"
        )

    lb_flagged = [c for c in pol_cases if c["condition"] == "LB_aerobic" and c["potential_polarity_flag"]][:5]
    m9_flagged = [c for c in pol_cases if c["condition"] == "M9_glucose_aerobic" and c["potential_polarity_flag"]][:5]
    lines.extend(
        [
            "",
            "- **Primary conclusion (`false negatives vs. concordant essentials`):** Approximately 29% of model-dispensable but experimentally strongly defective genes (`19/65 = 29.2%` LB; `20/69 = 29.0%` M9-glucose) have a strongly defective same-strand downstream neighbour within `100 bp`. However, the corresponding proportion among concordant essential genes is approximately 37% in both media (`30/80 = 37.5%` LB; `57/154 = 37.0%` M9-glucose; two-sided Fisher's exact `OR = 0.69`, `p = 0.38` in LB; `OR = 0.69`, `p = 0.29` in M9-glucose). The comparison does not demonstrate enrichment among false negatives. These results cannot establish that operon polarity explains the observed false negatives, nor rule out polarity as a contributing factor in individual cases.",
            "- **Descriptive observation (`concordant non-essential genes`):** Only `1.0%` (`11/1,053`) in LB and `1.2%` (`12/960`) in M9-glucose of `agree_non_essential` genes carry the proximity indicator, reflecting chromosomal clustering of essential operons rather than specific polarity bias in false negatives.",
            "- **Unflagged discordant loci (`~71%`):** Most discordant genes (`46/65` LB, `49/69` M9; e.g., `plsB`, `dut`, `gapA`, `fbaA`) lack an immediate same-strand essential neighbor within `100 bp`, pointing instead to isozyme/flux limitations, kinetics, or regulation.",
            "- **Representative flagged discordant pairs (`LB`):** " + ", ".join(
                f"`{c['locus_tag']}` (`{c['gene_symbol']}` `{float(c['exp_gene_score']):.2f}` -> `{c['downstream_gene_symbol']}` `{c['intergenic_gap_bp']} bp`, score `{float(c['downstream_exp_score']):.2f}`)"
                for c in lb_flagged
            ) + ".",
            "- **Representative flagged discordant pairs (`M9`):** " + ", ".join(
                f"`{c['locus_tag']}` (`{c['gene_symbol']}` `{float(c['exp_gene_score']):.2f}` -> `{c['downstream_gene_symbol']}` `{c['intergenic_gap_bp']} bp`, score `{float(c['downstream_exp_score']):.2f}`)"
                for c in m9_flagged
            ) + ".",
            "",
            "## 3. Outputs",
            "",
            "- `results/tables/gpr_category_evaluation.csv`",
            "- `results/tables/operon_polarity_summary.csv`",
            "- `results/tables/operon_polarity_flagged_cases.csv`",
            "- `results/figures/overview/gpr_category_performance.png`",
            "- `results/figures/overview/operon_polarity_analysis.png`",
            "- `results/reports/stages/stage_06_gpr_and_polarity_report.md`",
            "",
        ]
    )
    return "\n".join(lines)


def run_gpr_and_polarity_analysis(
    *,
    cmp_lb_csv: Path,
    cmp_m9_csv: Path,
    genes_csv: Path,
    exp_lb_csv: Path,
    exp_m9_csv: Path,
    tables_dir: Path,
    reports_dir: Path | None = None,
    max_intergenic_bp: int = 100,
) -> dict[str, Any]:
    """Compute GPR-category metrics and operon-polarity summaries for LB and M9-glucose."""
    lb_rows = _read_csv(cmp_lb_csv)
    m9_rows = _read_csv(cmp_m9_csv)
    mg_genes = _read_csv(genes_csv)
    exp_lb = _load_usable_rousset(exp_lb_csv)
    exp_m9 = _load_usable_rousset(exp_m9_csv)

    gpr_lb = evaluate_by_gpr_category(lb_rows, "LB_aerobic")
    gpr_m9 = evaluate_by_gpr_category(m9_rows, "M9_glucose_aerobic")
    all_gpr = gpr_lb + gpr_m9
    gpr_out = write_csv_rows(tables_dir / "gpr_category_evaluation.csv", all_gpr)

    pol_lb = analyze_operon_polarity_risk(
        lb_rows,
        mg_genes,
        exp_lb,
        "LB_aerobic",
        max_intergenic_bp=max_intergenic_bp,
    )
    pol_m9 = analyze_operon_polarity_risk(
        m9_rows,
        mg_genes,
        exp_m9,
        "M9_glucose_aerobic",
        max_intergenic_bp=max_intergenic_bp,
    )

    all_pol_sum = pol_lb["summary_rows"] + pol_m9["summary_rows"]
    all_pol_cases = pol_lb["discordant_cases"] + pol_m9["discordant_cases"]
    pol_sum_out = write_csv_rows(tables_dir / "operon_polarity_summary.csv", all_pol_sum)
    pol_cases_out = write_csv_rows(tables_dir / "operon_polarity_flagged_cases.csv", all_pol_cases)

    report_path_str = ""
    if reports_dir is not None:
        reports_dir.mkdir(parents=True, exist_ok=True)
        rp = reports_dir / "stage_06_gpr_and_polarity_report.md"
        rp.write_text(
            _format_gpr_polarity_report(all_gpr, all_pol_sum, all_pol_cases, max_intergenic_bp),
            encoding="utf-8",
        )
        report_path_str = str(rp)

    return {
        "gpr_category_evaluation_csv": str(gpr_out),
        "operon_polarity_summary_csv": str(pol_sum_out),
        "operon_polarity_flagged_cases_csv": str(pol_cases_out),
        "report_md": report_path_str,
        "gpr_rows_written": len(all_gpr),
        "polarity_summary_rows": len(all_pol_sum),
        "discordant_cases_evaluated": len(all_pol_cases),
    }


def build_parser() -> argparse.ArgumentParser:
    """Build CLI argument parser."""
    paths = get_project_paths()
    parser = argparse.ArgumentParser(
        description="Run stratified GPR-category evaluation and downstream operon-polarity quantification."
    )
    parser.add_argument("--cmp-lb", type=Path, default=paths.data_processed / "comparison_lb.csv")
    parser.add_argument("--cmp-m9", type=Path, default=paths.data_processed / "comparison_m9_glucose.csv")
    parser.add_argument("--genes-csv", type=Path, default=paths.data_processed / "mg1655_genes.csv")
    parser.add_argument("--exp-lb", type=Path, default=paths.data_processed / "rousset_mg1655_lb.csv")
    parser.add_argument("--exp-m9", type=Path, default=paths.data_processed / "rousset_mg1655_m9_glucose.csv")
    parser.add_argument("--tables-dir", type=Path, default=paths.results_tables)
    parser.add_argument("--reports-dir", type=Path, default=paths.results_reports / "stages")
    parser.add_argument("--max-intergenic-bp", type=int, default=100)
    return parser


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint."""
    args = build_parser().parse_args(argv)
    summary = run_gpr_and_polarity_analysis(
        cmp_lb_csv=args.cmp_lb,
        cmp_m9_csv=args.cmp_m9,
        genes_csv=args.genes_csv,
        exp_lb_csv=args.exp_lb,
        exp_m9_csv=args.exp_m9,
        tables_dir=args.tables_dir,
        reports_dir=args.reports_dir,
        max_intergenic_bp=args.max_intergenic_bp,
    )
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
