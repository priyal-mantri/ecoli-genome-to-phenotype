"""CLI entrypoint for Stage 6 experimental comparison and validation.

Compares Stage 5 iML1515 single-gene knockout predictions against Stage 3
Rousset et al. MG1655 CRISPRi measurements independently in LB and M9-glucose.

Run from the repository root:
    python3 scripts/run_experimental_comparison.py
"""

from __future__ import annotations

import argparse
from collections import Counter
from datetime import datetime, timezone
import json
from pathlib import Path
import sys
from typing import Any

_SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if _SRC_DIR.is_dir() and str(_SRC_DIR) not in sys.path:
    sys.path.insert(0, str(_SRC_DIR))

from ecoli_project.benchmarking import (
    analyze_condition_dependent_effects,
    build_binary_essentiality_evaluation,
    build_category_confusion_matrix,
    categorize_prediction_errors,
    match_knockouts_to_rousset,
    summarize_agreement_counts,
)
from ecoli_project.config import get_project_paths
from ecoli_project.io_utils import write_csv_rows


def build_parser() -> argparse.ArgumentParser:
    """Create the CLI argument parser."""
    paths = get_project_paths()
    parser = argparse.ArgumentParser(
        description="Compare iML1515 knockout predictions against Rousset et al. MG1655 CRISPRi data."
    )
    parser.add_argument(
        "--ko-lb",
        type=Path,
        default=paths.data_processed / "knockout_lb_aerobic.csv",
        help="Stage 5 LB knockout CSV.",
    )
    parser.add_argument(
        "--ko-m9",
        type=Path,
        default=paths.data_processed / "knockout_m9_glucose_aerobic.csv",
        help="Stage 5 M9-glucose knockout CSV.",
    )
    parser.add_argument(
        "--exp-lb",
        type=Path,
        default=paths.data_processed / "rousset_mg1655_lb.csv",
        help="Stage 3 processed MG1655 LB CSV.",
    )
    parser.add_argument(
        "--exp-m9",
        type=Path,
        default=paths.data_processed / "rousset_mg1655_m9_glucose.csv",
        help="Stage 3 processed MG1655 M9-glucose CSV.",
    )
    parser.add_argument(
        "--mapping",
        type=Path,
        default=paths.data_processed / "gene_model_mapping.csv",
        help="Stage 2 gene_model_mapping.csv.",
    )
    parser.add_argument(
        "--gpr-summary",
        type=Path,
        default=paths.data_processed / "iml1515_gpr_summary.csv",
        help="Stage 2 iml1515_gpr_summary.csv for GPR/subsystem context.",
    )
    parser.add_argument("--processed-dir", type=Path, default=paths.data_processed)
    parser.add_argument("--tables-dir", type=Path, default=paths.results_tables)
    parser.add_argument("--reports-dir", type=Path, default=paths.results_reports / "stages")
    return parser


def _build_stage4_report(
    lb_data: dict[str, Any],
    m9_data: dict[str, Any],
    lb_eval: dict[str, Any],
    m9_eval: dict[str, Any],
    lb_3x4: list[dict[str, Any]],
    m9_3x4: list[dict[str, Any]],
    lb_agree_counts: dict[str, int],
    m9_agree_counts: dict[str, int],
    cond_dep: list[dict[str, Any]],
    disagreements: list[dict[str, Any]],
) -> str:
    """Format the Stage 4 comparison report strictly from computed tables."""
    generated_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    lb_c = lb_data["counts"]
    m9_c = m9_data["counts"]
    lb_bin = lb_eval["metrics_all_matched"]
    m9_bin = m9_eval["metrics_all_matched"]
    lb_strict = lb_eval["metrics_excluding_intermediate"]
    m9_strict = m9_eval["metrics_excluding_intermediate"]

    def _format_3x4(rows: list[dict[str, Any]]) -> str:
        lines = []
        for r in rows:
            lines.append(
                f"| `{r['experimental_category']}` | {r['essential_no_growth']:,} | "
                f"{r['strong_growth_impairment']:,} | {r['moderate_growth_impairment']:,} | "
                f"{r['no_substantial_effect']:,} | {r['row_total']:,} |"
            )
        return "\n".join(lines)

    cond_counts = Counter(r["condition_shift_pattern"] for r in cond_dep)
    cond_lines = "\n".join(
        f"| `{k}` | {v:,} |" for k, v in sorted(cond_counts.items(), key=lambda x: (-x[1], x[0]))
    )

    concordant_m9 = [
        r for r in cond_dep if r["condition_shift_pattern"] == "concordant_m9_specific_essential"
    ][:10]
    concordant_str = ", ".join(
        f"`{r['gene_id']}` ({r['gene_symbol']}: LB={float(r['exp_lb_score']):.2f}, M9={float(r['exp_m9_score']):.2f})"
        for r in concordant_m9
    )

    sample_disp = [
        r for r in disagreements if r["agreement_category"] == "disagree_model_dispensable_exp_defect"
    ][:8]
    sample_ess = [
        r for r in disagreements if r["agreement_category"] == "disagree_model_essential_exp_no_defect"
    ][:8]
    disp_str = ", ".join(
        f"`{r['gene_id']}` ({r['gene_symbol']}, {r['condition']}, score={float(r['exp_gene_score']):.2f})"
        for r in sample_disp
    )
    ess_str = ", ".join(
        f"`{r['gene_id']}` ({r['gene_symbol']}, {r['condition']}, score={float(r['exp_gene_score']):.2f})"
        for r in sample_ess
    )

    return f"""# Stage 6 Experimental Comparison Report — `iML1515` vs. Rousset et al. MG1655 CRISPRi

Generated (UTC): `{generated_utc}`

## 1. Objective & Experimental Context

Compare Stage 5 single-gene knockout predictions (`iML1515`, 1,515 biological genes) against Stage 3 *E. coli* K-12 MG1655 CRISPRi scores (`MG1655_LB` and `MG1655_M9`) from Rousset et al. (2021) independently in both growth environments.

> **Methodological distinction:** Rousset et al. measured **CRISPRi transcriptional repression** (knockdown via dCas9 + sgRNA), whereas COBRApy FBA simulates **complete metabolic gene deletion** at steady state. Disagreements therefore reflect both modelling assumptions and experimental assay differences rather than proving either dataset "wrong".

## 2. Filtering & Gene-Matching Funnel

| Filtering / Matching Step | `LB_aerobic` | `M9_glucose_aerobic` |
| --- | ---: | ---: |
| Raw Rousset `Table S4` rows | {lb_c['total_rows']:,} | {m9_c['total_rows']:,} |
| Excluded non-targeting `control` rows | {lb_c['excluded_control']:,} | {m9_c['excluded_control']:,} |
| Excluded non-CDS RNA rows (`ncRNA`, `tRNA`, `rRNA`) | {lb_c['excluded_non_cds']:,} | {m9_c['excluded_non_cds']:,} |
| Total `CDS` rows | {lb_c['cds_total']:,} | {m9_c['cds_total']:,} |
| Excluded duplicate `CDS` isoform rows (`b0470` `dnaX` dup) | {lb_c['excluded_duplicate_cds']:,} | {m9_c['excluded_duplicate_cds']:,} |
| Excluded missing/`NaN` `CDS` rows (`b1210` `hemA`, `b1212` `prmC`, `b3560` `glyQ`) | {lb_c['excluded_missing_cds']:,} | {m9_c['excluded_missing_cds']:,} |
| **Usable unique experimental CDS loci** | **{lb_c['usable_unique_cds']:,}** | **{m9_c['usable_unique_cds']:,}** |
| `iML1515` biological genes simulated (excluding `s0001`) | {lb_c['model_biological_genes']:,} | {m9_c['model_biological_genes']:,} |
| **Matched model <-> usable CDS (primary `locus_tag` join)** | **{lb_c['matched_genes']:,}** | **{m9_c['matched_genes']:,}** |
| Unmatched model genes (total) | {lb_c['model_unmatched_total']:,} | {m9_c['model_unmatched_total']:,} |
| - Missing/`NaN` experimental score (`b1210` `hemA`) | {lb_c['model_unmatched_missing_exp_score']:,} | {m9_c['model_unmatched_missing_exp_score']:,} |
| - Unmapped in `NC_000913.3` (`b4104` `phnE` pseudogene split) | {lb_c['model_unmatched_reference_unmapped']:,} | {m9_c['model_unmatched_reference_unmapped']:,} |
| - Reference pseudogene not in Rousset CDS (`b2092` `gatC`) | {lb_c['model_unmatched_reference_pseudo']:,} | {m9_c['model_unmatched_reference_pseudo']:,} |
| - Model CDS absent from Rousset Table S4 | {lb_c['model_unmatched_not_in_library']:,} | {m9_c['model_unmatched_not_in_library']:,} |
| Usable Rousset CDS loci absent from `iML1515` | {lb_c['experimental_usable_cds_not_in_model']:,} | {m9_c['experimental_usable_cds_not_in_model']:,} |

## 3. Multi-Category Phenotype Confusion Matrices (`n = {lb_c['matched_genes']:,}` per condition)

### `LB_aerobic` vs. `MG1655_LB` (3x4 Matrix)

| Experimental Category \\ Model Prediction | `essential_no_growth` | `strong_growth_impairment` | `moderate_growth_impairment` | `no_substantial_effect` | Row Total |
| --- | ---: | ---: | ---: | ---: | ---: |
{_format_3x4(lb_3x4)}

### `M9_glucose_aerobic` vs. `MG1655_M9` (3x4 Matrix)

| Experimental Category \\ Model Prediction | `essential_no_growth` | `strong_growth_impairment` | `moderate_growth_impairment` | `no_substantial_effect` | Row Total |
| --- | ---: | ---: | ---: | ---: | ---: |
{_format_3x4(m9_3x4)}

## 4. Binary Essentiality Summary (`model essential_no_growth` vs. `CRISPRi score < -3`)

| Condition | TP | FP | TN | FN | Precision | Recall | Specificity | Balanced Acc. | Bal. Acc. (excl. intermediate) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `LB_aerobic` | {lb_bin.tp:,} | {lb_bin.fp:,} | {lb_bin.tn:,} | {lb_bin.fn:,} | {lb_bin.precision:.4f} | {lb_bin.recall:.4f} | {lb_bin.specificity:.4f} | {lb_bin.balanced_accuracy:.4f} | {lb_strict.balanced_accuracy:.4f} |
| `M9_glucose_aerobic` | {m9_bin.tp:,} | {m9_bin.fp:,} | {m9_bin.tn:,} | {m9_bin.fn:,} | {m9_bin.precision:.4f} | {m9_bin.recall:.4f} | {m9_bin.specificity:.4f} | {m9_bin.balanced_accuracy:.4f} | {m9_strict.balanced_accuracy:.4f} |

## 5. Agreement & Disagreement Breakdown

| Agreement / Disagreement Category | `LB_aerobic` | `M9_glucose_aerobic` |
| --- | ---: | ---: |
| `agree_non_essential` | {lb_agree_counts.get('agree_non_essential', 0):,} | {m9_agree_counts.get('agree_non_essential', 0):,} |
| `agree_essential` | {lb_agree_counts.get('agree_essential', 0):,} | {m9_agree_counts.get('agree_essential', 0):,} |
| `partial_impairment_agreement` | {lb_agree_counts.get('partial_impairment_agreement', 0):,} | {m9_agree_counts.get('partial_impairment_agreement', 0):,} |
| `disagree_model_dispensable_exp_defect` | {lb_agree_counts.get('disagree_model_dispensable_exp_defect', 0):,} | {m9_agree_counts.get('disagree_model_dispensable_exp_defect', 0):,} |
| `disagree_model_essential_exp_no_defect` | {lb_agree_counts.get('disagree_model_essential_exp_no_defect', 0):,} | {m9_agree_counts.get('disagree_model_essential_exp_no_defect', 0):,} |
| `intermediate_or_graded_mismatch` | {lb_agree_counts.get('intermediate_or_graded_mismatch', 0):,} | {m9_agree_counts.get('intermediate_or_graded_mismatch', 0):,} |

- **Sample model-dispensable / experimentally essential (`disagree_model_dispensable_exp_defect`):** {disp_str}.
- **Sample model-essential / experimentally neutral (`disagree_model_essential_exp_no_defect`):** {ess_str}.

## 6. Condition-Dependent Effects (`LB` vs. `M9-glucose`)

Total matched genes showing a category change across conditions in either experiment or model: **{len(cond_dep):,}** (see `results/tables/comparison_condition_dependent.csv`).

| Shift Pattern | Gene Count |
| --- | ---: |
{cond_lines}

- **Sample concordant M9-specific essentials (`concordant_m9_specific_essential`):** {concordant_str}.

## 7. Scientific Interpretation of Discrepancies

Disagreements between `iML1515` FBA knockouts and Rousset et al. CRISPRi screens arise from distinct biological and methodological factors:
1. **CRISPRi repression vs. physical deletion:** CRISPRi reduces transcription rather than eliminating protein; partial residual expression can allow growth when a gene is FBA-essential, while **operon polarity** (downstream co-transcribed essential genes repressed by a single sgRNA) can produce a strong CRISPRi defect for a gene that is FBA-dispensable.
2. **Metabolic bypasses & unexpressed isoenzymes:** `iML1515` allows flux through any thermodynamically feasible alternative enzyme (`OR` rules) or bypass route even if that alternative is transcriptionally repressed or kinetically insufficient *in vivo*.
3. **Model scope & regulatory/kinetic omissions:** FBA omits enzyme kinetics, cofactor/metabolite toxicity, allosteric regulation, and non-metabolic roles of metabolic enzymes ("moonlighting" functions).
4. **Approximate LB medium constraints:** `LB_aerobic` models defined free amino acids, nucleobases/nucleosides, and vitamins; unmodeled oligopeptides, trace micronutrients, or uptake rate limits in real Miller's LB broth can shift essentiality boundaries.
5. **Steady-state optimality vs. dynamic fitness:** FBA maximizes steady-state biomass yield (`c^T v`), whereas CRISPRi pooled competition reflects exponential growth rate, lag-phase dynamics, and cell viability over ~15 generations.

## 8. Generated Stage 4 Outputs

- `data/processed/comparison_lb.csv`
- `data/processed/comparison_m9_glucose.csv`
- `data/processed/comparison_unmatched.csv`
- `results/tables/comparison_summary.csv`
- `results/tables/confusion_matrix_lb_2x2.csv` & `confusion_matrix_lb_3x4.csv`
- `results/tables/confusion_matrix_m9_glucose_2x2.csv` & `confusion_matrix_m9_glucose_3x4.csv`
- `results/tables/comparison_condition_dependent.csv`
- `results/tables/comparison_key_disagreements.csv`
- `results/reports/stages/stage_06_experimental_comparison_report.md`
"""


def run_stage4_comparison(
    ko_lb_csv: Path,
    ko_m9_csv: Path,
    exp_lb_csv: Path,
    exp_m9_csv: Path,
    mapping_csv: Path,
    gpr_summary_csv: Path,
    processed_dir: Path,
    tables_dir: Path,
    reports_dir: Path,
) -> dict[str, Any]:
    """Execute Stage 4 comparison and write all tables and report."""
    lb_raw = match_knockouts_to_rousset(ko_lb_csv, exp_lb_csv, mapping_csv, "LB_aerobic")
    m9_raw = match_knockouts_to_rousset(ko_m9_csv, exp_m9_csv, mapping_csv, "M9_glucose_aerobic")

    gpr_arg: Path | None = gpr_summary_csv if gpr_summary_csv.is_file() else None
    lb_matched = categorize_prediction_errors(lb_raw["matched_rows"], gpr_summary=gpr_arg)
    m9_matched = categorize_prediction_errors(m9_raw["matched_rows"], gpr_summary=gpr_arg)

    lb_eval = build_binary_essentiality_evaluation(lb_matched)
    m9_eval = build_binary_essentiality_evaluation(m9_matched)
    lb_3x4 = build_category_confusion_matrix(lb_matched)
    m9_3x4 = build_category_confusion_matrix(m9_matched)

    lb_agree = summarize_agreement_counts(lb_matched)
    m9_agree = summarize_agreement_counts(m9_matched)
    cond_dep = analyze_condition_dependent_effects(lb_matched, m9_matched)

    disagreements = [
        r
        for r in (lb_matched + m9_matched)
        if r["agreement_category"]
        in {
            "disagree_model_dispensable_exp_defect",
            "disagree_model_essential_exp_no_defect",
        }
    ]
    disagreements.sort(
        key=lambda r: (r["condition"], r["agreement_category"], float(r["exp_gene_score"]))
    )

    unmatched_all = lb_raw["unmatched_rows"] + m9_raw["unmatched_rows"]

    lb_csv = write_csv_rows(processed_dir / "comparison_lb.csv", lb_matched)
    m9_csv = write_csv_rows(processed_dir / "comparison_m9_glucose.csv", m9_matched)
    unmatched_csv = write_csv_rows(processed_dir / "comparison_unmatched.csv", unmatched_all)

    cm_lb_2x2 = write_csv_rows(tables_dir / "confusion_matrix_lb_2x2.csv", lb_eval["matrix_2x2"])
    cm_lb_3x4 = write_csv_rows(tables_dir / "confusion_matrix_lb_3x4.csv", lb_3x4)
    cm_m9_2x2 = write_csv_rows(
        tables_dir / "confusion_matrix_m9_glucose_2x2.csv", m9_eval["matrix_2x2"]
    )
    cm_m9_3x4 = write_csv_rows(tables_dir / "confusion_matrix_m9_glucose_3x4.csv", m9_3x4)
    cond_csv = write_csv_rows(tables_dir / "comparison_condition_dependent.csv", cond_dep)
    disagree_csv = write_csv_rows(tables_dir / "comparison_key_disagreements.csv", disagreements)

    summary_rows: list[dict[str, Any]] = []
    for cond_name, data_d, ev, ag in (
        ("LB_aerobic", lb_raw, lb_eval, lb_agree),
        ("M9_glucose_aerobic", m9_raw, m9_eval, m9_agree),
    ):
        for k, v in data_d["counts"].items():
            if isinstance(v, dict):
                v_out: Any = json.dumps(v, sort_keys=True)
            else:
                v_out = v
            summary_rows.append({"condition": cond_name, "section": "counts", "metric": k, "value": v_out})
        for k, v in ag.items():
            summary_rows.append({"condition": cond_name, "section": "agreement", "metric": k, "value": v})
        m_all = ev["metrics_all_matched"]
        for metric_name in ("tp", "fp", "tn", "fn", "precision", "recall", "specificity", "balanced_accuracy"):
            val = getattr(m_all, metric_name)
            summary_rows.append(
                {
                    "condition": cond_name,
                    "section": "binary_metrics_all_matched",
                    "metric": metric_name,
                    "value": round(val, 6) if isinstance(val, float) else val,
                }
            )
    summary_csv = write_csv_rows(tables_dir / "comparison_summary.csv", summary_rows)

    reports_dir.mkdir(parents=True, exist_ok=True)
    report_md = reports_dir / "stage_06_experimental_comparison_report.md"
    report_md.write_text(
        _build_stage4_report(
            lb_data=lb_raw,
            m9_data=m9_raw,
            lb_eval=lb_eval,
            m9_eval=m9_eval,
            lb_3x4=lb_3x4,
            m9_3x4=m9_3x4,
            lb_agree_counts=lb_agree,
            m9_agree_counts=m9_agree,
            cond_dep=cond_dep,
            disagreements=disagreements,
        ),
        encoding="utf-8",
    )

    return {
        "lb_counts": lb_raw["counts"],
        "m9_counts": m9_raw["counts"],
        "lb_agreement": lb_agree,
        "m9_agreement": m9_agree,
        "lb_binary": vars(lb_eval["metrics_all_matched"]),
        "m9_binary": vars(m9_eval["metrics_all_matched"]),
        "condition_dependent_count": len(cond_dep),
        "outputs": {
            "comparison_lb_csv": str(lb_csv),
            "comparison_m9_csv": str(m9_csv),
            "comparison_unmatched_csv": str(unmatched_csv),
            "comparison_summary_csv": str(summary_csv),
            "confusion_matrix_lb_2x2_csv": str(cm_lb_2x2),
            "confusion_matrix_lb_3x4_csv": str(cm_lb_3x4),
            "confusion_matrix_m9_2x2_csv": str(cm_m9_2x2),
            "confusion_matrix_m9_3x4_csv": str(cm_m9_3x4),
            "comparison_condition_dependent_csv": str(cond_csv),
            "comparison_key_disagreements_csv": str(disagree_csv),
            "stage4_report_md": str(report_md),
        },
    }


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint."""
    args = build_parser().parse_args(argv)
    result = run_stage4_comparison(
        ko_lb_csv=args.ko_lb,
        ko_m9_csv=args.ko_m9,
        exp_lb_csv=args.exp_lb,
        exp_m9_csv=args.exp_m9,
        mapping_csv=args.mapping,
        gpr_summary_csv=args.gpr_summary,
        processed_dir=args.processed_dir,
        tables_dir=args.tables_dir,
        reports_dir=args.reports_dir,
    )
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
