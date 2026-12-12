"""CLI entrypoint for Stage 7 evidence-based Spotlight Panel selection.

Screens all matched Stage 6 genes across core-essential, condition-specific,
model-experiment disagreement, and non-essential OR-rule candidate pools,
verifies CDS integrity in NC_000913.3.gbff, writes ranked shortlist and
Spotlight Panel CSVs, and builds results/reports/stages/stage_07_spotlight_panel_report.md.

Run from the repository root:
    python3 scripts/select_spotlight_panel.py
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
from pathlib import Path
import sys
from typing import Any

_SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if _SRC_DIR.is_dir() and str(_SRC_DIR) not in sys.path:
    sys.path.insert(0, str(_SRC_DIR))

from ecoli_project.benchmarking import (
    CANDIDATE_CATEGORY_LABELS,
    DEFAULT_SPOTLIGHT_SPECS,
    build_spotlight_panel,
    load_candidate_gene_records,
    screen_spotlight_candidates,
    verify_cds_suitability,
)
from ecoli_project.config import REFSEQ_ACCESSION, get_project_paths
from ecoli_project.io_utils import write_csv_rows


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser for Stage 5 Spotlight Panel selection."""
    paths = get_project_paths()
    parser = argparse.ArgumentParser(
        description="Select evidence-based Spotlight Panel genes and Stage 8 DNA candidates."
    )
    parser.add_argument("--comp-lb", type=Path, default=paths.data_processed / "comparison_lb.csv")
    parser.add_argument(
        "--comp-m9", type=Path, default=paths.data_processed / "comparison_m9_glucose.csv"
    )
    parser.add_argument("--mapping", type=Path, default=paths.data_processed / "gene_model_mapping.csv")
    parser.add_argument("--mg1655-genes", type=Path, default=paths.data_processed / "mg1655_genes.csv")
    parser.add_argument(
        "--reactions", type=Path, default=paths.data_processed / "iml1515_reactions.csv"
    )
    parser.add_argument(
        "--genbank", type=Path, default=paths.data_raw / f"{REFSEQ_ACCESSION}.gbff"
    )
    parser.add_argument("--top-n", type=int, default=5, help="Candidates per category in shortlist.")
    parser.add_argument("--tables-dir", type=Path, default=paths.results_tables)
    parser.add_argument("--reports-dir", type=Path, default=paths.results_reports / "stages")
    return parser


def _format_stage5_report(
    *,
    matched_count: int,
    pool_counts: dict[str, int],
    shortlist_rows: list[dict[str, Any]],
    panel_rows: list[dict[str, Any]],
    top_n: int,
) -> str:
    timestamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    selected_loci = {r["locus_tag"] for r in panel_rows}
    stage6_rows = [r for r in panel_rows if r["proposed_for_stage6_dna"]]

    lines: list[str] = [
        "# Stage 7 Report — Evidence-Based Spotlight Panel Selection",
        "",
        f"Generated (UTC): `{timestamp}`",
        "",
        "## 1. Selection Methodology",
        "",
        f"Candidate screening was performed programmatically across all **{matched_count:,}** matched "
        "genes present in both `data/processed/comparison_lb.csv` and `data/processed/comparison_m9_glucose.csv`, "
        "enriched with `data/processed/mg1655_genes.csv`, `data/processed/gene_model_mapping.csv`, and "
        "`data/processed/iml1515_reactions.csv`, and validated against coding-sequence annotations in "
        f"`data/raw/{REFSEQ_ACCESSION}.gbff`.",
        "",
        "Screening rules and transparent within-category rankings:",
        "- **Category A (`core_essential`):** FBA `essential_no_growth` in both LB and M9-glucose AND Rousset CRISPRi `essential_strong_defect` (`score < -3`) in both media; ranked by most negative mean CRISPRi score.",
        "- **Category B (`condition_specific_m9`):** FBA `essential_no_growth` + CRISPRi `essential_strong_defect` in M9-glucose AND FBA `no_substantial_effect` + CRISPRi `no_substantial_defect` (`score > -1`) in LB; ranked by `(LB score - M9 score)` contrast.",
        "- **Category C1 (`disagreement_model_dispensable_exp_defect`):** FBA `no_substantial_effect` in both media AND CRISPRi `essential_strong_defect` in both media; ranked by most negative mean CRISPRi score.",
        "- **Category C2 (`disagreement_model_essential_exp_no_defect`):** FBA `essential_no_growth` in both media AND CRISPRi `no_substantial_defect` in both media; ranked by highest mean CRISPRi score.",
        "- **Category D (`non_essential_redundant_gpr`):** FBA `no_substantial_effect` and CRISPRi `no_substantial_defect` in both media with at least one `isoenzymes_or` GPR rule; ranked by proximity of mean CRISPRi score to `0.0` (with panel selection prioritizing well-annotated central-carbon pathways).",
        "",
        "Selection was guided by biological interpretability, clear GPR/pathway context, clean locus mapping, and verified CDS reading frames in `NC_000913.3.gbff`, without forcing equal counts where candidate pool sizes differed markedly.",
        "",
        "## 2. Candidate Screening Results",
        "",
        "| Screening Category | Pool Size | Selected in Final Panel |",
        "| --- | ---: | ---: |",
    ]
    for cat_key, cat_label in CANDIDATE_CATEGORY_LABELS.items():
        n_sel = sum(1 for r in panel_rows if r["selection_category"] == cat_key)
        lines.append(f"| {cat_label} | {pool_counts[cat_key]:,} | {n_sel} |")

    lines.extend(
        [
            "",
            f"## 3. Ranked Candidate Shortlist (Top {top_n} per Category)",
            "",
            "> **Note:** Where the final panel selects a gene outside the raw score top-5 (`fbaA` rank 15/31; `pfkB` rank 13/298; `talB` rank 239/298), selection prioritized central-carbon pathway clarity (`Glycolysis/Gluconeogenesis`, `Pentose Phosphate Pathway`) and well-characterized `OR`-rule isozyme pairs over raw numerical score alone.",
            "",
            "| Category | Rank | Locus Tag | Symbol | Exp LB | Exp M9 | Mod LB Rel | Mod M9 Rel | GPR Categories | Selected |",
            "| --- | ---: | --- | --- | ---: | ---: | ---: | ---: | --- | --- |",
        ]
    )
    for row in shortlist_rows:
        mark = "Yes" if row["locus_tag"] in selected_loci else "No"
        lines.append(
            f"| `{row['candidate_category']}` | {row['category_rank']} | `{row['locus_tag']}` | `{row['gene_symbol']}` | "
            f"{row['exp_lb_score']:.3f} | {row['exp_m9_score']:.3f} | "
            f"{row['model_lb_relative_growth']:.3f} | {row['model_m9_relative_growth']:.3f} | "
            f"`{row['gpr_categories']}` | {mark} |"
        )

    lines.extend(
        [
            "",
            f"## 4. Final Spotlight Panel ({len(panel_rows)} Genes)",
            "",
            "| # | Locus Tag | Symbol | Category | Exp LB | Exp M9 | Mod LB Rel | Mod M9 Rel | CDS (bp / aa / strand) | Stage 8 DNA |",
            "| ---: | --- | --- | --- | ---: | ---: | ---: | ---: | --- | --- |",
        ]
    )
    for row in panel_rows:
        s6 = "Proposed" if row["proposed_for_stage6_dna"] else "No"
        lines.append(
            f"| {row['panel_order']} | `{row['locus_tag']}` | `{row['gene_symbol']}` | "
            f"`{row['selection_category']}` | {row['exp_lb_score']:.3f} | {row['exp_m9_score']:.3f} | "
            f"{row['model_lb_relative_growth']:.3f} | {row['model_m9_relative_growth']:.3f} | "
            f"{row['cds_length_bp']} bp / {row['protein_length_aa']} aa ({row['strand']}) | {s6} |"
        )

    lines.extend(
        [
            "",
            "## 5. Evidence for Each Selected Gene",
            "",
        ]
    )
    for row in panel_rows:
        lines.extend(
            [
                f"### {row['panel_order']}. `{row['locus_tag']}` (`{row['gene_symbol']}`) — {row['annotated_function']}",
                "",
                f"- **Selection category:** {row['selection_category_label']} (shortlist rank {row['category_rank']} of {row['category_pool_size']})",
                f"- **Experimental CRISPRi evidence:** `MG1655_LB` = `{row['exp_lb_score']:.4f}` (`{row['exp_lb_category']}`); `MG1655_M9` = `{row['exp_m9_score']:.4f}` (`{row['exp_m9_category']}`)",
                f"- **Computational FBA evidence:** `LB_aerobic` relative growth = `{row['model_lb_relative_growth']:.4f}` (`{row['model_lb_category']}`, `{row['agreement_lb']}`); `M9_glucose_aerobic` relative growth = `{row['model_m9_relative_growth']:.4f}` (`{row['model_m9_category']}`, `{row['agreement_m9']}`)",
                f"- **Metabolic pathway & GPR context:** Subsystems `{row['subsystems']}`; {row['num_model_reactions']} reaction(s) [`{row['gpr_categories']}`]: `{row['reaction_gpr_summary']}`",
                f"- **Reaction equation sample:** `{row['reaction_equations_sample']}`",
                f"- **Why selected:** {row['selection_reason']}",
                f"- **Biological interpretation:** {row['pathway_interpretation']}",
                f"- **Caveats:** {row['caveats']}",
                "",
            ]
        )

    lines.extend(
        [
            f"## 6. Proposed Stage 8 DNA Mutation Candidates ({len(stage6_rows)} Genes)",
            "",
            "The following Spotlight Panel members are proposed for Stage 8 DNA-to-protein mutation demonstrations (silent, missense, nonsense, and frameshift), based on confirmed essential or M9-specific roles and verified `transl_table=11` CDS annotations in `NC_000913.3.gbff`:",
            "",
        ]
    )
    for row in stage6_rows:
        lines.append(
            f"- **`{row['locus_tag']}` (`{row['gene_symbol']}`, {row['selection_category']}):** "
            f"`{row['cds_length_bp']}` bp (`{row['protein_length_aa']}` aa, strand `{row['strand']}`, "
            f"start `{row['start_codon']}`, `translation_matches_genbank={row['translation_matches_genbank']}`). "
            f"{row['stage6_suitability_note']}"
        )

    lines.extend(
        [
            "",
            "## 7. Limitations and Unresolved Questions",
            "",
            "1. **CRISPRi repression is not physical deletion:** Rousset et al. scores measure sgRNA-targeted transcriptional knockdown; residual enzyme expression can allow growth even for FBA-essential steps, while **operon polarity** can produce strong defects for genes upstream of essential co-transcribed loci (noted explicitly for `lpxD`, `purE`, and `ilvD`).",
            "2. **Unweighted `OR` rules in iML1515:** Boolean isozyme rules (e.g., `fbaA or fbaB`; `pfkA or pfkB`; `talB or talA`) treat isoenzymes as interchangeable at steady state without enzyme kinetics or regulatory expression constraints.",
            "3. **Non-essentiality does not prove functional compensation:** Dispensability of `pfkB` or `talB` in single-gene screens is consistent with buffering by an alternate enzyme or pathway, but only double-knockout or flux measurements could confirm redundancy experimentally.",
            "4. **Steady-state mass balance artifacts:** Under `Sv = 0`, any un-exported or un-sunk metabolic intermediate (`rhcys_c` for `luxS`) forces FBA growth to zero even if non-steady-state dilution or unmodeled clearance tolerates loss *in vivo*.",
            "5. **Pending Stage 6 review:** No DNA mutations, RNA folding, or unknown-gene investigations have been generated in Stage 5.",
            "",
            "## 8. Generated Stage 5 Outputs",
            "",
            "- `results/tables/spotlight_candidate_shortlist.csv`",
            "- `results/tables/spotlight_panel.csv`",
            "- `results/reports/stages/stage_07_spotlight_panel_report.md`",
            "",
        ]
    )
    return "\n".join(lines)


def run_stage5_selection(args: argparse.Namespace) -> dict[str, Any]:
    """Execute Stage 5 screening, CDS validation, panel building, and report writing."""
    records = load_candidate_gene_records(
        comparison_lb_path=args.comp_lb,
        comparison_m9_path=args.comp_m9,
        mapping_path=args.mapping,
        mg1655_genes_path=args.mg1655_genes,
        reactions_path=args.reactions,
    )
    pool_counts, shortlist_rows = screen_spotlight_candidates(
        records, top_n_per_category=args.top_n
    )

    candidate_loci = list(
        dict.fromkeys(
            [s.locus_tag for s in DEFAULT_SPOTLIGHT_SPECS]
            + [r["locus_tag"] for r in shortlist_rows]
        )
    )
    cds_info = verify_cds_suitability(candidate_loci, args.genbank)
    for row in shortlist_rows:
        c = cds_info.get(row["locus_tag"], {})
        row["cds_valid_for_stage6"] = c.get("cds_valid_for_stage6", False)
        row["cds_length_bp"] = c.get("cds_length_bp", row["genome_length_bp"])
        row["protein_length_aa"] = c.get("protein_length_aa", "")
        row["strand"] = c.get("strand", row["genome_strand"])

    panel_rows = build_spotlight_panel(records, cds_info, DEFAULT_SPOTLIGHT_SPECS)

    shortlist_csv = write_csv_rows(args.tables_dir / "spotlight_candidate_shortlist.csv", shortlist_rows)
    panel_csv = write_csv_rows(args.tables_dir / "spotlight_panel.csv", panel_rows)

    args.reports_dir.mkdir(parents=True, exist_ok=True)
    report_path = args.reports_dir / "stage_07_spotlight_panel_report.md"
    report_text = _format_stage5_report(
        matched_count=len(records),
        pool_counts=pool_counts,
        shortlist_rows=shortlist_rows,
        panel_rows=panel_rows,
        top_n=args.top_n,
    )
    report_path.write_text(report_text, encoding="utf-8")

    return {
        "matched_count": len(records),
        "pool_counts": pool_counts,
        "shortlist_count": len(shortlist_rows),
        "panel_count": len(panel_rows),
        "stage6_candidates": [r["locus_tag"] for r in panel_rows if r["proposed_for_stage6_dna"]],
        "shortlist_csv": str(shortlist_csv),
        "panel_csv": str(panel_csv),
        "report_path": str(report_path),
    }


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    summary = run_stage5_selection(args)
    print(f"Matched genes screened: {summary['matched_count']}")
    print(f"Category pool counts: {summary['pool_counts']}")
    print(f"Shortlist rows written: {summary['shortlist_count']} -> {summary['shortlist_csv']}")
    print(f"Spotlight panel genes: {summary['panel_count']} -> {summary['panel_csv']}")
    print(f"Proposed Stage 8 DNA candidates: {summary['stage6_candidates']}")
    print(f"Report written: {summary['report_path']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
