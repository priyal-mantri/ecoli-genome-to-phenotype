"""CLI entrypoint to extract and document MG1655 CRISPRi data from Rousset et al. (2021) (Stage 3).

Generates:
- data/processed/rousset_mg1655_lb.csv
- data/processed/rousset_mg1655_m9_glucose.csv
- results/tables/rousset_mg1655_summary.csv
- results/reports/stages/stage_03_rousset_data_note.md

Run from the repository root:
    python3 scripts/process_rousset_data.py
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

from ecoli_project.benchmarking.rousset_data import extract_rousset_mg1655_datasets
from ecoli_project.config import (
    ROUSSET_ESM4_FILENAME,
    ROUSSET_ESM4_URL,
    ROUSSET_PAPER_DOI,
    ROUSSET_PAPER_PMID,
    get_project_paths,
)
from ecoli_project.genome.sequence_analysis import file_sha256
from ecoli_project.io_utils import write_csv_rows


def build_parser() -> argparse.ArgumentParser:
    """Create the CLI argument parser."""
    paths = get_project_paths()
    parser = argparse.ArgumentParser(
        description="Extract MG1655 LB and M9-glucose CRISPRi gene scores from Rousset et al. (2021)."
    )
    parser.add_argument(
        "--workbook",
        type=Path,
        default=paths.data_raw / ROUSSET_ESM4_FILENAME,
        help="Path to raw Rousset Supplementary Tables 1-11 .xlsx workbook.",
    )
    parser.add_argument(
        "--processed-dir",
        type=Path,
        default=paths.data_processed,
        help="Directory for processed MG1655 LB and M9 CSV datasets.",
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
        help="Directory for the data-source and processing note.",
    )
    return parser


def _build_processing_note(workbook_path: Path, extracted: dict[str, Any]) -> str:
    """Generate the Stage 3 Rousset et al. data-source and processing note."""
    insp = extracted["inspection"]
    s1 = insp.get("table_s1_mg1655", {})
    s3 = extracted["table_s3_summary"]
    lb = extracted["lb_summary"]
    m9 = extracted["m9_summary"]
    generated_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    return f"""# Stage 3 Experimental Data Note — Rousset et al. (2021) MG1655 CRISPRi Screens

Generated (UTC): `{generated_utc}`

## 1. Source & Provenance

- **Publication:** Rousset, F., Cabezas-Caballero, J., Piastra-Facon, F., *et al.* (2021). *The impact of genetic diversity on gene essentiality within the Escherichia coli species.* Nature Microbiology, DOI: `{ROUSSET_PAPER_DOI}`, PMID: `{ROUSSET_PAPER_PMID}`.
- **Official Supplementary File:** `{ROUSSET_ESM4_URL}`
- **Local Unmodified File:** `data/raw/{workbook_path.name}` ({workbook_path.stat().st_size:,} bytes, SHA-256 `{file_sha256(workbook_path)}`)
- **Workbook Sheets (`{len(insp['sheets'])}`):** `{', '.join(insp['sheets'])}`

## 2. Sheet & Column Structure

- **`Table S3` (`{insp['table_s3']['title']}`):** `{s3['total_sgrna_rows']:,}` sgRNA rows across `{insp['table_s3']['num_columns']}` columns (`log2FC` per sgRNA). MG1655 columns: `{', '.join(insp['table_s3']['mg1655_columns'])}` (note: the original workbook header spells the locus column `MG1665 locus_tag`; valid MG1655 sgRNAs: `{s3['mg1655_lb_valid_sgrnas']:,}` in LB, `{s3['mg1655_m9_valid_sgrnas']:,}` in M9-glucose).
- **`Table S4` (`{insp['table_s4']['title']}`):** `{lb['total_table_s4_rows']:,}` rows across `{insp['table_s4']['num_columns']}` columns (gene-level CRISPRi fitness scores). MG1655 score columns: `MG1655_LB`, `MG1655_M9` (M9-glucose), and `MG1655_GMM`, keyed by `locus_tag in MG1655` and `gene`.
- **`Table S1` K12-MG1655 Reference Summary:** Genome accession `{s1.get('genome_accession', 'N/A')}`, published count of protein-coding (`CDS`) genes with gene score `< -3`: LB = `{s1.get('published_cds_below_minus3_lb', 'N/A')}`, M9-glucose = `{s1.get('published_cds_below_minus3_m9', 'N/A')}`.

## 3. Experimental Method Distinction & Score Interpretation

- **CRISPRi vs. Gene Deletion:** This dataset measures **CRISPRi transcriptional repression** (knockdown via dCas9 + sgRNA), **not** complete physical gene deletion. Knockdown efficiency, polarity across operons, and partial repression can produce scores that differ from complete knockout phenotypes.
- **Score Interpretation (continuous `gene_score` values preserved verbatim):**
  - `gene_score < -3`: **essential / strong fitness defect** (`essential_strong_defect`)
  - `-3 <= gene_score <= -1`: **intermediate effect** (`intermediate_effect`)
  - `gene_score > -1`: **no substantial fitness defect** (`no_substantial_defect`)

## 4. Processing Summary & Data Quality Findings

| Metric | LB Aerobic (`MG1655_LB`) | M9-Glucose Aerobic (`MG1655_M9`) |
| --- | ---: | ---: |
| Total `Table S4` rows | {lb['total_table_s4_rows']:,} | {m9['total_table_s4_rows']:,} |
| Non-targeting `control` rows (`has_usable_measurement = False`) | {lb['control_rows']:,} | {m9['control_rows']:,} |
| Biological rows (`CDS`, `ncRNA`, `tRNA`, `rRNA`) | {lb['biological_rows']:,} | {m9['biological_rows']:,} |
| Unique biological `locus_tag`s | {lb['unique_biological_loci']:,} | {m9['unique_biological_loci']:,} |
| Missing/`NaN` measurement rows | {lb['missing_measurement_rows']:,} | {m9['missing_measurement_rows']:,} |
| Usable biological rows | {lb['usable_measurement_rows']:,} | {m9['usable_measurement_rows']:,} |
| Unique usable biological loci (`duplicate_occurrence == 1`) | {lb['unique_usable_biological_loci']:,} | {m9['unique_usable_biological_loci']:,} |
| `essential_strong_defect` (`score < -3`, unique loci / all rows) | {lb['essential_strong_defect_unique_loci']:,} / {lb['essential_strong_defect_rows']:,} | {m9['essential_strong_defect_unique_loci']:,} / {m9['essential_strong_defect_rows']:,} |
| `intermediate_effect` (`-3 <= score <= -1`, unique loci / all rows) | {lb['intermediate_effect_unique_loci']:,} / {lb['intermediate_effect_rows']:,} | {m9['intermediate_effect_unique_loci']:,} / {m9['intermediate_effect_rows']:,} |
| `no_substantial_defect` (`score > -1`, unique loci / all rows) | {lb['no_substantial_defect_unique_loci']:,} / {lb['no_substantial_defect_rows']:,} | {m9['no_substantial_defect_unique_loci']:,} / {m9['no_substantial_defect_rows']:,} |
| `CDS` rows with `score < -3` (cross-check with `Table S1`) | {lb['cds_essential_rows_matching_table_s1']:,} (unique: {lb['cds_essential_unique_loci']:,}) | {m9['cds_essential_rows_matching_table_s1']:,} (unique: {m9['cds_essential_unique_loci']:,}) |

### Specific Data Anomalies Documented

1. **Duplicate `locus_tag`s (`{', '.join(lb['duplicate_locus_tags'])}`):**
   - `b0470` (`dnaX`) appears twice (`DNA polymerase III subunit tau` and `DNA polymerase III subunit gamma`) with identical scores (`LB = -6.365632`, `M9 = -6.307418`).
   - `b4616` (`istR`) appears twice (`small RNA IstR-2` and `small regulatory RNA IstR-1`) with identical scores (`LB = -0.037697`, `M9 = 0.052985`).
   - Both occurrences are preserved in the processed CSVs and flagged with `is_duplicate_locus = True` and `duplicate_occurrence` (`1` or `2`). Note that `Table S1`'s published `CDS < -3` totals (`369` LB, `430` M9) count both `b0470` rows (`368` and `429` unique CDS loci).
2. **Genes without usable measurements (`{', '.join(lb['missing_locus_tags'])}`):**
   - `b1210` (`hemA`), `b1212` (`prmC`), and `b3560` (`glyQ`) have `NaN` across all sgRNAs in `Table S3` and `NaN` gene scores in `Table S4` for both `MG1655_LB` and `MG1655_M9`. They are retained with `has_usable_measurement = False` and `score_category = missing_measurement`.
3. **Non-targeting control row (`control`):**
   - Row 349 (`gene = control`, `locus_tag = control`, `gene_type = control`) carries near-zero median control values (`LB = 2.78e-17`, `M9 = -1.39e-17`) and is flagged `is_control = True`, `has_usable_measurement = False`.

## 5. Generated Processed Files

- `data/processed/rousset_mg1655_lb.csv`
- `data/processed/rousset_mg1655_m9_glucose.csv`
- `results/tables/rousset_mg1655_summary.csv`
- `results/reports/stages/stage_03_rousset_data_note.md`
"""


def process_rousset_mg1655(
    workbook_path: Path,
    processed_dir: Path,
    tables_dir: Path,
    reports_dir: Path,
) -> dict[str, Any]:
    """Run Stage 1 extraction and write processed CSVs, summary table, and data note."""
    extracted = extract_rousset_mg1655_datasets(workbook_path)

    lb_csv = write_csv_rows(processed_dir / "rousset_mg1655_lb.csv", extracted["lb_rows"])
    m9_csv = write_csv_rows(processed_dir / "rousset_mg1655_m9_glucose.csv", extracted["m9_rows"])

    summary_rows: list[dict[str, Any]] = []
    for cond_summary in (extracted["lb_summary"], extracted["m9_summary"]):
        cond = cond_summary["condition"]
        for key, val in cond_summary.items():
            if key == "condition":
                continue
            summary_rows.append(
                {
                    "condition": cond,
                    "metric": key,
                    "value": ";".join(val) if isinstance(val, list) else val,
                }
            )
    summary_csv = write_csv_rows(tables_dir / "rousset_mg1655_summary.csv", summary_rows)

    reports_dir.mkdir(parents=True, exist_ok=True)
    note_path = reports_dir / "stage_03_rousset_data_note.md"
    note_path.write_text(_build_processing_note(workbook_path, extracted), encoding="utf-8")

    return {
        "inspection": extracted["inspection"],
        "table_s3_summary": extracted["table_s3_summary"],
        "lb_summary": extracted["lb_summary"],
        "m9_summary": extracted["m9_summary"],
        "outputs": {
            "lb_csv": str(lb_csv),
            "m9_csv": str(m9_csv),
            "summary_csv": str(summary_csv),
            "note_md": str(note_path),
        },
    }


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint."""
    args = build_parser().parse_args(argv)
    result = process_rousset_mg1655(
        workbook_path=args.workbook,
        processed_dir=args.processed_dir,
        tables_dir=args.tables_dir,
        reports_dir=args.reports_dir,
    )
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
