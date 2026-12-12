"""CLI entrypoint to run Stage 1 sequence analysis on E. coli K-12 MG1655.

Generates:
- data/processed/mg1655_genes.csv
- results/tables/sequence_summary.csv
- results/tables/kmer_frequencies.csv
- results/tables/gc_skew.csv
- results/figures/overview/gc_skew.png
- results/figures/overview/kmer_distribution.png
- results/reports/stages/stage_01_genome_characterization_report.md

Run from the repository root:
    python3 scripts/run_sequence_analysis.py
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

from ecoli_project.config import REFSEQ_ACCESSION, get_project_paths
from ecoli_project.genome.sequence_analysis import (
    compute_gc_skew_windows,
    compute_kmer_counts_and_frequencies,
    extract_annotated_genes,
    load_genome_record,
    summarize_genome_sequence,
    validate_genome_pair,
)
from ecoli_project.visualization.plots import plot_gc_skew, plot_kmer_distribution


def build_parser() -> argparse.ArgumentParser:
    """Create the CLI argument parser."""
    paths = get_project_paths()
    parser = argparse.ArgumentParser(
        description=f"Run Stage 1 sequence analysis for {REFSEQ_ACCESSION}."
    )
    parser.add_argument(
        "--accession",
        default=REFSEQ_ACCESSION,
        help=f"Expected RefSeq accession (default: {REFSEQ_ACCESSION}).",
    )
    parser.add_argument(
        "--fasta",
        type=Path,
        default=paths.data_raw / f"{REFSEQ_ACCESSION}.fasta",
        help="Path to reference genome FASTA file.",
    )
    parser.add_argument(
        "--genbank",
        type=Path,
        default=paths.data_raw / f"{REFSEQ_ACCESSION}.gbff",
        help="Path to reference genome GenBank annotation file.",
    )
    parser.add_argument(
        "--processed-dir",
        type=Path,
        default=paths.data_processed,
        help="Directory for processed gene annotation tables.",
    )
    parser.add_argument(
        "--tables-dir",
        type=Path,
        default=paths.results_tables,
        help="Directory for generated summary CSV tables.",
    )
    parser.add_argument(
        "--figures-dir",
        type=Path,
        default=paths.results_figures / "overview",
        help="Directory for generated PNG figures.",
    )
    parser.add_argument(
        "--reports-dir",
        type=Path,
        default=paths.results_reports / "stages",
        help="Directory for generated markdown reports.",
    )
    parser.add_argument(
        "--window-size",
        type=int,
        default=10_000,
        help="Sliding-window width in bp for GC skew (default: 10000).",
    )
    parser.add_argument(
        "--step-size",
        type=int,
        default=5_000,
        help="Sliding-window step size in bp for GC skew (default: 5000).",
    )
    parser.add_argument(
        "--kmer-size",
        type=int,
        default=3,
        help="k-mer length for nucleotide word frequency analysis (default: 3).",
    )
    return parser


def _build_phase1_report(
    validation: dict[str, Any],
    summary: Any,
    skew_rows: list[dict[str, Any]],
    kmer_rows: list[dict[str, Any]],
    gene_rows: list[dict[str, Any]],
    window_size: int,
    step_size: int,
    kmer_size: int,
) -> str:
    """Format the Phase 1 markdown report strictly from computed results."""
    counts = summary.nucleotide_counts
    pcts = summary.nucleotide_percentages or {}

    total_genes = len(gene_rows)
    cds_count = sum(1 for g in gene_rows if g["has_cds"])
    pseudo_count = sum(1 for g in gene_rows if g["is_pseudo"])
    pseudo_cds_count = sum(1 for g in gene_rows if g["is_pseudo"] and g["has_cds"])
    pseudo_non_cds_count = pseudo_count - pseudo_cds_count
    plus_count = sum(1 for g in gene_rows if g["strand"] == "+")
    minus_count = sum(1 for g in gene_rows if g["strand"] == "-")
    symbol_count = sum(1 for g in gene_rows if g["gene_symbol"])
    product_count = sum(1 for g in gene_rows if g["product"])

    last_covered_bp = skew_rows[-1]["end_bp"] if skew_rows else 0
    trailing_uncovered_bp = max(0, summary.length - last_covered_bp)
    min_cum_row = min(skew_rows, key=lambda r: r["cumulative_gc_skew"])
    max_cum_row = max(skew_rows, key=lambda r: r["cumulative_gc_skew"])

    sorted_kmers = sorted(kmer_rows, key=lambda r: r["frequency"], reverse=True)
    top_kmers = sorted_kmers[:5]
    bottom_kmers = sorted_kmers[-5:]

    generated_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    top_kmer_lines = "\n".join(
        f"| `{row['kmer']}` | {row['count']:,} | {row['frequency']:.6f} | {row['percentage']:.3f}% |"
        for row in top_kmers
    )
    bottom_kmer_lines = "\n".join(
        f"| `{row['kmer']}` | {row['count']:,} | {row['frequency']:.6f} | {row['percentage']:.3f}% |"
        for row in bottom_kmers
    )

    return f"""# Phase 1 Sequence Analysis Report — *E. coli* K-12 MG1655

Generated (UTC): `{generated_utc}`

## 1. Objective

Characterize the complete reference genome sequence and gene-level annotations of *Escherichia coli* str. K-12 substr. MG1655 (`{validation['expected_accession']}`) as the genomic foundation for metabolic model mapping in Phase 2.

## 2. Input Data & Validation

- **Organism:** {validation['organism'] or 'Escherichia coli str. K-12 substr. MG1655'}
- **RefSeq Accession:** `{validation['expected_accession']}` (FASTA ID: `{validation['fasta_id']}`, GenBank ID: `{validation['genbank_id']}`)
- **GenBank Accessions:** `{', '.join(validation['genbank_accessions'])}`
- **Sequence Consistency Check:** FASTA and GenBank sequences are identical (`{validation['length_bp']:,}` bp; `sequences_identical = {validation['sequences_identical']}`)
- **Sequence SHA-256:** `{validation['sequence_sha256']}`
- **FASTA File SHA-256:** `{validation['fasta_file_sha256']}`
- **GenBank File SHA-256:** `{validation['genbank_file_sha256']}`

## 3. Methods & Parameters

- **Parsing:** Both FASTA and GenBank flat-file records were parsed with Biopython (`Bio.SeqIO`).
- **Base Composition & GC Content:** Counted `A`, `T`, `G`, `C`, and any ambiguous IUPAC DNA bases across the full chromosome; GC content was computed as `(G + C) / genome_length`.
- **Sliding-Window GC Skew:** Computed `(G - C) / (G + C)` using fixed-width `window_size = {window_size:,}` bp and `step_size = {step_size:,}` bp (`{len(skew_rows):,}` full windows spanning `1`–`{last_covered_bp:,}` bp; the trailing `{trailing_uncovered_bp:,}` bp shorter than one full window are omitted by fixed-width stepping), along with cumulative GC skew. A 10 kb window with 5 kb step (~0.22% of the 4.64 Mb chromosome) smooths local gene-level compositional noise while preserving chromosome-scale replication asymmetry.
- **k-mer Frequencies:** Computed overlapping forward-strand trinucleotide (`k = {kmer_size}`) frequencies across all `{4 ** kmer_size}` standard `A/C/G/T` words (excluding any window containing ambiguous bases).
- **Gene/CDS Extraction:** Extracted one record per unique genomic locus (`locus_tag`) by combining each `gene` feature with matching child `CDS` and RNA product features (preserving multiple CDS/RNA annotations per locus as `;`-separated values, and retaining any standalone `CDS` records lacking a parent `gene` feature).

## 4. Computed Genome Sequence Results

| Metric | Count | Percentage / Value |
| --- | ---: | ---: |
| Total genome length (bp) | {summary.length:,} | 100.0000% |
| Adenine (`A`) | {counts['A']:,} | {pcts.get('A', 0.0):.4f}% |
| Thymine (`T`) | {counts['T']:,} | {pcts.get('T', 0.0):.4f}% |
| Guanine (`G`) | {counts['G']:,} | {pcts.get('G', 0.0):.4f}% |
| Cytosine (`C`) | {counts['C']:,} | {pcts.get('C', 0.0):.4f}% |
| Ambiguous bases | {summary.ambiguous_count:,} | {summary.ambiguous_percentage:.4f}% |
| **GC content** | {counts['G'] + counts['C']:,} | **{summary.gc_content * 100.0:.4f}%** (fraction `{summary.gc_content:.6f}`) |

### Sliding-Window GC Skew Summary

- **Number of windows:** {len(skew_rows):,} (`window_size = {window_size:,}` bp, `step_size = {step_size:,}` bp)
- **Cumulative GC skew minimum:** `{min_cum_row['cumulative_gc_skew']:.4f}` at midpoint `{min_cum_row['midpoint_bp']:,}` bp (window `{min_cum_row['start_bp']:,}`–`{min_cum_row['end_bp']:,}` bp)
- **Cumulative GC skew maximum:** `{max_cum_row['cumulative_gc_skew']:.4f}` at midpoint `{max_cum_row['midpoint_bp']:,}` bp (window `{max_cum_row['start_bp']:,}`–`{max_cum_row['end_bp']:,}` bp)

In circular bacterial chromosomes, cumulative GC skew extrema typically correspond to the replication origin (`oriC`) and terminus (`ter`) regions due to strand-biased mutational and replicative asymmetry; for *E. coli* K-12 MG1655, `oriC` is located near ~3.92 Mb and `ter` near ~1.59 Mb.

### Trinucleotide (`k = {kmer_size}`) Frequency Highlights

**Most frequent `{kmer_size}`-mers:**

| k-mer | Count | Frequency | Percentage |
| --- | ---: | ---: | ---: |
{top_kmer_lines}

**Least frequent `{kmer_size}`-mers:**

| k-mer | Count | Frequency | Percentage |
| --- | ---: | ---: | ---: |
{bottom_kmer_lines}

## 5. Annotated Gene & CDS Metadata Summary

- **Total extracted unique gene loci (`locus_tag`s):** {total_genes:,}
- **Loci linked to a `CDS` feature (`has_cds = True`):** {cds_count:,} (note: individual loci with multiple annotated CDS isoforms are merged into one locus row)
- **Loci flagged as `pseudo`/`pseudogene`:** {pseudo_count:,} (`{pseudo_cds_count:,}` with a linked `CDS` feature and `{pseudo_non_cds_count:,}` without a `CDS` feature)
- **Loci with a gene symbol (`gene` qualifier):** {symbol_count:,}
- **Loci with a product description:** {product_count:,}
- **Strand distribution:** `+` strand = {plus_count:,}; `-` strand = {minus_count:,}

## 6. Output Files Generated

- `data/processed/mg1655_genes.csv`
- `results/tables/sequence_summary.csv`
- `results/tables/gc_skew.csv`
- `results/tables/kmer_frequencies.csv`
- `results/figures/overview/gc_skew.png`
- `results/figures/overview/kmer_distribution.png`
- `results/reports/stages/stage_01_genome_characterization_report.md`

## 7. Assumptions & Limitations

- All annotations reflect the NCBI RefSeq `{validation['expected_accession']}` flat-file release; newly proposed ORFs or post-release re-annotations are not reflected unless updated from RefSeq.
- Sequence composition, GC skew, and *k*-mer profiles describe genomic organization rather than gene expression levels, enzyme activity, or metabolic flux.
- Functional metabolic roles and gene–protein–reaction (GPR) mappings are performed in Stage 2 (`iML1515`).
"""


def _write_csv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str]) -> None:
    """Write a list of row dictionaries to CSV with UTF-8 encoding."""
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def run_phase1_analysis(
    fasta_path: Path,
    genbank_path: Path,
    processed_dir: Path,
    tables_dir: Path,
    figures_dir: Path,
    reports_dir: Path,
    accession: str = REFSEQ_ACCESSION,
    window_size: int = 10_000,
    step_size: int = 5_000,
    kmer_size: int = 3,
) -> dict[str, Any]:
    """Execute the full Phase 1 sequence analysis pipeline and write all outputs."""
    validation = validate_genome_pair(fasta_path, genbank_path, expected_accession=accession)
    record = load_genome_record(fasta_path, file_format="fasta")
    seq_str = str(record.seq)

    summary = summarize_genome_sequence(fasta_path, file_format="fasta")
    skew_rows = compute_gc_skew_windows(seq_str, window_size=window_size, step_size=step_size)
    kmer_rows = compute_kmer_counts_and_frequencies(seq_str, k=kmer_size)
    gene_rows = extract_annotated_genes(genbank_path)

    processed_dir.mkdir(parents=True, exist_ok=True)
    tables_dir.mkdir(parents=True, exist_ok=True)
    figures_dir.mkdir(parents=True, exist_ok=True)
    reports_dir.mkdir(parents=True, exist_ok=True)

    # 1. Processed gene table
    genes_path = processed_dir / "mg1655_genes.csv"
    _write_csv(
        genes_path,
        gene_rows,
        fieldnames=[
            "locus_tag",
            "old_locus_tag",
            "gene_symbol",
            "feature_types",
            "has_cds",
            "start",
            "end",
            "length_bp",
            "strand",
            "is_pseudo",
            "product",
            "protein_id",
            "db_xref",
        ],
    )

    # 2. Sequence summary table
    pcts = summary.nucleotide_percentages or {}
    summary_rows = [
        {"metric": "accession", "value": validation["expected_accession"], "percentage": ""},
        {"metric": "genome_length_bp", "value": summary.length, "percentage": 100.0},
        {"metric": "count_A", "value": summary.nucleotide_counts["A"], "percentage": round(pcts.get("A", 0.0), 6)},
        {"metric": "count_T", "value": summary.nucleotide_counts["T"], "percentage": round(pcts.get("T", 0.0), 6)},
        {"metric": "count_G", "value": summary.nucleotide_counts["G"], "percentage": round(pcts.get("G", 0.0), 6)},
        {"metric": "count_C", "value": summary.nucleotide_counts["C"], "percentage": round(pcts.get("C", 0.0), 6)},
        {"metric": "count_ambiguous", "value": summary.ambiguous_count, "percentage": round(summary.ambiguous_percentage, 6)},
        {"metric": "gc_content_fraction", "value": round(summary.gc_content, 8), "percentage": round(summary.gc_content * 100.0, 6)},
        {"metric": "sequences_identical_fasta_gbff", "value": validation["sequences_identical"], "percentage": ""},
        {"metric": "total_annotated_gene_entries", "value": len(gene_rows), "percentage": ""},
    ]
    summary_path = tables_dir / "sequence_summary.csv"
    _write_csv(summary_path, summary_rows, fieldnames=["metric", "value", "percentage"])

    # 3. GC skew table & figure
    gc_skew_path = tables_dir / "gc_skew.csv"
    _write_csv(
        gc_skew_path,
        skew_rows,
        fieldnames=[
            "window_index",
            "start_bp",
            "end_bp",
            "midpoint_bp",
            "g_count",
            "c_count",
            "gc_skew",
            "cumulative_gc_skew",
        ],
    )
    gc_skew_fig = plot_gc_skew(
        positions=[r["midpoint_bp"] for r in skew_rows],
        skew_values=[r["gc_skew"] for r in skew_rows],
        cumulative_skew=[r["cumulative_gc_skew"] for r in skew_rows],
        output_path=figures_dir / "gc_skew.png",
    )

    # 4. k-mer table & figure
    kmer_path = tables_dir / "kmer_frequencies.csv"
    _write_csv(kmer_path, kmer_rows, fieldnames=["kmer", "count", "frequency", "percentage"])
    kmer_fig = plot_kmer_distribution(
        kmer_frequencies={str(r["kmer"]): float(r["frequency"]) for r in kmer_rows},
        output_path=figures_dir / "kmer_distribution.png",
        title=f"{kmer_size}-mer Frequency Distribution ({accession})",
    )

    # 5. Markdown report
    report_path = reports_dir / "stage_01_genome_characterization_report.md"
    report_text = _build_phase1_report(
        validation=validation,
        summary=summary,
        skew_rows=skew_rows,
        kmer_rows=kmer_rows,
        gene_rows=gene_rows,
        window_size=window_size,
        step_size=step_size,
        kmer_size=kmer_size,
    )
    report_path.write_text(report_text, encoding="utf-8")

    return {
        "validation": validation,
        "genome_length_bp": summary.length,
        "gc_content_percent": round(summary.gc_content * 100.0, 4),
        "annotated_gene_entries": len(gene_rows),
        "outputs": {
            "genes_csv": str(genes_path),
            "sequence_summary_csv": str(summary_path),
            "gc_skew_csv": str(gc_skew_path),
            "kmer_frequencies_csv": str(kmer_path),
            "gc_skew_png": str(gc_skew_fig),
            "kmer_distribution_png": str(kmer_fig),
            "report_md": str(report_path),
        },
    }


def main(argv: list[str] | None = None) -> int:
    """Entrypoint for Phase 1 sequence analysis."""
    args = build_parser().parse_args(argv)
    result = run_phase1_analysis(
        fasta_path=args.fasta,
        genbank_path=args.genbank,
        processed_dir=args.processed_dir,
        tables_dir=args.tables_dir,
        figures_dir=args.figures_dir,
        reports_dir=args.reports_dir,
        accession=args.accession,
        window_size=args.window_size,
        step_size=args.step_size,
        kmer_size=args.kmer_size,
    )
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
