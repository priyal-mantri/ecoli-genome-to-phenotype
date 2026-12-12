"""CLI entrypoint to map iML1515 genes to Stage 1 NC_000913.3 annotations (Stage 2).

Run from the repository root:
    python3 scripts/map_model_genes.py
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
    build_genome_model_mapping_table,
    load_metabolic_model,
)
from ecoli_project.visualization.plots import plot_genome_model_coverage


def build_parser() -> argparse.ArgumentParser:
    """Create the CLI argument parser."""
    paths = get_project_paths()
    parser = argparse.ArgumentParser(
        description=f"Map {MODEL_ID} gene IDs to Stage 1 reference genome annotations."
    )
    parser.add_argument(
        "--model",
        type=Path,
        default=paths.data_raw / f"{MODEL_ID}.xml",
        help="Path to iML1515 SBML model file.",
    )
    parser.add_argument(
        "--genome-genes",
        type=Path,
        default=paths.data_processed / "mg1655_genes.csv",
        help="Path to Stage 1 mg1655_genes.csv.",
    )
    parser.add_argument(
        "--processed-dir",
        type=Path,
        default=paths.data_processed,
        help="Directory for gene_model_mapping.csv.",
    )
    parser.add_argument(
        "--tables-dir",
        type=Path,
        default=paths.results_tables,
        help="Directory for mapping summary CSV.",
    )
    parser.add_argument(
        "--figures-dir",
        type=Path,
        default=paths.results_figures / "metabolism",
        help="Directory for coverage figure.",
    )
    return parser


def run_gene_mapping(
    model: Any,
    genome_genes_csv: Path,
    processed_dir: Path,
    tables_dir: Path,
    figures_dir: Path,
) -> dict[str, Any]:
    """Run Task 5 genome-to-model mapping and write CSVs + coverage figure."""
    mapping_rows, stats = build_genome_model_mapping_table(genome_genes_csv, model)
    mapping_csv = write_csv_rows(processed_dir / "gene_model_mapping.csv", mapping_rows)

    summary_rows = [
        {"metric": "total_reference_loci", "value": stats["total_reference_loci"], "denominator": "All unique locus_tag entries in NC_000913.3"},
        {"metric": "total_reference_cds_loci", "value": stats["total_reference_cds_loci"], "denominator": "Reference loci with has_cds=True"},
        {"metric": "total_model_genes", "value": stats["total_model_genes"], "denominator": "All gene entries in iML1515"},
        {"metric": "matched_genes", "value": stats["matched_genes"], "denominator": "Exact locus_tag matches (non-ambiguous)"},
        {"metric": "unmatched_model_genes", "value": stats["unmatched_model_genes"], "denominator": "iML1515 genes absent from NC_000913.3 locus_tag"},
        {"metric": "reference_genes_absent_from_model", "value": stats["reference_genes_absent_from_model"], "denominator": "NC_000913.3 loci absent from iML1515"},
        {"metric": "ambiguous_or_duplicate_mappings", "value": stats["ambiguous_or_duplicate_mappings"], "denominator": "Duplicate identifiers in genome or model"},
        {"metric": "model_gene_mapping_pct", "value": round(stats["model_gene_mapping_pct"], 4), "denominator": f"matched_genes / total_model_genes ({stats['total_model_genes']})"},
        {"metric": "reference_genome_coverage_pct", "value": round(stats["reference_genome_coverage_pct"], 4), "denominator": f"matched_genes / total_reference_loci ({stats['total_reference_loci']})"},
        {"metric": "reference_cds_coverage_pct", "value": round(stats["reference_cds_coverage_pct"], 4), "denominator": f"matched_cds_loci / total_reference_cds_loci ({stats['total_reference_cds_loci']})"},
    ]
    summary_csv = write_csv_rows(tables_dir / "gene_mapping_summary.csv", summary_rows)
    coverage_png = plot_genome_model_coverage(stats, figures_dir / "genome_model_coverage.png")

    return {
        "stats": stats,
        "outputs": {
            "gene_model_mapping_csv": str(mapping_csv),
            "gene_mapping_summary_csv": str(summary_csv),
            "genome_model_coverage_png": str(coverage_png),
        },
    }


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint."""
    args = build_parser().parse_args(argv)
    model = load_metabolic_model(args.model)
    result = run_gene_mapping(
        model=model,
        genome_genes_csv=args.genome_genes,
        processed_dir=args.processed_dir,
        tables_dir=args.tables_dir,
        figures_dir=args.figures_dir,
    )
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
