"""CLI entrypoint to run Phase 1 sequence analysis on E. coli K-12 MG1655.

Run from the repository root:
    python scripts/run_sequence_analysis.py
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

_SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if _SRC_DIR.is_dir() and str(_SRC_DIR) not in sys.path:
    sys.path.insert(0, str(_SRC_DIR))

from ecoli_project.config import REFSEQ_ACCESSION, get_project_paths


def build_parser() -> argparse.ArgumentParser:
    """Create the CLI argument parser."""
    paths = get_project_paths()
    parser = argparse.ArgumentParser(
        description=f"Run Phase 1 sequence analysis for {REFSEQ_ACCESSION}."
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
        "--output-dir",
        type=Path,
        default=paths.results_tables,
        help="Directory for generated sequence analysis tables.",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    """Entrypoint for Phase 1 sequence analysis."""
    args = build_parser().parse_args(argv)
    if not args.fasta.is_file():
        raise FileNotFoundError(
            f"Reference FASTA file not found: {args.fasta}. "
            "Retrieve Phase 1 reference data before running sequence analysis."
        )
    raise NotImplementedError("Phase 1 sequence analysis workflow is pending Phase 1 implementation.")


if __name__ == "__main__":
    raise SystemExit(main())
