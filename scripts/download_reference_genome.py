"""CLI entrypoint to retrieve the E. coli K-12 MG1655 reference genome (Phase 1).

Run from the repository root:
    python scripts/download_reference_genome.py
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

_SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if _SRC_DIR.is_dir() and str(_SRC_DIR) not in sys.path:
    sys.path.insert(0, str(_SRC_DIR))

from ecoli_project.config import GENBANK_ACCESSION, REFSEQ_ACCESSION, get_project_paths


def build_parser() -> argparse.ArgumentParser:
    """Create the CLI argument parser."""
    paths = get_project_paths()
    parser = argparse.ArgumentParser(
        description=(
            f"Download E. coli K-12 MG1655 reference genome ({REFSEQ_ACCESSION} / "
            f"{GENBANK_ACCESSION}) into data/raw/."
        )
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=paths.data_raw,
        help="Destination directory for raw FASTA and GenBank files.",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    """Entrypoint for Phase 1 reference genome retrieval."""
    args = build_parser().parse_args(argv)
    raise NotImplementedError(
        f"Phase 1 genome retrieval into '{args.output_dir}' is pending Phase 1 implementation."
    )


if __name__ == "__main__":
    raise SystemExit(main())
