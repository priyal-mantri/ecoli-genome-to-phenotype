"""CLI entrypoint to retrieve the E. coli K-12 MG1655 reference genome (Phase 1).

Uses NCBI Entrez E-utilities via Biopython to download the RefSeq FASTA and
complete GenBank flat-file annotation (``gbwithparts``), then validates that
both files are non-empty, match the expected accession, and contain identical
nucleotide sequences.

Run from the repository root:
    python3 scripts/download_reference_genome.py
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import shutil
import sys

_SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if _SRC_DIR.is_dir() and str(_SRC_DIR) not in sys.path:
    sys.path.insert(0, str(_SRC_DIR))

from ecoli_project.config import REFSEQ_ACCESSION, get_project_paths
from ecoli_project.genome.sequence_analysis import validate_genome_pair


def build_parser() -> argparse.ArgumentParser:
    """Create the CLI argument parser."""
    paths = get_project_paths()
    parser = argparse.ArgumentParser(
        description=(
            f"Download E. coli K-12 MG1655 reference genome ({REFSEQ_ACCESSION}) "
            "FASTA and GenBank flat-file annotation from NCBI Entrez into data/raw/."
        )
    )
    parser.add_argument(
        "--accession",
        default=REFSEQ_ACCESSION,
        help=f"NCBI RefSeq nucleotide accession (default: {REFSEQ_ACCESSION}).",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=paths.data_raw,
        help="Destination directory for raw FASTA and GenBank files.",
    )
    parser.add_argument(
        "--email",
        default=os.environ.get("NCBI_EMAIL", "ecoli-genome-to-phenotype@users.noreply.github.com"),
        help="Contact email passed to NCBI Entrez E-utilities (or set NCBI_EMAIL).",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Re-download files even if they already exist locally.",
    )
    return parser


def _fetch_entrez_to_file(
    accession: str,
    rettype: str,
    dest_path: Path,
    email: str,
    api_key: str | None = None,
) -> None:
    """Fetch a single NCBI nuccore record via Bio.Entrez and write to ``dest_path``."""
    from Bio import Entrez

    Entrez.email = email
    if api_key:
        Entrez.api_key = api_key

    dest_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = dest_path.with_suffix(dest_path.suffix + ".tmp")

    with Entrez.efetch(
        db="nuccore",
        id=accession,
        rettype=rettype,
        retmode="text",
    ) as handle, tmp_path.open("w", encoding="utf-8") as out_handle:
        shutil.copyfileobj(handle, out_handle)

    if not tmp_path.is_file() or tmp_path.stat().st_size == 0:
        tmp_path.unlink(missing_ok=True)
        raise RuntimeError(f"NCBI Entrez returned an empty file for {accession} ({rettype}).")

    tmp_path.replace(dest_path)


def download_and_validate_reference_genome(
    accession: str,
    output_dir: Path,
    email: str,
    overwrite: bool = False,
) -> dict[str, object]:
    """Download FASTA and complete GenBank flat file for ``accession`` and validate them."""
    fasta_path = output_dir / f"{accession}.fasta"
    gbff_path = output_dir / f"{accession}.gbff"
    api_key = os.environ.get("NCBI_API_KEY")

    if overwrite or not fasta_path.is_file() or fasta_path.stat().st_size == 0:
        _fetch_entrez_to_file(accession, rettype="fasta", dest_path=fasta_path, email=email, api_key=api_key)

    if overwrite or not gbff_path.is_file() or gbff_path.stat().st_size == 0:
        _fetch_entrez_to_file(
            accession, rettype="gbwithparts", dest_path=gbff_path, email=email, api_key=api_key
        )

    validation = validate_genome_pair(fasta_path, gbff_path, expected_accession=accession)
    validation["retrieved_utc"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    validation["fasta_path"] = str(fasta_path)
    validation["genbank_path"] = str(gbff_path)
    validation["fasta_bytes"] = fasta_path.stat().st_size
    validation["genbank_bytes"] = gbff_path.stat().st_size
    return validation


def main(argv: list[str] | None = None) -> int:
    """Entrypoint for Phase 1 reference genome retrieval."""
    args = build_parser().parse_args(argv)
    summary = download_and_validate_reference_genome(
        accession=args.accession,
        output_dir=args.output_dir,
        email=args.email,
        overwrite=args.overwrite,
    )
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
