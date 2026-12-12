"""CLI entrypoint to download Rousset et al. (2021) Supplementary Tables 1-11.

Downloads the unmodified official Springer Nature Excel workbook into
``data/raw/41564_2020_839_MOESM4_ESM.xlsx``, computes its SHA-256 checksum,
and verifies that Supplementary Tables S3 and S4 are readable.

Run from the repository root:
    python3 scripts/download_rousset_data.py
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import shutil
import sys
import urllib.request

_SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if _SRC_DIR.is_dir() and str(_SRC_DIR) not in sys.path:
    sys.path.insert(0, str(_SRC_DIR))

from ecoli_project.benchmarking.rousset_data import inspect_rousset_workbook
from ecoli_project.config import (
    ROUSSET_ESM4_FILENAME,
    ROUSSET_ESM4_URL,
    ROUSSET_PAPER_DOI,
    ROUSSET_PAPER_PMID,
    get_project_paths,
)
from ecoli_project.genome.sequence_analysis import file_sha256


def build_parser() -> argparse.ArgumentParser:
    """Create the CLI argument parser."""
    paths = get_project_paths()
    parser = argparse.ArgumentParser(
        description="Download Rousset et al. (2021) Supplementary Tables 1-11 into data/raw/."
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=paths.data_raw,
        help="Destination directory for raw supplementary files (default: data/raw).",
    )
    parser.add_argument(
        "--url",
        default=ROUSSET_ESM4_URL,
        help="Official publisher URL for Supplementary Tables 1-11 (.xlsx).",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Re-download file even if it already exists locally.",
    )
    return parser


def download_and_verify_rousset_workbook(
    output_dir: Path,
    url: str = ROUSSET_ESM4_URL,
    overwrite: bool = False,
) -> dict[str, object]:
    """Download ``41564_2020_839_MOESM4_ESM.xlsx`` atomically and verify its sheets."""
    dest_path = output_dir / ROUSSET_ESM4_FILENAME
    dest_path.parent.mkdir(parents=True, exist_ok=True)

    if overwrite or not dest_path.is_file() or dest_path.stat().st_size == 0:
        tmp_path = dest_path.with_suffix(dest_path.suffix + ".tmp")
        req = urllib.request.Request(
            url,
            headers={"User-Agent": "ecoli-genome-to-phenotype/0.1.0"},
        )
        with urllib.request.urlopen(req, timeout=120) as resp, tmp_path.open("wb") as out:
            shutil.copyfileobj(resp, out)
        if not tmp_path.is_file() or tmp_path.stat().st_size == 0:
            tmp_path.unlink(missing_ok=True)
            raise RuntimeError(f"Downloaded empty file from {url}")
        tmp_path.replace(dest_path)

    inspection = inspect_rousset_workbook(dest_path)
    return {
        "doi": ROUSSET_PAPER_DOI,
        "pmid": ROUSSET_PAPER_PMID,
        "source_url": url,
        "filename": ROUSSET_ESM4_FILENAME,
        "local_path": str(dest_path),
        "file_bytes": dest_path.stat().st_size,
        "sha256": file_sha256(dest_path),
        "retrieved_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "inspection": inspection,
    }


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint."""
    args = build_parser().parse_args(argv)
    result = download_and_verify_rousset_workbook(
        output_dir=args.output_dir,
        url=args.url,
        overwrite=args.overwrite,
    )
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
