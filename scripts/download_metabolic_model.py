"""CLI entrypoint to acquire and verify the iML1515 genome-scale metabolic model (Stage 2).

Downloads the authoritative SBML distribution of ``iML1515`` (and the companion
BiGG JSON file strictly for curated subsystem annotations absent from the SBML
export) from BiGG Models, verifies model identity and *E. coli* K-12 MG1655
provenance, and records SHA-256 checksums without modifying the downloaded files.

Run from the repository root:
    python3 scripts/download_metabolic_model.py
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

from ecoli_project.config import (
    BIGG_IML1515_API_URL,
    BIGG_IML1515_JSON_URL,
    BIGG_IML1515_SBML_URL,
    MODEL_ID,
    REFSEQ_ACCESSION,
    get_project_paths,
)
from ecoli_project.genome.sequence_analysis import file_sha256


def build_parser() -> argparse.ArgumentParser:
    """Create the CLI argument parser."""
    paths = get_project_paths()
    parser = argparse.ArgumentParser(
        description=(
            f"Download and verify the {MODEL_ID} SBML model (and companion JSON subsystem "
            "metadata) from BiGG Models into data/raw/."
        )
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=paths.data_raw,
        help="Destination directory for raw model files (default: data/raw).",
    )
    parser.add_argument(
        "--sbml-url",
        default=BIGG_IML1515_SBML_URL,
        help=f"Source SBML URL (default: {BIGG_IML1515_SBML_URL}).",
    )
    parser.add_argument(
        "--json-url",
        default=BIGG_IML1515_JSON_URL,
        help=f"Companion BiGG JSON URL for subsystem annotations (default: {BIGG_IML1515_JSON_URL}).",
    )
    parser.add_argument(
        "--api-url",
        default=BIGG_IML1515_API_URL,
        help=f"BiGG API metadata URL (default: {BIGG_IML1515_API_URL}).",
    )
    parser.add_argument(
        "--skip-json",
        action="store_true",
        help="Only download the primary SBML (.xml) file.",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Re-download model files even if they already exist locally.",
    )
    return parser


def _download_url_to_file(url: str, dest_path: Path) -> None:
    """Download ``url`` atomically into ``dest_path``."""
    dest_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = dest_path.with_suffix(dest_path.suffix + ".tmp")
    request = urllib.request.Request(
        url,
        headers={"User-Agent": "ecoli-genome-to-phenotype/0.1.0"},
    )
    with urllib.request.urlopen(request, timeout=120) as response, tmp_path.open("wb") as out:
        shutil.copyfileobj(response, out)

    if not tmp_path.is_file() or tmp_path.stat().st_size == 0:
        tmp_path.unlink(missing_ok=True)
        raise RuntimeError(f"Downloaded empty file from {url}")
    tmp_path.replace(dest_path)


def _fetch_json(url: str) -> dict[str, object]:
    """Fetch JSON metadata from ``url``."""
    request = urllib.request.Request(
        url,
        headers={"User-Agent": "ecoli-genome-to-phenotype/0.1.0"},
    )
    with urllib.request.urlopen(request, timeout=60) as response:
        return json.loads(response.read().decode("utf-8"))


def download_and_verify_iml1515(
    output_dir: Path,
    sbml_url: str = BIGG_IML1515_SBML_URL,
    json_url: str = BIGG_IML1515_JSON_URL,
    api_url: str = BIGG_IML1515_API_URL,
    include_json: bool = True,
    overwrite: bool = False,
) -> dict[str, object]:
    """Acquire ``iML1515.xml``, verify identity via COBRApy & BiGG API, and return provenance."""
    import cobra

    dest_path = output_dir / f"{MODEL_ID}.xml"
    if overwrite or not dest_path.is_file() or dest_path.stat().st_size == 0:
        _download_url_to_file(sbml_url, dest_path)

    json_path = output_dir / f"{MODEL_ID}.json"
    if include_json and (overwrite or not json_path.is_file() or json_path.stat().st_size == 0):
        _download_url_to_file(json_url, json_path)

    metadata = _fetch_json(api_url)
    model = cobra.io.read_sbml_model(str(dest_path))

    if model.id != MODEL_ID:
        raise ValueError(f"Loaded model ID mismatch: expected '{MODEL_ID}', got '{model.id}'.")

    api_genome = str(metadata.get("genome_name", ""))
    api_organism = str(metadata.get("organism", ""))
    if api_genome and REFSEQ_ACCESSION not in api_genome:
        raise ValueError(
            f"BiGG API genome_name mismatch: expected '{REFSEQ_ACCESSION}', got '{api_genome}'."
        )

    json_info: dict[str, object] | None = None
    if include_json and json_path.is_file():
        json_data = json.loads(json_path.read_text(encoding="utf-8"))
        json_rxn_ids = {r["id"] for r in json_data.get("reactions", [])}
        sbml_rxn_ids = {r.id for r in model.reactions}
        json_info = {
            "source_json_url": json_url,
            "local_path": str(json_path),
            "file_bytes": json_path.stat().st_size,
            "sha256": file_sha256(json_path),
            "reaction_ids_match_sbml": json_rxn_ids == sbml_rxn_ids,
        }

    return {
        "model_id": model.id,
        "model_name": model.name or "",
        "source_sbml_url": sbml_url,
        "source_api_url": api_url,
        "original_filename": Path(sbml_url).name,
        "file_format": "SBML (XML)",
        "local_path": str(dest_path),
        "file_bytes": dest_path.stat().st_size,
        "sha256": file_sha256(dest_path),
        "retrieved_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "bigg_organism": api_organism,
        "bigg_genome_ref": str(metadata.get("genome_ref_string", "")),
        "bigg_reference_type": str(metadata.get("reference_type", "")),
        "bigg_reference_id": str(metadata.get("reference_id", "")),
        "bigg_last_updated": str(metadata.get("last_updated", "")),
        "bigg_published_filename": str(metadata.get("published_filename", "")),
        "loaded_counts": {
            "genes": len(model.genes),
            "reactions": len(model.reactions),
            "metabolites": len(model.metabolites),
            "compartments": len(model.compartments),
        },
        "api_counts": {
            "genes": metadata.get("gene_count"),
            "reactions": metadata.get("reaction_count"),
            "metabolites": metadata.get("metabolite_count"),
        },
        "companion_json": json_info,
    }


def main(argv: list[str] | None = None) -> int:
    """Entrypoint for Phase 2 iML1515 model acquisition."""
    args = build_parser().parse_args(argv)
    provenance = download_and_verify_iml1515(
        output_dir=args.output_dir,
        sbml_url=args.sbml_url,
        json_url=args.json_url,
        api_url=args.api_url,
        include_json=not args.skip_json,
        overwrite=args.overwrite,
    )
    print(json.dumps(provenance, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
