"""Project path and configuration utilities.

Separates repository directory configuration from scientific implementation
so scripts and notebooks can run portably from the repository root.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

# Reference identifiers for E. coli K-12 MG1655 (Phase 1)
REFERENCE_STRAIN = "Escherichia coli str. K-12 substr. MG1655"
REFSEQ_ACCESSION = "NC_000913.3"
GENBANK_ACCESSION = "U00096.3"

# Metabolic model identifier and authoritative BiGG Models distribution (Phase 2)
MODEL_ID = "iML1515"
BIGG_IML1515_SBML_URL = "https://bigg.ucsd.edu/static/models/iML1515.xml"
BIGG_IML1515_JSON_URL = "https://bigg.ucsd.edu/static/models/iML1515.json"
BIGG_IML1515_API_URL = "https://bigg.ucsd.edu/api/v2/models/iML1515"

# Experimental CRISPRi dataset (Rousset et al., Nature Microbiology 2021)
ROUSSET_PAPER_DOI = "10.1038/s41564-020-00839-y"
ROUSSET_PAPER_PMID = "33462433"
ROUSSET_ESM4_URL = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1038%2Fs41564-020-00839-y/MediaObjects/41564_2020_839_MOESM4_ESM.xlsx"
)
ROUSSET_ESM4_FILENAME = "41564_2020_839_MOESM4_ESM.xlsx"
ROUSSET_SCORE_ESSENTIAL_THRESHOLD = -3.0
ROUSSET_SCORE_NEUTRAL_THRESHOLD = -1.0


@dataclass(frozen=True)
class ProjectPaths:
    """Resolved directory layout for the repository."""

    root: Path
    data_raw: Path
    data_processed: Path
    data_external: Path
    results_figures: Path
    results_tables: Path
    results_reports: Path
    docs: Path


def get_project_paths(root: Path | str | None = None) -> ProjectPaths:
    """Return resolved project paths without hardcoding machine-specific locations.

    Parameters
    ----------
    root:
        Optional repository root directory. Defaults to two levels above this
        module (``src/ecoli_project/config.py`` -> repository root), or the
        current working directory if that layout is not found.
    """
    if root is None:
        candidate = Path(__file__).resolve().parents[2]
        repo_root = candidate if (candidate / "pyproject.toml").exists() else Path.cwd().resolve()
    else:
        repo_root = Path(root).expanduser().resolve()

    return ProjectPaths(
        root=repo_root,
        data_raw=repo_root / "data" / "raw",
        data_processed=repo_root / "data" / "processed",
        data_external=repo_root / "data" / "external",
        results_figures=repo_root / "results" / "figures",
        results_tables=repo_root / "results" / "tables",
        results_reports=repo_root / "results" / "reports",
        docs=repo_root / "docs",
    )
