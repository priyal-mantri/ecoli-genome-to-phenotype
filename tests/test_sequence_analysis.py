"""Initial tests for package configuration and Phase 1 sequence analysis module."""

from pathlib import Path

import pytest

import ecoli_project
from ecoli_project.config import GENBANK_ACCESSION, REFSEQ_ACCESSION, get_project_paths
from ecoli_project.genome.sequence_analysis import (
    compute_gc_skew,
    compute_kmer_frequencies,
    extract_annotated_genes,
    load_genome_record,
    summarize_genome_sequence,
)


def test_package_imports_and_reference_constants() -> None:
    assert ecoli_project.__version__ == "0.1.0"
    assert REFSEQ_ACCESSION == "NC_000913.3"
    assert GENBANK_ACCESSION == "U00096.3"


def test_project_paths_resolve_without_hardcoded_root() -> None:
    paths = get_project_paths()
    assert paths.root.is_dir()
    assert paths.data_raw == paths.root / "data" / "raw"
    assert paths.results_tables == paths.root / "results" / "tables"


def test_missing_genome_files_raise_file_not_found(tmp_path: Path) -> None:
    missing_fasta = tmp_path / "missing.fasta"
    missing_gb = tmp_path / "missing.gbff"

    with pytest.raises(FileNotFoundError):
        load_genome_record(missing_fasta, file_format="fasta")

    with pytest.raises(FileNotFoundError):
        summarize_genome_sequence(missing_fasta, file_format="fasta")

    with pytest.raises(FileNotFoundError):
        extract_annotated_genes(missing_gb)


def test_invalid_sequence_parameters_raise_value_error(tmp_path: Path) -> None:
    # Small synthetic placeholder file for input validation testing only
    synthetic_fasta = tmp_path / "synthetic_seq.fasta"
    synthetic_fasta.write_text(">synthetic_test_record\nATGCATGC\n", encoding="utf-8")

    with pytest.raises(ValueError):
        load_genome_record(synthetic_fasta, file_format="fastq")

    with pytest.raises(ValueError):
        compute_gc_skew("ATGCATGC", window_size=0, step_size=10)

    with pytest.raises(ValueError):
        compute_kmer_frequencies("ATGCATGC", k=0)
