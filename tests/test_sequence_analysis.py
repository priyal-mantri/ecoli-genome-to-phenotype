"""Unit tests for package configuration and Phase 1 sequence analysis.

All biological/sequence tests in this file use small synthetic sequences and
synthetic GenBank fixtures, strictly separated from the NC_000913.3 analysis.
"""

from __future__ import annotations

from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
import pytest

import ecoli_project
from ecoli_project.config import GENBANK_ACCESSION, REFSEQ_ACCESSION, get_project_paths
from ecoli_project.genome.sequence_analysis import (
    compute_gc_content,
    compute_gc_skew,
    compute_gc_skew_windows,
    compute_kmer_counts_and_frequencies,
    compute_kmer_frequencies,
    extract_annotated_genes,
    load_genome_record,
    summarize_genome_sequence,
    validate_genome_pair,
)
from ecoli_project.visualization.plots import plot_gc_skew, plot_kmer_distribution


def _write_synthetic_genbank(
    path: Path,
    sequence: str = "ATGGCTAGCAAAGGGTTTCCCAAATAGATGGCCCTTTAAA",
    accession: str = "SYNTH_001.1",
) -> Path:
    """Create a small synthetic GenBank record for unit testing only."""
    record = SeqRecord(
        Seq(sequence),
        id=accession,
        name="SYNTH_001",
        description="Synthetic bacterial test contig (not real biological data)",
        annotations={
            "molecule_type": "DNA",
            "accessions": [accession.split(".")[0]],
            "sequence_version": 1,
            "organism": "Synthetic test organism",
        },
    )

    gene1 = SeqFeature(
        FeatureLocation(0, 15, strand=1),
        type="gene",
        qualifiers={"locus_tag": ["s0001"], "gene": ["synA"]},
    )
    cds1 = SeqFeature(
        FeatureLocation(0, 15, strand=1),
        type="CDS",
        qualifiers={
            "locus_tag": ["s0001"],
            "gene": ["synA"],
            "product": ["synthetic enzyme A"],
            "protein_id": ["SYN_PROT_1"],
        },
    )
    gene2 = SeqFeature(
        FeatureLocation(18, 30, strand=-1),
        type="gene",
        qualifiers={"locus_tag": ["s0002"], "pseudo": [""]},
    )
    ncrna2 = SeqFeature(
        FeatureLocation(18, 30, strand=-1),
        type="ncRNA",
        qualifiers={"locus_tag": ["s0002"], "product": ["synthetic pseudogenic RNA"]},
    )
    standalone_cds = SeqFeature(
        FeatureLocation(30, 39, strand=1),
        type="CDS",
        qualifiers={
            "locus_tag": ["s0003"],
            "product": ["standalone synthetic CDS"],
            "protein_id": ["SYN_PROT_3"],
        },
    )
    record.features = [gene1, cds1, gene2, ncrna2, standalone_cds]
    SeqIO.write(record, str(path), "genbank")
    return path


def test_package_imports_and_reference_constants() -> None:
    assert ecoli_project.__version__ == "0.1.0"
    assert REFSEQ_ACCESSION == "NC_000913.3"
    assert GENBANK_ACCESSION == "U00096.3"


def test_project_paths_resolve_without_hardcoded_root() -> None:
    paths = get_project_paths()
    assert paths.root.is_dir()
    assert paths.data_raw == paths.root / "data" / "raw"
    assert paths.results_tables == paths.root / "results" / "tables"


def test_fasta_loading_and_nucleotide_summary(tmp_path: Path) -> None:
    # Synthetic DNA: 4 A, 2 T, 2 G, 2 C, 2 N -> length 12, GC = 4/12
    synthetic_fasta = tmp_path / "synthetic.fasta"
    synthetic_fasta.write_text(">SYNTH_001.1 synthetic sequence\naaaattggccnn\n", encoding="utf-8")

    record = load_genome_record(synthetic_fasta, file_format="fasta")
    assert record.id == "SYNTH_001.1"
    assert len(record.seq) == 12

    summary = summarize_genome_sequence(synthetic_fasta, file_format="fasta")
    assert summary.length == 12
    assert summary.nucleotide_counts == {"A": 4, "T": 2, "G": 2, "C": 2}
    assert summary.ambiguous_count == 2
    assert summary.ambiguous_breakdown == {"N": 2}
    assert summary.nucleotide_percentages is not None
    assert summary.nucleotide_percentages["A"] == pytest.approx(4 / 12 * 100.0)
    assert summary.ambiguous_percentage == pytest.approx(2 / 12 * 100.0)
    assert summary.gc_content == pytest.approx(4 / 12)


def test_genbank_loading_and_pair_validation(tmp_path: Path) -> None:
    seq = "ATGGCTAGCAAAGGGTTTCCCAAATAGATGGCCCTTTAAA"
    fasta_path = tmp_path / "synthetic.fasta"
    fasta_path.write_text(f">SYNTH_001.1 synthetic record\n{seq}\n", encoding="utf-8")
    gb_path = _write_synthetic_genbank(tmp_path / "synthetic.gbff", sequence=seq, accession="SYNTH_001.1")

    gb_record = load_genome_record(gb_path, file_format="genbank")
    assert gb_record.id == "SYNTH_001.1"
    assert str(gb_record.seq) == seq

    validation = validate_genome_pair(fasta_path, gb_path, expected_accession="SYNTH_001.1")
    assert validation["sequences_identical"] is True
    assert validation["length_bp"] == len(seq)
    assert validation["feature_count"] == 5


def test_gc_content_computation() -> None:
    assert compute_gc_content("ATGC") == pytest.approx(0.5)
    assert compute_gc_content("ggcc") == pytest.approx(1.0)
    assert compute_gc_content("AATT") == pytest.approx(0.0)
    assert compute_gc_content("GGCCNNNN") == pytest.approx(0.5)


def test_gc_skew_computation() -> None:
    # Window 1: GGGG -> (4 - 0) / 4 = 1.0
    # Window 2: CCCC -> (0 - 4) / 4 = -1.0
    # Window 3: AATT -> G+C = 0 -> skew = 0.0
    seq = "GGGGCCCCAATT"
    skew_points = compute_gc_skew(seq, window_size=4, step_size=4)
    assert skew_points == [(2, 1.0), (6, -1.0), (10, 0.0)]

    windows = compute_gc_skew_windows(seq, window_size=4, step_size=4)
    assert [w["cumulative_gc_skew"] for w in windows] == [1.0, 0.0, 0.0]

    # Sequence shorter than window_size falls back to a single window
    short_points = compute_gc_skew("GGGC", window_size=100, step_size=50)
    assert short_points == [(2, pytest.approx(0.5))]


def test_kmer_frequencies_computation() -> None:
    # Sequence "AAATTT" has k=3 windows: AAA, AAT, ATT, TTT (4 total)
    freqs = compute_kmer_frequencies("AAATTT", k=3)
    assert len(freqs) == 64
    assert sum(freqs.values()) == pytest.approx(1.0)
    assert freqs["AAA"] == pytest.approx(0.25)
    assert freqs["AAT"] == pytest.approx(0.25)
    assert freqs["ATT"] == pytest.approx(0.25)
    assert freqs["TTT"] == pytest.approx(0.25)
    assert freqs["GGG"] == pytest.approx(0.0)

    # Ambiguous bases are skipped when counting valid A/T/G/C k-mers
    rows = compute_kmer_counts_and_frequencies("AAANTTT", k=3)
    counts_by_kmer = {r["kmer"]: r["count"] for r in rows}
    assert counts_by_kmer["AAA"] == 1
    assert counts_by_kmer["TTT"] == 1
    assert sum(counts_by_kmer.values()) == 2


def test_gene_annotation_extraction(tmp_path: Path) -> None:
    gb_path = _write_synthetic_genbank(tmp_path / "synthetic_genes.gbff")
    genes = extract_annotated_genes(gb_path)

    assert len(genes) == 3
    assert [g["locus_tag"] for g in genes] == ["s0001", "s0002", "s0003"]

    first = genes[0]
    assert first["gene_symbol"] == "synA"
    assert first["has_cds"] is True
    assert first["start"] == 1
    assert first["end"] == 15
    assert first["length_bp"] == 15
    assert first["strand"] == "+"
    assert first["is_pseudo"] is False
    assert first["product"] == "synthetic enzyme A"
    assert first["protein_id"] == "SYN_PROT_1"

    second = genes[1]
    assert second["has_cds"] is False
    assert second["strand"] == "-"
    assert second["is_pseudo"] is True
    assert second["product"] == "synthetic pseudogenic RNA"

    third = genes[2]
    assert third["feature_types"] == "CDS"
    assert third["product"] == "standalone synthetic CDS"


def test_gene_extraction_merges_multiple_cds_isoforms_per_locus(tmp_path: Path) -> None:
    record = SeqRecord(
        Seq("ATGGCTAGCAAAGGGTTTCCCAAATAGATGGCCCTTTAAA"),
        id="SYNTH_ISO.1",
        name="SYNTH_ISO",
        annotations={"molecule_type": "DNA"},
    )
    record.features = [
        SeqFeature(
            FeatureLocation(0, 27, strand=1),
            type="gene",
            qualifiers={"locus_tag": ["s0010"], "gene": ["isoA"]},
        ),
        SeqFeature(
            FeatureLocation(0, 27, strand=1),
            type="CDS",
            qualifiers={
                "locus_tag": ["s0010"],
                "product": ["isoform long"],
                "protein_id": ["SYN_P1"],
            },
        ),
        SeqFeature(
            FeatureLocation(9, 27, strand=1),
            type="CDS",
            qualifiers={
                "locus_tag": ["s0010"],
                "product": ["isoform short"],
                "protein_id": ["SYN_P2"],
            },
        ),
    ]
    gb_path = tmp_path / "synthetic_isoforms.gbff"
    SeqIO.write(record, str(gb_path), "genbank")

    genes = extract_annotated_genes(gb_path)
    assert len(genes) == 1
    assert genes[0]["locus_tag"] == "s0010"
    assert genes[0]["has_cds"] is True
    assert genes[0]["product"] == "isoform long; isoform short"
    assert genes[0]["protein_id"] == "SYN_P1; SYN_P2"


def test_invalid_inputs_and_missing_annotations(tmp_path: Path) -> None:
    missing_fasta = tmp_path / "missing.fasta"
    missing_gb = tmp_path / "missing.gbff"

    with pytest.raises(FileNotFoundError):
        load_genome_record(missing_fasta, file_format="fasta")
    with pytest.raises(FileNotFoundError):
        summarize_genome_sequence(missing_fasta, file_format="fasta")
    with pytest.raises(FileNotFoundError):
        extract_annotated_genes(missing_gb)

    empty_file = tmp_path / "empty.fasta"
    empty_file.write_text("", encoding="utf-8")
    with pytest.raises(ValueError):
        load_genome_record(empty_file, file_format="fasta")

    multi_fasta = tmp_path / "multi.fasta"
    multi_fasta.write_text(">seq1\nATGC\n>seq2\nGGGG\n", encoding="utf-8")
    with pytest.raises(ValueError):
        load_genome_record(multi_fasta, file_format="fasta")

    synthetic_fasta = tmp_path / "synthetic_seq.fasta"
    synthetic_fasta.write_text(">SYNTH_001.1\nATGCATGC\n", encoding="utf-8")
    with pytest.raises(ValueError):
        load_genome_record(synthetic_fasta, file_format="fastq")

    with pytest.raises(ValueError):
        compute_gc_content("")
    with pytest.raises(ValueError):
        compute_gc_content("ATGC123")
    with pytest.raises(ValueError):
        compute_gc_skew("ATGCATGC", window_size=0, step_size=10)
    with pytest.raises(ValueError):
        compute_kmer_frequencies("ATGCATGC", k=0)
    with pytest.raises(ValueError):
        compute_kmer_frequencies("ATGC", k=10)
    with pytest.raises(ValueError):
        compute_kmer_frequencies("NNNNNN", k=3)

    # GenBank with no gene/CDS annotations raises ValueError
    no_annot_gb = tmp_path / "no_features.gbff"
    rec = SeqRecord(
        Seq("ATGCATGCATGC"),
        id="SYNTH_EMPTY",
        name="SYNTH_EMPTY",
        annotations={"molecule_type": "DNA"},
    )
    SeqIO.write(rec, str(no_annot_gb), "genbank")
    with pytest.raises(ValueError):
        extract_annotated_genes(no_annot_gb)

    # Mismatched sequence between FASTA and GenBank raises ValueError
    gb_other = _write_synthetic_genbank(
        tmp_path / "other.gbff",
        sequence="TTTTTTTTTTTTTTTTTTTT",
        accession="SYNTH_001.1",
    )
    with pytest.raises(ValueError):
        validate_genome_pair(synthetic_fasta, gb_other, expected_accession="SYNTH_001.1")


def test_phase1_plots_write_png_files(tmp_path: Path) -> None:
    skew_png = plot_gc_skew(
        positions=[100, 200, 300],
        skew_values=[0.1, -0.2, 0.05],
        output_path=tmp_path / "gc_skew_test.png",
        cumulative_skew=[0.1, -0.1, -0.05],
    )
    kmer_png = plot_kmer_distribution(
        kmer_frequencies={"AAA": 0.5, "TTT": 0.5},
        output_path=tmp_path / "kmer_test.png",
    )
    assert skew_png.is_file() and skew_png.stat().st_size > 0
    assert kmer_png.is_file() and kmer_png.stat().st_size > 0
