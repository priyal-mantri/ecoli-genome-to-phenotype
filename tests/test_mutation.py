"""Unit tests for Stage 6 DNA-to-protein mutation experiments."""

from __future__ import annotations

from pathlib import Path
import sys

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
import pytest

from ecoli_project.genome.mutation import (
    MutationSpec,
    apply_and_verify_mutation,
    extract_verified_cds_map,
    run_mutation_suite,
)

_SCRIPTS_DIR = Path(__file__).resolve().parents[1] / "scripts"
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from run_mutation_experiments import main as stage6_main


def _create_synthetic_genbank(tmp_path: Path) -> Path:
    """Create a synthetic GenBank file with one + strand CDS and one - strand CDS."""
    # + strand CDS (24 bp, 7 aa + stop): ATG GAA CAG GCA AAA CCT GGT TAA
    # Codon 1: ATG (M)
    # Codon 2: GAA (E) -> pos 4..6 (pos 4 G->T = TAA nonsense; pos 5 A->C missense; pos 6 A->G silent? GAG=E)
    # Codon 3: CAG (Q) -> pos 7..9 (pos 7 C->T = TAG nonsense)
    # Codon 4: GCA (A) -> pos 10..12
    # Codon 5: AAA (K) -> pos 13..15
    # Codon 6: CCT (P) -> pos 16..18
    # Codon 7: GGT (G) -> pos 19..21
    # Codon 8: TAA (*) -> pos 22..24
    fwd_cds = "ATGGAACAGGCAAAACCTGGTTAA"

    # - strand CDS (27 bp, 8 aa + stop): ATG GCC GAC CAG TTC AAA GGT GCG TGA
    # Put an early out-of-frame stop on 1-nt deletion at codon 3 (C>del or similar):
    # Codon 1: ATG (M)
    # Codon 2: GCC (A)
    # Codon 3: GAC (D)
    # Codon 4: CAG (Q) -> let's use GTA AAT GCC:
    # Check 1-nt deletion at pos 4 (del G in GAA -> AAC AGC AAA ACC TGG TTA A -> early TAA at end)
    rev_cds_5_to_3 = "ATGGCCGACCAGTACTAAGCTAGGTGA"  # Wait - contains internal TAA! Don't use TAA inside!
    # Clean - strand CDS: ATG GCC GAC CAG TTC TGG ATT GGT TGA
    rev_cds_5_to_3 = "ATGGCCGACCAGTTCTGGATTGGTTGA"

    fwd_seq = Seq(fwd_cds)
    rev_seq_5_to_3 = Seq(rev_cds_5_to_3)
    rev_stored = rev_seq_5_to_3.reverse_complement()

    # Chromosomal DNA: spacer + fwd + spacer + rev_stored + spacer
    chrom = "NNNNN" + str(fwd_seq) + "NNNNN" + str(rev_stored) + "NNNNN"
    fwd_start = 5
    fwd_end = 5 + len(fwd_seq)
    rev_start = fwd_end + 5
    rev_end = rev_start + len(rev_stored)

    features = [
        SeqFeature(
            FeatureLocation(fwd_start, fwd_end, strand=1),
            type="CDS",
            qualifiers={
                "locus_tag": ["b_fwd"],
                "gene": ["fwdG"],
                "product": ["synthetic forward enzyme"],
                "protein_id": ["NP_SYN1"],
                "transl_table": ["11"],
                "translation": [str(fwd_seq.translate(table=11, cds=True))],
            },
        ),
        SeqFeature(
            FeatureLocation(rev_start, rev_end, strand=-1),
            type="CDS",
            qualifiers={
                "locus_tag": ["b_rev"],
                "gene": ["revG"],
                "product": ["synthetic reverse enzyme"],
                "protein_id": ["NP_SYN2"],
                "transl_table": ["11"],
                "translation": [str(rev_seq_5_to_3.translate(table=11, cds=True))],
            },
        ),
    ]
    rec = SeqRecord(
        Seq(chrom),
        id="SYN_MUT",
        name="SYN_MUT",
        description="Synthetic mutation test genome",
        annotations={"molecule_type": "DNA"},
        features=features,
    )
    gb_path = tmp_path / "synth_mut.gbff"
    with gb_path.open("w", encoding="utf-8") as handle:
        SeqIO.write(rec, handle, "genbank")
    return gb_path


def test_cds_extraction_and_strand_orientation(tmp_path: Path) -> None:
    gb_path = _create_synthetic_genbank(tmp_path)
    cds_map = extract_verified_cds_map(gb_path, ["b_fwd", "b_rev"])
    assert list(cds_map.keys()) == ["b_fwd", "b_rev"]
    assert cds_map["b_fwd"].strand == "+"
    assert cds_map["b_fwd"].cds_dna.startswith("ATGGAACAG")
    assert cds_map["b_rev"].strand == "-"
    assert cds_map["b_rev"].cds_dna == "ATGGCCGACCAGTTCTGGATTGGTTGA"
    assert cds_map["b_rev"].matches_genbank_translation is True

    with pytest.raises(KeyError, match="not found"):
        extract_verified_cds_map(gb_path, ["b_missing"])


def test_four_mutation_categories_on_forward_and_reverse_strands(tmp_path: Path) -> None:
    gb_path = _create_synthetic_genbank(tmp_path)
    cds_map = extract_verified_cds_map(gb_path, ["b_fwd", "b_rev"])

    specs = [
        # b_fwd (+ strand): ATG GAA CAG GCA AAA CCT GGT TAA
        MutationSpec("b_fwd", "silent", 6, "A", "G", 0),
        MutationSpec("b_fwd", "missense", 4, "G", "A", 0),   # GAA(E)->AAA(K)
        MutationSpec("b_fwd", "nonsense", 7, "C", "T", 0),   # CAG(Q)->TAG(*)
        MutationSpec("b_fwd", "frameshift_deletion", 4, "G", "", 1),
        # b_rev (- strand): ATG GCC GAC CAG TTC TGG ATT GGT TGA
        MutationSpec("b_rev", "silent", 6, "C", "T", 0),     # GCC(A)->GCT(A)
        MutationSpec("b_rev", "missense", 7, "G", "A", 0),   # GAC(D)->AAC(N)
        MutationSpec("b_rev", "nonsense", 10, "C", "T", 0),  # CAG(Q)->TAG(*)
        MutationSpec("b_rev", "frameshift_deletion", 4, "G", "", 1),
    ]
    outcomes = run_mutation_suite(cds_map, specs)
    assert len(outcomes) == 8

    by_key = {(o.locus_tag, o.mutation_category): o for o in outcomes}

    # Silent preserves protein and reading frame
    s_fwd = by_key[("b_fwd", "silent")]
    assert s_fwd.mut_protein == s_fwd.ref_protein
    assert s_fwd.reading_frame_preserved is True
    assert s_fwd.premature_stop_introduced is False
    assert s_fwd.genomic_position_1based == 5 + 6  # + strand coordinate check

    # Missense changes exactly one AA, preserves length
    m_rev = by_key[("b_rev", "missense")]
    assert m_rev.original_aa == "D" and m_rev.mutated_aa == "N"
    assert m_rev.mut_protein_length_aa == m_rev.ref_protein_length_aa
    assert m_rev.first_aa_diff_pos_1based == 3
    assert m_rev.reading_frame_preserved is True
    # Negative strand c.7 maps to genomic_end - 7 + 1
    ref_rev = cds_map["b_rev"]
    assert m_rev.genomic_position_1based == ref_rev.genomic_end_1based - 7 + 1

    # Nonsense truncates before reference stop
    n_rev = by_key[("b_rev", "nonsense")]
    assert n_rev.mutated_aa == "*"
    assert n_rev.premature_stop_introduced is True
    assert n_rev.premature_stop_pos_1based == 4
    assert n_rev.mut_protein_length_aa == 3

    # Frameshift alters reading frame and stops or changes downstream
    f_fwd = by_key[("b_fwd", "frameshift_deletion")]
    assert f_fwd.reading_frame_preserved is False
    assert f_fwd.mut_cds_length_bp == f_fwd.ref_cds_length_bp - 1
    assert f_fwd.first_aa_diff_pos_1based == 2


def test_invalid_mutations_rejected(tmp_path: Path) -> None:
    gb_path = _create_synthetic_genbank(tmp_path)
    cds = extract_verified_cds_map(gb_path, ["b_fwd"])["b_fwd"]

    # Reject start-codon mutation by default
    with pytest.raises(ValueError, match="start codon"):
        apply_and_verify_mutation(cds, MutationSpec("b_fwd", "missense", 1, "A", "G", 0))

    # Reject reference base mismatch
    with pytest.raises(ValueError, match="Reference base mismatch"):
        apply_and_verify_mutation(cds, MutationSpec("b_fwd", "missense", 4, "C", "A", 0))

    # Reject invalid nucleotide symbol
    with pytest.raises(ValueError, match="Invalid mutated nucleotide"):
        apply_and_verify_mutation(cds, MutationSpec("b_fwd", "missense", 4, "G", "N", 0))

    # Reject non-synonymous claimed as silent
    with pytest.raises(ValueError, match="Silent mutation validation failed"):
        apply_and_verify_mutation(cds, MutationSpec("b_fwd", "silent", 4, "G", "A", 0))

    # Reject synonymous claimed as missense
    with pytest.raises(ValueError, match="Missense mutation validation failed"):
        apply_and_verify_mutation(cds, MutationSpec("b_fwd", "missense", 6, "A", "G", 0))

    # Reject non-stop claimed as nonsense
    with pytest.raises(ValueError, match="Nonsense mutation validation failed"):
        apply_and_verify_mutation(cds, MutationSpec("b_fwd", "nonsense", 4, "G", "A", 0))

    # Reject deletion of multiple of 3 for frameshift
    with pytest.raises(ValueError, match="not divisible by 3"):
        apply_and_verify_mutation(cds, MutationSpec("b_fwd", "frameshift_deletion", 4, "G", "", 3))


def test_stage6_script_end_to_end_on_synthetic_gb(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    gb_path = _create_synthetic_genbank(tmp_path)
    import run_mutation_experiments as s6_mod

    specs = (
        MutationSpec("b_fwd", "silent", 6, "A", "G", 0),
        MutationSpec("b_fwd", "missense", 4, "G", "A", 0),
        MutationSpec("b_fwd", "nonsense", 7, "C", "T", 0),
        MutationSpec("b_fwd", "frameshift_deletion", 4, "G", "", 1),
    )
    monkeypatch.setattr(s6_mod, "DEFAULT_STAGE6_MUTATIONS", specs)

    tables_dir = tmp_path / "tables"
    seq_dir = tmp_path / "sequences"
    reports_dir = tmp_path / "reports"
    rc = stage6_main(
        [
            "--genbank", str(gb_path),
            "--tables-dir", str(tables_dir),
            "--sequences-dir", str(seq_dir),
            "--reports-dir", str(reports_dir),
        ]
    )
    assert rc == 0
    assert (tables_dir / "mutation_summary.csv").is_file()
    assert (tables_dir / "mutation_sequence_comparison.csv").is_file()
    assert (seq_dir / "b_fwd_fwdG_dna.fasta").is_file()
    assert (seq_dir / "b_fwd_fwdG_mrna.fasta").is_file()
    assert (seq_dir / "b_fwd_fwdG_protein.fasta").is_file()
    report_text = (reports_dir / "stage6_mutation_experiments_report.md").read_text(encoding="utf-8")
    assert "b_fwd" in report_text and "frameshift_deletion" in report_text
