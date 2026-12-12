"""Unit tests for Stage 7 sRNA extraction and ViennaRNA folding experiments."""

from __future__ import annotations

from pathlib import Path
import sys

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
import pytest

from ecoli_project.rna import (
    RNAMutationSpec,
    apply_rna_substitutions,
    compare_rna_structures,
    extract_verified_rna_map,
    fold_rna_sequence,
    validate_rna_sequence,
)
from ecoli_project.visualization import plot_rna_structure_comparison

_SCRIPTS_DIR = Path(__file__).resolve().parents[1] / "scripts"
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from run_rna_folding_experiments import main as stage7_main


def _create_synthetic_rna_genbank(tmp_path: Path) -> Path:
    """Create a synthetic GenBank file containing one + strand and one - strand ncRNA hairpin."""
    # + strand hairpin: GGGGCC UUUU GGCCCC (16 nt)
    fwd_dna = "GGGGCCTTTTGGCCCC"
    # - strand hairpin (5'->3' RNA will be CUGGGCUUUUGCCCAG -> C5-G12, etc.): GGGCGCAAAAGCGCCC
    rev_dna_5_to_3 = "GGGCGCAAAAGCGCCC"
    rev_stored = str(Seq(rev_dna_5_to_3).reverse_complement())

    chrom = "NNNNN" + fwd_dna + "NNNNN" + rev_stored + "NNNNN"
    fwd_start, fwd_end = 5, 5 + len(fwd_dna)
    rev_start, rev_end = fwd_end + 5, fwd_end + 5 + len(rev_stored)

    features = [
        SeqFeature(
            FeatureLocation(fwd_start, fwd_end, strand=1),
            type="ncRNA",
            qualifiers={
                "locus_tag": ["b_rna1"],
                "gene": ["rnaOne"],
                "product": ["synthetic forward sRNA"],
            },
        ),
        SeqFeature(
            FeatureLocation(rev_start, rev_end, strand=-1),
            type="ncRNA",
            qualifiers={
                "locus_tag": ["b_rna2"],
                "gene": ["rnaTwo"],
                "product": ["synthetic reverse sRNA"],
            },
        ),
    ]
    rec = SeqRecord(
        Seq(chrom),
        id="SYN_RNA",
        name="SYN_RNA",
        description="Synthetic E. coli sRNA test record",
        annotations={"molecule_type": "DNA"},
        features=features,
    )
    gb_path = tmp_path / "synth_rna.gbff"
    with gb_path.open("w", encoding="utf-8") as handle:
        SeqIO.write(rec, handle, "genbank")
    return gb_path


def test_rna_validation_and_strand_extraction(tmp_path: Path) -> None:
    assert validate_rna_sequence(" augc\n") == "AUGC"
    with pytest.raises(ValueError, match="non-canonical RNA"):
        validate_rna_sequence("AUGT")
    with pytest.raises(ValueError, match="empty"):
        validate_rna_sequence("   ")

    gb_path = _create_synthetic_rna_genbank(tmp_path)
    rna_map = extract_verified_rna_map(gb_path, ["b_rna1", "b_rna2"])
    assert list(rna_map.keys()) == ["b_rna1", "b_rna2"]
    assert rna_map["b_rna1"].strand == "+"
    assert rna_map["b_rna1"].rna_sequence == "GGGGCCUUUUGGCCCC"
    assert rna_map["b_rna2"].strand == "-"
    assert rna_map["b_rna2"].rna_sequence == "GGGCGCAAAAGCGCCC"
    assert "T" not in rna_map["b_rna2"].rna_sequence

    with pytest.raises(KeyError, match="not found"):
        extract_verified_rna_map(gb_path, ["b_missing"])


def test_rna_substitution_validation_and_length_preservation(tmp_path: Path) -> None:
    gb_path = _create_synthetic_rna_genbank(tmp_path)
    ref = extract_verified_rna_map(gb_path, ["b_rna1"])["b_rna1"]

    spec_stem = RNAMutationSpec("b_rna1", "stem3C>G", "stem_disruption", ((3, "G", "C"),), "stem", "test")
    mut = apply_rna_substitutions(ref, spec_stem)
    assert len(mut) == ref.length_nt
    assert mut[2] == "C"

    # Reject out of bounds
    with pytest.raises(ValueError, match="out of bounds"):
        apply_rna_substitutions(
            ref, RNAMutationSpec("b_rna1", "oob", "stem_disruption", ((99, "G", "C"),), "x", "y")
        )
    # Reject reference mismatch
    with pytest.raises(ValueError, match="Reference base mismatch"):
        apply_rna_substitutions(
            ref, RNAMutationSpec("b_rna1", "badref", "stem_disruption", ((3, "A", "C"),), "x", "y")
        )
    # Reject DNA T in RNA substitution
    with pytest.raises(ValueError, match="canonical A/U/G/C"):
        apply_rna_substitutions(
            ref, RNAMutationSpec("b_rna1", "dnaT", "stem_disruption", ((3, "G", "T"),), "x", "y")
        )
    # Reject no-op
    with pytest.raises(ValueError, match="no-op"):
        apply_rna_substitutions(
            ref, RNAMutationSpec("b_rna1", "noop", "stem_disruption", ((3, "G", "G"),), "x", "y")
        )


def test_viennarna_folding_and_compensatory_comparison(tmp_path: Path) -> None:
    pytest.importorskip("RNA")
    gb_path = _create_synthetic_rna_genbank(tmp_path)
    ref = extract_verified_rna_map(gb_path, ["b_rna1"])["b_rna1"]
    wt_fold = fold_rna_sequence(ref.rna_sequence)

    assert len(wt_fold.mfe_structure) == ref.length_nt
    assert wt_fold.mfe_kcal_mol < 0.0
    assert len(wt_fold.base_pairs) >= 4
    assert len(wt_fold.positional_pairing_prob) == ref.length_nt

    # Disrupt pos 3 (G->C) paired with pos 14 (C->G) in GGGGCC-UUUU-GGCCCC
    single_a = RNAMutationSpec("b_rna1", "s3G>C", "stem_disruption", ((3, "G", "C"),), "stem", "disrupt")
    single_b = RNAMutationSpec("b_rna1", "s14C>G", "stem_disruption", ((14, "C", "G"),), "stem", "disrupt")
    comp = RNAMutationSpec(
        "b_rna1", "comp", "compensatory_double", ((3, "G", "C"), (14, "C", "G")), "stem", "restore"
    )
    loop = RNAMutationSpec("b_rna1", "loop8U>A", "loop_substitution", ((8, "U", "A"),), "loop", "neutral")

    c_a = compare_rna_structures(ref, single_a, ref_fold=wt_fold)
    c_b = compare_rna_structures(ref, single_b, ref_fold=wt_fold)
    c_comp = compare_rna_structures(ref, comp, ref_fold=wt_fold)
    c_loop = compare_rna_structures(ref, loop, ref_fold=wt_fold)

    assert c_a.mfe_diff_kcal_mol > 0.0 and c_a.bp_distance > 0
    assert c_b.mfe_diff_kcal_mol > 0.0 and c_b.bp_distance > 0
    assert c_comp.bp_distance == 0
    assert c_comp.structural_effect == "compensatory_restoration"
    assert c_loop.bp_distance == 0

    png = plot_rna_structure_comparison(
        ref,
        wt_fold,
        [c_a, c_b, c_comp, c_loop],
        {"s3G>C": (3,), "s14C>G": (14,), "comp": (3, 14), "loop8U>A": (8,)},
        tmp_path / "synth_rna.png",
    )
    assert png.is_file() and png.stat().st_size > 1000


def test_stage7_script_end_to_end_on_synthetic_gb(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    pytest.importorskip("RNA")
    gb_path = _create_synthetic_rna_genbank(tmp_path)
    import run_rna_folding_experiments as s7_mod

    specs = (
        RNAMutationSpec("b_rna1", "r1_3G>C", "stem_disruption", ((3, "G", "C"),), "stem", "disrupt"),
        RNAMutationSpec("b_rna1", "r1_comp", "compensatory_double", ((3, "G", "C"), (14, "C", "G")), "stem", "restore"),
        RNAMutationSpec("b_rna2", "r2_8A>U", "loop_substitution", ((8, "A", "U"),), "loop", "loop"),
    )
    monkeypatch.setattr(s7_mod, "DEFAULT_STAGE7_SRNAS", ("b_rna1", "b_rna2"))
    monkeypatch.setattr(s7_mod, "DEFAULT_STAGE7_MUTATIONS", specs)

    rc = stage7_main(
        [
            "--genbank", str(gb_path),
            "--tables-dir", str(tmp_path / "tables"),
            "--sequences-dir", str(tmp_path / "sequences"),
            "--structures-dir", str(tmp_path / "structures"),
            "--figures-dir", str(tmp_path / "figures"),
            "--reports-dir", str(tmp_path / "reports"),
        ]
    )
    assert rc == 0
    assert (tmp_path / "tables" / "rna_folding_summary.csv").is_file()
    assert (tmp_path / "tables" / "rna_mutation_comparison.csv").is_file()
    assert (tmp_path / "sequences" / "b_rna1_rnaOne_rna.fasta").is_file()
    assert (tmp_path / "structures" / "b_rna2_rnaTwo_structures.dbn").is_file()
    assert (tmp_path / "figures" / "rna_structure_rnaOne.png").is_file()
    assert (tmp_path / "reports" / "stage_09_rna_folding_report.md").is_file()
