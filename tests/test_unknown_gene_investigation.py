"""Unit tests for Stage 8 poorly characterized gene investigation (offline fixtures)."""

from __future__ import annotations

import json
from pathlib import Path
import sys

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
import pytest

from ecoli_project.annotation import (
    UnknownGeneTargetSpec,
    classify_annotation_tier,
    extract_genomic_neighborhood,
    investigate_target_genes,
    parse_alphafold_summary,
    parse_interpro_jsonl,
    parse_mmseqs2_markdown,
    parse_uniprot_entry,
    screen_unknown_gene_candidates,
)
from ecoli_project.io_utils import write_csv_rows

_SCRIPTS_DIR = Path(__file__).resolve().parents[1] / "scripts"
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from investigate_unknown_genes import main as stage8_main


def _build_synthetic_stage8_fixtures(tmp_path: Path) -> dict[str, Path]:
    """Create minimal synthetic MG1655, Rousset, GenBank, and external database fixtures."""
    cds1 = Seq("ATGGCTAAAGGGTAA")  # 15 bp -> 4 aa (MAKG)
    cds2 = Seq("ATGCCCTTTGGGTGA")  # 15 bp -> 4 aa (MPFG)
    cds3 = Seq("ATGAAACCCTTTTAA")  # 15 bp -> 4 aa (MKPF)

    chrom = "NNNNN" + str(cds1) + "NNNNN" + str(cds2) + "NNNNN" + str(cds3.reverse_complement()) + "NNNNN"
    features = [
        SeqFeature(
            FeatureLocation(5, 20, strand=1),
            type="CDS",
            qualifiers={
                "locus_tag": ["b_ychar"],
                "gene": ["yajC"],
                "product": ["preprotein translocase subunit YajC"],
                "protein_id": ["NP_SYN1"],
                "transl_table": ["11"],
                "translation": ["MAKG"],
            },
        ),
        SeqFeature(
            FeatureLocation(25, 40, strand=1),
            type="CDS",
            qualifiers={
                "locus_tag": ["b_unk1"],
                "gene": ["yunkA"],
                "product": ["DUF999 domain-containing protein YunkA"],
                "protein_id": ["NP_SYN2"],
                "transl_table": ["11"],
                "translation": ["MPFG"],
            },
        ),
        SeqFeature(
            FeatureLocation(45, 60, strand=-1),
            type="CDS",
            qualifiers={
                "locus_tag": ["b_unk2"],
                "gene": ["yunkB"],
                "product": ["uncharacterized protein YunkB"],
                "protein_id": ["NP_SYN3"],
                "transl_table": ["11"],
                "translation": ["MKPF"],
            },
        ),
    ]
    rec = SeqRecord(
        Seq(chrom),
        id="SYN_STG8",
        name="SYN_STG8",
        description="Synthetic Stage 8 chromosome",
        annotations={"molecule_type": "DNA"},
        features=features,
    )
    gb_path = tmp_path / "synth.gbff"
    with gb_path.open("w", encoding="utf-8") as handle:
        SeqIO.write(rec, handle, "genbank")

    mg_csv = write_csv_rows(
        tmp_path / "mg1655_genes.csv",
        [
            {
                "locus_tag": "b_ychar", "old_locus_tag": "", "gene_symbol": "yajC",
                "feature_types": "gene;CDS", "has_cds": "True", "start": "6", "end": "20",
                "length_bp": "15", "strand": "+", "is_pseudo": "False",
                "product": "preprotein translocase subunit YajC", "protein_id": "NP_SYN1", "db_xref": "",
            },
            {
                "locus_tag": "b_unk1", "old_locus_tag": "", "gene_symbol": "yunkA",
                "feature_types": "gene;CDS", "has_cds": "True", "start": "26", "end": "40",
                "length_bp": "15", "strand": "+", "is_pseudo": "False",
                "product": "DUF999 domain-containing protein YunkA", "protein_id": "NP_SYN2", "db_xref": "",
            },
            {
                "locus_tag": "b_unk2", "old_locus_tag": "", "gene_symbol": "yunkB",
                "feature_types": "gene;CDS", "has_cds": "True", "start": "46", "end": "60",
                "length_bp": "15", "strand": "-", "is_pseudo": "False",
                "product": "uncharacterized protein YunkB", "protein_id": "NP_SYN3", "db_xref": "",
            },
            {
                "locus_tag": "b_part", "old_locus_tag": "", "gene_symbol": "ypart",
                "feature_types": "gene;CDS", "has_cds": "True", "start": "65", "end": "80",
                "length_bp": "15", "strand": "+", "is_pseudo": "False",
                "product": "putative hydrolase Ypart", "protein_id": "NP_SYN4", "db_xref": "",
            },
            {
                "locus_tag": "b_pseudo", "old_locus_tag": "", "gene_symbol": "ypseud",
                "feature_types": "gene;CDS", "has_cds": "True", "start": "85", "end": "100",
                "length_bp": "15", "strand": "+", "is_pseudo": "True",
                "product": "hypothetical pseudogene", "protein_id": "", "db_xref": "",
            },
        ],
    )
    lb_csv = write_csv_rows(
        tmp_path / "rousset_lb.csv",
        [
            {"locus_tag": "b_ychar", "gene_type": "CDS", "duplicate_occurrence": "1", "has_usable_measurement": "True", "gene_score": "-0.1", "score_category": "no_substantial_defect"},
            {"locus_tag": "b_unk1", "gene_type": "CDS", "duplicate_occurrence": "1", "has_usable_measurement": "True", "gene_score": "-5.2", "score_category": "essential_strong_defect"},
            {"locus_tag": "b_unk2", "gene_type": "CDS", "duplicate_occurrence": "1", "has_usable_measurement": "True", "gene_score": "-3.5", "score_category": "essential_strong_defect"},
        ],
    )
    m9_csv = write_csv_rows(
        tmp_path / "rousset_m9.csv",
        [
            {"locus_tag": "b_ychar", "gene_type": "CDS", "duplicate_occurrence": "1", "has_usable_measurement": "True", "gene_score": "0.2", "score_category": "no_substantial_defect"},
            {"locus_tag": "b_unk1", "gene_type": "CDS", "duplicate_occurrence": "1", "has_usable_measurement": "True", "gene_score": "-2.1", "score_category": "intermediate_effect"},
            {"locus_tag": "b_unk2", "gene_type": "CDS", "duplicate_occurrence": "1", "has_usable_measurement": "True", "gene_score": "0.1", "score_category": "no_substantial_defect"},
        ],
    )
    map_csv = write_csv_rows(
        tmp_path / "gene_model_mapping.csv",
        [
            {"reference_locus_tag": "b_ychar", "model_gene_id": ""},
            {"reference_locus_tag": "b_unk1", "model_gene_id": ""},
            {"reference_locus_tag": "b_unk2", "model_gene_id": ""},
        ],
    )

    ext_dir = tmp_path / "ext"
    ext_dir.mkdir()
    (ext_dir / "retrieval_timestamp.txt").write_text("Retrieved: 2026-12-12T00:00:00Z\n", encoding="utf-8")
    (ext_dir / "uniprot_4.json").write_text(
        json.dumps(
            {
                "results": [
                    {
                        "primaryAccession": "P_SYN1",
                        "proteinDescription": {"recommendedName": {"fullName": {"value": "UPF protein YunkA"}}},
                        "annotationScore": 2.0,
                        "sequence": {"length": 4},
                        "comments": [{"commentType": "SIMILARITY", "texts": [{"value": "Belongs to DUF999"}]}],
                        "uniProtKBCrossReferences": [],
                        "references": [],
                    }
                ]
            }
        ),
        encoding="utf-8",
    )
    (ext_dir / "interpro_P_SYN1.jsonl").write_text(
        json.dumps(
            {
                "metadata": {"accession": "IPR999", "source_database": "interpro", "type": "family", "name": "DUF999 family"},
                "proteins": [{"entry_protein_locations": [{"fragments": [{"start": 1, "end": 4}]}]}],
            }
        )
        + "\n",
        encoding="utf-8",
    )
    (ext_dir / "P_SYN1_mmseqs2.md").write_text(
        "[*] Parsed 42 hits from uniref.a3m\n"
        "| Target ID | Q-Cov | E-value | Seq Identity(%) | Aln Length |\n"
        "|---|---|---|---|---|\n"
        "| UniRef100_TEST1 | 100.0% | 1.0e-10 | 75.0% | 4 |\n",
        encoding="utf-8",
    )
    (ext_dir / "AF-P_SYN1-F1-metadata.json").write_text(
        json.dumps(
            {
                "entryId": "AF-P_SYN1-F1",
                "latestVersion": 6,
                "globalMetricValue": 88.5,
                "fractionPlddtVeryLow": 0.0,
                "fractionPlddtLow": 0.1,
                "fractionPlddtConfident": 0.4,
                "fractionPlddtVeryHigh": 0.5,
                "uniprotSequence": "MPFG",
            }
        ),
        encoding="utf-8",
    )
    (ext_dir / "AF-P_SYN1-F1-predicted_aligned_error_v6.json").write_text(
        json.dumps([{"predicted_aligned_error": [[0.5, 2.0], [2.0, 0.5]]}]),
        encoding="utf-8",
    )
    return {
        "gb": gb_path,
        "mg": mg_csv,
        "lb": lb_csv,
        "m9": m9_csv,
        "map": map_csv,
        "ext": ext_dir,
    }


def test_annotation_tier_does_not_assume_y_prefix_is_unknown() -> None:
    assert classify_annotation_tier("preprotein translocase subunit YajC") == "well_characterized"
    assert classify_annotation_tier("putative hydrolase Ypart") == "partially_characterized"
    assert classify_annotation_tier("DUF179 domain-containing protein YqgE") == "unknown_hypothetical_duf"
    assert classify_annotation_tier("hypothetical pseudogene", is_pseudo=True) == "pseudogene_or_artifact"


def test_candidate_screening_and_neighborhood(tmp_path: Path) -> None:
    fx = _build_synthetic_stage8_fixtures(tmp_path)
    tiers, candidates = screen_unknown_gene_candidates(fx["mg"], fx["lb"], fx["m9"], fx["map"])
    assert tiers == {
        "well_characterized": 1,
        "partially_characterized": 1,
        "unknown_hypothetical_duf": 2,
        "pseudogene_or_artifact": 1,
    }
    assert [c["locus_tag"] for c in candidates] == ["b_unk1", "b_unk2"]
    assert candidates[0]["exp_min_score"] == -5.2

    nb = extract_genomic_neighborhood(fx["mg"], "b_unk1", fx["lb"], fx["m9"], fx["map"], window=1)
    assert [n["locus_tag"] for n in nb] == ["b_ychar", "b_unk1", "b_unk2"]
    assert nb[0]["gap_bp_to_target"] == 5

    with pytest.raises(KeyError, match="not found"):
        extract_genomic_neighborhood(fx["mg"], "b_missing", fx["lb"], fx["m9"], fx["map"])


def test_external_parsers_and_missing_files_graceful(tmp_path: Path) -> None:
    fx = _build_synthetic_stage8_fixtures(tmp_path)
    up = parse_uniprot_entry(fx["ext"] / "uniprot_4.json", "P_SYN1")
    assert up["available"] is True and up["has_function_comment"] is False

    ipr = parse_interpro_jsonl(fx["ext"] / "interpro_P_SYN1.jsonl")
    assert ipr["available"] is True and ipr["entries"][0]["accession"] == "IPR999"

    mm = parse_mmseqs2_markdown(fx["ext"] / "P_SYN1_mmseqs2.md")
    assert mm["available"] is True and mm["total_hits"] == 42

    af = parse_alphafold_summary(
        fx["ext"] / "AF-P_SYN1-F1-metadata.json",
        fx["ext"] / "AF-P_SYN1-F1-predicted_aligned_error_v6.json",
    )
    assert af["available"] is True and af["global_plddt"] == 88.5
    assert af["pae_lt_5a_fraction"] == 1.0

    # Missing files return available=False cleanly without raising
    assert parse_uniprot_entry(tmp_path / "missing.json", "P_SYN1")["available"] is False
    assert parse_interpro_jsonl(tmp_path / "missing.jsonl")["available"] is False
    assert parse_mmseqs2_markdown(tmp_path / "missing.md")["available"] is False
    assert parse_alphafold_summary(tmp_path / "missing_af.json")["available"] is False


def test_stage8_investigation_and_script_outputs(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    fx = _build_synthetic_stage8_fixtures(tmp_path)
    targets = (
        UnknownGeneTargetSpec(
            locus_tag="b_unk1",
            uniprot_accession="P_SYN1",
            selection_rationale="Synthetic primary unknown",
            known_pdb_ids=(),
            ortholog_pdb_notes="None",
            hypotheses=(
                {
                    "id": "H1",
                    "title": "Test hypothesis",
                    "confidence": "low",
                    "supporting_evidence": "Synthetic DUF",
                    "alternative_explanations": "Polarity",
                    "validation_experiment": "Non-polar KO",
                },
            ),
            recommended_experiments=("Delta deletion",),
        ),
        UnknownGeneTargetSpec(
            locus_tag="b_unk2",
            uniprot_accession="P_SYN_MISSING",
            selection_rationale="Synthetic second unknown with missing external data",
            known_pdb_ids=(),
            ortholog_pdb_notes="None",
            hypotheses=(
                {
                    "id": "H1",
                    "title": "Minimal external coverage hypothesis",
                    "confidence": "low",
                    "supporting_evidence": "CRISPRi LB defect",
                    "alternative_explanations": "Condition artifact",
                    "validation_experiment": "Complementation",
                },
            ),
            recommended_experiments=("Complement",),
        ),
    )

    profiles = investigate_target_genes(
        genbank_path=fx["gb"],
        mg1655_genes_path=fx["mg"],
        rousset_lb_path=fx["lb"],
        rousset_m9_path=fx["m9"],
        mapping_path=fx["map"],
        external_dir=fx["ext"],
        targets=targets,
    )
    assert len(profiles) == 2
    assert profiles[0]["in_iml1515"] is False
    assert profiles[0]["model_knockout_phenotype"] == "not_applicable_absent_from_iML1515"
    assert profiles[1]["interpro"]["available"] is False  # Missing external handled gracefully

    import investigate_unknown_genes as s8_mod

    monkeypatch.setattr(s8_mod, "DEFAULT_STAGE8_TARGETS", targets)
    tables_dir = tmp_path / "tables"
    reports_dir = tmp_path / "reports"
    profiles_dir = tmp_path / "gene_profiles"
    rc = stage8_main(
        [
            "--genbank", str(fx["gb"]),
            "--mg1655-genes", str(fx["mg"]),
            "--rousset-lb", str(fx["lb"]),
            "--rousset-m9", str(fx["m9"]),
            "--mapping", str(fx["map"]),
            "--external-dir", str(fx["ext"]),
            "--tables-dir", str(tables_dir),
            "--reports-dir", str(reports_dir),
            "--profiles-dir", str(profiles_dir),
        ]
    )
    assert rc == 0
    assert (tables_dir / "unknown_gene_candidates.csv").is_file()
    assert (tables_dir / "unknown_gene_evidence.csv").is_file()
    assert (profiles_dir / "b_unk1_yunkA_profile.md").is_file()
    assert (profiles_dir / "b_unk2_yunkB_profile.md").is_file()
    assert (reports_dir / "stage_10_unknown_gene_report.md").is_file()
