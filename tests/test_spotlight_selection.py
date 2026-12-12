"""Unit tests for Stage 5 Spotlight Panel selection and CDS suitability checks."""

from __future__ import annotations

from pathlib import Path
import sys

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
import pytest

from ecoli_project.benchmarking.spotlight_selection import (
    PanelSelectionSpec,
    build_spotlight_panel,
    load_candidate_gene_records,
    screen_spotlight_candidates,
    verify_cds_suitability,
)
from ecoli_project.io_utils import write_csv_rows

_SCRIPTS_DIR = Path(__file__).resolve().parents[1] / "scripts"
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from select_spotlight_panel import main as stage5_main


def _write_synthetic_stage5_workspace(tmp_path: Path) -> dict[str, Path]:
    """Create synthetic Stage 1-4 CSVs and a small GenBank record for Stage 5 testing."""
    genes = [
        # (locus_tag, symbol, product, lb_exp, m9_exp, lb_cat, m9_cat, lb_rel, m9_rel, lb_mcat, m9_mcat, agr_lb, agr_m9, gpr_cat, rxn_id, gpr_rule, sub, strand_int, seq_bp)
        (
            "b0001", "coreA", "essential enzyme A",
            -9.1, -8.9, "essential_strong_defect", "essential_strong_defect",
            0.0, 0.0, "essential_no_growth", "essential_no_growth",
            "agree_essential", "agree_essential",
            "single_gene", "RXN1", "b0001", "Cell Envelope Biosynthesis",
            1, "ATGAAACCCTTTGGGTAA",
        ),
        (
            "b0002", "condB", "minimal medium synthase",
            0.1, -8.5, "no_substantial_defect", "essential_strong_defect",
            1.0, 0.0, "no_substantial_effect", "essential_no_growth",
            "agree_non_essential", "agree_essential",
            "single_gene", "RXN2", "b0002", "Purine and Pyrimidine Biosynthesis",
            -1, "ATGAAACCCTTTCCCTAG",
        ),
        (
            "b0003", "disC1", "dispensable-predicted isozyme",
            -6.2, -7.1, "essential_strong_defect", "essential_strong_defect",
            1.0, 1.0, "no_substantial_effect", "no_substantial_effect",
            "disagree_model_dispensable_exp_defect", "disagree_model_dispensable_exp_defect",
            "isoenzymes_or", "RXN3", "b0003 or b0009", "Glycolysis/Gluconeogenesis",
            1, "ATGAAAGGGTTTTAA",
        ),
        (
            "b0004", "disC2", "steady-state blocked enzyme",
            0.05, 0.02, "no_substantial_defect", "no_substantial_defect",
            0.0, 0.0, "essential_no_growth", "essential_no_growth",
            "disagree_model_essential_exp_no_defect", "disagree_model_essential_exp_no_defect",
            "single_gene", "RXN4", "b0004", "Methionine Metabolism",
            -1, "ATGGGGGCCCCTTGA",
        ),
        (
            "b0005", "redD1", "redundant isozyme 1",
            -0.02, 0.01, "no_substantial_defect", "no_substantial_defect",
            1.0, 1.0, "no_substantial_effect", "no_substantial_effect",
            "agree_non_essential", "agree_non_essential",
            "isoenzymes_or", "RXN5", "b0005 or b0006", "Pentose Phosphate Pathway",
            1, "ATGTTTCCCGGGTGA",
        ),
        (
            "b0006", "redD2", "redundant isozyme 2",
            -0.25, -0.15, "no_substantial_defect", "no_substantial_defect",
            1.0, 1.0, "no_substantial_effect", "no_substantial_effect",
            "agree_non_essential", "agree_non_essential",
            "isoenzymes_or", "RXN5", "b0005 or b0006", "Pentose Phosphate Pathway",
            1, "ATGCCCAAAGGGTAA",
        ),
    ]

    lb_rows = []
    m9_rows = []
    map_rows = []
    mg_rows = []
    rxn_rows = []
    seen_rxns: set[str] = set()

    # Build a synthetic chromosome placing each gene cleanly with spacers.
    full_seq_parts: list[str] = []
    features: list[SeqFeature] = []
    cursor = 0

    for row in genes:
        (
            lt, sym, prod, s_lb, s_m9, ecat_lb, ecat_m9,
            r_lb, r_m9, mcat_lb, mcat_m9, agr_lb, agr_m9,
            gpr_cat, rxn_id, gpr_rule, sub, strand, cds_dna_fwd
        ) = row

        cds_seq = Seq(cds_dna_fwd)
        trans = str(cds_seq.translate(table=11, cds=True))
        stored_seq = str(cds_seq if strand == 1 else cds_seq.reverse_complement())

        full_seq_parts.append("NNNNN")
        cursor += 5
        start = cursor
        end = cursor + len(stored_seq)
        full_seq_parts.append(stored_seq)
        cursor = end

        features.append(
            SeqFeature(
                FeatureLocation(start, end, strand=strand),
                type="CDS",
                qualifiers={
                    "locus_tag": [lt],
                    "gene": [sym],
                    "product": [prod],
                    "transl_table": ["11"],
                    "translation": [trans],
                },
            )
        )

        common = {
            "gene_id": lt,
            "locus_tag": lt,
            "gene_symbol": sym,
            "exp_gene_symbol": sym,
            "exp_measurement_usable": "True",
            "exp_sgrna_count": "3",
            "exp_sgrna_valid": "True",
            "wildtype_growth": "1.0",
            "knockout_status": "optimal",
            "solver_status": "optimal",
            "mapping_status": "matched_locus_tag",
            "notes": "",
            "num_model_reactions": "1",
            "gpr_categories": gpr_cat,
            "subsystems": sub,
        }
        lb_rows.append(
            {
                **common,
                "condition": "LB_aerobic",
                "exp_gene_score": str(s_lb),
                "exp_phenotype_category": ecat_lb,
                "predicted_growth_rate": str(r_lb),
                "relative_growth": str(r_lb),
                "pct_growth_reduction": str((1.0 - r_lb) * 100.0),
                "predicted_phenotype_category": mcat_lb,
                "agreement_category": agr_lb,
            }
        )
        m9_rows.append(
            {
                **common,
                "condition": "M9_glucose_aerobic",
                "exp_gene_score": str(s_m9),
                "exp_phenotype_category": ecat_m9,
                "predicted_growth_rate": str(r_m9),
                "relative_growth": str(r_m9),
                "pct_growth_reduction": str((1.0 - r_m9) * 100.0),
                "predicted_phenotype_category": mcat_m9,
                "agreement_category": agr_m9,
            }
        )
        map_rows.append(
            {
                "reference_locus_tag": lt,
                "reference_gene_name": sym,
                "reference_product": prod,
                "reference_has_cds": "True",
                "reference_is_pseudo": "False",
                "model_gene_id": lt,
                "model_gene_name": sym,
                "mapping_status": "matched_locus_tag",
                "associated_reaction_ids": rxn_id,
                "num_associated_reactions": "1",
                "gpr_information": gpr_rule,
                "notes": "",
            }
        )
        mg_rows.append(
            {
                "locus_tag": lt,
                "old_locus_tag": "",
                "gene_symbol": sym,
                "feature_types": "gene;CDS",
                "has_cds": "True",
                "start": str(start + 1),
                "end": str(end),
                "length_bp": str(len(stored_seq)),
                "strand": "+" if strand == 1 else "-",
                "is_pseudo": "False",
                "product": prod,
                "protein_id": f"NP_{lt}",
                "db_xref": "",
            }
        )
        if rxn_id not in seen_rxns:
            seen_rxns.add(rxn_id)
            rxn_rows.append(
                {
                    "reaction_id": rxn_id,
                    "reaction_name": f"Synthetic {rxn_id}",
                    "reactants": "a_c",
                    "products": "b_c",
                    "stoichiometry": "a_c: -1; b_c: 1",
                    "reaction_equation": "a_c --> b_c",
                    "lower_bound": "0.0",
                    "upper_bound": "1000.0",
                    "reversible": "False",
                    "direction": "forward",
                    "gpr_rule": gpr_rule,
                    "num_genes": str(len(gpr_rule.split(" or "))),
                    "gene_ids": ";".join(x.strip() for x in gpr_rule.split("or")),
                    "num_metabolites": "2",
                    "metabolite_ids": "a_c;b_c",
                    "compartments": "c",
                    "subsystem": sub,
                    "annotations": "{}",
                }
            )

    # Add an extra bad CDS feature (not divisible by 3) to test CDS validation.
    bad_start = cursor + 5
    full_seq_parts.append("NNNNNATGAA")
    features.append(
        SeqFeature(
            FeatureLocation(bad_start, bad_start + 5, strand=1),
            type="CDS",
            qualifiers={"locus_tag": ["b_bad"], "transl_table": ["11"], "translation": ["MK"]},
        )
    )

    gb_record = SeqRecord(
        Seq("".join(full_seq_parts)),
        id="SYNTH_001",
        name="SYNTH_001",
        description="Synthetic E. coli test chromosome",
        annotations={"molecule_type": "DNA"},
        features=features,
    )
    gb_path = tmp_path / "synthetic.gbff"
    with gb_path.open("w", encoding="utf-8") as handle:
        SeqIO.write(gb_record, handle, "genbank")

    paths = {
        "comp_lb": write_csv_rows(tmp_path / "comparison_lb.csv", lb_rows),
        "comp_m9": write_csv_rows(tmp_path / "comparison_m9.csv", m9_rows),
        "mapping": write_csv_rows(tmp_path / "gene_model_mapping.csv", map_rows),
        "mg1655": write_csv_rows(tmp_path / "mg1655_genes.csv", mg_rows),
        "reactions": write_csv_rows(tmp_path / "iml1515_reactions.csv", rxn_rows),
        "genbank": gb_path,
    }
    return paths


def test_load_and_screen_spotlight_candidates(tmp_path: Path) -> None:
    paths = _write_synthetic_stage5_workspace(tmp_path)
    records = load_candidate_gene_records(
        paths["comp_lb"],
        paths["comp_m9"],
        paths["mapping"],
        paths["mg1655"],
        paths["reactions"],
    )
    assert len(records) == 6
    pool_counts, shortlist = screen_spotlight_candidates(records, top_n_per_category=1)
    assert pool_counts == {
        "core_essential": 1,
        "condition_specific_m9": 1,
        "disagreement_model_dispensable_exp_defect": 1,
        "disagreement_model_essential_exp_no_defect": 1,
        "non_essential_redundant_gpr": 2,
    }
    assert len(shortlist) == 5
    by_cat = {r["candidate_category"]: r for r in shortlist}
    assert by_cat["core_essential"]["locus_tag"] == "b0001"
    assert by_cat["condition_specific_m9"]["locus_tag"] == "b0002"
    assert by_cat["disagreement_model_dispensable_exp_defect"]["locus_tag"] == "b0003"
    assert by_cat["disagreement_model_essential_exp_no_defect"]["locus_tag"] == "b0004"
    # b0005 has mean score -0.005 (closer to 0 than b0006 -0.20)
    assert by_cat["non_essential_redundant_gpr"]["locus_tag"] == "b0005"


def test_verify_cds_suitability_and_invalid_cases(tmp_path: Path) -> None:
    paths = _write_synthetic_stage5_workspace(tmp_path)
    cds = verify_cds_suitability(["b0001", "b0002", "b_bad", "b_missing"], paths["genbank"])
    assert cds["b0001"]["cds_valid_for_stage6"] is True
    assert cds["b0001"]["strand"] == "+"
    assert cds["b0002"]["cds_valid_for_stage6"] is True
    assert cds["b0002"]["strand"] == "-"
    assert cds["b_bad"]["cds_valid_for_stage6"] is False
    assert "b_missing" not in cds

    with pytest.raises(FileNotFoundError):
        verify_cds_suitability(["b0001"], tmp_path / "does_not_exist.gbff")


def test_build_spotlight_panel_validation_and_assembly(tmp_path: Path) -> None:
    paths = _write_synthetic_stage5_workspace(tmp_path)
    records = load_candidate_gene_records(
        paths["comp_lb"], paths["comp_m9"], paths["mapping"], paths["mg1655"], paths["reactions"]
    )
    cds = verify_cds_suitability(["b0001", "b0002", "b0003", "b0004", "b0005", "b0006"], paths["genbank"])

    specs = (
        PanelSelectionSpec("b0001", "core_essential", "core", "path", "cav", True, "ok"),
        PanelSelectionSpec("b0002", "condition_specific_m9", "cond", "path", "cav", True, "ok"),
        PanelSelectionSpec("b0003", "disagreement_model_dispensable_exp_defect", "c1", "path", "cav"),
        PanelSelectionSpec("b0004", "disagreement_model_essential_exp_no_defect", "c2", "path", "cav"),
        PanelSelectionSpec("b0005", "non_essential_redundant_gpr", "d1", "path", "cav"),
        PanelSelectionSpec("b0006", "non_essential_redundant_gpr", "d2", "path", "cav"),
    )
    panel = build_spotlight_panel(records, cds, specs)
    assert len(panel) == 6
    assert [r["locus_tag"] for r in panel] == ["b0001", "b0002", "b0003", "b0004", "b0005", "b0006"]
    assert sum(1 for r in panel if r["proposed_for_stage6_dna"]) == 2

    with pytest.raises(ValueError, match="6 to 8 genes"):
        build_spotlight_panel(records, cds, specs[:4])

    with pytest.raises(KeyError, match="not found"):
        build_spotlight_panel(
            records,
            cds,
            specs[:-1] + (PanelSelectionSpec("b9999", "non_essential_redundant_gpr", "x", "y", "z"),),
        )


def test_stage5_script_on_synthetic_inputs(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    paths = _write_synthetic_stage5_workspace(tmp_path)
    specs = (
        PanelSelectionSpec("b0001", "core_essential", "core", "path", "cav", True, "ok"),
        PanelSelectionSpec("b0002", "condition_specific_m9", "cond", "path", "cav", True, "ok"),
        PanelSelectionSpec("b0003", "disagreement_model_dispensable_exp_defect", "c1", "path", "cav"),
        PanelSelectionSpec("b0004", "disagreement_model_essential_exp_no_defect", "c2", "path", "cav"),
        PanelSelectionSpec("b0005", "non_essential_redundant_gpr", "d1", "path", "cav"),
        PanelSelectionSpec("b0006", "non_essential_redundant_gpr", "d2", "path", "cav"),
    )
    import select_spotlight_panel as s5_mod

    monkeypatch.setattr(s5_mod, "DEFAULT_SPOTLIGHT_SPECS", specs)
    tables_dir = tmp_path / "tables"
    reports_dir = tmp_path / "reports"
    exit_code = stage5_main(
        [
            "--comp-lb", str(paths["comp_lb"]),
            "--comp-m9", str(paths["comp_m9"]),
            "--mapping", str(paths["mapping"]),
            "--mg1655-genes", str(paths["mg1655"]),
            "--reactions", str(paths["reactions"]),
            "--genbank", str(paths["genbank"]),
            "--top-n", "2",
            "--tables-dir", str(tables_dir),
            "--reports-dir", str(reports_dir),
        ]
    )
    assert exit_code == 0
    assert (tables_dir / "spotlight_candidate_shortlist.csv").is_file()
    assert (tables_dir / "spotlight_panel.csv").is_file()
    report = reports_dir / "stage_07_spotlight_panel_report.md"
    assert report.is_file()
    text = report.read_text(encoding="utf-8")
    assert "b0001" in text and "b0004" in text and "Proposed Stage 8 DNA Mutation Candidates" in text
