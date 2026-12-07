"""Unit tests for Phase 2 metabolic model loading, GPR, mapping, and validation.

All tests use small, self-contained synthetic COBRApy models in ``tmp_path`` and
never depend on downloading iML1515 from the internet.
"""

from __future__ import annotations

import csv
from pathlib import Path
import sys

import cobra
from cobra import Metabolite, Model, Reaction
import pytest

from ecoli_project.metabolic_model import (
    ModelSummary,
    analyze_functional_areas,
    audit_reaction_balance,
    build_genome_model_mapping_table,
    check_baseline_feasibility,
    classify_gpr_rule,
    compute_gpr_summary_metrics,
    evaluate_gpr_boolean,
    extract_compartment_table,
    extract_gene_table,
    extract_metabolite_table,
    extract_reaction_table,
    inspect_biomass_objective,
    load_metabolic_model,
    map_genome_to_model_genes,
    parse_gpr_ast_metrics,
    run_structural_checks,
    summarize_gpr_relationships,
    summarize_model,
    summarize_reaction_bounds,
    summarize_subsystems,
)

_SCRIPTS_DIR = Path(__file__).resolve().parents[1] / "scripts"
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from analyze_gpr_relationships import run_gpr_analysis
from inspect_metabolic_model import run_model_inspection
from map_model_genes import run_gene_mapping
from validate_metabolic_model import run_model_validation


def _build_synthetic_model() -> Model:
    """Create a small, mass/charge-balanced synthetic metabolic model for testing."""
    model = Model("SYNTH_MODEL")
    model.compartments = {"c": "cytosol", "e": "extracellular"}

    glc_e = Metabolite("glc__D_e", formula="C6H12O6", charge=0, compartment="e", name="D-Glucose")
    glc_c = Metabolite("glc__D_c", formula="C6H12O6", charge=0, compartment="c", name="D-Glucose")
    atp_c = Metabolite("atp_c", formula="C10H12N5O13P3", charge=-4, compartment="c", name="ATP")
    adp_c = Metabolite("adp_c", formula="C10H12N5O10P2", charge=-3, compartment="c", name="ADP")
    g6p_c = Metabolite("g6p_c", formula="C6H11O9P", charge=-2, compartment="c", name="D-Glucose 6-phosphate")
    h_c = Metabolite("h_c", formula="H", charge=1, compartment="c", name="H+")
    pyr_c = Metabolite("pyr_c", formula="C3H3O3", charge=-1, compartment="c", name="Pyruvate")
    biomass_c = Metabolite("biomass_c", formula="", charge=None, compartment="c", name="Biomass")

    ex_glc = Reaction("EX_glc__D_e", name="Glucose exchange", lower_bound=-10.0, upper_bound=1000.0)
    ex_glc.add_metabolites({glc_e: -1.0})
    ex_glc.annotation = {"sbo": "SBO:0000627"}

    glc_t = Reaction("GLCt", name="Glucose transport", lower_bound=0.0, upper_bound=1000.0)
    glc_t.add_metabolites({glc_e: -1.0, glc_c: 1.0})
    glc_t.gene_reaction_rule = "b0001 and b0002"
    glc_t.subsystem = "Transport"
    glc_t.annotation = {"sbo": "SBO:0000185"}

    hex1 = Reaction("HEX1", name="Hexokinase", lower_bound=0.0, upper_bound=1000.0)
    hex1.add_metabolites({glc_c: -1.0, atp_c: -1.0, g6p_c: 1.0, adp_c: 1.0, h_c: 1.0})
    hex1.gene_reaction_rule = "b0003 or b0004"
    hex1.subsystem = "Glycolysis/Gluconeogenesis"
    hex1.annotation = {"sbo": "SBO:0000176"}

    # Reversible reaction using mixed AND/OR GPR rule (produces 2 ATP so net ATP > 0)
    pyr_syn = Reaction("PYRS", name="Synthetic pyruvate conversion", lower_bound=-1000.0, upper_bound=1000.0)
    pyr_syn.add_metabolites({g6p_c: -1.0, adp_c: -2.0, h_c: -2.0, pyr_c: 2.0, atp_c: 2.0})
    # Note: deliberately imbalanced to verify stoichiometric auditing catches it
    pyr_syn.gene_reaction_rule = "(b0001 and b0005) or b0006"
    pyr_syn.subsystem = "Pyruvate Metabolism"

    # Reverse-only and blocked reactions for bounds coverage testing
    rev_only = Reaction("REV1", name="Reverse-only test", lower_bound=-5.0, upper_bound=0.0)
    rev_only.add_metabolites({glc_c: -1.0, g6p_c: 1.0})  # imbalanced intentionally
    rev_only.gene_reaction_rule = "b0007"

    blocked = Reaction("BLK1", name="Blocked test", lower_bound=0.0, upper_bound=0.0)
    blocked.add_metabolites({glc_c: -1.0, glc_e: 1.0})
    blocked.gene_reaction_rule = ""

    biomass = Reaction("BIOMASS_SYNTH", name="Synthetic biomass", lower_bound=0.0, upper_bound=1000.0)
    biomass.add_metabolites({pyr_c: -2.0, atp_c: -1.0, adp_c: 1.0, h_c: 1.0, biomass_c: 1.0})
    biomass.annotation = {"sbo": "SBO:0000629"}

    ex_bio = Reaction("DM_biomass_c", name="Biomass demand", lower_bound=0.0, upper_bound=1000.0)
    ex_bio.add_metabolites({biomass_c: -1.0})
    ex_bio.annotation = {"sbo": "SBO:0000628"}

    model.add_reactions([ex_glc, glc_t, hex1, pyr_syn, rev_only, blocked, biomass, ex_bio])
    model.objective = "BIOMASS_SYNTH"
    return model


def _write_synthetic_genome_csv(path: Path, duplicate_locus: bool = False) -> Path:
    """Create a small synthetic Phase 1 mg1655_genes.csv fixture."""
    rows = [
        {
            "locus_tag": "b0001",
            "old_locus_tag": "",
            "gene_symbol": "synA",
            "feature_types": "gene;CDS",
            "has_cds": "True",
            "start": "1",
            "end": "300",
            "length_bp": "300",
            "strand": "+",
            "is_pseudo": "False",
            "product": "synthetic transporter subunit A",
            "protein_id": "SYN1",
            "db_xref": "",
        },
        {
            "locus_tag": "b0002",
            "old_locus_tag": "",
            "gene_symbol": "synB",
            "feature_types": "gene;CDS",
            "has_cds": "True",
            "start": "301",
            "end": "600",
            "length_bp": "300",
            "strand": "+",
            "is_pseudo": "False",
            "product": "synthetic transporter subunit B",
            "protein_id": "SYN2",
            "db_xref": "",
        },
        {
            "locus_tag": "b0003",
            "old_locus_tag": "",
            "gene_symbol": "hxkA",
            "feature_types": "gene;CDS",
            "has_cds": "True",
            "start": "601",
            "end": "900",
            "length_bp": "300",
            "strand": "-",
            "is_pseudo": "False",
            "product": "synthetic hexokinase 1",
            "protein_id": "SYN3",
            "db_xref": "",
        },
        {
            "locus_tag": "b9999",
            "old_locus_tag": "",
            "gene_symbol": "regX",
            "feature_types": "gene;CDS",
            "has_cds": "True",
            "start": "901",
            "end": "1200",
            "length_bp": "300",
            "strand": "+",
            "is_pseudo": "False",
            "product": "synthetic non-metabolic regulator",
            "protein_id": "SYN99",
            "db_xref": "",
        },
    ]
    if duplicate_locus:
        rows.append(dict(rows[0]))

    fieldnames = list(rows[0].keys())
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    return path


def test_metabolic_model_module_imports() -> None:
    assert ModelSummary is not None
    assert callable(load_metabolic_model)
    assert callable(summarize_model)
    assert callable(classify_gpr_rule)
    assert callable(summarize_gpr_relationships)
    assert callable(map_genome_to_model_genes)


def test_model_loading_errors_and_sbml_json_roundtrip(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError):
        load_metabolic_model(tmp_path / "nonexistent_model.xml")

    empty_file = tmp_path / "empty.xml"
    empty_file.write_text("", encoding="utf-8")
    with pytest.raises(ValueError):
        load_metabolic_model(empty_file)

    bad_file = tmp_path / "synthetic_model.txt"
    bad_file.write_text("synthetic placeholder", encoding="utf-8")
    with pytest.raises(ValueError):
        load_metabolic_model(bad_file)

    model = _build_synthetic_model()
    sbml_path = tmp_path / "synthetic.xml"
    json_path = tmp_path / "synthetic.json"
    cobra.io.write_sbml_model(model, str(sbml_path))
    cobra.io.save_json_model(model, str(json_path))

    loaded_sbml = load_metabolic_model(sbml_path)
    loaded_json = load_metabolic_model(json_path)
    assert loaded_sbml.id == "SYNTH_MODEL"
    assert len(loaded_sbml.reactions) == len(model.reactions)
    assert len(loaded_json.genes) == len(model.genes)


def test_model_statistics_and_entity_extraction() -> None:
    model = _build_synthetic_model()
    summary = summarize_model(model)
    assert summary.model_id == "SYNTH_MODEL"
    assert summary.num_genes == 7
    assert summary.unique_genes == 7
    assert summary.num_reactions == 8
    assert summary.unique_reactions == 8
    assert summary.num_metabolites == 8
    assert summary.compartments == ("c", "e")

    genes = extract_gene_table(model)
    assert len(genes) == 7
    b0001 = next(g for g in genes if g["gene_id"] == "b0001")
    assert b0001["num_reactions"] == 2
    assert "GLCt" in b0001["reaction_ids"]

    reactions = extract_reaction_table(model)
    assert len(reactions) == 8
    hex1 = next(r for r in reactions if r["reaction_id"] == "HEX1")
    assert hex1["direction"] == "forward_only"
    assert "glc__D_c" in hex1["reactants"]
    assert "g6p_c" in hex1["products"]

    metabolites = extract_metabolite_table(model)
    assert len(metabolites) == 8
    glc_c = next(m for m in metabolites if m["metabolite_id"] == "glc__D_c")
    assert glc_c["formula"] == "C6H12O6"
    assert glc_c["charge"] == 0
    assert glc_c["compartment"] == "c"

    compartments = extract_compartment_table(model)
    assert [c["compartment_id"] for c in compartments] == ["c", "e"]


def test_gpr_parsing_and_boolean_evaluation() -> None:
    with pytest.raises(TypeError):
        classify_gpr_rule(123)  # type: ignore[arg-type]

    assert classify_gpr_rule("") == "no_gpr"
    assert classify_gpr_rule("b0001") == "single_gene"
    assert classify_gpr_rule("b0001 and b0002") == "complex_and"
    assert classify_gpr_rule("b0003 or b0004") == "isoenzymes_or"
    assert classify_gpr_rule("(b0001 and b0005) or b0006") == "mixed_and_or"

    ast_metrics = parse_gpr_ast_metrics("(b0001 and b0005) or b0006")
    assert ast_metrics["has_and"] is True
    assert ast_metrics["has_or"] is True
    assert ast_metrics["ast_depth"] == 2
    assert ast_metrics["is_complex_expression"] is True

    # Deletion semantics
    assert evaluate_gpr_boolean("", {"b0001"}) is True
    assert evaluate_gpr_boolean("b0001 and b0002", {"b0001"}) is False
    assert evaluate_gpr_boolean("b0003 or b0004", {"b0003"}) is True
    assert evaluate_gpr_boolean("b0003 or b0004", {"b0003", "b0004"}) is False
    assert evaluate_gpr_boolean("(b0001 and b0005) or b0006", {"b0001"}) is True
    assert evaluate_gpr_boolean("(b0001 and b0005) or b0006", {"b0001", "b0006"}) is False

    model = _build_synthetic_model()
    gpr_rows = summarize_gpr_relationships(model)
    metrics = compute_gpr_summary_metrics(model, gpr_rows=gpr_rows)
    assert metrics["total_reactions"] == 8
    assert metrics["reactions_with_gpr"] == 4
    assert metrics["reactions_without_gpr"] == 4
    assert metrics["gpr_only_and"] == 1
    assert metrics["gpr_only_or"] == 1
    assert metrics["gpr_combined_and_or"] == 1
    assert metrics["gpr_single_gene"] == 1
    assert metrics["genes_associated_with_multiple_reactions"] == 1


def test_genome_to_model_gene_mapping_and_ambiguity(tmp_path: Path) -> None:
    coverage = map_genome_to_model_genes({"b0001", "b0002", "b9999"}, {"b0001", "s0001"})
    assert coverage["matched"] == {"b0001"}
    assert coverage["genome_only"] == {"b0002", "b9999"}
    assert coverage["model_only"] == {"s0001"}

    model = _build_synthetic_model()
    genome_csv = _write_synthetic_genome_csv(tmp_path / "mg1655_genes.csv")
    rows, stats = build_genome_model_mapping_table(genome_csv, model)

    assert stats["total_reference_loci"] == 4
    assert stats["total_model_genes"] == 7
    assert stats["matched_genes"] == 3  # b0001, b0002, b0003
    assert stats["unmatched_model_genes"] == 4  # b0004, b0005, b0006, b0007
    assert stats["reference_genes_absent_from_model"] == 1  # b9999
    assert stats["ambiguous_or_duplicate_mappings"] == 0
    assert stats["model_gene_mapping_pct"] == pytest.approx(3 / 7 * 100.0)

    # Duplicate locus_tag in reference CSV is flagged as ambiguous_duplicate
    dup_csv = _write_synthetic_genome_csv(tmp_path / "dup_genes.csv", duplicate_locus=True)
    dup_rows, dup_stats = build_genome_model_mapping_table(dup_csv, model)
    assert dup_stats["ambiguous_or_duplicate_mappings"] == 1
    b0001_row = next(r for r in dup_rows if r["reference_locus_tag"] == "b0001")
    assert b0001_row["mapping_status"] == "ambiguous_duplicate"


def test_quality_checks_balance_bounds_biomass_and_feasibility() -> None:
    model = _build_synthetic_model()

    structural = run_structural_checks(model)
    assert structural["duplicate_gene_ids"] == []
    assert structural["duplicate_reaction_ids"] == []
    assert structural["reactions_without_metabolites"] == []
    assert structural["reactions_with_invalid_bounds"] == []
    assert structural["missing_metabolite_formulas"] == 1  # biomass_c

    # Confirm invalid bounds detection (bypassing COBRApy setter validation as could occur in malformed inputs)
    blk = model.reactions.get_by_id("BLK1")
    blk._lower_bound = 5.0
    blk._upper_bound = 1.0
    invalid_struct = run_structural_checks(model)
    assert "BLK1" in invalid_struct["reactions_with_invalid_bounds"]
    blk._lower_bound = 0.0
    blk._upper_bound = 0.0

    _, bal_summary = audit_reaction_balance(model)
    assert bal_summary["balanced_internal_reactions"] == 3  # GLCt, HEX1, BLK1
    assert bal_summary["imbalanced_internal_reactions"] == 2  # PYRS, REV1
    assert set(bal_summary["imbalanced_reaction_ids"]) == {"PYRS", "REV1"}

    bounds = summarize_reaction_bounds(model)
    assert bounds["forward_only"] == 4  # GLCt, HEX1, BIOMASS_SYNTH, EX_biomass_c
    assert bounds["reversible"] == 2  # EX_glc__D_e, PYRS
    assert bounds["reverse_only"] == 1  # REV1
    assert bounds["blocked_zero_bounds"] == 1  # BLK1

    biomass = inspect_biomass_objective(model)
    assert biomass["active_objective_reactions"][0]["reaction_id"] == "BIOMASS_SYNTH"
    assert biomass["active_objective_reactions"][0]["objective_coefficient"] == pytest.approx(1.0)

    # Baseline feasibility: growth succeeds on synthetic glucose medium
    feas = check_baseline_feasibility(model)
    assert feas["is_feasible"] is True
    assert feas["supports_positive_biomass_growth"] is True
    assert feas["objective_value"] > 0.0

    # Blocking glucose uptake yields zero growth
    blocked_model = model.copy()
    blocked_model.reactions.get_by_id("EX_glc__D_e").lower_bound = 0.0
    zero_feas = check_baseline_feasibility(blocked_model)
    assert zero_feas["is_feasible"] is True
    assert zero_feas["supports_positive_biomass_growth"] is False
    assert zero_feas["objective_value"] == pytest.approx(0.0)


def test_phase2_pipeline_output_file_generation(tmp_path: Path) -> None:
    model = _build_synthetic_model()
    genome_csv = _write_synthetic_genome_csv(tmp_path / "mg1655_genes.csv")

    processed_dir = tmp_path / "processed"
    tables_dir = tmp_path / "tables"
    figures_dir = tmp_path / "figures"
    reports_dir = tmp_path / "reports"

    insp = run_model_inspection(model, processed_dir, tables_dir, figures_dir)
    gpr = run_gpr_analysis(model, processed_dir, tables_dir, figures_dir, reports_dir)
    mapping = run_gene_mapping(model, genome_csv, processed_dir, tables_dir, figures_dir)
    validation = run_model_validation(model, tables_dir)

    for output_group in (insp["outputs"], gpr["outputs"], mapping["outputs"], validation["outputs"]):
        for file_path in output_group.values():
            p = Path(file_path)
            assert p.is_file(), f"Missing expected output: {p}"
            assert p.stat().st_size > 0, f"Empty output file: {p}"

    assert len(summarize_subsystems(model)) >= 1
    assert analyze_functional_areas(model)["exchange_count"] == 1
    assert analyze_functional_areas(model)["demand_count"] == 1
