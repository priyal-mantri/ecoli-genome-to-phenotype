"""Unit tests for Stage 4 experimental comparison, filtering, matching, and evaluation.

All tests use small synthetic CSV fixtures in ``tmp_path``.
"""

from __future__ import annotations

import csv
from pathlib import Path
import sys

import pytest

from ecoli_project.benchmarking import (
    ClassificationMetrics,
    ExperimentalDatasetSpec,
    analyze_condition_dependent_effects,
    analyze_operon_polarity_risk,
    build_binary_essentiality_evaluation,
    build_category_confusion_matrix,
    categorize_prediction_errors,
    classify_agreement,
    compute_classification_metrics,
    evaluate_by_gpr_category,
    load_experimental_dataset,
    match_knockouts_to_rousset,
    match_predictions_to_observations,
    prepare_rousset_cds_dataset,
    wilson_confidence_interval,
)
from ecoli_project.visualization import (
    plot_benchmark_comparison,
    plot_gc_skew,
    plot_knockout_growth_distribution,
)

_SCRIPTS_DIR = Path(__file__).resolve().parents[1] / "scripts"
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from run_experimental_comparison import run_stage4_comparison


def _write_csv(path: Path, rows: list[dict[str, object]]) -> Path:
    fieldnames = list(rows[0].keys())
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    return path


def _build_synthetic_stage4_fixtures(tmp_path: Path) -> dict[str, Path]:
    """Create small synthetic Stage 1, Phase 2, and Stage 3 CSV fixtures for Stage 4 testing."""
    exp_common = [
        # Matched essential in both
        {
            "table_s4_row": 1,
            "locus_tag": "b0001",
            "gene_symbol": "synE",
            "gene_type": "CDS",
            "strand": "+",
            "product": "essential enzyme",
            "condition": "LB_aerobic",
            "intervention": "CRISPRi_repression",
            "gene_score": -5.0,
            "score_category": "essential_strong_defect",
            "has_usable_measurement": "True",
            "is_control": "False",
            "is_duplicate_locus": "False",
            "duplicate_occurrence": 1,
            "sgrna_count_table_s3": 4,
            "sgrna_valid_table_s3": 4,
            "notes": "",
        },
        # Matched non-essential in LB, essential in M9 (condition-dependent)
        {
            "table_s4_row": 2,
            "locus_tag": "b0002",
            "gene_symbol": "synM9",
            "gene_type": "CDS",
            "strand": "+",
            "product": "amino acid biosynthesis",
            "condition": "LB_aerobic",
            "intervention": "CRISPRi_repression",
            "gene_score": 0.1,
            "score_category": "no_substantial_defect",
            "has_usable_measurement": "True",
            "is_control": "False",
            "is_duplicate_locus": "False",
            "duplicate_occurrence": 1,
            "sgrna_count_table_s3": 3,
            "sgrna_valid_table_s3": 3,
            "notes": "",
        },
        # Disagreement: model dispensable, exp essential
        {
            "table_s4_row": 3,
            "locus_tag": "b0003",
            "gene_symbol": "synD",
            "gene_type": "CDS",
            "strand": "-",
            "product": "redundant enzyme in model",
            "condition": "LB_aerobic",
            "intervention": "CRISPRi_repression",
            "gene_score": -4.2,
            "score_category": "essential_strong_defect",
            "has_usable_measurement": "True",
            "is_control": "False",
            "is_duplicate_locus": "False",
            "duplicate_occurrence": 1,
            "sgrna_count_table_s3": 3,
            "sgrna_valid_table_s3": 3,
            "notes": "",
        },
        # Duplicate CDS isoform row (must be filtered out)
        {
            "table_s4_row": 4,
            "locus_tag": "b0001",
            "gene_symbol": "synE",
            "gene_type": "CDS",
            "strand": "+",
            "product": "essential enzyme isoform 2",
            "condition": "LB_aerobic",
            "intervention": "CRISPRi_repression",
            "gene_score": -5.0,
            "score_category": "essential_strong_defect",
            "has_usable_measurement": "True",
            "is_control": "False",
            "is_duplicate_locus": "True",
            "duplicate_occurrence": 2,
            "sgrna_count_table_s3": 4,
            "sgrna_valid_table_s3": 4,
            "notes": "Duplicate occurrence 2",
        },
        # Missing / NaN experimental measurement (in model)
        {
            "table_s4_row": 5,
            "locus_tag": "b0004",
            "gene_symbol": "synNaN",
            "gene_type": "CDS",
            "strand": "+",
            "product": "missing score gene",
            "condition": "LB_aerobic",
            "intervention": "CRISPRi_repression",
            "gene_score": "",
            "score_category": "missing_measurement",
            "has_usable_measurement": "False",
            "is_control": "False",
            "is_duplicate_locus": "False",
            "duplicate_occurrence": 1,
            "sgrna_count_table_s3": 3,
            "sgrna_valid_table_s3": 0,
            "notes": "Missing NaN",
        },
        # Non-coding RNA (must be excluded from CDS metabolic comparison)
        {
            "table_s4_row": 6,
            "locus_tag": "b0005",
            "gene_symbol": "rnaX",
            "gene_type": "ncRNA",
            "strand": "+",
            "product": "noncoding RNA",
            "condition": "LB_aerobic",
            "intervention": "CRISPRi_repression",
            "gene_score": -4.0,
            "score_category": "essential_strong_defect",
            "has_usable_measurement": "True",
            "is_control": "False",
            "is_duplicate_locus": "False",
            "duplicate_occurrence": 1,
            "sgrna_count_table_s3": 2,
            "sgrna_valid_table_s3": 2,
            "notes": "",
        },
        # Control row (must be excluded)
        {
            "table_s4_row": 7,
            "locus_tag": "control",
            "gene_symbol": "control",
            "gene_type": "control",
            "strand": "",
            "product": "",
            "condition": "LB_aerobic",
            "intervention": "CRISPRi_repression",
            "gene_score": 0.0,
            "score_category": "control_baseline",
            "has_usable_measurement": "False",
            "is_control": "True",
            "is_duplicate_locus": "False",
            "duplicate_occurrence": 1,
            "sgrna_count_table_s3": 0,
            "sgrna_valid_table_s3": 0,
            "notes": "",
        },
        # Experimental CDS absent from model
        {
            "table_s4_row": 8,
            "locus_tag": "b9001",
            "gene_symbol": "nonMet",
            "gene_type": "CDS",
            "strand": "-",
            "product": "ribosomal protein",
            "condition": "LB_aerobic",
            "intervention": "CRISPRi_repression",
            "gene_score": -5.5,
            "score_category": "essential_strong_defect",
            "has_usable_measurement": "True",
            "is_control": "False",
            "is_duplicate_locus": "False",
            "duplicate_occurrence": 1,
            "sgrna_count_table_s3": 4,
            "sgrna_valid_table_s3": 4,
            "notes": "",
        },
    ]

    m9_rows = [dict(r, condition="M9_glucose_aerobic") for r in exp_common]
    # Make b0002 essential in M9 experimentally
    m9_rows[1]["gene_score"] = -4.5
    m9_rows[1]["score_category"] = "essential_strong_defect"

    exp_lb = _write_csv(tmp_path / "rousset_lb.csv", exp_common)
    exp_m9 = _write_csv(tmp_path / "rousset_m9.csv", m9_rows)

    ko_lb_rows = [
        {
            "gene_id": "b0001",
            "condition": "LB_aerobic",
            "wildtype_growth": 2.0,
            "mutant_growth": 0.0,
            "relative_growth": 0.0,
            "solver_status": "optimal",
            "locus_tag": "b0001",
            "gene_symbol": "synE",
            "knockout_status": "evaluated_optimal",
            "pct_growth_reduction": 100.0,
            "predicted_phenotype": "essential_no_growth",
            "error_message": "",
        },
        {
            "gene_id": "b0002",
            "condition": "LB_aerobic",
            "wildtype_growth": 2.0,
            "mutant_growth": 2.0,
            "relative_growth": 1.0,
            "solver_status": "optimal",
            "locus_tag": "b0002",
            "gene_symbol": "synM9",
            "knockout_status": "evaluated_optimal",
            "pct_growth_reduction": 0.0,
            "predicted_phenotype": "no_substantial_effect",
            "error_message": "",
        },
        {
            "gene_id": "b0003",
            "condition": "LB_aerobic",
            "wildtype_growth": 2.0,
            "mutant_growth": 2.0,
            "relative_growth": 1.0,
            "solver_status": "optimal",
            "locus_tag": "b0003",
            "gene_symbol": "synD",
            "knockout_status": "evaluated_optimal",
            "pct_growth_reduction": 0.0,
            "predicted_phenotype": "no_substantial_effect",
            "error_message": "",
        },
        {
            "gene_id": "b0004",
            "condition": "LB_aerobic",
            "wildtype_growth": 2.0,
            "mutant_growth": 0.0,
            "relative_growth": 0.0,
            "solver_status": "optimal",
            "locus_tag": "b0004",
            "gene_symbol": "synNaN",
            "knockout_status": "evaluated_optimal",
            "pct_growth_reduction": 100.0,
            "predicted_phenotype": "essential_no_growth",
            "error_message": "",
        },
        {
            "gene_id": "b4104",
            "condition": "LB_aerobic",
            "wildtype_growth": 2.0,
            "mutant_growth": 2.0,
            "relative_growth": 1.0,
            "solver_status": "optimal",
            "locus_tag": "b4104",
            "gene_symbol": "phnE",
            "knockout_status": "evaluated_optimal",
            "pct_growth_reduction": 0.0,
            "predicted_phenotype": "no_substantial_effect",
            "error_message": "",
        },
    ]
    ko_m9_rows = [dict(r, condition="M9_glucose_aerobic", wildtype_growth=0.9) for r in ko_lb_rows]
    # Make b0002 essential in M9 computationally too
    ko_m9_rows[1]["mutant_growth"] = 0.0
    ko_m9_rows[1]["relative_growth"] = 0.0
    ko_m9_rows[1]["pct_growth_reduction"] = 100.0
    ko_m9_rows[1]["predicted_phenotype"] = "essential_no_growth"

    ko_lb = _write_csv(tmp_path / "ko_lb.csv", ko_lb_rows)
    ko_m9 = _write_csv(tmp_path / "ko_m9.csv", ko_m9_rows)

    mapping_rows = [
        {"reference_locus_tag": "b0001", "model_gene_id": "b0001", "mapping_status": "matched_locus_tag", "reference_has_cds": "True", "reference_is_pseudo": "False", "notes": ""},
        {"reference_locus_tag": "b0002", "model_gene_id": "b0002", "mapping_status": "matched_locus_tag", "reference_has_cds": "True", "reference_is_pseudo": "False", "notes": ""},
        {"reference_locus_tag": "b0003", "model_gene_id": "b0003", "mapping_status": "matched_locus_tag", "reference_has_cds": "True", "reference_is_pseudo": "False", "notes": ""},
        {"reference_locus_tag": "b0004", "model_gene_id": "b0004", "mapping_status": "matched_locus_tag", "reference_has_cds": "True", "reference_is_pseudo": "False", "notes": ""},
        {"reference_locus_tag": "", "model_gene_id": "b4104", "mapping_status": "model_only_not_in_reference", "reference_has_cds": "", "reference_is_pseudo": "", "notes": "b4104 pseudogene split in reference"},
    ]
    mapping_csv = _write_csv(tmp_path / "mapping.csv", mapping_rows)

    gpr_csv = _write_csv(
        tmp_path / "gpr.csv",
        [
            {"reaction_id": "R1", "gpr_category": "single_gene", "subsystem": "Core", "gene_ids": "b0001"},
            {"reaction_id": "R2", "gpr_category": "isoenzymes_or", "subsystem": "Core", "gene_ids": "b0003"},
        ],
    )
    return {
        "exp_lb": exp_lb,
        "exp_m9": exp_m9,
        "ko_lb": ko_lb,
        "ko_m9": ko_m9,
        "mapping": mapping_csv,
        "gpr": gpr_csv,
    }


def test_benchmarking_and_visualization_imports() -> None:
    assert ClassificationMetrics is not None
    assert callable(match_predictions_to_observations)
    assert callable(categorize_prediction_errors)
    assert callable(plot_gc_skew)
    assert callable(plot_knockout_growth_distribution)
    assert callable(plot_benchmark_comparison)


def test_evaluation_input_validation_and_metrics() -> None:
    with pytest.raises(ValueError):
        compute_classification_metrics([True, False], [True])

    with pytest.raises(ValueError):
        compute_classification_metrics([], [])

    metrics = compute_classification_metrics(
        [True, True, False, False],
        [True, False, True, False],
    )
    assert (metrics.tp, metrics.fp, metrics.tn, metrics.fn) == (1, 1, 1, 1)
    assert metrics.precision == pytest.approx(0.5)
    assert metrics.recall == pytest.approx(0.5)
    assert metrics.specificity == pytest.approx(0.5)
    assert metrics.balanced_accuracy == pytest.approx(0.5)


def test_missing_experimental_dataset_raises_file_not_found(tmp_path: Path) -> None:
    spec = ExperimentalDatasetSpec(
        name="synthetic_dataset",
        strain="MG1655",
        medium="synthetic_medium",
        source="synthetic_unit_test",
        retrieval_date="2026-12-02",
        identifier_column="gene_id",
        phenotype_column="essential",
    )
    with pytest.raises(FileNotFoundError):
        load_experimental_dataset(tmp_path / "missing_dataset.csv", spec)


def test_rousset_cds_filtering_excludes_non_cds_duplicates_and_missing(tmp_path: Path) -> None:
    fx = _build_synthetic_stage4_fixtures(tmp_path)
    prep = prepare_rousset_cds_dataset(fx["exp_lb"])
    c = prep["counts"]

    assert c["total_rows"] == 8
    assert c["excluded_control"] == 1
    assert c["excluded_non_cds"] == 1  # b0005 ncRNA excluded
    assert c["excluded_duplicate_cds"] == 1  # b0001 occurrence 2 excluded
    assert c["excluded_missing_cds"] == 1  # b0004 NaN excluded
    assert c["usable_unique_cds"] == 4  # b0001, b0002, b0003, b9001
    assert "b0005" not in prep["usable_by_locus"]
    assert "b0004" not in prep["usable_by_locus"]


def test_stage4_matching_confusion_and_outputs(tmp_path: Path) -> None:
    fx = _build_synthetic_stage4_fixtures(tmp_path)
    matched_lb = match_knockouts_to_rousset(fx["ko_lb"], fx["exp_lb"], fx["mapping"], "LB_aerobic")
    counts = matched_lb["counts"]

    assert counts["matched_genes"] == 3  # b0001, b0002, b0003
    assert counts["model_unmatched_missing_exp_score"] == 1  # b0004
    assert counts["model_unmatched_reference_unmapped"] == 1  # b4104
    assert counts["experimental_usable_cds_not_in_model"] == 1  # b9001

    assert classify_agreement("essential_strong_defect", "essential_no_growth") == "agree_essential"
    assert classify_agreement("essential_strong_defect", "no_substantial_effect") == "disagree_model_dispensable_exp_defect"

    annotated = categorize_prediction_errors(matched_lb["matched_rows"], gpr_summary=fx["gpr"])
    by_id = {r["gene_id"]: r for r in annotated}
    assert by_id["b0001"]["agreement_category"] == "agree_essential"
    assert by_id["b0002"]["agreement_category"] == "agree_non_essential"
    assert by_id["b0003"]["agreement_category"] == "disagree_model_dispensable_exp_defect"

    cm_3x4 = build_category_confusion_matrix(annotated)
    assert cm_3x4[-1]["row_total"] == 3
    ev = build_binary_essentiality_evaluation(annotated)
    assert ev["metrics_all_matched"].tp == 1
    assert ev["metrics_all_matched"].fn == 1  # b0003
    assert ev["metrics_all_matched"].tn == 1  # b0002

    # Full pipeline output check
    out = run_stage4_comparison(
        ko_lb_csv=fx["ko_lb"],
        ko_m9_csv=fx["ko_m9"],
        exp_lb_csv=fx["exp_lb"],
        exp_m9_csv=fx["exp_m9"],
        mapping_csv=fx["mapping"],
        gpr_summary_csv=fx["gpr"],
        processed_dir=tmp_path / "processed",
        tables_dir=tmp_path / "tables",
        reports_dir=tmp_path / "reports",
    )
    assert out["condition_dependent_count"] == 1  # b0002 concordant M9-specific
    for p_str in out["outputs"].values():
        p = Path(p_str)
        assert p.is_file() and p.stat().st_size > 0


def test_evaluate_by_gpr_category_handles_degenerate_and_small_strata() -> None:
    """Stratified GPR evaluation computes exact metrics and flags insufficient/degenerate strata."""
    rows = []
    # 10 single_gene rows: 4 TP, 1 FP, 4 TN, 1 FN -> sufficient
    for i in range(4):
        rows.append({"gpr_categories": "single_gene", "exp_phenotype_category": "essential_strong_defect", "predicted_phenotype_category": "essential_no_growth"})
    rows.append({"gpr_categories": "single_gene", "exp_phenotype_category": "no_substantial_defect", "predicted_phenotype_category": "essential_no_growth"})
    for i in range(4):
        rows.append({"gpr_categories": "single_gene", "exp_phenotype_category": "no_substantial_defect", "predicted_phenotype_category": "no_substantial_effect"})
    rows.append({"gpr_categories": "single_gene", "exp_phenotype_category": "essential_strong_defect", "predicted_phenotype_category": "no_substantial_effect"})

    # 10 isoenzymes_or rows: 0 model positives -> degenerate_class_distribution (Precision = NA)
    for i in range(8):
        rows.append({"gpr_categories": "isoenzymes_or", "exp_phenotype_category": "no_substantial_defect", "predicted_phenotype_category": "no_substantial_effect"})
    for i in range(2):
        rows.append({"gpr_categories": "isoenzymes_or", "exp_phenotype_category": "essential_strong_defect", "predicted_phenotype_category": "no_substantial_effect"})

    # 3 rare pleiotropic rows -> insufficient_small_sample
    for i in range(3):
        rows.append({"gpr_categories": "complex_and;isoenzymes_or", "exp_phenotype_category": "no_substantial_defect", "predicted_phenotype_category": "no_substantial_effect"})

    out = evaluate_by_gpr_category(rows, "LB_aerobic", min_group_size=10, min_primary_tier_size=10)
    by_scope_cat = {(r["scope"], r["gpr_category"]): r for r in out}

    sg = by_scope_cat[("exact_gpr_signature", "single_gene")]
    assert sg["n_genes"] == 10
    assert sg["precision"] == pytest.approx(0.8)
    assert sg["recall"] == pytest.approx(0.8)
    assert sg["specificity"] == pytest.approx(0.8)
    assert sg["balanced_accuracy"] == pytest.approx(0.8)
    assert sg["sufficiency_status"] == "sufficient"

    iso = by_scope_cat[("exact_gpr_signature", "isoenzymes_or")]
    assert iso["precision"] == "NA"
    assert iso["recall"] == pytest.approx(0.0)
    assert iso["sufficiency_status"] == "degenerate_class_distribution"

    rare = by_scope_cat[("exact_gpr_signature", "complex_and;isoenzymes_or")]
    assert rare["sufficiency_status"] == "insufficient_small_sample"
    assert ("primary_gpr_tier", "other_multi_gpr_pleiotropic") in by_scope_cat


def test_analyze_operon_polarity_risk_forward_and_reverse_strands() -> None:
    """Polarity indicator respects strand orientation, intergenic distance, and enrichment counts."""
    genes = [
        # + strand: b0001 (0..99) -> 20bp -> b0002 (120..219, strong defect)
        {"locus_tag": "b0001", "gene_symbol": "g1", "start": "1", "end": "100", "strand": "+", "product": "u1"},
        {"locus_tag": "b0002", "gene_symbol": "g2", "start": "121", "end": "220", "strand": "+", "product": "ess2"},
        # - strand: b0003 (300..399, strong defect) <- 30bp <- b0004 (430..529, discordant)
        {"locus_tag": "b0003", "gene_symbol": "g3", "start": "300", "end": "399", "strand": "-", "product": "ess3"},
        {"locus_tag": "b0004", "gene_symbol": "g4", "start": "430", "end": "529", "strand": "-", "product": "u4"},
        # + strand non-discordant neutral gene -> distant downstream (+ strand, 250bp away)
        {"locus_tag": "b0005", "gene_symbol": "g5", "start": "600", "end": "699", "strand": "+", "product": "u5"},
        {"locus_tag": "b0006", "gene_symbol": "g6", "start": "950", "end": "1049", "strand": "+", "product": "ess6"},
    ]
    exp_map = {
        "b0001": {"has_usable_measurement": "True", "gene_score": "-4.0", "score_category": "essential_strong_defect"},
        "b0002": {"has_usable_measurement": "True", "gene_score": "-5.0", "score_category": "essential_strong_defect"},
        "b0003": {"has_usable_measurement": "True", "gene_score": "-6.0", "score_category": "essential_strong_defect"},
        "b0004": {"has_usable_measurement": "True", "gene_score": "-4.5", "score_category": "essential_strong_defect"},
        "b0005": {"has_usable_measurement": "True", "gene_score": "0.1", "score_category": "no_substantial_defect"},
        "b0006": {"has_usable_measurement": "True", "gene_score": "-4.0", "score_category": "essential_strong_defect"},
    }
    matched = [
        {
            "gene_id": "b0001", "locus_tag": "b0001", "gene_symbol": "g1",
            "exp_gene_score": -4.0, "relative_growth": 1.0,
            "agreement_category": "disagree_model_dispensable_exp_defect",
            "gpr_categories": "isoenzymes_or", "subsystems": "Test",
        },
        {
            "gene_id": "b0004", "locus_tag": "b0004", "gene_symbol": "g4",
            "exp_gene_score": -4.5, "relative_growth": 1.0,
            "agreement_category": "disagree_model_dispensable_exp_defect",
            "gpr_categories": "single_gene", "subsystems": "Test",
        },
        {
            "gene_id": "b0005", "locus_tag": "b0005", "gene_symbol": "g5",
            "exp_gene_score": 0.1, "relative_growth": 1.0,
            "agreement_category": "agree_non_essential",
            "gpr_categories": "single_gene", "subsystems": "Test",
        },
        {
            "gene_id": "b0003", "locus_tag": "b0003", "gene_symbol": "g3",
            "exp_gene_score": -6.0, "relative_growth": 0.0,
            "agreement_category": "agree_essential",
            "gpr_categories": "single_gene", "subsystems": "Test",
        },
    ]

    res = analyze_operon_polarity_risk(matched, genes, exp_map, "LB_aerobic", max_intergenic_bp=100)
    by_lt = {r["locus_tag"]: r for r in res["discordant_cases"]}
    assert by_lt["b0001"]["intergenic_gap_bp"] == 20
    assert by_lt["b0001"]["potential_polarity_flag"] is True
    assert by_lt["b0004"]["downstream_locus_tag"] == "b0003"
    assert by_lt["b0004"]["intergenic_gap_bp"] == 30
    assert by_lt["b0004"]["potential_polarity_flag"] is True

    by_sum = {
        (r["intergenic_threshold"], r["stratum"]): r for r in res["summary_rows"]
    }
    assert by_sum[("<= 100 bp", "disagree_model_dispensable_exp_defect")]["flagged_count"] == 2
    assert by_sum[("<= 100 bp", "disagree_model_dispensable_exp_defect")]["comparison_group"] == "vs_agree_essential"
    assert by_sum[("<= 100 bp", "agree_essential")]["comparison_group"] == "primary_control_concordant_essential"
    assert by_sum[("<= 100 bp", "agree_non_essential")]["flagged_count"] == 0
    assert by_sum[("any_same_strand", "agree_non_essential")]["flagged_count"] == 1
    assert by_sum[("<= 50 bp", "agree_essential")]["n_genes"] == 1

    lo, hi = wilson_confidence_interval(19, 65)
    assert 0.18 < lo < 0.21 and 0.40 < hi < 0.43
