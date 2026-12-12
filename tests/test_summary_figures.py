"""Unit tests for Stage 1-10 publication summary figure generation."""

from __future__ import annotations

import csv
from pathlib import Path

import pytest

from ecoli_project.visualization.summary_plots import (
    plot_dna_rna_mutation_summary,
    plot_experimental_validation_summary,
    plot_gpr_category_performance,
    plot_knockout_sweep_summary,
    plot_operon_polarity_analysis,
    plot_unknown_gene_profiles,
)


def _write_csv(path: Path, fieldnames: list[str], rows: list[list[object]]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(fieldnames)
        writer.writerows(rows)
    return path


def test_knockout_sweep_summary_generates_png_and_svg(tmp_path: Path) -> None:
    """plot_knockout_sweep_summary renders PNG and SVG from synthetic summary counts."""
    summary_csv = _write_csv(
        tmp_path / "ko_summary.csv",
        ["scope", "category", "gene_count"],
        [
            ["LB_aerobic", "essential_no_growth", 10],
            ["LB_aerobic", "strong_growth_impairment", 2],
            ["LB_aerobic", "moderate_growth_impairment", 3],
            ["LB_aerobic", "no_substantial_effect", 85],
            ["M9_glucose_aerobic", "essential_no_growth", 20],
            ["M9_glucose_aerobic", "strong_growth_impairment", 2],
            ["M9_glucose_aerobic", "moderate_growth_impairment", 3],
            ["M9_glucose_aerobic", "no_substantial_effect", 75],
            ["combined_cross_condition", "essential_both", 10],
            ["combined_cross_condition", "m9_specific_essential", 10],
            ["combined_cross_condition", "impaired_both", 4],
            ["combined_cross_condition", "condition_dependent_impairment", 1],
            ["combined_cross_condition", "no_substantial_effect_both", 75],
        ],
    )
    png_out = tmp_path / "out" / "ko.png"
    svg_out = tmp_path / "out" / "ko.svg"
    ret_png, ret_svg = plot_knockout_sweep_summary(summary_csv, png_out, svg_out)
    assert ret_png.exists() and ret_png.stat().st_size > 1000
    assert ret_svg is not None and ret_svg.exists() and ret_svg.stat().st_size > 1000


def test_experimental_validation_summary_rejects_missing_columns(tmp_path: Path) -> None:
    """Missing required CSV columns trigger an explicit ValueError."""
    bad_csv = _write_csv(tmp_path / "bad.csv", ["experimental_category"], [["essential_strong_defect"]])
    with pytest.raises(ValueError, match="Missing required columns"):
        plot_experimental_validation_summary(bad_csv, bad_csv, bad_csv, tmp_path / "x.png")


def test_dna_rna_and_unknown_gene_summary_plots(tmp_path: Path) -> None:
    """DNA/RNA mutation and unknown-gene profile summary plots render cleanly on synthetic inputs."""
    mut_rows = []
    for gene, locus, strand, ref_aa_len in [("lpxD", "b0179", "+", 341), ("murI", "b3967", "+", 285), ("purE", "b0523", "-", 169)]:
        mut_rows.extend(
            [
                [locus, gene, strand, "silent", "c.30G>A", "A", "A", 10, ref_aa_len, ref_aa_len, "True", "None", ""],
                [locus, gene, strand, "missense", "c.46G>A", "E", "K", 16, ref_aa_len, ref_aa_len, "True", "E16K", ""],
                [locus, gene, strand, "nonsense", "c.31C>T", "Q", "*", 11, ref_aa_len, 10, "True", "Q11* (truncated)", "11"],
                [locus, gene, strand, "frameshift_deletion", "c.58delG", "D", "M", 20, ref_aa_len, 50, "False", "D20M", "51"],
            ]
        )
    mut_csv = _write_csv(
        tmp_path / "mut.csv",
        [
            "locus_tag",
            "gene_symbol",
            "strand",
            "mutation_category",
            "hgvs_like_cdna",
            "original_aa",
            "mutated_aa",
            "codon_index_1based",
            "ref_protein_length_aa",
            "mut_protein_length_aa",
            "reading_frame_preserved",
            "first_aa_diff_detail",
            "premature_stop_pos_1based",
        ],
        mut_rows,
    )
    rna_sum = _write_csv(
        tmp_path / "rna_sum.csv",
        ["locus_tag", "gene_symbol", "strand", "length_nt", "mfe_kcal_mol", "num_base_pairs"],
        [["b4442", "micA", "+", 73, -20.5, 19], ["b4451", "ryhB", "-", 95, -24.1, 23]],
    )
    rna_mut = _write_csv(
        tmp_path / "rna_mut.csv",
        ["gene_symbol", "variant_id", "mutation_category", "mutation_notation", "mfe_diff_kcal_mol", "mut_mfe_kcal_mol", "bp_distance", "structural_effect"],
        [
            ["micA", "v1", "stem_disruption", "r.53C>G", 4.4, -16.1, 1, "local_stem_destabilization"],
            ["micA", "v2", "compensatory_double", "r.53C>G; r.66G>C", 0.0, -20.5, 0, "compensatory_restoration"],
            ["ryhB", "v3", "stem_disruption", "r.71C>G", 4.4, -19.7, 45, "disruptive_rearrangement"],
            ["ryhB", "v4", "loop_substitution", "r.39A>U", 0.0, -24.1, 0, "structure_preserved"],
        ],
    )
    png3, _ = plot_dna_rna_mutation_summary(mut_csv, rna_sum, rna_mut, tmp_path / "fig3.png", tmp_path / "fig3.svg")
    assert png3.exists()

    ev_csv = _write_csv(
        tmp_path / "ev.csv",
        [
            "locus_tag",
            "gene_symbol",
            "uniprot_accession",
            "genomic_coords",
            "cds_length_bp",
            "protein_length_aa",
            "genbank_product",
            "in_iml1515",
            "model_knockout_phenotype",
            "exp_lb_score",
            "exp_lb_category",
            "exp_m9_score",
            "exp_m9_category",
            "uniprot_annotation_score",
            "uniprot_has_function_comment",
            "interpro_accessions",
            "mmseqs2_total_hits",
            "alphafold_global_plddt",
            "direct_pdb_ids",
            "top_hypothesis",
            "top_hypothesis_confidence",
            "retrieval_timestamp",
        ],
        [
            ["b2948", "yqgE", "P0A8W5", "3092937..3093500 (+)", 564, 187, "DUF179", "False", "absent", -5.97, "essential_strong_defect", -2.80, "intermediate_effect", 2.0, "False", "IPR003774;PF02622", 5099, 90.38, "", "Hyp 1", "moderate", "Retrieved: 2026-12-12T11:56:46Z"],
            ["b0631", "ybeD", "P0A8J4", "662379..662642 (-)", 264, 87, "DUF493", "False", "absent", -3.30, "essential_strong_defect", 0.003, "no_substantial_defect", 2.0, "False", "IPR007454;PF04359", 2612, 86.06, "1RWU", "Hyp 2", "moderate", "Retrieved: 2026-12-12T11:56:46Z"],
        ],
    )
    genes_csv = _write_csv(
        tmp_path / "genes.csv",
        ["locus_tag", "gene_symbol", "start", "end", "strand", "product"],
        [
            ["b0630", "lipB", 10, 20, "-", "lipoyl transferase"],
            ["b0631", "ybeD", 30, 40, "-", "DUF493"],
            ["b0632", "dacA", 50, 60, "-", "carboxypeptidase"],
            ["b2947", "gshB", 100, 110, "+", "glutathione synthetase"],
            ["b2948", "yqgE", 120, 130, "+", "DUF179"],
            ["b2949", "yqgF", 131, 140, "+", "nuclease"],
        ],
    )
    lb_csv = _write_csv(
        tmp_path / "lb.csv",
        ["locus_tag", "gene_score", "has_usable_measurement", "duplicate_occurrence"],
        [["b2948", -5.97, "True", 1], ["b2949", -4.95, "True", 1], ["b0631", -3.30, "True", 1]],
    )
    m9_csv = _write_csv(
        tmp_path / "m9.csv",
        ["locus_tag", "gene_score", "has_usable_measurement", "duplicate_occurrence"],
        [["b2948", -2.80, "True", 1], ["b2949", -3.05, "True", 1], ["b0631", 0.003, "True", 1]],
    )
    png4, _ = plot_unknown_gene_profiles(ev_csv, genes_csv, lb_csv, m9_csv, tmp_path / "fig4.png", tmp_path / "fig4.svg")
    assert png4.exists()


def test_gpr_and_polarity_summary_plots(tmp_path: Path) -> None:
    """GPR-category performance and operon-polarity plots render cleanly from synthetic CSVs."""
    gpr_csv = _write_csv(
        tmp_path / "gpr.csv",
        ["condition", "scope", "gpr_category", "n_genes", "tp", "fp", "tn", "fn", "precision", "recall", "specificity", "balanced_accuracy", "sufficiency_status"],
        [
            ["LB_aerobic", "primary_gpr_tier", "single_gene", 100, 15, 5, 75, 5, 0.75, 0.75, 0.9375, 0.84375, "sufficient"],
            ["LB_aerobic", "primary_gpr_tier", "isoenzymes_or", 50, 0, 0, 45, 5, "NA", 0.0, 1.0, 0.5, "degenerate_class_distribution"],
            ["M9_glucose_aerobic", "primary_gpr_tier", "single_gene", 100, 20, 4, 72, 4, 0.8333, 0.8333, 0.9474, 0.8904, "sufficient"],
            ["M9_glucose_aerobic", "primary_gpr_tier", "isoenzymes_or", 50, 0, 0, 42, 8, "NA", 0.0, 1.0, 0.5, "degenerate_class_distribution"],
        ],
    )
    png_gpr, svg_gpr = plot_gpr_category_performance(gpr_csv, tmp_path / "gpr.png", tmp_path / "gpr.svg")
    assert png_gpr.exists() and svg_gpr is not None and svg_gpr.exists()

    pol_rows = []
    for cond in ("LB_aerobic", "M9_glucose_aerobic"):
        for thr, is_p in [("<= 50 bp", "False"), ("<= 100 bp", "True"), ("<= 150 bp", "False"), ("any_same_strand", "False")]:
            pol_rows.append([cond, thr, is_p, "disagree_model_dispensable_exp_defect", 65, 18, 0.277, 0.18, 0.39, 30.0, "1.0e-12"])
            pol_rows.append([cond, thr, is_p, "agree_non_essential", 1000, 10, 0.01, 0.005, 0.018, "", ""])
            if is_p == "True":
                pol_rows.append([cond, thr, is_p, "all_non_discordant", 1200, 40, 0.033, 0.024, 0.045, 10.0, "1.0e-9"])
                pol_rows.append([cond, thr, is_p, "agree_essential", 80, 30, 0.375, 0.27, 0.48, "", ""])
    pol_csv = _write_csv(
        tmp_path / "pol.csv",
        ["condition", "intergenic_threshold", "is_primary_threshold", "stratum", "n_genes", "flagged_count", "flagged_proportion", "ci95_low", "ci95_high", "fisher_odds_ratio", "fisher_p_value"],
        pol_rows,
    )
    png_pol, svg_pol = plot_operon_polarity_analysis(pol_csv, tmp_path / "pol.png", tmp_path / "pol.svg")
    assert png_pol.exists() and svg_pol is not None and svg_pol.exists()
