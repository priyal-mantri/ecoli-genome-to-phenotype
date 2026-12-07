"""Phase 2: Metabolic model loading, functional analysis, GPR parsing, mapping, and validation."""

from ecoli_project.metabolic_model.functional_analysis import (
    analyze_functional_areas,
    is_transport_reaction,
    load_subsystem_map_from_bigg_json,
    summarize_subsystems,
)
from ecoli_project.metabolic_model.gpr_analysis import (
    build_genome_model_mapping_table,
    classify_gpr_rule,
    compute_gpr_summary_metrics,
    evaluate_gpr_boolean,
    map_genome_to_model_genes,
    parse_gpr_ast_metrics,
    summarize_gpr_relationships,
)
from ecoli_project.metabolic_model.model_loader import (
    ModelSummary,
    extract_compartment_table,
    extract_gene_table,
    extract_metabolite_table,
    extract_reaction_table,
    load_metabolic_model,
    summarize_model,
)
from ecoli_project.metabolic_model.model_validation import (
    audit_reaction_balance,
    check_baseline_feasibility,
    inspect_biomass_objective,
    run_structural_checks,
    summarize_reaction_bounds,
)

__all__ = [
    "ModelSummary",
    "analyze_functional_areas",
    "audit_reaction_balance",
    "build_genome_model_mapping_table",
    "check_baseline_feasibility",
    "classify_gpr_rule",
    "compute_gpr_summary_metrics",
    "evaluate_gpr_boolean",
    "extract_compartment_table",
    "extract_gene_table",
    "extract_metabolite_table",
    "extract_reaction_table",
    "inspect_biomass_objective",
    "is_transport_reaction",
    "load_metabolic_model",
    "load_subsystem_map_from_bigg_json",
    "map_genome_to_model_genes",
    "parse_gpr_ast_metrics",
    "run_structural_checks",
    "summarize_gpr_relationships",
    "summarize_model",
    "summarize_reaction_bounds",
    "summarize_subsystems",
]
