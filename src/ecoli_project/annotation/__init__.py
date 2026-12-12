"""Stage 8: Poorly characterized gene candidate screening and investigation."""

from ecoli_project.annotation.unknown_genes import (
    DEFAULT_STAGE8_TARGETS,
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

__all__ = [
    "DEFAULT_STAGE8_TARGETS",
    "UnknownGeneTargetSpec",
    "classify_annotation_tier",
    "extract_genomic_neighborhood",
    "investigate_target_genes",
    "parse_alphafold_summary",
    "parse_interpro_jsonl",
    "parse_mmseqs2_markdown",
    "parse_uniprot_entry",
    "screen_unknown_gene_candidates",
]