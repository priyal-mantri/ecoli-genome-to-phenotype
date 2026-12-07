"""Gene-protein-reaction (GPR) Boolean analysis and genome-to-model mapping (Phase 2)."""

from __future__ import annotations

import ast
from collections import Counter
import csv
from pathlib import Path
from typing import Any


def _walk_gpr_ast(node: ast.AST | None) -> tuple[int, int, int]:
    """Return ``(and_op_count, or_op_count, bool_depth)`` from a COBRApy GPR AST node."""
    if node is None:
        return (0, 0, 0)
    if isinstance(node, ast.Expression):
        return _walk_gpr_ast(node.body)
    if isinstance(node, ast.Name):
        return (0, 0, 0)
    if isinstance(node, ast.BoolOp):
        is_and = 1 if isinstance(node.op, ast.And) else 0
        is_or = 1 if isinstance(node.op, ast.Or) else 0
        child_depths = [0]
        for child in node.values:
            c_and, c_or, c_depth = _walk_gpr_ast(child)
            is_and += c_and
            is_or += c_or
            child_depths.append(c_depth)
        return (is_and, is_or, 1 + max(child_depths))
    raise ValueError(f"Unexpected AST node type in GPR expression: {type(node).__name__}")


def parse_gpr_ast_metrics(gpr_input: Any) -> dict[str, Any]:
    """Parse a GPR string or COBRApy ``GPR`` object using COBRApy's AST parser."""
    from cobra.core.gene import GPR

    if isinstance(gpr_input, str):
        rule_str = gpr_input.strip()
        gpr_obj = GPR.from_string(rule_str)
    elif isinstance(gpr_input, GPR):
        gpr_obj = gpr_input
        rule_str = gpr_obj.to_string().strip()
    else:
        raise TypeError("gpr_input must be a str or cobra.core.gene.GPR instance.")

    if gpr_obj.body is None:
        return {
            "gpr_rule": "",
            "gpr_category": "no_gpr",
            "has_gpr": False,
            "has_and": False,
            "has_or": False,
            "has_and_and_or": False,
            "and_op_count": 0,
            "or_op_count": 0,
            "ast_depth": 0,
            "is_complex_expression": False,
            "genes": [],
        }

    and_count, or_count, depth = _walk_gpr_ast(gpr_obj.body)
    has_and = and_count > 0
    has_or = or_count > 0
    if has_and and has_or:
        category = "mixed_and_or"
    elif has_and:
        category = "complex_and"
    elif has_or:
        category = "isoenzymes_or"
    else:
        category = "single_gene"

    return {
        "gpr_rule": rule_str,
        "gpr_category": category,
        "has_gpr": True,
        "has_and": has_and,
        "has_or": has_or,
        "has_and_and_or": has_and and has_or,
        "and_op_count": and_count,
        "or_op_count": or_count,
        "ast_depth": depth,
        "is_complex_expression": (has_and and has_or) or (depth >= 2),
        "genes": sorted(str(g) for g in gpr_obj.genes),
    }


def classify_gpr_rule(gpr_rule: str) -> str:
    """Classify a COBRApy GPR Boolean string using COBRApy's AST parser.

    Categories: ``'no_gpr'``, ``'single_gene'``, ``'isoenzymes_or'``,
    ``'complex_and'``, and ``'mixed_and_or'``.
    """
    if not isinstance(gpr_rule, str):
        raise TypeError("gpr_rule must be a string.")
    return str(parse_gpr_ast_metrics(gpr_rule)["gpr_category"])


def evaluate_gpr_boolean(gpr_rule: str, knocked_out_genes: set[str]) -> bool:
    """Evaluate reaction availability under a GPR rule when ``knocked_out_genes`` are absent.

    Reactions without a GPR rule evaluate to ``True`` (no gene requirement).
    """
    from cobra.core.gene import GPR

    if not isinstance(gpr_rule, str):
        raise TypeError("gpr_rule must be a string.")
    gpr_obj = GPR.from_string(gpr_rule.strip())
    if gpr_obj.body is None:
        return True
    return bool(gpr_obj.eval(set(knocked_out_genes)))


def summarize_gpr_relationships(model: Any) -> list[dict[str, Any]]:
    """Summarize reaction-level GPR Boolean structure across all reactions in ``model``."""
    rows: list[dict[str, Any]] = []
    for rxn in sorted(model.reactions, key=lambda r: r.id):
        gpr_source = getattr(rxn, "gpr", None)
        if gpr_source is None:
            gpr_source = getattr(rxn, "gene_reaction_rule", "") or ""
        metrics = parse_gpr_ast_metrics(gpr_source)
        model_genes = sorted(g.id for g in rxn.genes)

        rows.append(
            {
                "reaction_id": rxn.id,
                "reaction_name": rxn.name or "",
                "subsystem": rxn.subsystem or "",
                "gpr_rule": metrics["gpr_rule"],
                "gpr_category": metrics["gpr_category"],
                "has_gpr": metrics["has_gpr"],
                "has_and": metrics["has_and"],
                "has_or": metrics["has_or"],
                "has_and_and_or": metrics["has_and_and_or"],
                "and_op_count": metrics["and_op_count"],
                "or_op_count": metrics["or_op_count"],
                "ast_depth": metrics["ast_depth"],
                "is_complex_expression": metrics["is_complex_expression"],
                "num_genes": len(model_genes),
                "gene_ids": ";".join(model_genes),
            }
        )
    return rows


def compute_gpr_summary_metrics(
    model: Any,
    gpr_rows: list[dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Compute aggregate GPR and gene-reaction multiplicity metrics for ``model``."""
    rows = gpr_rows if gpr_rows is not None else summarize_gpr_relationships(model)
    cat_counts = Counter(r["gpr_category"] for r in rows)

    genes_with_rxns = sum(1 for g in model.genes if len(g.reactions) > 0)
    genes_multi_rxn = sum(1 for g in model.genes if len(g.reactions) > 1)

    return {
        "total_reactions": len(rows),
        "reactions_with_gpr": sum(1 for r in rows if r["has_gpr"]),
        "reactions_without_gpr": sum(1 for r in rows if not r["has_gpr"]),
        "total_genes": len(model.genes),
        "genes_associated_with_reactions": genes_with_rxns,
        "genes_without_reactions": len(model.genes) - genes_with_rxns,
        "reactions_with_multiple_genes": sum(1 for r in rows if r["num_genes"] > 1),
        "genes_associated_with_multiple_reactions": genes_multi_rxn,
        "gpr_single_gene": cat_counts.get("single_gene", 0),
        "gpr_only_and": cat_counts.get("complex_and", 0),
        "gpr_only_or": cat_counts.get("isoenzymes_or", 0),
        "gpr_combined_and_or": cat_counts.get("mixed_and_or", 0),
        "gpr_containing_and": sum(1 for r in rows if r["has_and"]),
        "gpr_containing_or": sum(1 for r in rows if r["has_or"]),
        "gpr_complex_expressions_nested_or_mixed": sum(
            1 for r in rows if r["is_complex_expression"]
        ),
    }


def map_genome_to_model_genes(
    genome_locus_tags: set[str],
    model_gene_ids: set[str],
) -> dict[str, set[str]]:
    """Compare genome locus tags against metabolic model gene identifiers.

    Returns coverage sets (``matched``, ``genome_only``, ``model_only``) without
    hardcoding unverified identifier mappings.
    """
    matched = genome_locus_tags & model_gene_ids
    return {
        "matched": matched,
        "genome_only": genome_locus_tags - model_gene_ids,
        "model_only": model_gene_ids - genome_locus_tags,
    }


def build_genome_model_mapping_table(
    genome_genes_csv: Path | str,
    model: Any,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Map ``iML1515`` gene IDs against Phase 1 ``NC_000913.3`` reference locus tags.

    Uses exact locus-tag matching as the primary deterministic rule. Potential
    symbol or ``old_locus_tag`` overlaps for unmatched entries are logged strictly
    as diagnostic notes without forcing unverified matches.
    """
    csv_path = Path(genome_genes_csv)
    if not csv_path.is_file():
        raise FileNotFoundError(f"Phase 1 gene annotation CSV not found: {csv_path}")

    with csv_path.open("r", encoding="utf-8", newline="") as handle:
        genome_rows = list(csv.DictReader(handle))

    if not genome_rows:
        raise ValueError(f"Phase 1 gene annotation CSV is empty: {csv_path}")

    genome_by_locus: dict[str, list[dict[str, str]]] = {}
    genome_by_symbol: dict[str, list[str]] = {}
    genome_by_old_locus: dict[str, list[str]] = {}
    for row in genome_rows:
        lt = (row.get("locus_tag") or "").strip()
        sym = (row.get("gene_symbol") or "").strip()
        old_lt = (row.get("old_locus_tag") or "").strip()
        if lt:
            genome_by_locus.setdefault(lt, []).append(row)
        if sym:
            genome_by_symbol.setdefault(sym, []).append(lt)
        if old_lt:
            genome_by_old_locus.setdefault(old_lt, []).append(lt)

    model_by_id: dict[str, list[Any]] = {}
    for gene in model.genes:
        gid = (gene.id or "").strip()
        model_by_id.setdefault(gid, []).append(gene)

    all_genome_loci = set(genome_by_locus.keys())
    all_model_ids = set(model_by_id.keys())
    coverage = map_genome_to_model_genes(all_genome_loci, all_model_ids)

    duplicate_genome_loci = {lt for lt, rows in genome_by_locus.items() if len(rows) > 1}
    duplicate_model_ids = {gid for gid, genes in model_by_id.items() if len(genes) > 1}
    ambiguous_ids = (duplicate_genome_loci | duplicate_model_ids) & (
        all_genome_loci | all_model_ids
    )

    mapping_rows: list[dict[str, Any]] = []

    def _model_gene_fields(gene: Any) -> tuple[str, str, int, str]:
        rxns = sorted(gene.reactions, key=lambda r: r.id)
        rxn_ids = ";".join(r.id for r in rxns)
        gpr_info = " | ".join(f"{r.id}: {r.gene_reaction_rule}" for r in rxns)
        return (gene.name or "", rxn_ids, len(rxns), gpr_info)

    # 1. All reference genome loci (matched + genome-only)
    for lt in sorted(all_genome_loci):
        g_entries = genome_by_locus[lt]
        g_row = g_entries[0]
        ref_name = (g_row.get("gene_symbol") or "").strip()
        ref_product = (g_row.get("product") or "").strip()
        has_cds = (g_row.get("has_cds") or "").strip()
        is_pseudo = (g_row.get("is_pseudo") or "").strip()

        if lt in coverage["matched"]:
            m_entries = model_by_id[lt]
            m_gene = m_entries[0]
            m_name, rxn_ids, n_rxns, gpr_info = _model_gene_fields(m_gene)
            if lt in ambiguous_ids:
                status = "ambiguous_duplicate"
                note = (
                    f"Duplicate identifier detected (genome rows={len(g_entries)}, "
                    f"model entries={len(m_entries)})."
                )
            else:
                status = "matched_locus_tag"
                note = ""
                if m_name and ref_name and m_name != ref_name:
                    note = f"Matched by locus_tag; symbol differs (ref={ref_name}, model={m_name})."
            mapping_rows.append(
                {
                    "reference_locus_tag": lt,
                    "reference_gene_name": ref_name,
                    "reference_product": ref_product,
                    "reference_has_cds": has_cds,
                    "reference_is_pseudo": is_pseudo,
                    "model_gene_id": m_gene.id,
                    "model_gene_name": m_name,
                    "mapping_status": status,
                    "associated_reaction_ids": rxn_ids,
                    "num_associated_reactions": n_rxns,
                    "gpr_information": gpr_info,
                    "notes": note,
                }
            )
        else:
            note = "Reference locus not present in iML1515 (may be non-metabolic, unmodeled, or unannotated in GEM)."
            if lt in duplicate_genome_loci:
                note = f"Duplicate genome locus_tag ({len(g_entries)} rows) and absent from model."
            mapping_rows.append(
                {
                    "reference_locus_tag": lt,
                    "reference_gene_name": ref_name,
                    "reference_product": ref_product,
                    "reference_has_cds": has_cds,
                    "reference_is_pseudo": is_pseudo,
                    "model_gene_id": "",
                    "model_gene_name": "",
                    "mapping_status": "genome_only_not_in_model",
                    "associated_reaction_ids": "",
                    "num_associated_reactions": 0,
                    "gpr_information": "",
                    "notes": note,
                }
            )

    # 2. Model-only genes (not matched to any reference locus_tag)
    for gid in sorted(coverage["model_only"]):
        m_entries = model_by_id[gid]
        m_gene = m_entries[0]
        m_name, rxn_ids, n_rxns, gpr_info = _model_gene_fields(m_gene)

        note_parts: list[str] = ["Model gene ID not found in NC_000913.3 locus_tag column."]
        if gid in duplicate_model_ids:
            note_parts.append(f"Duplicate model gene ID ({len(m_entries)} entries).")
        if gid in genome_by_old_locus:
            note_parts.append(
                f"Matches old_locus_tag for {','.join(genome_by_old_locus[gid])} (not auto-merged)."
            )
        if m_name and m_name in genome_by_symbol:
            note_parts.append(
                f"Gene symbol '{m_name}' appears on locus {','.join(genome_by_symbol[m_name])} (not auto-merged)."
            )

        status = "ambiguous_duplicate" if gid in duplicate_model_ids else "model_only_not_in_reference"
        mapping_rows.append(
            {
                "reference_locus_tag": "",
                "reference_gene_name": "",
                "reference_product": "",
                "reference_has_cds": "",
                "reference_is_pseudo": "",
                "model_gene_id": gid,
                "model_gene_name": m_name,
                "mapping_status": status,
                "associated_reaction_ids": rxn_ids,
                "num_associated_reactions": n_rxns,
                "gpr_information": gpr_info,
                "notes": " ".join(note_parts),
            }
        )

    matched_clean = len(coverage["matched"] - ambiguous_ids)
    total_ref = len(all_genome_loci)
    total_model = len(all_model_ids)
    total_ref_cds = sum(
        1 for lt in all_genome_loci if (genome_by_locus[lt][0].get("has_cds") or "") == "True"
    )
    matched_cds = sum(
        1
        for lt in (coverage["matched"] - ambiguous_ids)
        if (genome_by_locus[lt][0].get("has_cds") or "") == "True"
    )

    stats = {
        "total_reference_loci": total_ref,
        "total_reference_cds_loci": total_ref_cds,
        "total_model_genes": total_model,
        "matched_genes": matched_clean,
        "matched_cds_loci": matched_cds,
        "ambiguous_or_duplicate_mappings": len(ambiguous_ids),
        "unmatched_model_genes": len(coverage["model_only"] - ambiguous_ids),
        "reference_genes_absent_from_model": len(coverage["genome_only"] - ambiguous_ids),
        "model_gene_mapping_pct": (matched_clean / total_model * 100.0) if total_model else 0.0,
        "reference_genome_coverage_pct": (matched_clean / total_ref * 100.0) if total_ref else 0.0,
        "reference_cds_coverage_pct": (matched_cds / total_ref_cds * 100.0) if total_ref_cds else 0.0,
        "model_only_ids": sorted(coverage["model_only"]),
        "duplicate_genome_loci": sorted(duplicate_genome_loci),
        "duplicate_model_ids": sorted(duplicate_model_ids),
    }
    return mapping_rows, stats
