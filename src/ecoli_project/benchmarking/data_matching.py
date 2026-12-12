"""Experimental dataset verification and locus-tag matching (Stage 4)."""

from __future__ import annotations

from collections import Counter
import csv
from dataclasses import dataclass
from pathlib import Path
from typing import Any


@dataclass(frozen=True)
class ExperimentalDatasetSpec:
    """Provenance and biological metadata for an experimental knockout dataset."""

    name: str
    strain: str
    medium: str
    source: str
    retrieval_date: str
    identifier_column: str
    phenotype_column: str


def load_experimental_dataset(file_path: Path | str, spec: ExperimentalDatasetSpec) -> list[dict[str, str]]:
    """Load an external CSV dataset after verifying file presence and required columns."""
    path = Path(file_path)
    if not path.is_file():
        raise FileNotFoundError(f"Experimental dataset file not found: {path}")
    if not spec.strain:
        raise ValueError("ExperimentalDatasetSpec.strain must be explicitly documented.")

    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        fieldnames = reader.fieldnames or []
        for required_col in (spec.identifier_column, spec.phenotype_column):
            if required_col not in fieldnames:
                raise ValueError(
                    f"Required column '{required_col}' missing from {path}. Found: {fieldnames}"
                )
        rows = list(reader)

    if not rows:
        raise ValueError(f"Experimental dataset file is empty: {path}")
    return rows


def match_predictions_to_observations(
    predictions: list[dict[str, Any]],
    observations: list[dict[str, Any]],
    gene_id_col: str = "gene_id",
) -> dict[str, Any]:
    """Align prediction rows with observation rows by ``gene_id_col`` without forcing matches."""
    pred_by_id = {str(r[gene_id_col]).strip(): r for r in predictions if r.get(gene_id_col)}
    obs_by_id = {str(r[gene_id_col]).strip(): r for r in observations if r.get(gene_id_col)}

    matched_ids = sorted(set(pred_by_id) & set(obs_by_id))
    return {
        "matched": [(pred_by_id[gid], obs_by_id[gid]) for gid in matched_ids],
        "prediction_only_ids": sorted(set(pred_by_id) - set(obs_by_id)),
        "observation_only_ids": sorted(set(obs_by_id) - set(pred_by_id)),
    }


def prepare_rousset_cds_dataset(csv_path: Path | str) -> dict[str, Any]:
    """Filter a processed Stage 1 Rousset MG1655 CSV to unique usable protein-coding CDS loci.

    Applies explicit filtering without altering the source CSV:
    1. Exclude non-targeting control rows (``is_control == 'True'``).
    2. Exclude non-coding RNA rows (``gene_type != 'CDS'``).
    3. Exclude duplicate isoform rows (``duplicate_occurrence != '1'``).
    4. Exclude missing/NaN measurements (``has_usable_measurement != 'True'``).
    """
    path = Path(csv_path)
    if not path.is_file():
        raise FileNotFoundError(f"Processed Rousset CSV not found: {path}")

    with path.open("r", encoding="utf-8", newline="") as handle:
        all_rows = list(csv.DictReader(handle))

    if not all_rows:
        raise ValueError(f"Processed Rousset CSV is empty: {path}")

    usable_by_locus: dict[str, dict[str, str]] = {}
    excluded_rows: list[dict[str, str]] = []
    non_cds_breakdown: Counter[str] = Counter()

    counts = {
        "total_rows": len(all_rows),
        "excluded_control": 0,
        "excluded_non_cds": 0,
        "cds_total": 0,
        "excluded_duplicate_cds": 0,
        "excluded_missing_cds": 0,
        "usable_unique_cds": 0,
    }

    for row in all_rows:
        locus = (row.get("locus_tag") or "").strip()
        is_control = (row.get("is_control") or "").strip() == "True"
        gene_type = (row.get("gene_type") or "").strip()
        dup_occ = (row.get("duplicate_occurrence") or "1").strip()
        usable = (row.get("has_usable_measurement") or "").strip() == "True"

        if is_control:
            counts["excluded_control"] += 1
            excluded_rows.append(
                {**row, "exclusion_reason": "non_targeting_control"}
            )
            continue

        if gene_type != "CDS":
            counts["excluded_non_cds"] += 1
            non_cds_breakdown[gene_type] += 1
            excluded_rows.append(
                {**row, "exclusion_reason": f"non_cds_gene_type:{gene_type}"}
            )
            continue

        counts["cds_total"] += 1
        if dup_occ != "1":
            counts["excluded_duplicate_cds"] += 1
            excluded_rows.append(
                {**row, "exclusion_reason": "duplicate_cds_isoform_occurrence"}
            )
            continue

        if not usable:
            counts["excluded_missing_cds"] += 1
            excluded_rows.append(
                {**row, "exclusion_reason": "missing_or_nan_score"}
            )
            continue

        if locus in usable_by_locus:
            counts["excluded_duplicate_cds"] += 1
            excluded_rows.append(
                {**row, "exclusion_reason": "duplicate_locus_tag"}
            )
            continue

        usable_by_locus[locus] = row

    counts["usable_unique_cds"] = len(usable_by_locus)
    counts["non_cds_breakdown"] = dict(non_cds_breakdown)

    return {
        "usable_by_locus": usable_by_locus,
        "excluded_rows": excluded_rows,
        "counts": counts,
    }


def _load_csv_rows(path: Path | str) -> list[dict[str, str]]:
    """Read UTF-8 CSV rows after verifying existence."""
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(f"Required input CSV not found: {p}")
    with p.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def match_knockouts_to_rousset(
    knockout_csv: Path | str,
    rousset_csv: Path | str,
    mapping_csv: Path | str,
    condition_label: str,
) -> dict[str, Any]:
    """Match Stage 3 knockout predictions to Stage 1 usable Rousset CDS records by locus tag.

    Uses ``gene_model_mapping.csv`` to track reference genome mapping status
    (such as ``b4104``/``phnE`` and ``b2092``/``gatC``) and preserves unmatched,
    excluded, and missing-measurement records without forcing symbol matches.
    """
    ko_rows = _load_csv_rows(knockout_csv)
    map_rows = _load_csv_rows(mapping_csv)
    prepared = prepare_rousset_cds_dataset(rousset_csv)

    map_by_model_id = {
        (r.get("model_gene_id") or "").strip(): r
        for r in map_rows
        if (r.get("model_gene_id") or "").strip()
    }
    ko_by_id = {(r.get("gene_id") or "").strip(): r for r in ko_rows if (r.get("gene_id") or "").strip()}
    usable_exp = prepared["usable_by_locus"]

    # Index experimental exclusions by locus_tag so model genes with NaN/non-CDS are clearly labeled
    excluded_exp_by_locus: dict[str, list[dict[str, str]]] = {}
    for ex in prepared["excluded_rows"]:
        lt = (ex.get("locus_tag") or "").strip()
        if lt:
            excluded_exp_by_locus.setdefault(lt, []).append(ex)

    # Index secondary symbol collisions in experimental CDS strictly for diagnostic notes
    exp_loci_by_symbol: dict[str, list[str]] = {}
    for lt, erow in usable_exp.items():
        sym = (erow.get("gene_symbol") or "").strip()
        if sym:
            exp_loci_by_symbol.setdefault(sym, []).append(lt)

    matched_rows: list[dict[str, Any]] = []
    unmatched_rows: list[dict[str, Any]] = []

    ko_matched_count = 0
    ko_only_missing_exp = 0
    ko_only_model_only_ref = 0
    ko_only_ref_pseudo = 0
    ko_only_not_in_library = 0

    for gid in sorted(ko_by_id.keys()):
        krow = ko_by_id[gid]
        lt = (krow.get("locus_tag") or "").strip() or gid
        m_info = map_by_model_id.get(gid, {})
        mapping_status = m_info.get("mapping_status", "unknown")
        ref_has_cds = m_info.get("reference_has_cds", "")
        ref_is_pseudo = m_info.get("reference_is_pseudo", "")

        if mapping_status == "matched_locus_tag" and lt in usable_exp:
            ko_matched_count += 1
            erow = usable_exp[lt]
            model_sym = (krow.get("gene_symbol") or "").strip()
            exp_sym = (erow.get("gene_symbol") or "").strip()
            note = m_info.get("notes", "").strip()
            if model_sym and exp_sym and model_sym != exp_sym:
                extra = f"Symbol differs (model={model_sym}, rousset={exp_sym}); matched by locus_tag."
                note = f"{note} {extra}".strip()

            matched_rows.append(
                {
                    "condition": condition_label,
                    "gene_id": gid,
                    "locus_tag": lt,
                    "gene_symbol": model_sym or exp_sym,
                    "exp_gene_symbol": exp_sym,
                    "exp_gene_score": float(erow["gene_score"]),
                    "exp_phenotype_category": erow["score_category"],
                    "exp_measurement_usable": True,
                    "exp_sgrna_count": erow.get("sgrna_count_table_s3", ""),
                    "exp_sgrna_valid": erow.get("sgrna_valid_table_s3", ""),
                    "wildtype_growth": float(krow["wildtype_growth"]),
                    "predicted_growth_rate": float(krow["mutant_growth"]),
                    "relative_growth": float(krow["relative_growth"]),
                    "pct_growth_reduction": float(krow["pct_growth_reduction"]),
                    "predicted_phenotype_category": krow["predicted_phenotype"],
                    "knockout_status": krow["knockout_status"],
                    "solver_status": krow["solver_status"],
                    "mapping_status": mapping_status,
                    "notes": note,
                }
            )
            continue

        # Record unmatched / excluded model gene cleanly
        exp_ex_hits = excluded_exp_by_locus.get(lt, [])
        exp_sym_collision = ""
        model_sym = (krow.get("gene_symbol") or "").strip()
        if model_sym and model_sym in exp_loci_by_symbol:
            exp_sym_collision = (
                f"Gene symbol '{model_sym}' appears at experimental locus "
                f"{','.join(exp_loci_by_symbol[model_sym])} (not auto-merged)."
            )

        if mapping_status != "matched_locus_tag":
            ko_only_model_only_ref += 1
            reason = f"unmapped_in_reference_genome:{mapping_status}"
            note = m_info.get("notes", "") or "Model gene ID absent from NC_000913.3 locus_tag."
        elif exp_ex_hits:
            ko_only_missing_exp += 1
            reason = f"excluded_from_rousset:{exp_ex_hits[0]['exclusion_reason']}"
            note = exp_ex_hits[0].get("notes", "") or "Present in Rousset Table S4 without usable CDS score."
        elif ref_has_cds == "False" or ref_is_pseudo == "True":
            ko_only_ref_pseudo += 1
            reason = "reference_pseudogene_or_non_cds_not_in_rousset_cds"
            note = "Annotated as pseudogene/non-CDS in NC_000913.3 and absent from Rousset CDS screen."
        else:
            ko_only_not_in_library += 1
            reason = "not_in_rousset_crispri_library"
            note = "iML1515 gene not targeted in Rousset Table S4 MG1655 screen."

        if exp_sym_collision:
            note = f"{note} {exp_sym_collision}".strip()

        unmatched_rows.append(
            {
                "condition": condition_label,
                "source_side": "iML1515_model",
                "gene_id": gid,
                "locus_tag": lt,
                "gene_symbol": model_sym,
                "gene_type": "CDS" if ref_has_cds == "True" else "non_cds_or_unmapped",
                "mapping_status": mapping_status,
                "exclusion_or_unmatched_reason": reason,
                "exp_gene_score": exp_ex_hits[0].get("gene_score", "") if exp_ex_hits else "",
                "predicted_phenotype_category": krow["predicted_phenotype"],
                "notes": note,
            }
        )

    # Record Rousset usable CDS genes absent from iML1515
    matched_loci = {r["locus_tag"] for r in matched_rows}
    exp_only_count = 0
    for lt in sorted(set(usable_exp.keys()) - matched_loci):
        exp_only_count += 1
        erow = usable_exp[lt]
        unmatched_rows.append(
            {
                "condition": condition_label,
                "source_side": "Rousset_MG1655_CDS",
                "gene_id": "",
                "locus_tag": lt,
                "gene_symbol": erow.get("gene_symbol", ""),
                "gene_type": erow.get("gene_type", "CDS"),
                "mapping_status": "experimental_only_not_in_model",
                "exclusion_or_unmatched_reason": "absent_from_iML1515",
                "exp_gene_score": erow.get("gene_score", ""),
                "predicted_phenotype_category": "",
                "notes": "MG1655 CDS measured in Rousset et al. but outside iML1515 metabolic coverage.",
            }
        )

    # Record Rousset excluded rows (control, non-CDS, duplicate, NaN) for complete audit trail
    for ex in prepared["excluded_rows"]:
        lt = (ex.get("locus_tag") or "").strip()
        if lt in ko_by_id and ex["exclusion_reason"] == "missing_or_nan_score":
            continue  # Already captured on the iML1515 side above
        unmatched_rows.append(
            {
                "condition": condition_label,
                "source_side": "Rousset_MG1655_excluded",
                "gene_id": lt if lt in ko_by_id else "",
                "locus_tag": lt,
                "gene_symbol": ex.get("gene_symbol", ""),
                "gene_type": ex.get("gene_type", ""),
                "mapping_status": "excluded_from_primary_comparison",
                "exclusion_or_unmatched_reason": ex["exclusion_reason"],
                "exp_gene_score": ex.get("gene_score", ""),
                "predicted_phenotype_category": ko_by_id[lt]["predicted_phenotype"] if lt in ko_by_id else "",
                "notes": ex.get("notes", ""),
            }
        )

    counts = {
        **prepared["counts"],
        "model_biological_genes": len(ko_by_id),
        "matched_genes": ko_matched_count,
        "model_unmatched_total": len(ko_by_id) - ko_matched_count,
        "model_unmatched_missing_exp_score": ko_only_missing_exp,
        "model_unmatched_reference_unmapped": ko_only_model_only_ref,
        "model_unmatched_reference_pseudo": ko_only_ref_pseudo,
        "model_unmatched_not_in_library": ko_only_not_in_library,
        "experimental_usable_cds_not_in_model": exp_only_count,
    }

    return {
        "condition": condition_label,
        "matched_rows": matched_rows,
        "unmatched_rows": unmatched_rows,
        "counts": counts,
    }
