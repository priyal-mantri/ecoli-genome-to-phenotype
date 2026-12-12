"""Acquisition, inspection, and MG1655 extraction for Rousset et al. (2021) CRISPRi data.

Note: CRISPRi measures gene repression rather than complete gene deletion.
Continuous gene scores are preserved without alteration.
"""

from __future__ import annotations

from collections import Counter
import math
from pathlib import Path
from typing import Any

from ecoli_project.config import (
    ROUSSET_SCORE_ESSENTIAL_THRESHOLD,
    ROUSSET_SCORE_NEUTRAL_THRESHOLD,
)


def _parse_optional_float(value: Any) -> float | None:
    """Parse a numeric cell value to float, returning None for missing/NaN values."""
    if value is None:
        return None
    if isinstance(value, bool):
        raise ValueError(f"Unexpected boolean value for numeric score: {value!r}")
    if isinstance(value, (int, float)):
        fval = float(value)
        return None if math.isnan(fval) else fval
    text = str(value).strip()
    if text in {"", "NaN", "nan", "NA", "N/A", "null", "None"}:
        return None
    fval = float(text)
    return None if math.isnan(fval) else fval


def _clean_text(value: Any) -> str:
    """Convert an Excel cell to clean string, normalizing NaN/None placeholders to ''."""
    if value is None:
        return ""
    if isinstance(value, float) and math.isnan(value):
        return ""
    text = str(value).strip()
    return "" if text in {"NaN", "nan"} else text


def _format_strand(value: Any) -> str:
    """Normalize Excel strand representation (1/-1/'+'/'-') to '+', '-', or ''."""
    text = _clean_text(value)
    if text in {"1", "+1", "+"}:
        return "+"
    if text in {"-1", "-"}:
        return "-"
    return text


def classify_crispri_score(score: float | None, is_control: bool = False) -> str:
    """Classify a Rousset et al. CRISPRi gene score using documented thresholds.

    - Below ``-3``: ``essential_strong_defect``
    - Between ``-3`` and ``-1`` (inclusive): ``intermediate_effect``
    - Above ``-1``: ``no_substantial_defect``
    - Missing/NaN: ``missing_measurement``
    - Non-targeting control row: ``control_baseline``
    """
    if is_control:
        return "control_baseline"
    if score is None:
        return "missing_measurement"
    if score < ROUSSET_SCORE_ESSENTIAL_THRESHOLD:
        return "essential_strong_defect"
    if score > ROUSSET_SCORE_NEUTRAL_THRESHOLD:
        return "no_substantial_defect"
    return "intermediate_effect"


def inspect_rousset_workbook(xlsx_path: Path | str) -> dict[str, Any]:
    """Inspect sheet names, Table S1 MG1655 benchmarks, and Table S3/S4 schemas."""
    import openpyxl

    path = Path(xlsx_path)
    if not path.is_file():
        raise FileNotFoundError(f"Rousset supplementary workbook not found: {path}")
    if path.stat().st_size == 0:
        raise ValueError(f"Rousset supplementary workbook is empty: {path}")

    wb = openpyxl.load_workbook(str(path), read_only=True, data_only=True)
    try:
        sheets = list(wb.sheetnames)
        for required in ("Table S3", "Table S4"):
            if required not in sheets:
                raise ValueError(
                    f"Expected sheet '{required}' not found in {path}. Found: {sheets}"
                )

        def _read_header_and_title(sheet_name: str) -> tuple[str, list[str]]:
            ws = wb[sheet_name]
            it = ws.iter_rows(values_only=True)
            title_row = next(it, ())
            title = _clean_text(title_row[0]) if title_row else ""
            # Advance to the first row containing multiple non-empty headers
            for row in it:
                non_empty = [c for c in row if _clean_text(c)]
                if len(non_empty) >= 3:
                    return title, [_clean_text(c) for c in row]
            return title, []

        s3_title, s3_header = _read_header_and_title("Table S3")
        s4_title, s4_header = _read_header_and_title("Table S4")

        s1_mg1655: dict[str, Any] = {}
        if "Table S1" in sheets:
            ws1 = wb["Table S1"]
            for row in ws1.iter_rows(values_only=True):
                if row and _clean_text(row[0]) == "K12-MG1655":
                    s1_mg1655 = {
                        "strain": _clean_text(row[0]),
                        "genome_size_mb": row[1],
                        "genome_accession": _clean_text(row[6]),
                        "published_cds_below_minus3_lb": row[7],
                        "published_cds_below_minus3_m9": row[8],
                        "published_cds_below_minus3_gmm": row[9],
                    }
                    break

        return {
            "workbook_path": str(path),
            "sheets": sheets,
            "table_s1_mg1655": s1_mg1655,
            "table_s3": {
                "title": s3_title,
                "num_columns": len(s3_header),
                "mg1655_columns": [c for c in s3_header if "MG1655" in c or "MG1665" in c],
            },
            "table_s4": {
                "title": s4_title,
                "num_columns": len(s4_header),
                "mg1655_columns": [c for c in s4_header if "MG1655" in c],
            },
        }
    finally:
        wb.close()


def _find_header_and_rows(ws: Any, required_cols: set[str]) -> tuple[list[str], list[tuple[Any, ...]]]:
    """Locate the header row matching ``required_cols`` and return ``(header, data_rows)``."""
    it = ws.iter_rows(values_only=True)
    header: list[str] | None = None
    for row in it:
        cleaned = [_clean_text(c) for c in row]
        if required_cols.issubset(set(cleaned)):
            header = cleaned
            break

    if header is None:
        raise ValueError(
            f"Could not locate expected header columns {sorted(required_cols)} in sheet '{ws.title}'."
        )
    return header, list(it)


def extract_rousset_mg1655_datasets(xlsx_path: Path | str) -> dict[str, Any]:
    """Extract MG1655 LB and M9-glucose gene-level CRISPRi scores from Table S4.

    Cross-checks sgRNA completeness from Table S3 (``MG1655_LB``, ``MG1655_M9``)
    and preserves all continuous scores, missing-value flags, control rows, and
    duplicate-locus indicators without fabrication or forced deduplication.
    """
    import openpyxl

    path = Path(xlsx_path)
    inspection = inspect_rousset_workbook(path)

    wb = openpyxl.load_workbook(str(path), read_only=True, data_only=True)
    try:
        # 1. Cross-check sgRNA counts per locus from Table S3
        s3_header, s3_rows = _find_header_and_rows(
            wb["Table S3"],
            required_cols={"target", "MG1655_LB", "MG1655_M9"},
        )
        # Note: Table S3 contains a known header typo 'MG1665 locus_tag' in the published file
        if "locus_tag in MG1655" in s3_header:
            s3_locus_col = "locus_tag in MG1655"
        elif "MG1655 locus_tag" in s3_header:
            s3_locus_col = "MG1655 locus_tag"
        elif "MG1665 locus_tag" in s3_header:
            s3_locus_col = "MG1665 locus_tag"
        else:
            raise ValueError("Could not find MG1655 locus_tag column in Table S3.")

        idx_s3_locus = s3_header.index(s3_locus_col)
        idx_s3_lb = s3_header.index("MG1655_LB")
        idx_s3_m9 = s3_header.index("MG1655_M9")

        s3_total_by_locus: Counter[str] = Counter()
        s3_valid_lb_by_locus: Counter[str] = Counter()
        s3_valid_m9_by_locus: Counter[str] = Counter()
        s3_lb_valid_total = 0
        s3_m9_valid_total = 0

        for row in s3_rows:
            if not row or all(c is None for c in row):
                continue
            locus = _clean_text(row[idx_s3_locus])
            if locus:
                s3_total_by_locus[locus] += 1
            lb_val = _parse_optional_float(row[idx_s3_lb])
            m9_val = _parse_optional_float(row[idx_s3_m9])
            if lb_val is not None:
                s3_lb_valid_total += 1
                if locus:
                    s3_valid_lb_by_locus[locus] += 1
            if m9_val is not None:
                s3_m9_valid_total += 1
                if locus:
                    s3_valid_m9_by_locus[locus] += 1

        # 2. Extract MG1655 gene scores from Table S4
        s4_header, s4_rows = _find_header_and_rows(
            wb["Table S4"],
            required_cols={"gene", "locus_tag in MG1655", "gene_type", "MG1655_LB", "MG1655_M9"},
        )
        idx_gene = s4_header.index("gene")
        idx_locus = s4_header.index("locus_tag in MG1655")
        idx_type = s4_header.index("gene_type")
        idx_strand = s4_header.index("strand")
        idx_product = s4_header.index("product")
        idx_lb = s4_header.index("MG1655_LB")
        idx_m9 = s4_header.index("MG1655_M9")

        non_empty_s4 = [r for r in s4_rows if r and any(c is not None for c in r)]
        locus_counts = Counter(_clean_text(r[idx_locus]) for r in non_empty_s4)
        seen_loci: Counter[str] = Counter()

        lb_rows: list[dict[str, Any]] = []
        m9_rows: list[dict[str, Any]] = []

        for raw_idx, row in enumerate(non_empty_s4, start=1):
            gene_symbol = _clean_text(row[idx_gene])
            locus_tag = _clean_text(row[idx_locus])
            gene_type = _clean_text(row[idx_type])
            strand = _format_strand(row[idx_strand])
            product = _clean_text(row[idx_product])

            is_control = gene_type.lower() == "control" or locus_tag.lower() == "control"
            seen_loci[locus_tag] += 1
            occurrence = seen_loci[locus_tag]
            is_duplicate = (not is_control) and bool(locus_tag) and locus_counts[locus_tag] > 1

            lb_score = _parse_optional_float(row[idx_lb])
            m9_score = _parse_optional_float(row[idx_m9])

            for condition_label, score, s3_valid_map, target_list in (
                ("LB_aerobic", lb_score, s3_valid_lb_by_locus, lb_rows),
                ("M9_glucose_aerobic", m9_score, s3_valid_m9_by_locus, m9_rows),
            ):
                category = classify_crispri_score(score, is_control=is_control)
                usable = (not is_control) and (score is not None) and bool(locus_tag)
                notes: list[str] = []
                if is_control:
                    notes.append("Non-targeting negative control entry (not an MG1655 gene).")
                if score is None:
                    notes.append("Missing/NaN CRISPRi gene score in Table S4.")
                if is_duplicate:
                    notes.append(
                        f"Duplicate MG1655 locus_tag in Table S4 (occurrence {occurrence} of {locus_counts[locus_tag]})."
                    )

                target_list.append(
                    {
                        "table_s4_row": raw_idx,
                        "locus_tag": locus_tag,
                        "gene_symbol": gene_symbol,
                        "gene_type": gene_type,
                        "strand": strand,
                        "product": product,
                        "condition": condition_label,
                        "intervention": "CRISPRi_repression",
                        "gene_score": "" if score is None else score,
                        "score_category": category,
                        "has_usable_measurement": usable,
                        "is_control": is_control,
                        "is_duplicate_locus": is_duplicate,
                        "duplicate_occurrence": occurrence,
                        "sgrna_count_table_s3": s3_total_by_locus.get(locus_tag, 0),
                        "sgrna_valid_table_s3": s3_valid_map.get(locus_tag, 0),
                        "notes": " ".join(notes),
                    }
                )

        def _summarize_condition(rows_list: list[dict[str, Any]], label: str) -> dict[str, Any]:
            bio_rows = [r for r in rows_list if not r["is_control"]]
            usable_rows = [r for r in bio_rows if r["has_usable_measurement"]]
            unique_usable = [r for r in usable_rows if r["duplicate_occurrence"] == 1]
            missing_rows = [r for r in bio_rows if r["score_category"] == "missing_measurement"]
            cat_all = Counter(r["score_category"] for r in usable_rows)
            cat_unique = Counter(r["score_category"] for r in unique_usable)
            cds_essential_rows = sum(
                1
                for r in usable_rows
                if r["gene_type"] == "CDS" and r["score_category"] == "essential_strong_defect"
            )
            cds_essential_unique = sum(
                1
                for r in unique_usable
                if r["gene_type"] == "CDS" and r["score_category"] == "essential_strong_defect"
            )
            return {
                "condition": label,
                "total_table_s4_rows": len(rows_list),
                "control_rows": sum(1 for r in rows_list if r["is_control"]),
                "biological_rows": len(bio_rows),
                "unique_biological_loci": len({r["locus_tag"] for r in bio_rows}),
                "duplicate_locus_tags": sorted(
                    {r["locus_tag"] for r in bio_rows if r["is_duplicate_locus"]}
                ),
                "usable_measurement_rows": len(usable_rows),
                "unique_usable_biological_loci": len(unique_usable),
                "missing_measurement_rows": len(missing_rows),
                "missing_locus_tags": [r["locus_tag"] for r in missing_rows],
                "essential_strong_defect_rows": cat_all.get("essential_strong_defect", 0),
                "intermediate_effect_rows": cat_all.get("intermediate_effect", 0),
                "no_substantial_defect_rows": cat_all.get("no_substantial_defect", 0),
                "essential_strong_defect_unique_loci": cat_unique.get("essential_strong_defect", 0),
                "intermediate_effect_unique_loci": cat_unique.get("intermediate_effect", 0),
                "no_substantial_defect_unique_loci": cat_unique.get("no_substantial_defect", 0),
                "cds_essential_rows_matching_table_s1": cds_essential_rows,
                "cds_essential_unique_loci": cds_essential_unique,
            }

        return {
            "inspection": inspection,
            "table_s3_summary": {
                "total_sgrna_rows": len([r for r in s3_rows if r and any(c is not None for c in r)]),
                "mg1655_lb_valid_sgrnas": s3_lb_valid_total,
                "mg1655_m9_valid_sgrnas": s3_m9_valid_total,
            },
            "lb_rows": lb_rows,
            "m9_rows": m9_rows,
            "lb_summary": _summarize_condition(lb_rows, "LB_aerobic"),
            "m9_summary": _summarize_condition(m9_rows, "M9_glucose_aerobic"),
        }
    finally:
        wb.close()
