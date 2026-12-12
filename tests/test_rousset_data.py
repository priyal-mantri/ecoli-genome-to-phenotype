"""Unit tests for Stage 1 Rousset et al. (2021) MG1655 CRISPRi data processing.

All tests build small synthetic ``.xlsx`` workbooks in ``tmp_path`` and never
depend on external network downloads.
"""

from __future__ import annotations

import csv
from pathlib import Path
import sys

import openpyxl
import pytest

from ecoli_project.benchmarking import (
    classify_crispri_score,
    extract_rousset_mg1655_datasets,
    inspect_rousset_workbook,
)

_SCRIPTS_DIR = Path(__file__).resolve().parents[1] / "scripts"
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from process_rousset_data import process_rousset_mg1655


def _write_synthetic_rousset_workbook(path: Path, include_s4: bool = True) -> Path:
    """Create a minimal synthetic Excel workbook matching Rousset Table S1/S3/S4 layout."""
    wb = openpyxl.Workbook()
    ws1 = wb.active
    ws1.title = "Table S1"
    ws1.append(["Synthetic Table S1"])
    ws1.append([None])
    ws1.append([None, None, None, None, None, None, None, "CDS < -3"])
    ws1.append(["Strain name", "Genome size (Mb)", "Host", "Sample", "Path", "Phylogroup", "Accession", "LB", "M9-glucose", "GMM"])
    ws1.append(["K12-MG1655", 4.64, "Human", "Faeces", "Commensal", "A", "NC_000913.3", 1, 2, 1])

    ws3 = wb.create_sheet("Table S3")
    ws3.append(["Synthetic Table S3 | sgRNA log2FC"])
    ws3.append([None])
    ws3.append(["target", "MG1665 locus_tag", "gene_type", "gene", "strand", "product", "n_targets", "MG1655_LB", "MG1655_M9"])
    ws3.append(["AAAA", "b0001", "CDS", "synA", 1, "synthetic essential", 1, -5.0, -5.5])
    ws3.append(["CCCC", "b0002", "CDS", "synB", 1, "synthetic m9 essential", 1, 0.2, -4.1])
    ws3.append(["GGGG", "b0003", "CDS", "synMissing", 1, "synthetic missing", 1, "NaN", "NaN"])

    if include_s4:
        ws4 = wb.create_sheet("Table S4")
        ws4.append(["Synthetic Table 4 | Gene scores"])
        ws4.append([None])
        ws4.append(["gene", "locus_tag in MG1655", "gene_type", "strand", "product", "MG1655_LB", "MG1655_M9", "MG1655_GMM"])
        ws4.append(["synA", "b0001", "CDS", 1, "synthetic essential", -5.2, -5.6, -4.0])
        ws4.append(["synB", "b0002", "CDS", 1, "synthetic m9 essential", 0.1, -4.2, -0.5])
        ws4.append(["synMid", "b0004", "CDS", -1, "synthetic intermediate", -2.0, -0.4, 0.0])
        ws4.append(["synMissing", "b0003", "CDS", 1, "synthetic missing", "NaN", "NaN", "NaN"])
        ws4.append(["synDup", "b0001", "CDS", 1, "synthetic isoform 2", -5.2, -5.6, -4.0])
        ws4.append(["control", "control", "control", "NaN", "NaN", 0.0, 0.0, 0.0])

    wb.save(str(path))
    return path


def test_classify_crispri_score_boundaries() -> None:
    assert classify_crispri_score(-3.01) == "essential_strong_defect"
    assert classify_crispri_score(-3.0) == "intermediate_effect"
    assert classify_crispri_score(-1.5) == "intermediate_effect"
    assert classify_crispri_score(-1.0) == "intermediate_effect"
    assert classify_crispri_score(-0.99) == "no_substantial_defect"
    assert classify_crispri_score(None) == "missing_measurement"
    assert classify_crispri_score(0.0, is_control=True) == "control_baseline"


def test_inspect_and_extract_synthetic_rousset(tmp_path: Path) -> None:
    xlsx_path = _write_synthetic_rousset_workbook(tmp_path / "synthetic_rousset.xlsx")
    info = inspect_rousset_workbook(xlsx_path)
    assert "Table S3" in info["sheets"]
    assert "Table S4" in info["sheets"]
    assert info["table_s1_mg1655"]["strain"] == "K12-MG1655"

    extracted = extract_rousset_mg1655_datasets(xlsx_path)
    lb = extracted["lb_summary"]
    m9 = extracted["m9_summary"]

    assert lb["total_table_s4_rows"] == 6
    assert lb["control_rows"] == 1
    assert lb["biological_rows"] == 5
    assert lb["unique_biological_loci"] == 4
    assert lb["duplicate_locus_tags"] == ["b0001"]
    assert lb["missing_locus_tags"] == ["b0003"]
    assert lb["usable_measurement_rows"] == 4
    assert lb["unique_usable_biological_loci"] == 3
    assert lb["essential_strong_defect_unique_loci"] == 1
    assert m9["essential_strong_defect_unique_loci"] == 2

    # Continuous score preservation check
    b0002_m9 = next(r for r in extracted["m9_rows"] if r["locus_tag"] == "b0002")
    assert b0002_m9["gene_score"] == pytest.approx(-4.2)
    assert b0002_m9["intervention"] == "CRISPRi_repression"
    assert b0002_m9["strand"] == "+"


def test_rousset_invalid_inputs(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError):
        inspect_rousset_workbook(tmp_path / "missing.xlsx")

    empty_xlsx = tmp_path / "empty.xlsx"
    empty_xlsx.write_bytes(b"")
    with pytest.raises(ValueError):
        inspect_rousset_workbook(empty_xlsx)

    no_s4 = _write_synthetic_rousset_workbook(tmp_path / "no_s4.xlsx", include_s4=False)
    with pytest.raises(ValueError):
        inspect_rousset_workbook(no_s4)


def test_process_rousset_writes_expected_outputs(tmp_path: Path) -> None:
    xlsx_path = _write_synthetic_rousset_workbook(tmp_path / "synthetic_rousset.xlsx")
    result = process_rousset_mg1655(
        workbook_path=xlsx_path,
        processed_dir=tmp_path / "processed",
        tables_dir=tmp_path / "tables",
        reports_dir=tmp_path / "reports",
    )
    for out_path in result["outputs"].values():
        p = Path(out_path)
        assert p.is_file() and p.stat().st_size > 0

    with Path(result["outputs"]["lb_csv"]).open("r", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 6
    dup_rows = [r for r in rows if r["locus_tag"] == "b0001"]
    assert len(dup_rows) == 2
    assert all(r["is_duplicate_locus"] == "True" for r in dup_rows)
