"""Shared file and CSV input/output utilities."""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Any


def write_csv_rows(
    path: Path | str,
    rows: list[dict[str, Any]],
    fieldnames: list[str] | None = None,
) -> Path:
    """Write a list of dictionaries to a UTF-8 CSV file, creating parent directories."""
    out_path = Path(path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    if fieldnames is None:
        if not rows:
            raise ValueError("fieldnames must be provided when rows is empty.")
        fieldnames = list(rows[0].keys())

    with out_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    return out_path
