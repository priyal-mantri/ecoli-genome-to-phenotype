"""CLI entrypoint to inspect iML1515 structure and functional pathways (Stage 2).

Run from the repository root:
    python3 scripts/inspect_metabolic_model.py
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
from typing import Any

_SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if _SRC_DIR.is_dir() and str(_SRC_DIR) not in sys.path:
    sys.path.insert(0, str(_SRC_DIR))

from ecoli_project.config import MODEL_ID, get_project_paths
from ecoli_project.io_utils import write_csv_rows
from ecoli_project.metabolic_model import (
    analyze_functional_areas,
    extract_compartment_table,
    extract_gene_table,
    extract_metabolite_table,
    extract_reaction_table,
    load_metabolic_model,
    load_subsystem_map_from_bigg_json,
    summarize_model,
    summarize_subsystems,
)
from ecoli_project.visualization.plots import plot_functional_subsystems


def build_parser() -> argparse.ArgumentParser:
    """Create the CLI argument parser."""
    paths = get_project_paths()
    parser = argparse.ArgumentParser(
        description=f"Inspect {MODEL_ID} genes, reactions, metabolites, compartments, and pathways."
    )
    parser.add_argument(
        "--model",
        type=Path,
        default=paths.data_raw / f"{MODEL_ID}.xml",
        help="Path to iML1515 SBML model file.",
    )
    parser.add_argument(
        "--companion-json",
        type=Path,
        default=paths.data_raw / f"{MODEL_ID}.json",
        help="Optional BiGG JSON file used solely for subsystem annotations.",
    )
    parser.add_argument(
        "--processed-dir",
        type=Path,
        default=paths.data_processed,
        help="Directory for processed entity tables.",
    )
    parser.add_argument(
        "--tables-dir",
        type=Path,
        default=paths.results_tables,
        help="Directory for summary tables.",
    )
    parser.add_argument(
        "--figures-dir",
        type=Path,
        default=paths.results_figures / "metabolism",
        help="Directory for figures.",
    )
    return parser


def run_model_inspection(
    model: Any,
    processed_dir: Path,
    tables_dir: Path,
    figures_dir: Path,
    subsystem_map: dict[str, str] | None = None,
) -> dict[str, Any]:
    """Run Tasks 2 and 4 model inspection and write CSVs + subsystem figure."""
    summary = summarize_model(model)
    genes = extract_gene_table(model)
    reactions = extract_reaction_table(model)
    if subsystem_map:
        for row in reactions:
            if not row["subsystem"]:
                row["subsystem"] = subsystem_map.get(row["reaction_id"], "")
    metabolites = extract_metabolite_table(model)
    compartments = extract_compartment_table(model)

    subsystems = summarize_subsystems(model, subsystem_map=subsystem_map)
    functional = analyze_functional_areas(model, subsystem_map=subsystem_map)

    summary_rows = [
        {"metric": "model_id", "value": summary.model_id},
        {"metric": "model_name", "value": summary.model_name or "(empty in SBML)"},
        {"metric": "total_genes", "value": summary.num_genes},
        {"metric": "unique_gene_ids", "value": summary.unique_genes},
        {"metric": "total_reactions", "value": summary.num_reactions},
        {"metric": "unique_reaction_ids", "value": summary.unique_reactions},
        {"metric": "total_metabolites", "value": summary.num_metabolites},
        {"metric": "unique_metabolite_ids", "value": summary.unique_metabolites},
        {"metric": "total_compartments", "value": len(summary.compartments)},
        {"metric": "compartments", "value": ";".join(summary.compartments)},
    ]

    model_summary_csv = write_csv_rows(tables_dir / "model_summary.csv", summary_rows)
    genes_csv = write_csv_rows(processed_dir / "iml1515_genes.csv", genes)
    reactions_csv = write_csv_rows(processed_dir / "iml1515_reactions.csv", reactions)
    metabolites_csv = write_csv_rows(processed_dir / "iml1515_metabolites.csv", metabolites)
    compartments_csv = write_csv_rows(tables_dir / "compartment_summary.csv", compartments)
    subsystems_csv = write_csv_rows(tables_dir / "subsystem_summary.csv", subsystems)
    areas_csv = write_csv_rows(
        tables_dir / "functional_areas_summary.csv", functional["functional_areas"]
    )
    landmarks_csv = write_csv_rows(
        tables_dir / "landmark_pathway_reactions.csv", functional["landmark_checks"]
    )
    subsystems_png = plot_functional_subsystems(
        subsystems, figures_dir / "functional_subsystems.png"
    )

    return {
        "summary": {
            "model_id": summary.model_id,
            "model_name": summary.model_name,
            "num_genes": summary.num_genes,
            "unique_genes": summary.unique_genes,
            "num_reactions": summary.num_reactions,
            "unique_reactions": summary.unique_reactions,
            "num_metabolites": summary.num_metabolites,
            "unique_metabolites": summary.unique_metabolites,
            "compartments": list(summary.compartments),
        },
        "compartments": compartments,
        "subsystems": subsystems,
        "functional": functional,
        "outputs": {
            "model_summary_csv": str(model_summary_csv),
            "genes_csv": str(genes_csv),
            "reactions_csv": str(reactions_csv),
            "metabolites_csv": str(metabolites_csv),
            "compartments_csv": str(compartments_csv),
            "subsystems_csv": str(subsystems_csv),
            "functional_areas_csv": str(areas_csv),
            "landmark_reactions_csv": str(landmarks_csv),
            "functional_subsystems_png": str(subsystems_png),
        },
    }


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint."""
    args = build_parser().parse_args(argv)
    model = load_metabolic_model(args.model)
    subsystem_map = (
        load_subsystem_map_from_bigg_json(args.companion_json)
        if args.companion_json and args.companion_json.is_file()
        else None
    )
    result = run_model_inspection(
        model=model,
        processed_dir=args.processed_dir,
        tables_dir=args.tables_dir,
        figures_dir=args.figures_dir,
        subsystem_map=subsystem_map,
    )
    print(json.dumps({"summary": result["summary"], "outputs": result["outputs"]}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
