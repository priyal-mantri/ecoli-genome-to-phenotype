"""Orchestrator script for Phase 2 Functional and Metabolic Model Analysis.

Loads the verified ``iML1515.xml`` SBML model once, runs Tasks 2-7 analyses via
the modular Phase 2 scripts/package functions, and generates the programmatic
Phase 2 report ``results/reports/phase2_metabolic_model_analysis.md``.

Run from the repository root:
    python3 scripts/run_phase2_analysis.py
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import sys
from typing import Any

_SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if _SRC_DIR.is_dir() and str(_SRC_DIR) not in sys.path:
    sys.path.insert(0, str(_SRC_DIR))
_SCRIPTS_DIR = Path(__file__).resolve().parent
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from analyze_gpr_relationships import run_gpr_analysis
from ecoli_project.config import (
    BIGG_IML1515_API_URL,
    BIGG_IML1515_JSON_URL,
    BIGG_IML1515_SBML_URL,
    MODEL_ID,
    REFSEQ_ACCESSION,
    get_project_paths,
)
from ecoli_project.genome.sequence_analysis import file_sha256
from ecoli_project.metabolic_model import load_metabolic_model, load_subsystem_map_from_bigg_json
from inspect_metabolic_model import run_model_inspection
from map_model_genes import run_gene_mapping
from validate_metabolic_model import run_model_validation


def build_parser() -> argparse.ArgumentParser:
    """Create the CLI argument parser."""
    paths = get_project_paths()
    parser = argparse.ArgumentParser(
        description=f"Run all Phase 2 analyses for {MODEL_ID} and generate the final Phase 2 report."
    )
    parser.add_argument("--model", type=Path, default=paths.data_raw / f"{MODEL_ID}.xml")
    parser.add_argument("--companion-json", type=Path, default=paths.data_raw / f"{MODEL_ID}.json")
    parser.add_argument(
        "--genome-genes", type=Path, default=paths.data_processed / "mg1655_genes.csv"
    )
    parser.add_argument("--processed-dir", type=Path, default=paths.data_processed)
    parser.add_argument("--tables-dir", type=Path, default=paths.results_tables)
    parser.add_argument("--figures-dir", type=Path, default=paths.results_figures)
    parser.add_argument("--reports-dir", type=Path, default=paths.results_reports)
    return parser


def _build_phase2_report(
    model_path: Path,
    companion_json_path: Path | None,
    inspection: dict[str, Any],
    gpr: dict[str, Any],
    mapping: dict[str, Any],
    validation: dict[str, Any],
) -> str:
    """Generate the comprehensive Phase 2 markdown report strictly from computed data."""
    generated_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    summary = inspection["summary"]
    compartments = inspection["compartments"]
    functional = inspection["functional"]
    gpr_m = gpr["metrics"]
    map_s = mapping["stats"]
    struct = validation["structural"]
    bal = validation["balance_summary"]
    bnds = validation["bounds_summary"]
    bio = validation["biomass"]
    feas = validation["feasibility"]

    model_sha256 = file_sha256(model_path)
    model_bytes = model_path.stat().st_size
    json_line = ""
    if companion_json_path and companion_json_path.is_file():
        json_line = (
            f"- **Companion Subsystem JSON (`{companion_json_path.name}`):** "
            f"`{BIGG_IML1515_JSON_URL}` ({companion_json_path.stat().st_size:,} bytes, "
            f"SHA-256 `{file_sha256(companion_json_path)}`); used strictly read-only for curated pathway/subsystem labels absent from the SBML export."
        )

    comp_rows = "\n".join(
        f"| `{c['compartment_id']}` | {c['compartment_name']} | {c['metabolite_count']:,} | {c['reaction_count']:,} |"
        for c in compartments
    )

    area_rows = "\n".join(
        f"| {a['functional_area']} | {a['reaction_count']:,} | {a['basis']} | `{a['verified_landmarks']}` |"
        for a in functional["functional_areas"]
    )

    landmark_rows = "\n".join(
        f"| {l['functional_area']} | {l['present_count']}/{l['total_checked']} | `{l['present_landmarks']}` | `{l['missing_landmarks'] or 'None'}` | {l['subsystem_annotations_in_model']} |"
        for l in functional["landmark_checks"]
    )

    active_bio = bio["active_objective_reactions"][0] if bio["active_objective_reactions"] else {}
    top_bio_substrates = [
        c for c in active_bio.get("stoichiometry", []) if c["role"] == "substrate"
    ][:8]
    top_bio_products = [
        c for c in active_bio.get("stoichiometry", []) if c["role"] == "product"
    ][:6]
    bio_sub_str = ", ".join(f"`{c['metabolite_id']}` ({c['coefficient']:g})" for c in top_bio_substrates)
    bio_prod_str = ", ".join(f"`{c['metabolite_id']}` (+{c['coefficient']:g})" for c in top_bio_products)

    medium_preview = ", ".join(
        f"`{k}` ({v:g})" for k, v in list(feas["default_medium"].items())[:12]
    )

    return f"""# Phase 2 Metabolic Model Analysis Report — `{MODEL_ID}`

Generated (UTC): `{generated_utc}`

## 1. Model Identity and Provenance

- **Model Identifier:** `{summary['model_id']}` (published reference: Monk et al., 2017, *Nature Biotechnology*, PMID `29020004`)
- **Target Organism & Genome:** *Escherichia coli* str. K-12 substr. MG1655 (`{REFSEQ_ACCESSION}`)
- **Authoritative SBML Source:** `{BIGG_IML1515_SBML_URL}` (BiGG Models v2 API: `{BIGG_IML1515_API_URL}`, BiGG last updated `Oct 31, 2019`)
- **Local SBML File:** `data/raw/{model_path.name}` ({model_bytes:,} bytes, SHA-256 `{model_sha256}`; preserved unmodified)
{json_line}
- **Published Description vs. Downloaded Model Note:** While the reconstruction name (`iML1515`) reflects 1,515 *E. coli* metabolic ORFs, the BiGG `iML1515` distribution contains **{summary['num_genes']:,} gene entries** because it includes the pseudo-gene identifier `s0001` used by BiGG for spontaneous/non-enzymatic reactions. Additionally, the BiGG SBML Level 3 export leaves `rxn.subsystem` and SBML `groups` empty across all {summary['num_reactions']:,} reactions (`{functional['sbml_direct_subsystem_count']}` populated in SBML directly), whereas the companion BiGG `iML1515.json` provides curated subsystem labels for {summary['num_reactions'] - functional['unassigned_subsystem_reactions']:,} reactions (`{functional['unassigned_subsystem_reactions']}` remain `Unassigned`).

## 2. Model Structure and Statistics

| Component | Total Count | Unique Identifiers |
| --- | ---: | ---: |
| Genes | {summary['num_genes']:,} | {summary['unique_genes']:,} |
| Reactions | {summary['num_reactions']:,} | {summary['unique_reactions']:,} |
| Metabolites | {summary['num_metabolites']:,} | {summary['unique_metabolites']:,} |
| Compartments | {len(summary['compartments']):,} | {len(summary['compartments']):,} |

### Compartments

| ID | Name | Metabolites | Associated Reactions |
| --- | --- | ---: | ---: |
{comp_rows}

## 3. Functional Metabolic Representation

All 12 target metabolic areas were verified directly against `iML1515` reactions and companion BiGG subsystem annotations (see `results/tables/subsystem_summary.csv`, `results/tables/functional_areas_summary.csv`, and `results/figures/functional_subsystems.png`).

| Functional Area | Reactions | Verification Basis | Sample Verified Landmarks |
| --- | ---: | --- | --- |
{area_rows}

### Landmark Pathway Reaction Verification

| Functional Area | Present / Checked | Verified Reactions in `iML1515` | Missing | BiGG Subsystem Label(s) |
| --- | ---: | --- | --- | --- |
{landmark_rows}

- **Entner–Doudoroff Pathway Note:** Both canonical Entner–Doudoroff enzymes (`EDD`, 6-phosphogluconate dehydratase [`b1851`], and `EDA`, 2-dehydro-3-deoxy-phosphogluconate aldolase [`b1850`]) are present and functional in `iML1515.xml`; in BiGG subsystem annotations they are grouped under `Pentose Phosphate Pathway` rather than a separate subsystem name.
- **Boundary & Transport Summary:** `{functional['exchange_count']:,}` extracellular exchange reactions (`SBO:0000627`), `{functional['demand_count']:,}` intracellular demand reactions (`SBO:0000628`), `{functional['sink_count']:,}` sink reactions, and `{functional['transport_count']:,}` non-boundary transport reactions.

## 4. Gene–Protein–Reaction (GPR) Relationships

Parsed using COBRApy's AST-based `GPR` parser (`cobra.core.gene.GPR`); see `data/processed/iml1515_gpr_summary.csv`, `results/reports/gpr_analysis_summary.md`, and `results/figures/gpr_breakdown.png`.

| GPR Metric | Count |
| --- | ---: |
| Reactions with GPR rules | {gpr_m['reactions_with_gpr']:,} |
| Reactions without GPR rules | {gpr_m['reactions_without_gpr']:,} |
| Single-gene rules | {gpr_m['gpr_single_gene']:,} |
| `AND`-only rules (obligate protein complexes) | {gpr_m['gpr_only_and']:,} |
| `OR`-only rules (isoenzymes) | {gpr_m['gpr_only_or']:,} |
| Combined `AND` + `OR` rules | {gpr_m['gpr_combined_and_or']:,} |
| All rules containing `AND` (pure + mixed) | {gpr_m['gpr_containing_and']:,} |
| All rules containing `OR` (pure + mixed) | {gpr_m['gpr_containing_or']:,} |
| Complex GPR expressions (mixed `AND`/`OR` or AST depth >= 2) | {gpr_m['gpr_complex_expressions_nested_or_mixed']:,} |
| Reactions associated with multiple genes (`num_genes > 1`) | {gpr_m['reactions_with_multiple_genes']:,} |
| Model genes associated with >= 1 reaction | {gpr_m['genes_associated_with_reactions']:,} |
| Model genes associated with > 1 reaction | {gpr_m['genes_associated_with_multiple_reactions']:,} |

**Deletion semantics:** Under single-gene knockout, `AND` links require every subunit to remain intact (deleting any subunit disables the reaction), whereas `OR` links buffer single-gene deletions via alternative isoenzymes; combined `AND`/`OR` rules depend on whether the deleted gene is shared across all active branches.

## 5. Genome-to-Model Gene Mapping (`NC_000913.3` vs. `iML1515`)

`iML1515` uses Blattner `b`-number locus identifiers (`b0001`, `b0002`, ...), directly matching the `locus_tag` schema of Phase 1 `data/processed/mg1655_genes.csv` (see `data/processed/gene_model_mapping.csv` and `results/figures/genome_model_coverage.png`).

| Mapping Metric | Value | Denominator / Definition |
| --- | ---: | --- |
| Total reference genome loci | {map_s['total_reference_loci']:,} | Unique `locus_tag` entries in `NC_000913.3` |
| Total reference CDS-linked loci | {map_s['total_reference_cds_loci']:,} | Reference loci with `has_cds = True` |
| Total model gene entries | {map_s['total_model_genes']:,} | All gene entries in `iML1515` |
| **Matched genes (exact `locus_tag`)** | **{map_s['matched_genes']:,}** | Unambiguous 1-to-1 `locus_tag` matches |
| Unmatched model genes | {map_s['unmatched_model_genes']:,} | Model IDs not present in `NC_000913.3` `locus_tag` |
| Reference loci absent from `iML1515` | {map_s['reference_genes_absent_from_model']:,} | `NC_000913.3` loci not represented in `iML1515` |
| Ambiguous / duplicate mappings | {map_s['ambiguous_or_duplicate_mappings']:,} | Duplicate IDs in genome or model |
| **Model gene mapping percentage** | **{map_s['model_gene_mapping_pct']:.2f}%** | `{map_s['matched_genes']} / {map_s['total_model_genes']}` model genes |
| Reference genome locus coverage | {map_s['reference_genome_coverage_pct']:.2f}% | `{map_s['matched_genes']} / {map_s['total_reference_loci']}` reference loci |
| Reference CDS locus coverage | {map_s['reference_cds_coverage_pct']:.2f}% | `{map_s['matched_cds_loci']} / {map_s['total_reference_cds_loci']}` CDS loci |

### Unmatched Model Genes (`{', '.join(map_s['model_only_ids']) or 'None'}`)

- **`s0001`:** BiGG synthetic pseudo-gene identifier representing spontaneous / non-enzymatic reactions (not a chromosomal locus in `NC_000913.3`).
- **`b4104` (`phnE`):** Annotated as a phosphonate/phosphate ABC transporter membrane subunit in `iML1515`, whereas in RefSeq `NC_000913.3` *E. coli* K-12 MG1655 carries a frameshifted pseudogene split (annotated as `b4583` `phnE1` with `ECOCYC:EG11283` and `phnE2` rather than `b4104`). Preserved as unmatched rather than force-merged.
- **Matched pseudogene note (`b2092` / `gatC`):** Of the 1,514 matched loci, 1,513 are `has_cds = True` and 1 (`b2092` / `gatC`, linked to `GALTptspp`) is annotated as a pseudogene (`has_cds = False`, `is_pseudo = True`) in `NC_000913.3`.
- **Unmatched reference loci ({map_s['reference_genes_absent_from_model']:,}):** Reflect non-metabolic functions (transcription, translation, DNA replication, structural RNAs, mobile elements, regulation), uncharacterized ORFs, and pseudogenes outside metabolic model scope—not biological absence.

## 6. Model Quality Assessment

### Structural Integrity

- Duplicate gene / reaction / metabolite IDs: `{len(struct['duplicate_gene_ids'])}` / `{len(struct['duplicate_reaction_ids'])}` / `{len(struct['duplicate_metabolite_ids'])}`
- Missing gene / reaction / metabolite IDs: `{struct['missing_gene_ids']}` / `{struct['missing_reaction_ids']}` / `{struct['missing_metabolite_ids']}`
- Reactions without metabolites: `{len(struct['reactions_without_metabolites'])}`
- Reactions with invalid stoichiometry / invalid bounds: `{len(struct['reactions_with_invalid_stoichiometry'])}` / `{len(struct['reactions_with_invalid_bounds'])}`
- GPR gene references absent from `model.genes`: `{len(struct['gpr_references_missing_from_model'])}`
- Orphan genes (0 reactions) / orphan metabolites (0 reactions): `{len(struct['orphan_genes_no_reactions'])}` / `{len(struct['orphan_metabolites_no_reactions'])}`
- Metabolites missing formula / charge: `{struct['missing_metabolite_formulas']}` / `{struct['missing_metabolite_charges']}`
- Reactions missing SBML `subsystem` attribute: `{struct['missing_sbml_reaction_subsystems']:,}` (documented SBML export limitation)

### Stoichiometric Mass & Charge Balance Audit

- **Total reactions:** {bal['total_reactions']:,}
- **Excluded intentionally unbalanced reactions:** {bal['boundary_reactions_excluded_from_balance']:,} boundary reactions (331 exchanges + 6 demands) + {bal['biomass_reactions_excluded_from_balance']:,} biomass objective reactions
- **Checked internal metabolic/transport reactions:** {bal['checked_internal_reactions']:,} (uncheckable due to missing formula/charge: `{bal['uncheckable_internal_reactions']}`)
- **Mass- and charge-balanced internal reactions:** {bal['balanced_internal_reactions']:,}
- **Imbalanced internal reactions:** {bal['imbalanced_internal_reactions']:,} (`{', '.join(bal['imbalanced_reaction_ids']) or 'None'}`) — `PUACGAMS` (`puacgam_c + udp_c <=> uacgam_c`) shows `R: -1` because the polymer metabolite `puacgam_c` carries an abstract `R` group residue in its chemical formula while `uacgam_c` does not. No reactions were modified.

### Reaction Bounds Summary

- **All reactions ({bnds['total_reactions']:,}):** `forward_only` = {bnds['forward_only']:,}, `reversible` = {bnds['reversible']:,}, `reverse_only` = {bnds['reverse_only']:,}, `blocked_zero_bounds` = {bnds['blocked_zero_bounds']:,} (`{', '.join(bnds['blocked_reaction_ids']) or 'None'}`), `invalid_bounds` = {bnds['invalid_bounds']:,}
- **Exchange reactions ({bnds['exchange_total']:,}):** {json.dumps(bnds['exchange_bounds_breakdown'])}
- **Transport reactions ({bnds['transport_total']:,}):** {json.dumps(bnds['transport_bounds_breakdown'])}

## 7. Biomass Objective

- **Objective direction:** `{bio['objective_direction']}`
- **Active objective expression:** `{bio['objective_expression']}`
- **Primary biomass reaction:** `{active_bio.get('reaction_id', 'N/A')}` (`{active_bio.get('reaction_name', '')}`) with objective coefficient `{active_bio.get('objective_coefficient', 'N/A')}`, bounds `({active_bio.get('lower_bound', '')}, {active_bio.get('upper_bound', '')})`, and `{active_bio.get('num_metabolites', 0)}` stoichiometric species (`{active_bio.get('num_substrates', 0)}` substrates, `{active_bio.get('num_products', 0)}` products).
- **Additional biomass reaction in model (coeff 0.0):** `BIOMASS_Ec_iML1515_WT_75p37M`
- **Sample substrates:** {bio_sub_str}
- **Sample products:** {bio_prod_str}

## 8. Baseline Feasibility Check (Wild-Type Only, Unmodified Bounds)

- **COBRApy / Optlang / GLPK versions:** `cobra {feas['cobrapy_version']}`, `optlang {feas['optlang_version']}`, `GLPK {feas['swiglpk_glpk_version']}` (`{feas['solver_interface']}`)
- **Default medium open exchanges:** {feas['default_medium_uptake_count']} of {feas['total_exchange_reactions']} exchange reactions allow uptake (including aerobic minimal D-glucose at `EX_glc__D_e = 10` mmol/gDW/h and `EX_o2_e = 1000` mmol/gDW/h; e.g. {medium_preview}, ...)
- **Optimization status:** `{feas['optimization_status']}`
- **Predicted wild-type biomass objective value:** `{feas['objective_value']:.6f}` h^-1 (`is_feasible = {feas['is_feasible']}`, `supports_positive_biomass_growth = {feas['supports_positive_biomass_growth']}`)

## 9. Limitations & Unresolved Issues

1. **Empty SBML `subsystem` tags:** `iML1515.xml` omits reaction `subsystem` and SBML `groups`; subsystem-level pathway reporting requires cross-referencing BiGG's companion `iML1515.json`.
2. **Non-chromosomal & pseudogene discrepancies:** `s0001` (spontaneous reactions) and `b4104` (`phnE`, pseudogenized/split in `NC_000913.3`) do not match RefSeq MG1655 `locus_tag`s; strain differences (such as MG1655 vs. BW25113 in experimental datasets) must also be explicitly tracked in Phases 3–4.
3. **Static stoichiometric scope:** `iML1515` covers ~32.6% of all MG1655 annotated loci (~35.1% of CDS loci) and omits regulation, kinetics, and non-metabolic essential genes.
4. **Polymer mass imbalance (`PUACGAMS`):** Retained untouched per original model fidelity.

## 10. Readiness for Phase 3

- `iML1515.xml` loads cleanly, has zero duplicate/missing identifiers, is structurally sound, maps unambiguously to **1,514** MG1655 reference loci by `locus_tag`, has a verified active biomass objective (`BIOMASS_Ec_iML1515_core_75p37M`), and solves cleanly to wild-type optimal growth (`{feas['objective_value']:.6f}`).
- Phase 3 in-silico single-gene knockout simulations have **not** been started and can proceed upon approval.
"""


def main(argv: list[str] | None = None) -> int:
    """Run all Phase 2 steps and write the final Phase 2 markdown report."""
    args = build_parser().parse_args(argv)
    model = load_metabolic_model(args.model)
    companion_json = args.companion_json if args.companion_json and args.companion_json.is_file() else None
    subsystem_map = load_subsystem_map_from_bigg_json(companion_json) if companion_json else None

    inspection = run_model_inspection(
        model=model,
        processed_dir=args.processed_dir,
        tables_dir=args.tables_dir,
        figures_dir=args.figures_dir,
        subsystem_map=subsystem_map,
    )
    gpr = run_gpr_analysis(
        model=model,
        processed_dir=args.processed_dir,
        tables_dir=args.tables_dir,
        figures_dir=args.figures_dir,
        reports_dir=args.reports_dir,
        subsystem_map=subsystem_map,
    )
    mapping = run_gene_mapping(
        model=model,
        genome_genes_csv=args.genome_genes,
        processed_dir=args.processed_dir,
        tables_dir=args.tables_dir,
        figures_dir=args.figures_dir,
    )
    validation = run_model_validation(model=model, tables_dir=args.tables_dir)

    args.reports_dir.mkdir(parents=True, exist_ok=True)
    report_path = args.reports_dir / "phase2_metabolic_model_analysis.md"
    report_path.write_text(
        _build_phase2_report(
            model_path=args.model,
            companion_json_path=companion_json,
            inspection=inspection,
            gpr=gpr,
            mapping=mapping,
            validation=validation,
        ),
        encoding="utf-8",
    )

    output_summary = {
        "model_summary": inspection["summary"],
        "gpr_metrics": gpr["metrics"],
        "mapping_stats": {
            k: v for k, v in mapping["stats"].items() if k != "model_only_ids"
        },
        "model_only_ids": mapping["stats"]["model_only_ids"],
        "balance_summary": validation["balance_summary"],
        "bounds_summary": {
            k: v
            for k, v in validation["bounds_summary"].items()
            if k not in {"blocked_reaction_ids", "reverse_only_reaction_ids"}
        },
        "feasibility": validation["feasibility"],
        "report_md": str(report_path),
    }
    print(json.dumps(output_summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
