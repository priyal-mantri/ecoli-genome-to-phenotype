"""Functional metabolic characterization of iML1515 (Phase 2, Task 4)."""

from __future__ import annotations

from collections import Counter
import json
from pathlib import Path
from typing import Any

# Landmark reactions verified directly against iML1515 reaction IDs
LANDMARK_PATHWAY_REACTIONS: dict[str, tuple[str, ...]] = {
    "Glycolysis": ("HEX1", "PGI", "PFK", "FBA", "TPI", "GAPD", "PGK", "PGM", "ENO", "PYK"),
    "Pentose phosphate pathway": ("G6PDH2r", "PGL", "GND", "RPE", "RPI", "TKT1", "TKT2", "TALA"),
    "Entner-Doudoroff pathway": ("EDD", "EDA"),
    "Pyruvate metabolism": ("PDH", "PFL", "LDH_D", "PPS"),
    "TCA cycle": ("CS", "ACONTa", "ACONTb", "ICDHyr", "AKGDH", "SUCOAS", "SUCDi", "FUM", "MDH"),
    "Energy metabolism": ("NADH16pp", "CYTBO3_4pp", "CYTBDpp", "ATPS4rpp"),
    "Biomass synthesis": (
        "BIOMASS_Ec_iML1515_core_75p37M",
        "BIOMASS_Ec_iML1515_WT_75p37M",
        "ATPM",
    ),
}

_AMINO_ACID_SUBSYSTEMS = frozenset(
    {
        "Alanine and Aspartate Metabolism",
        "Arginine and Proline Metabolism",
        "Cysteine Metabolism",
        "Glutamate Metabolism",
        "Glycine and Serine Metabolism",
        "Histidine Metabolism",
        "Methionine Metabolism",
        "Threonine and Lysine Metabolism",
        "Tyrosine, Tryptophan, and Phenylalanine Metabolism",
        "Valine, Leucine, and Isoleucine Metabolism",
    }
)

_NUCLEOTIDE_SUBSYSTEMS = frozenset(
    {
        "Nucleotide Salvage Pathway",
        "Purine and Pyrimidine Biosynthesis",
    }
)

_CENTRAL_CARBON_SUBSYSTEMS = frozenset(
    {
        "Glycolysis/Gluconeogenesis",
        "Pentose Phosphate Pathway",
        "Pyruvate Metabolism",
        "Citric Acid Cycle",
        "Anaplerotic Reactions",
        "Glyoxylate Metabolism",
    }
)


def load_subsystem_map_from_bigg_json(json_path: Path | str) -> dict[str, str]:
    """Load read-only reaction ``subsystem`` annotations from the companion BiGG JSON file."""
    path = Path(json_path)
    if not path.is_file():
        raise FileNotFoundError(f"Companion BiGG JSON file not found: {path}")

    data = json.loads(path.read_text(encoding="utf-8"))
    return {
        str(rxn["id"]): str(rxn.get("subsystem") or "")
        for rxn in data.get("reactions", [])
        if rxn.get("id")
    }


def _resolve_subsystem(rxn: Any, subsystem_map: dict[str, str] | None) -> str:
    """Resolve subsystem from the reaction itself first, falling back to companion JSON."""
    direct = (getattr(rxn, "subsystem", "") or "").strip()
    if direct:
        return direct
    if subsystem_map:
        mapped = (subsystem_map.get(rxn.id, "") or "").strip()
        if mapped:
            return mapped
    return "Unassigned"


def is_transport_reaction(rxn: Any) -> bool:
    """Return True if ``rxn`` moves metabolites across compartments or carries SBO:0000185."""
    sbo = str((getattr(rxn, "annotation", None) or {}).get("sbo", ""))
    if sbo == "SBO:0000185":
        return True
    compartments = {m.compartment for m in rxn.metabolites if getattr(m, "compartment", None)}
    return len(compartments) > 1


def summarize_subsystems(
    model: Any,
    subsystem_map: dict[str, str] | None = None,
) -> list[dict[str, Any]]:
    """Summarize reaction counts, GPR coverage, and reversibility across subsystems."""
    grouped: dict[str, list[Any]] = {}
    for rxn in model.reactions:
        sub = _resolve_subsystem(rxn, subsystem_map)
        grouped.setdefault(sub, []).append(rxn)

    rows: list[dict[str, Any]] = []
    for sub, rxns in sorted(grouped.items(), key=lambda item: (-len(item[1]), item[0])):
        with_gpr = sum(1 for r in rxns if (r.gene_reaction_rule or "").strip())
        reversible = sum(1 for r in rxns if r.reversibility)
        rows.append(
            {
                "subsystem": sub,
                "reaction_count": len(rxns),
                "reactions_with_gpr": with_gpr,
                "reactions_without_gpr": len(rxns) - with_gpr,
                "reversible_reactions": reversible,
                "sample_reaction_ids": ";".join(sorted(r.id for r in rxns)[:5]),
            }
        )
    return rows


def analyze_functional_areas(
    model: Any,
    subsystem_map: dict[str, str] | None = None,
) -> dict[str, Any]:
    """Characterize major metabolic areas, transport, exchange, and biomass in ``model``."""
    rxn_by_id = {r.id: r for r in model.reactions}
    boundary_ids = {r.id for r in model.boundary}
    exchange_ids = {r.id for r in model.exchanges}
    demand_ids = {r.id for r in model.demands}
    sink_ids = {r.id for r in model.sinks}
    transport_ids = {r.id for r in model.reactions if r.id not in boundary_ids and is_transport_reaction(r)}

    sbml_populated = sum(1 for r in model.reactions if (r.subsystem or "").strip())
    resolved_subsystems = {r.id: _resolve_subsystem(r, subsystem_map) for r in model.reactions}
    subsystem_counts = Counter(resolved_subsystems.values())

    def _rxns_in_subsystems(target_subs: set[str] | frozenset[str]) -> list[str]:
        return sorted(rid for rid, sub in resolved_subsystems.items() if sub in target_subs)

    # Verify landmark reactions in the loaded model
    landmark_checks: list[dict[str, Any]] = []
    for area, candidates in LANDMARK_PATHWAY_REACTIONS.items():
        present = [rid for rid in candidates if rid in rxn_by_id]
        missing = [rid for rid in candidates if rid not in rxn_by_id]
        sub_labels = sorted({resolved_subsystems[rid] for rid in present})
        landmark_checks.append(
            {
                "functional_area": area,
                "expected_landmarks": ";".join(candidates),
                "present_landmarks": ";".join(present),
                "missing_landmarks": ";".join(missing),
                "present_count": len(present),
                "total_checked": len(candidates),
                "subsystem_annotations_in_model": ";".join(sub_labels),
            }
        )

    area_rows = [
        {
            "functional_area": "Central carbon metabolism (combined core subsystems)",
            "reaction_count": len(_rxns_in_subsystems(_CENTRAL_CARBON_SUBSYSTEMS)),
            "basis": "Curated subsystems: Glycolysis/Gluconeogenesis, PPP, Pyruvate, TCA, Anaplerotic, Glyoxylate",
            "verified_landmarks": ";".join(
                rid for rid in ("HEX1", "PFK", "G6PDH2r", "PDH", "CS", "MDH") if rid in rxn_by_id
            ),
        },
        {
            "functional_area": "Glycolysis / Gluconeogenesis",
            "reaction_count": subsystem_counts.get("Glycolysis/Gluconeogenesis", 0),
            "basis": "Subsystem 'Glycolysis/Gluconeogenesis'",
            "verified_landmarks": ";".join(
                rid for rid in LANDMARK_PATHWAY_REACTIONS["Glycolysis"] if rid in rxn_by_id
            ),
        },
        {
            "functional_area": "Pentose phosphate pathway",
            "reaction_count": subsystem_counts.get("Pentose Phosphate Pathway", 0),
            "basis": "Subsystem 'Pentose Phosphate Pathway'",
            "verified_landmarks": ";".join(
                rid for rid in LANDMARK_PATHWAY_REACTIONS["Pentose phosphate pathway"] if rid in rxn_by_id
            ),
        },
        {
            "functional_area": "Entner-Doudoroff pathway",
            "reaction_count": sum(1 for rid in ("EDD", "EDA") if rid in rxn_by_id),
            "basis": (
                "Direct reaction verification (EDD, EDA); grouped under "
                + (
                    ", ".join(sorted({resolved_subsystems[r] for r in ("EDD", "EDA") if r in rxn_by_id}))
                    or "N/A"
                )
            ),
            "verified_landmarks": ";".join(rid for rid in ("EDD", "EDA") if rid in rxn_by_id),
        },
        {
            "functional_area": "Pyruvate metabolism",
            "reaction_count": subsystem_counts.get("Pyruvate Metabolism", 0),
            "basis": "Subsystem 'Pyruvate Metabolism'",
            "verified_landmarks": ";".join(
                rid for rid in LANDMARK_PATHWAY_REACTIONS["Pyruvate metabolism"] if rid in rxn_by_id
            ),
        },
        {
            "functional_area": "TCA cycle (Citric Acid Cycle)",
            "reaction_count": subsystem_counts.get("Citric Acid Cycle", 0),
            "basis": "Subsystem 'Citric Acid Cycle'",
            "verified_landmarks": ";".join(
                rid for rid in LANDMARK_PATHWAY_REACTIONS["TCA cycle"] if rid in rxn_by_id
            ),
        },
        {
            "functional_area": "Energy metabolism (Oxidative Phosphorylation)",
            "reaction_count": subsystem_counts.get("Oxidative Phosphorylation", 0),
            "basis": "Subsystem 'Oxidative Phosphorylation'",
            "verified_landmarks": ";".join(
                rid for rid in LANDMARK_PATHWAY_REACTIONS["Energy metabolism"] if rid in rxn_by_id
            ),
        },
        {
            "functional_area": "Amino acid metabolism / biosynthesis",
            "reaction_count": len(_rxns_in_subsystems(_AMINO_ACID_SUBSYSTEMS)),
            "basis": "10 curated amino-acid metabolism subsystems",
            "verified_landmarks": ";".join(
                rid for rid in ("ASPK", "THRS", "GLNS", "TRPS1", "HISPD") if rid in rxn_by_id
            ),
        },
        {
            "functional_area": "Nucleotide metabolism",
            "reaction_count": len(_rxns_in_subsystems(_NUCLEOTIDE_SUBSYSTEMS)),
            "basis": "Subsystems 'Nucleotide Salvage Pathway' + 'Purine and Pyrimidine Biosynthesis'",
            "verified_landmarks": ";".join(
                rid for rid in ("ADK1", "GLUPRT", "PRPPS", "TMDS") if rid in rxn_by_id
            ),
        },
        {
            "functional_area": "Transport reactions (multi-compartment / SBO:0000185)",
            "reaction_count": len(transport_ids),
            "basis": "Non-boundary reactions spanning >1 compartment or annotated SBO:0000185",
            "verified_landmarks": ";".join(
                rid for rid in ("GLCptspp", "O2tpp", "H2Otpp", "NH4tpp") if rid in rxn_by_id
            ),
        },
        {
            "functional_area": "Exchange reactions",
            "reaction_count": len(exchange_ids),
            "basis": "COBRApy model.exchanges (extracellular boundary reactions, SBO:0000627)",
            "verified_landmarks": ";".join(
                rid for rid in ("EX_glc__D_e", "EX_o2_e", "EX_nh4_e", "EX_pi_e") if rid in rxn_by_id
            ),
        },
        {
            "functional_area": "Biomass and maintenance functions",
            "reaction_count": subsystem_counts.get("Biomass and maintenance functions", 0)
            or sum(
                1
                for r in model.reactions
                if "BIOMASS" in r.id.upper()
                or str((r.annotation or {}).get("sbo", "")) == "SBO:0000629"
            ),
            "basis": "Subsystem 'Biomass and maintenance functions' / SBO:0000629 biomass reactions",
            "verified_landmarks": ";".join(
                rid for rid in LANDMARK_PATHWAY_REACTIONS["Biomass synthesis"] if rid in rxn_by_id
            ),
        },
    ]

    return {
        "sbml_direct_subsystem_count": sbml_populated,
        "companion_subsystem_source_used": subsystem_map is not None,
        "unassigned_subsystem_reactions": subsystem_counts.get("Unassigned", 0),
        "exchange_count": len(exchange_ids),
        "demand_count": len(demand_ids),
        "sink_count": len(sink_ids),
        "transport_count": len(transport_ids),
        "functional_areas": area_rows,
        "landmark_checks": landmark_checks,
    }
