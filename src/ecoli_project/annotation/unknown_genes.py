"""Candidate screening and multi-source evidence integration for poorly characterized E. coli genes (Stage 8).

Combines Phase 1 GenBank/reference annotations, Phase 2 iML1515 mapping, Stage 1-4
Rousset CRISPRi measurements, and externally fetched UniProtKB, InterPro, MMseqs2,
and AlphaFold DB metadata to formulate cautious, explicitly attributed hypotheses.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
import json
from pathlib import Path
import re
from typing import Any

from ecoli_project.genome.mutation import extract_verified_cds_map

_UNKNOWN_KEYWORDS = ("uncharacterized", "hypothetical", "duf", "unknown function", "upf")
_PARTIAL_KEYWORDS = ("putative", "probable", "family protein", "domain-containing", "predicted", "-like protein")


@dataclass(frozen=True)
class UnknownGeneTargetSpec:
    """Target gene metadata and curated scientific hypotheses for Stage 8 profiles."""

    locus_tag: str
    uniprot_accession: str
    selection_rationale: str
    known_pdb_ids: tuple[str, ...]
    ortholog_pdb_notes: str
    hypotheses: tuple[dict[str, str], ...]
    recommended_experiments: tuple[str, ...]


DEFAULT_STAGE8_TARGETS: tuple[UnknownGeneTargetSpec, ...] = (
    UnknownGeneTargetSpec(
        locus_tag="b2948",
        uniprot_accession="P0A8W5",
        selection_rationale=(
            "Full-length 187-aa conserved bacterial DUF/UPF0301 protein (DUF179 / AlgH-like) with "
            "a strong LB CRISPRi fitness defect (-5.974) and intermediate M9 defect (-2.797), absent "
            "from iML1515, lacking any UniProtKB FUNCTION annotation or E. coli PDB structure, and "
            "paired at a 0-bp junction with RNase H-like nuclease yqgF (b2949)."
        ),
        known_pdb_ids=(),
        ortholog_pdb_notes=(
            "No direct E. coli experimental PDB structure; solved Proteobacteria UPF0301 orthologs in "
            "IPR003774 include Vibrio cholerae VC_0467 (PDB 2AJ2 X-ray, 2HAF, 46.5% global identity), "
            "Shewanella oneidensis SO_3346 (PDB 2GZO, 45.5% identity), and Pseudomonas aeruginosa AlgH "
            "(PDB 2MUI solution NMR, 43.9% identity), all deposited as 'UNKNOWN FUNCTION'."
        ),
        hypotheses=(
            {
                "id": "H1",
                "title": "RNA-metabolism / nuclease-pathway accessory factor or transcriptional co-unit with yqgF",
                "confidence": "moderate",
                "supporting_evidence": (
                    "Adjacent 0-bp co-directional gene junction with yqgF (b2949, ribonuclease H-like nuclease, "
                    "LB=-4.946, M9=-3.050); UniProt GO cytosol (GO:0005829) and antibiotic-response term; "
                    "highly ordered 180-aa single rigid structural domain (AlphaFold pLDDT 90.38)."
                ),
                "alternative_explanations": (
                    "CRISPRi knockdown of yqgE on the + strand may exert strong downstream operon polarity onto "
                    "essential yqgF rather than reflecting intrinsic essentiality of YqgE itself; co-transcription "
                    "alone does not establish biochemical interaction with YqgF."
                ),
                "validation_experiment": (
                    "Construct a markerless non-polar in-frame delta-yqgE deletion (with native RBS preserved for yqgF) "
                    "plus trans-complementation with plasmid-borne yqgE vs. yqgF to decouple polarity from intrinsic function."
                ),
            },
            {
                "id": "H2",
                "title": "Conserved bacterial cytosolic stress/regulatory fold lacking an annotated metabolic reaction",
                "confidence": "low",
                "supporting_evidence": (
                    "Universal Proteobacterial conservation (>5,000 MMseqs2 UniRef100 hits; IPR003774 / PF02622 "
                    "AlgH-like two-subdomain VC0467 fold) despite complete absence from iML1515 and absence of "
                    "known catalytic motifs across 343 reviewed Swiss-Prot IPR003774 family orthologs."
                ),
                "alternative_explanations": (
                    "Protein could function as a structural scaffold, protein-protein interaction adaptor, or "
                    "ligand-binding regulator rather than an enzyme."
                ),
                "validation_experiment": (
                    "Co-immunoprecipitation / pull-down mass spectrometry of tagged YqgE in exponential MG1655 "
                    "followed by targeted mutational disruption of conserved surface pockets seen in AF-P0A8W5 / 2AJ2."
                ),
            },
        ),
        recommended_experiments=(
            "Non-polar in-frame deletion of b2948 with yqgF transcript/protein quantification (RT-qPCR) to resolve CRISPRi polarity.",
            "Pull-down / affinity proteomics of epitope-tagged YqgE in LB and M9-glucose to identify physical partners.",
            "Differential scanning fluorimetry or metabolomic ligand screening guided by conserved cleft residues on AF-P0A8W5-F1 / PDB 2AJ2.",
        ),
    ),
    UnknownGeneTargetSpec(
        locus_tag="b0631",
        uniprot_accession="P0A8J4",
        selection_rationale=(
            "Conserved bacterial DUF493 / UPF0250 protein (87 aa) with an LB-specific strong CRISPRi "
            "defect (-3.297) and neutral M9-glucose phenotype (+0.003), absent from iML1515, lacking any "
            "UniProtKB FUNCTION comment across the entire IPR007454 family, and supported by an experimental "
            "E. coli solution NMR structure (PDB 1RWU) plus AlphaFold prediction."
        ),
        known_pdb_ids=("1RWU",),
        ortholog_pdb_notes=(
            "Direct E. coli K-12 solution NMR structure PDB 1RWU (Northeast Structural Genomics Consortium; "
            "Kozlov et al., 2004 J. Bacteriol., PMID 15547281), noting structural similarity of the mixed "
            "alpha-beta fold to allosteric ACT-like regulatory domains; Helicobacter pylori ortholog HP_0495 "
            "(O25237, 20.7% global identity) also has NMR structures (PDB 2H9Z, 2JOQ) with unknown function."
        ),
        hypotheses=(
            {
                "id": "H1",
                "title": "Small-molecule-binding allosteric regulatory module active during rapid rich-medium growth or cell-envelope/stress adaptation",
                "confidence": "moderate",
                "supporting_evidence": (
                    "Experimental NMR fold (PDB 1RWU) reported as structurally homologous to allosteric regulatory "
                    "domains (PMID 15547281); strong CRISPRi fitness defect restricted to rich LB medium (-3.297) "
                    "vs. neutral M9 (+0.003); downstream lipB (-2.23 LB / -1.71 M9) does not easily explain an "
                    "LB-only CRISPRi defect; UniProt GO heat-response / cytosol terms."
                ),
                "alternative_explanations": (
                    "LB-specific defect could arise from condition-dependent CRISPRi sgRNA efficiency, indirect "
                    "transcriptional interference in the dacA-ybeD-lipB locus (note dacA peptidoglycan carboxypeptidase "
                    "is 109 bp upstream on the - strand), or an unmodeled rich-medium stress sensitivity."
                ),
                "validation_experiment": (
                    "Generate a clean delta-ybeD knockout in MG1655 and compare growth curves in LB vs. M9-glucose, "
                    "complemented with wild-type ybeD vs. point variants in the putative ligand-binding pocket of PDB 1RWU."
                ),
            },
            {
                "id": "H2",
                "title": "Accessory factor modulating lipB / lipoyl-protein or cell-envelope homeostasis in nutrient-rich broth",
                "confidence": "low",
                "supporting_evidence": (
                    "Proximity (100 bp) upstream of lipB (b0630, lipoyl(octanoyl) transferase) on the - strand "
                    "and shared operon-region characterization literature (PMID 8444795)."
                ),
                "alternative_explanations": (
                    "LipB is modeled in iML1515 (essential in M9 without exogenous lipoate), whereas ybeD has +0.003 "
                    "in M9, indicating any ybeD effect is distinct from simple loss of lipB catalysis."
                ),
                "validation_experiment": (
                    "Measure lipoate-dependent enzyme activities (PDH/OGDH) and lipB expression in delta-ybeD vs. WT "
                    "grown in LB and M9-glucose."
                ),
            },
        ),
        recommended_experiments=(
            "Clean delta-ybeD growth-kinetics comparison in LB vs. M9-glucose (plus heat/envelope stress assays) with plasmid complementation.",
            "NMR titration / thermal shift ligand screening against amino acids and central metabolites using recombinant YbeD (guided by PDB 1RWU).",
            "Transcriptional reporter / RT-qPCR checks on flanking dacA and lipB under ybeD CRISPRi knockdown vs. delta-ybeD deletion.",
        ),
    ),
)


def classify_annotation_tier(
    product: str,
    *,
    is_pseudo: bool = False,
) -> str:
    """Classify a gene's reference product description without relying solely on y-prefix symbols."""
    if is_pseudo:
        return "pseudogene_or_artifact"
    text = (product or "").strip().lower()
    if not text:
        return "unknown_hypothetical_duf"
    if any(kw in text for kw in _UNKNOWN_KEYWORDS):
        return "unknown_hypothetical_duf"
    if any(kw in text for kw in _PARTIAL_KEYWORDS):
        return "partially_characterized"
    return "well_characterized"


def _read_csv_dicts(path: Path | str) -> list[dict[str, str]]:
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(f"Required input CSV not found: {p}")
    with p.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def _load_rousset_by_locus(path: Path | str) -> dict[str, dict[str, str]]:
    rows: dict[str, dict[str, str]] = {}
    for row in _read_csv_dicts(path):
        if row.get("gene_type") == "CDS" and row.get("duplicate_occurrence") == "1":
            rows[row["locus_tag"]] = row
    return rows


def screen_unknown_gene_candidates(
    mg1655_genes_path: Path | str,
    rousset_lb_path: Path | str,
    rousset_m9_path: Path | str,
    mapping_path: Path | str,
    *,
    known_antifam_loci: set[str] | None = None,
    known_characterized_overrides: set[str] | None = None,
) -> tuple[dict[str, int], list[dict[str, Any]]]:
    """Screen all MG1655 loci by annotation tier, CDS validity, iML1515 presence, and Rousset defect."""
    mg_rows = _read_csv_dicts(mg1655_genes_path)
    lb_by_lt = _load_rousset_by_locus(rousset_lb_path)
    m9_by_lt = _load_rousset_by_locus(rousset_m9_path)
    map_by_lt = {r["reference_locus_tag"]: r for r in _read_csv_dicts(mapping_path)}

    antifam_set = known_antifam_loci or set()
    char_override_set = known_characterized_overrides or set()

    tier_counts: dict[str, int] = {
        "well_characterized": 0,
        "partially_characterized": 0,
        "unknown_hypothetical_duf": 0,
        "pseudogene_or_artifact": 0,
    }
    candidates: list[dict[str, Any]] = []

    for idx, g in enumerate(mg_rows):
        lt = g["locus_tag"]
        has_cds = g.get("has_cds") == "True"
        is_pseudo = g.get("is_pseudo") == "True"
        if not has_cds:
            continue

        tier = classify_annotation_tier(g.get("product", ""), is_pseudo=is_pseudo)
        tier_counts[tier] += 1
        if tier != "unknown_hypothetical_duf":
            continue

        rl = lb_by_lt.get(lt, {})
        rm = m9_by_lt.get(lt, {})
        lb_usable = rl.get("has_usable_measurement") == "True"
        m9_usable = rm.get("has_usable_measurement") == "True"
        lb_score = float(rl["gene_score"]) if lb_usable else None
        m9_score = float(rm["gene_score"]) if m9_usable else None
        scores = [s for s in (lb_score, m9_score) if s is not None]
        min_score = min(scores) if scores else None

        in_iml = bool((map_by_lt.get(lt) or {}).get("model_gene_id"))
        length_bp = int(g["length_bp"])
        protein_len_est = (length_bp // 3) - 1

        # Check immediate downstream neighbor on same strand for CRISPRi polarity caveat.
        strand = g.get("strand", "")
        same_strand_neighbors = []
        step_dir = 1 if strand == "+" else -1
        nb_idx = idx + step_dir
        if 0 <= nb_idx < len(mg_rows):
            nb = mg_rows[nb_idx]
            if nb.get("strand") == strand:
                nb_lb = lb_by_lt.get(nb["locus_tag"], {})
                nb_m9 = m9_by_lt.get(nb["locus_tag"], {})
                nb_lb_s = float(nb_lb["gene_score"]) if nb_lb.get("has_usable_measurement") == "True" else None
                nb_m9_s = float(nb_m9["gene_score"]) if nb_m9.get("has_usable_measurement") == "True" else None
                same_strand_neighbors.append((nb["locus_tag"], nb.get("gene_symbol", ""), nb_lb_s, nb_m9_s))

        ds_lt = same_strand_neighbors[0][0] if same_strand_neighbors else ""
        ds_sym = same_strand_neighbors[0][1] if same_strand_neighbors else ""
        ds_essential = bool(
            same_strand_neighbors
            and any(s is not None and s < -3.0 for s in same_strand_neighbors[0][2:])
        )

        # Screening exclusion / refinement note
        notes = []
        if lt in antifam_set:
            notes.append("InterPro AntiFam ANF00069 flag (potential non-coding regulatory artifact)")
        if lt in char_override_set:
            notes.append("UniProtKB curated FUNCTION present (partially characterized despite DUF label)")
        if ds_essential:
            notes.append(f"Co-directional downstream essential neighbor {ds_lt} ({ds_sym}); possible polarity")
        if protein_len_est < 80:
            notes.append("Short peptide (<80 aa)")

        candidates.append(
            {
                "locus_tag": lt,
                "gene_symbol": g.get("gene_symbol", ""),
                "product": g.get("product", ""),
                "strand": strand,
                "start": int(g["start"]),
                "end": int(g["end"]),
                "length_bp": length_bp,
                "protein_length_aa_est": protein_len_est,
                "in_iml1515": in_iml,
                "exp_lb_usable": lb_usable,
                "exp_m9_usable": m9_usable,
                "exp_lb_score": round(lb_score, 4) if lb_score is not None else "",
                "exp_m9_score": round(m9_score, 4) if m9_score is not None else "",
                "exp_min_score": round(min_score, 4) if min_score is not None else "",
                "has_strong_defect_lt_minus3": bool(min_score is not None and min_score < -3.0),
                "downstream_same_strand_gene": f"{ds_lt} ({ds_sym})" if ds_lt else "",
                "downstream_neighbor_defect_lt_minus3": ds_essential,
                "screening_notes": "; ".join(notes),
            }
        )

    # Sort primarily by strong defect first (most negative min_score), then longer CDS cleanly
    candidates.sort(
        key=lambda r: (
            0 if r["exp_min_score"] != "" else 1,
            float(r["exp_min_score"]) if r["exp_min_score"] != "" else 999.0,
            -int(r["protein_length_aa_est"]),
            r["locus_tag"],
        )
    )
    for rank_i, row in enumerate(candidates, start=1):
        row["candidate_rank"] = rank_i
    return tier_counts, candidates


def extract_genomic_neighborhood(
    mg1655_genes_path: Path | str,
    locus_tag: str,
    rousset_lb_path: Path | str,
    rousset_m9_path: Path | str,
    mapping_path: Path | str,
    *,
    window: int = 3,
) -> list[dict[str, Any]]:
    """Extract flanking upstream and downstream genes for a target locus tag."""
    mg_rows = _read_csv_dicts(mg1655_genes_path)
    lb_by_lt = _load_rousset_by_locus(rousset_lb_path)
    m9_by_lt = _load_rousset_by_locus(rousset_m9_path)
    map_by_lt = {r["reference_locus_tag"]: r for r in _read_csv_dicts(mapping_path)}

    idx_by_lt = {g["locus_tag"]: i for i, g in enumerate(mg_rows)}
    if locus_tag not in idx_by_lt:
        raise KeyError(f"Locus tag '{locus_tag}' not found in {mg1655_genes_path}")

    center_i = idx_by_lt[locus_tag]
    center_g = mg_rows[center_i]
    c_start, c_end = int(center_g["start"]), int(center_g["end"])

    neighbors: list[dict[str, Any]] = []
    for j in range(max(0, center_i - window), min(len(mg_rows), center_i + window + 1)):
        g = mg_rows[j]
        lt = g["locus_tag"]
        g_start, g_end = int(g["start"]), int(g["end"])
        if j == center_i:
            rel_gap = 0
            rel_pos = "target"
        elif g_end < c_start:
            rel_gap = c_start - g_end - 1
            rel_pos = "left_genomic"
        elif g_start > c_end:
            rel_gap = g_start - c_end - 1
            rel_pos = "right_genomic"
        else:
            rel_gap = 0
            rel_pos = "overlapping"

        rl = lb_by_lt.get(lt, {})
        rm = m9_by_lt.get(lt, {})
        s_lb = float(rl["gene_score"]) if rl.get("has_usable_measurement") == "True" else None
        s_m9 = float(rm["gene_score"]) if rm.get("has_usable_measurement") == "True" else None

        neighbors.append(
            {
                "locus_tag": lt,
                "gene_symbol": g.get("gene_symbol", ""),
                "feature_types": g.get("feature_types", ""),
                "start": g_start,
                "end": g_end,
                "strand": g.get("strand", ""),
                "same_strand_as_target": g.get("strand", "") == center_g.get("strand", ""),
                "relative_position": rel_pos,
                "gap_bp_to_target": rel_gap,
                "product": g.get("product", ""),
                "in_iml1515": bool((map_by_lt.get(lt) or {}).get("model_gene_id")),
                "exp_lb_score": round(s_lb, 4) if s_lb is not None else "NA",
                "exp_m9_score": round(s_m9, 4) if s_m9 is not None else "NA",
            }
        )
    return neighbors


def parse_uniprot_entry(uniprot_json_path: Path | str | None, accession: str) -> dict[str, Any]:
    """Parse a saved UniProtKB search JSON for a specific accession."""
    if not uniprot_json_path:
        return {"available": False, "reason": "No UniProt JSON file provided."}
    p = Path(uniprot_json_path)
    if not p.is_file():
        return {"available": False, "reason": f"UniProt file missing: {p}"}

    data = json.loads(p.read_text(encoding="utf-8"))
    for entry in data.get("results", []):
        if entry.get("primaryAccession") != accession:
            continue
        pdesc = entry.get("proteinDescription", {})
        rec_name = (pdesc.get("recommendedName") or {}).get("fullName", {}).get("value", "")
        comments = {}
        for c in entry.get("comments", []):
            ctype = c.get("commentType", "")
            texts = [t.get("value", "") for t in c.get("texts", []) if t.get("value")]
            if ctype and texts:
                comments.setdefault(ctype, []).extend(texts)
        go_terms = []
        pdbs = []
        pmids = []
        for x in entry.get("uniProtKBCrossReferences", []):
            db = x.get("database")
            if db == "GO":
                val = next((pr.get("value", "") for pr in x.get("properties", []) if pr.get("key") == "GoTerm"), "")
                go_terms.append(f"{x.get('id')} ({val})")
            elif db == "PDB":
                pdbs.append(x.get("id"))
        for r in entry.get("references", []):
            for cx in r.get("citation", {}).get("citationCrossReferences", []):
                if cx.get("database") == "PubMed":
                    pmids.append(cx.get("id"))

        return {
            "available": True,
            "accession": accession,
            "recommended_name": rec_name,
            "annotation_score": entry.get("annotationScore"),
            "length_aa": (entry.get("sequence") or {}).get("length"),
            "has_function_comment": "FUNCTION" in comments,
            "function_comments": comments.get("FUNCTION", []),
            "similarity_comments": comments.get("SIMILARITY", []),
            "go_terms": go_terms,
            "pdb_ids": pdbs,
            "pubmed_ids": pmids,
        }
    return {"available": False, "reason": f"Accession '{accession}' not found in {p}"}


def parse_interpro_jsonl(jsonl_path: Path | str | None) -> dict[str, Any]:
    """Parse InterPro API JSONL entries for domains, families, and coordinates."""
    if not jsonl_path:
        return {"available": False, "entries": [], "reason": "No InterPro JSONL provided."}
    p = Path(jsonl_path)
    if not p.is_file():
        return {"available": False, "entries": [], "reason": f"InterPro file missing: {p}"}

    entries: list[dict[str, Any]] = []
    for raw_line in p.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line:
            continue
        obj = json.loads(line)
        meta = obj.get("metadata", {})
        coords: list[str] = []
        for prot in obj.get("proteins", []):
            for loc in prot.get("entry_protein_locations", []):
                for frag in loc.get("fragments", []):
                    coords.append(f"{frag.get('start')}-{frag.get('end')}")
        entries.append(
            {
                "accession": meta.get("accession", ""),
                "source_database": meta.get("source_database", ""),
                "entry_type": meta.get("type", ""),
                "name": meta.get("name") or meta.get("accession", ""),
                "coordinates": ", ".join(coords) if coords else "full/unspecified",
            }
        )
    return {"available": True, "entries": entries, "count": len(entries)}


def parse_mmseqs2_markdown(md_path: Path | str | None, *, top_n: int = 5) -> dict[str, Any]:
    """Parse summary hit count and top homolog rows from an MMseqs2 Markdown report."""
    if not md_path:
        return {"available": False, "top_hits": [], "reason": "No MMseqs2 report provided."}
    p = Path(md_path)
    if not p.is_file():
        return {"available": False, "top_hits": [], "reason": f"MMseqs2 report missing: {p}"}

    text = p.read_text(encoding="utf-8")
    total_match = re.search(r"Parsed\s+(\d+)\s+hits", text)
    total_hits = int(total_match.group(1)) if total_match else 0

    top_hits: list[dict[str, str]] = []
    for line in text.splitlines():
        line_s = line.strip()
        if not line_s.startswith("| UniRef"):
            continue
        parts = [c.strip() for c in line_s.strip("|").split("|")]
        if len(parts) >= 5:
            top_hits.append(
                {
                    "target_id": parts[0],
                    "query_coverage": parts[1],
                    "e_value": parts[2],
                    "seq_identity_pct": parts[3],
                    "alignment_length": parts[4],
                }
            )
        if len(top_hits) >= top_n:
            break

    return {
        "available": True,
        "method": "MMseqs2 (ColabFold API / UniRef100)",
        "total_hits": total_hits,
        "top_hits": top_hits,
    }


def parse_alphafold_summary(
    metadata_path: Path | str | None,
    pae_json_path: Path | str | None = None,
) -> dict[str, Any]:
    """Parse AlphaFold DB metadata JSON and PAE summary without external downloads."""
    if not metadata_path:
        return {"available": False, "reason": "No AlphaFold metadata JSON provided."}
    p = Path(metadata_path)
    if not p.is_file():
        return {"available": False, "reason": f"AlphaFold metadata missing: {p}"}

    raw = json.loads(p.read_text(encoding="utf-8"))
    item = raw[0] if isinstance(raw, list) and raw else raw
    out: dict[str, Any] = {
        "available": True,
        "entry_id": item.get("entryId", ""),
        "latest_version": item.get("latestVersion", ""),
        "global_plddt": item.get("globalMetricValue"),
        "fraction_very_low": item.get("fractionPlddtVeryLow"),
        "fraction_low": item.get("fractionPlddtLow"),
        "fraction_confident": item.get("fractionPlddtConfident"),
        "fraction_very_high": item.get("fractionPlddtVeryHigh"),
        "uniprot_sequence_len": len(item.get("uniprotSequence", "")),
    }

    if pae_json_path and Path(pae_json_path).is_file():
        pae_raw = json.loads(Path(pae_json_path).read_text(encoding="utf-8"))
        pae_item = pae_raw[0] if isinstance(pae_raw, list) and pae_raw else pae_raw
        mat = pae_item.get("predicted_aligned_error", [])
        if mat:
            flat = [val for row in mat for val in row]
            mean_pae = sum(flat) / len(flat)
            lt5_frac = sum(1 for v in flat if v < 5.0) / len(flat)
            out["pae_mean_error_angstrom"] = round(mean_pae, 2)
            out["pae_lt_5a_fraction"] = round(lt5_frac, 4)

    return out


def investigate_target_genes(
    *,
    genbank_path: Path | str,
    mg1655_genes_path: Path | str,
    rousset_lb_path: Path | str,
    rousset_m9_path: Path | str,
    mapping_path: Path | str,
    external_dir: Path | str | None = None,
    targets: tuple[UnknownGeneTargetSpec, ...] = DEFAULT_STAGE8_TARGETS,
) -> list[dict[str, Any]]:
    """Assemble verified annotation, neighborhood, CRISPRi, model, and external evidence profiles."""
    if not (1 <= len(targets) <= 2):
        raise ValueError(f"Stage 8 expects 1 to 2 target genes; received {len(targets)}.")

    loci = [t.locus_tag for t in targets]
    cds_map = extract_verified_cds_map(genbank_path, loci)
    lb_by_lt = _load_rousset_by_locus(rousset_lb_path)
    m9_by_lt = _load_rousset_by_locus(rousset_m9_path)
    map_by_lt = {r["reference_locus_tag"]: r for r in _read_csv_dicts(mapping_path)}

    ext_root = Path(external_dir) if external_dir else None
    retrieval_date = "unavailable"
    if ext_root and (ext_root / "retrieval_timestamp.txt").is_file():
        retrieval_date = (ext_root / "retrieval_timestamp.txt").read_text(encoding="utf-8").strip()

    profiles: list[dict[str, Any]] = []
    for spec in targets:
        lt = spec.locus_tag
        acc = spec.uniprot_accession
        ref_cds = cds_map[lt]

        rl = lb_by_lt.get(lt, {})
        rm = m9_by_lt.get(lt, {})
        lb_usable = rl.get("has_usable_measurement") == "True"
        m9_usable = rm.get("has_usable_measurement") == "True"
        gmap = map_by_lt.get(lt, {})
        in_iml = bool(gmap.get("model_gene_id"))

        neighborhood = extract_genomic_neighborhood(
            mg1655_genes_path, lt, rousset_lb_path, rousset_m9_path, mapping_path, window=2
        )

        uniprot_info = parse_uniprot_entry(
            (ext_root / "uniprot_4.json") if ext_root else None, acc
        )
        interpro_info = parse_interpro_jsonl(
            (ext_root / f"interpro_{acc}.jsonl") if ext_root else None
        )
        mmseqs_info = parse_mmseqs2_markdown(
            (ext_root / f"{acc}_mmseqs2.md") if ext_root else None, top_n=5
        )
        af_info = parse_alphafold_summary(
            (ext_root / f"AF-{acc}-F1-metadata.json") if ext_root else None,
            (ext_root / f"AF-{acc}-F1-predicted_aligned_error_v6.json") if ext_root else None,
        )

        profiles.append(
            {
                "locus_tag": lt,
                "gene_symbol": ref_cds.gene_symbol,
                "uniprot_accession": acc,
                "retrieval_timestamp": retrieval_date,
                "genomic_coords": f"{ref_cds.genomic_start_1based}..{ref_cds.genomic_end_1based} ({ref_cds.strand})",
                "cds_length_bp": ref_cds.cds_length_bp,
                "protein_length_aa": ref_cds.protein_length_aa,
                "protein_id": ref_cds.protein_id,
                "genbank_product": ref_cds.product,
                "protein_sequence": ref_cds.protein,
                "in_iml1515": in_iml,
                "model_knockout_phenotype": (
                    "assigned_via_model" if in_iml else "not_applicable_absent_from_iML1515"
                ),
                "exp_lb_score": float(rl["gene_score"]) if lb_usable else None,
                "exp_lb_category": rl.get("score_category", "unavailable") if lb_usable else "unavailable",
                "exp_m9_score": float(rm["gene_score"]) if m9_usable else None,
                "exp_m9_category": rm.get("score_category", "unavailable") if m9_usable else "unavailable",
                "selection_rationale": spec.selection_rationale,
                "known_pdb_ids": spec.known_pdb_ids,
                "ortholog_pdb_notes": spec.ortholog_pdb_notes,
                "neighborhood": neighborhood,
                "uniprot": uniprot_info,
                "interpro": interpro_info,
                "mmseqs2": mmseqs_info,
                "alphafold": af_info,
                "hypotheses": spec.hypotheses,
                "recommended_experiments": spec.recommended_experiments,
            }
        )
    return profiles
