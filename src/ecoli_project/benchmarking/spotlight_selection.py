"""Evidence-based Spotlight Panel selection and CDS suitability checks (Stage 5)."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from Bio import SeqIO


CANDIDATE_CATEGORY_LABELS: dict[str, str] = {
    "core_essential": "A. Core essential (both media, model + experiment)",
    "condition_specific_m9": "B. Condition-specific (M9-glucose essential, LB neutral)",
    "disagreement_model_dispensable_exp_defect": "C1. Disagreement (model dispensable, experimental strong defect)",
    "disagreement_model_essential_exp_no_defect": "C2. Disagreement (model essential, experimental neutral)",
    "non_essential_redundant_gpr": "D. Non-essential with OR-rule GPR / candidate redundancy",
}


@dataclass(frozen=True)
class PanelSelectionSpec:
    """Curated selection rationale and caveat template for a Spotlight Panel gene.

    Quantitative metrics, annotations, GPR rules, reaction equations, and CDS
    sequences are always populated dynamically from processed CSVs and GenBank.
    """

    locus_tag: str
    selection_category: str
    selection_reason: str
    pathway_interpretation: str
    caveats: str
    proposed_for_stage6_dna: bool = False
    stage6_suitability_note: str = ""


DEFAULT_SPOTLIGHT_SPECS: tuple[PanelSelectionSpec, ...] = (
    PanelSelectionSpec(
        locus_tag="b0179",
        selection_category="core_essential",
        selection_reason=(
            "Strongest combined CRISPRi fitness defect among matched core essentials "
            "with complete FBA growth loss in both LB and M9-glucose."
        ),
        pathway_interpretation=(
            "Single-gene GPR for U23GAAT (lipid A biosynthesis) in the outer-membrane "
            "lipopolysaccharide pathway; indispensable in both rich and minimal media."
        ),
        caveats=(
            "In NC_000913.3, lpxD lies directly upstream of fabZ (b0180) and lpxA (b0181) "
            "on the + strand, so CRISPRi knockdown may exert downstream operon polarity "
            "in addition to direct lpxD repression."
        ),
        proposed_for_stage6_dna=True,
        stage6_suitability_note=(
            "Core essential (+ strand, 1,026 bp / 341 aa, ATG start, exact GenBank translation); "
            "well-suited for silent, missense, nonsense, and frameshift mutation demonstrations."
        ),
    ),
    PanelSelectionSpec(
        locus_tag="b3967",
        selection_category="core_essential",
        selection_reason=(
            "Clean single-reaction peptidoglycan biosynthesis essential gene with strong "
            "CRISPRi defect and zero FBA growth in both media."
        ),
        pathway_interpretation=(
            "Single-gene GPR for GLUR (glutamate racemase), supplying D-glutamate needed "
            "for peptidoglycan cross-linking without an exogenous or metabolic bypass in iML1515."
        ),
        caveats=(
            "CRISPRi causes transcriptional knockdown rather than a null allele, and D-glutamate "
            "is omitted from both the model LB bounds and standard unsupplemented media."
        ),
        proposed_for_stage6_dna=True,
        stage6_suitability_note=(
            "Core essential (+ strand, 858 bp / 285 aa, ATG start, exact GenBank translation); "
            "compact single-gene coding sequence ideal for Stage 6 mutation experiments."
        ),
    ),
    PanelSelectionSpec(
        locus_tag="b3771",
        selection_category="condition_specific_m9",
        selection_reason=(
            "High-contrast concordant M9-glucose-specific essential gene with neutral "
            "behavior in LB in both CRISPRi and FBA."
        ),
        pathway_interpretation=(
            "Single-gene GPR for DHAD1/DHAD2 (dihydroxy-acid dehydratase) in de novo "
            "branched-chain amino acid synthesis; bypassed by amino acid uptake in LB."
        ),
        caveats=(
            "Located inside the ilvGMEDA cluster upstream of ilvA (b3772, 3 bp downstream on + strand), "
            "so CRISPRi polarity may co-repress downstream ilvA in M9-glucose."
        ),
        proposed_for_stage6_dna=False,
        stage6_suitability_note=(
            "Valid annotated CDS (1,851 bp / 616 aa, + strand); retained as an alternative "
            "M9-specific Stage 6 candidate if a longer amino-acid biosynthesis gene is desired."
        ),
    ),
    PanelSelectionSpec(
        locus_tag="b0523",
        selection_category="condition_specific_m9",
        selection_reason=(
            "Largest negative M9-glucose CRISPRi defect among concordant M9-specific essentials, "
            "contrasting with near-neutral growth in LB."
        ),
        pathway_interpretation=(
            "Single-gene GPR for AIRC3 in de novo purine biosynthesis; bypassed by exogenous "
            "purine nucleobase/nucleoside salvage in LB but strictly required in M9-glucose."
        ),
        caveats=(
            "Transcribed on the - strand directly upstream of purK (b0522, 4 bp overlap), so "
            "CRISPRi knockdown can simultaneously affect both purE and purK in the purEK operon."
        ),
        proposed_for_stage6_dna=True,
        stage6_suitability_note=(
            "M9-specific essential (- strand, 510 bp / 169 aa, ATG start, exact GenBank translation); "
            "compact CDS that also exercises reverse-complement strand translation in Biopython."
        ),
    ),
    PanelSelectionSpec(
        locus_tag="b2925",
        selection_category="disagreement_model_dispensable_exp_defect",
        selection_reason=(
            "Central glycolysis enzyme predicted fully dispensable in both media by FBA "
            "yet strongly defective by CRISPRi, especially in M9-glucose."
        ),
        pathway_interpretation=(
            "FBA models reaction FBA via an OR rule (b2925 or b2097 [fbaB]), allowing unconstrained "
            "flux rerouting through class I aldolase fbaB even though fbaA provides dominant "
            "glycolytic capacity in vivo."
        ),
        caveats=(
            "Downstream - strand neighbor mscS (b2924) shows no CRISPRi defect, making operon "
            "polarity an unlikely sole explanation; illustrates absent transcriptional/kinetic limits in FBA."
        ),
        proposed_for_stage6_dna=False,
        stage6_suitability_note=(
            "Valid CDS (1,080 bp / 359 aa, - strand), but prioritized for metabolic disagreement "
            "analysis rather than Stage 6 essential/M9-specific mutation demos."
        ),
    ),
    PanelSelectionSpec(
        locus_tag="b2687",
        selection_category="disagreement_model_essential_exp_no_defect",
        selection_reason=(
            "Cleanest model-essential / experimentally neutral disagreement (CRISPRi near zero in "
            "both media while FBA predicts zero growth)."
        ),
        pathway_interpretation=(
            "Single-gene GPR for RHCCE (S-ribosylhomocysteine cleavage); because intermediate rhcys_c "
            "has no alternate sink or export in iML1515, steady-state mass balance (Sv = 0) blocks "
            "methylation-linked SAH turnover and halts biomass."
        ),
        caveats=(
            "Genomically isolated from essential neighbors; in vivo viability may reflect metabolite "
            "dilution/export not modeled at steady state or incomplete CRISPRi depletion."
        ),
        proposed_for_stage6_dna=False,
        stage6_suitability_note=(
            "Valid CDS (516 bp / 171 aa, - strand); retained for steady-state modeling caveat discussion."
        ),
    ),
    PanelSelectionSpec(
        locus_tag="b1723",
        selection_category="non_essential_redundant_gpr",
        selection_reason=(
            "Asymmetric glycolytic OR-rule pair: pfkB is dispensable in both model and experiment "
            "while its isozyme partner pfkA (b3916) shows an M9 CRISPRi defect."
        ),
        pathway_interpretation=(
            "PFK carries GPR 'b3916 or b1723' (pfkA or pfkB). Loss of minor isozyme pfkB leaves "
            "flux through pfkA intact, whereas pfkA deletion reveals asymmetric in vivo dominance."
        ),
        caveats=(
            "Dispensability of pfkB alone does not prove symmetric mutual compensation, as demonstrated "
            "by pfkA's strong experimental defect in M9-glucose despite FBA predicting relative growth 1.0."
        ),
        proposed_for_stage6_dna=False,
        stage6_suitability_note=(
            "Valid CDS (930 bp / 309 aa, + strand); used to interpret isozyme GPR asymmetry."
        ),
    ),
    PanelSelectionSpec(
        locus_tag="b0008",
        selection_category="non_essential_redundant_gpr",
        selection_reason=(
            "Symmetric Pentose Phosphate Pathway OR-rule pair (talB or talA) where both isozymes "
            "are individually neutral in FBA and CRISPRi across both media."
        ),
        pathway_interpretation=(
            "TALA carries GPR 'b0008 or b2464' (talB or talA), allowing non-oxidative PPP transaldolase "
            "activity to proceed via the alternate isozyme or redistributed PPP/glycolytic flux."
        ),
        caveats=(
            "Single-gene non-essentiality in both model and CRISPRi is consistent with isozyme or "
            "pathway buffering, but double-knockout or flux data would be needed to prove redundancy."
        ),
        proposed_for_stage6_dna=False,
        stage6_suitability_note=(
            "Valid CDS (954 bp / 317 aa, + strand); representative non-essential PPP isozyme candidate."
        ),
    ),
)


def _read_csv_dicts(path: Path | str) -> list[dict[str, str]]:
    csv_path = Path(path)
    if not csv_path.is_file():
        raise FileNotFoundError(f"Required input CSV does not exist: {csv_path}")
    with csv_path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def load_candidate_gene_records(
    comparison_lb_path: Path | str,
    comparison_m9_path: Path | str,
    mapping_path: Path | str,
    mg1655_genes_path: Path | str,
    reactions_path: Path | str,
) -> dict[str, dict[str, Any]]:
    """Load and merge Stage 4 comparison tables with genome and reaction metadata."""
    lb_rows = {r["gene_id"]: r for r in _read_csv_dicts(comparison_lb_path)}
    m9_rows = {r["gene_id"]: r for r in _read_csv_dicts(comparison_m9_path)}
    mapping_rows = {
        r["model_gene_id"]: r
        for r in _read_csv_dicts(mapping_path)
        if r.get("model_gene_id")
    }
    mg_rows = {r["locus_tag"]: r for r in _read_csv_dicts(mg1655_genes_path)}

    rxns_by_gene: dict[str, list[dict[str, str]]] = {}
    for rxn in _read_csv_dicts(reactions_path):
        for gid in (rxn.get("gene_ids") or "").split(";"):
            gid = gid.strip()
            if gid:
                rxns_by_gene.setdefault(gid, []).append(rxn)

    common_genes = sorted(set(lb_rows) & set(m9_rows))
    if not common_genes:
        raise ValueError("No overlapping matched genes found between LB and M9 comparison CSVs.")

    records: dict[str, dict[str, Any]] = {}
    for gid in common_genes:
        lb = lb_rows[gid]
        m9 = m9_rows[gid]
        locus_tag = lb.get("locus_tag") or gid
        mg = mg_rows.get(locus_tag, {})
        gmap = mapping_rows.get(gid, {})
        linked_rxns = rxns_by_gene.get(gid, [])

        rxn_summary = "; ".join(
            f"{r['reaction_id']} [{r.get('gpr_rule', '')}]"
            for r in linked_rxns[:5]
        )
        if len(linked_rxns) > 5:
            rxn_summary += f"; ... (+{len(linked_rxns) - 5} more)"

        rxn_equations = "; ".join(
            f"{r['reaction_id']}: {r.get('reaction_equation', '')}"
            for r in linked_rxns[:3]
        )

        records[gid] = {
            "gene_id": gid,
            "locus_tag": locus_tag,
            "gene_symbol": lb.get("gene_symbol") or mg.get("gene_symbol") or "",
            "annotated_product": (
                mg.get("product")
                or gmap.get("reference_product")
                or ""
            ),
            "exp_lb_score": float(lb["exp_gene_score"]),
            "exp_m9_score": float(m9["exp_gene_score"]),
            "exp_lb_category": lb["exp_phenotype_category"],
            "exp_m9_category": m9["exp_phenotype_category"],
            "exp_lb_sgrna_count": lb.get("exp_sgrna_count", ""),
            "exp_m9_sgrna_count": m9.get("exp_sgrna_count", ""),
            "model_lb_growth_rate": float(lb["predicted_growth_rate"]),
            "model_m9_growth_rate": float(m9["predicted_growth_rate"]),
            "model_lb_relative_growth": float(lb["relative_growth"]),
            "model_m9_relative_growth": float(m9["relative_growth"]),
            "model_lb_category": lb["predicted_phenotype_category"],
            "model_m9_category": m9["predicted_phenotype_category"],
            "agreement_lb": lb["agreement_category"],
            "agreement_m9": m9["agreement_category"],
            "num_model_reactions": int(lb.get("num_model_reactions") or len(linked_rxns)),
            "gpr_categories": lb.get("gpr_categories", ""),
            "subsystems": lb.get("subsystems", ""),
            "reaction_gpr_summary": rxn_summary,
            "reaction_equations_sample": rxn_equations,
            "genome_start": mg.get("start", ""),
            "genome_end": mg.get("end", ""),
            "genome_length_bp": mg.get("length_bp", ""),
            "genome_strand": mg.get("strand", ""),
            "reference_has_cds": mg.get("has_cds", ""),
            "reference_is_pseudo": mg.get("is_pseudo", ""),
            "mapping_status": lb.get("mapping_status") or gmap.get("mapping_status", ""),
        }
    return records


def _rank_category_candidates(
    records: dict[str, dict[str, Any]],
) -> dict[str, list[dict[str, Any]]]:
    """Screen and rank candidate genes within each Stage 5 category."""
    buckets: dict[str, list[tuple[float, str, dict[str, Any]]]] = {
        cat: [] for cat in CANDIDATE_CATEGORY_LABELS
    }

    for gid, rec in records.items():
        mod_lb = rec["model_lb_category"]
        mod_m9 = rec["model_m9_category"]
        exp_lb = rec["exp_lb_category"]
        exp_m9 = rec["exp_m9_category"]
        s_lb = rec["exp_lb_score"]
        s_m9 = rec["exp_m9_score"]
        mean_score = (s_lb + s_m9) / 2.0

        if (
            mod_lb == "essential_no_growth"
            and mod_m9 == "essential_no_growth"
            and exp_lb == "essential_strong_defect"
            and exp_m9 == "essential_strong_defect"
        ):
            # Lower (more negative) mean CRISPRi score ranks first.
            buckets["core_essential"].append((mean_score, gid, rec))

        elif (
            mod_m9 == "essential_no_growth"
            and exp_m9 == "essential_strong_defect"
            and mod_lb == "no_substantial_effect"
            and exp_lb == "no_substantial_defect"
        ):
            # Larger positive difference (LB - M9) -> more negative sort key ranks first.
            contrast = s_lb - s_m9
            buckets["condition_specific_m9"].append((-contrast, gid, rec))

        elif (
            mod_lb == "no_substantial_effect"
            and mod_m9 == "no_substantial_effect"
            and exp_lb == "essential_strong_defect"
            and exp_m9 == "essential_strong_defect"
        ):
            buckets["disagreement_model_dispensable_exp_defect"].append((mean_score, gid, rec))

        elif (
            mod_lb == "essential_no_growth"
            and mod_m9 == "essential_no_growth"
            and exp_lb == "no_substantial_defect"
            and exp_m9 == "no_substantial_defect"
        ):
            # Closest/highest above -1 ranks first.
            buckets["disagreement_model_essential_exp_no_defect"].append((-mean_score, gid, rec))

        elif (
            mod_lb == "no_substantial_effect"
            and mod_m9 == "no_substantial_effect"
            and exp_lb == "no_substantial_defect"
            and exp_m9 == "no_substantial_defect"
            and "isoenzymes_or" in (rec["gpr_categories"] or "")
        ):
            # Neutral score closest to 0 ranks first among OR-rule candidates.
            buckets["non_essential_redundant_gpr"].append((abs(mean_score), gid, rec))

    ranked: dict[str, list[dict[str, Any]]] = {}
    for cat, entries in buckets.items():
        entries.sort(key=lambda item: (item[0], item[1]))
        out: list[dict[str, Any]] = []
        for rank_idx, (sort_metric, _, rec) in enumerate(entries, start=1):
            out.append(
                {
                    **rec,
                    "candidate_category": cat,
                    "candidate_category_label": CANDIDATE_CATEGORY_LABELS[cat],
                    "category_pool_size": len(entries),
                    "category_rank": rank_idx,
                    "ranking_score": round(float(sort_metric), 6),
                }
            )
        ranked[cat] = out
    return ranked


def screen_spotlight_candidates(
    records: dict[str, dict[str, Any]],
    *,
    top_n_per_category: int = 5,
) -> tuple[dict[str, int], list[dict[str, Any]]]:
    """Return category pool sizes and ranked top-N shortlist across all categories."""
    if top_n_per_category < 1:
        raise ValueError("top_n_per_category must be >= 1.")
    ranked = _rank_category_candidates(records)
    pool_counts = {cat: len(rows) for cat, rows in ranked.items()}
    shortlist: list[dict[str, Any]] = []
    for cat in CANDIDATE_CATEGORY_LABELS:
        shortlist.extend(ranked[cat][:top_n_per_category])
    return pool_counts, shortlist


def verify_cds_suitability(
    locus_tags: list[str] | tuple[str, ...],
    genbank_path: Path | str,
) -> dict[str, dict[str, Any]]:
    """Verify CDS presence, reading frame, length, and GenBank translation for target loci."""
    gb_path = Path(genbank_path)
    if not gb_path.is_file():
        raise FileNotFoundError(f"GenBank file does not exist: {gb_path}")

    target_set = set(locus_tags)
    records = list(SeqIO.parse(str(gb_path), "genbank"))
    if not records:
        raise ValueError(f"No GenBank records found in {gb_path}")

    cds_info: dict[str, dict[str, Any]] = {}
    for gb_rec in records:
        for feat in gb_rec.features:
            if feat.type != "CDS":
                continue
            lt = (feat.qualifiers.get("locus_tag") or [""])[0]
            if lt not in target_set:
                continue
            if "pseudo" in feat.qualifiers or "pseudogene" in feat.qualifiers:
                cds_info[lt] = {
                    "cds_valid_for_stage6": False,
                    "reason": "pseudogene_feature",
                }
                continue

            cds_seq = feat.extract(gb_rec.seq)
            cds_str = str(cds_seq).upper()
            transl_table = int((feat.qualifiers.get("transl_table") or ["11"])[0])
            gb_trans = (feat.qualifiers.get("translation") or [""])[0]

            div_by_3 = len(cds_str) % 3 == 0 and len(cds_str) >= 6
            starts_with_atg = cds_str.startswith("ATG")
            start_codon = cds_str[:3]
            stop_codon = cds_str[-3:] if len(cds_str) >= 3 else ""

            trans_matches = False
            if div_by_3 and gb_trans:
                try:
                    computed = str(cds_seq.translate(table=transl_table, cds=True))
                    trans_matches = computed == gb_trans
                except Exception:
                    trans_matches = False

            cds_info[lt] = {
                "cds_valid_for_stage6": bool(div_by_3 and trans_matches),
                "cds_length_bp": len(cds_str),
                "protein_length_aa": len(gb_trans),
                "divisible_by_3": div_by_3,
                "start_codon": start_codon,
                "starts_with_atg": starts_with_atg,
                "stop_codon": stop_codon,
                "strand": "+" if feat.location.strand == 1 else "-",
                "transl_table": transl_table,
                "translation_matches_genbank": trans_matches,
            }

    return cds_info


def build_spotlight_panel(
    records: dict[str, dict[str, Any]],
    cds_info: dict[str, dict[str, Any]],
    specifications: tuple[PanelSelectionSpec, ...] = DEFAULT_SPOTLIGHT_SPECS,
) -> list[dict[str, Any]]:
    """Assemble the final 6-8 gene Spotlight Panel from verified records."""
    if not (6 <= len(specifications) <= 8):
        raise ValueError(
            f"Spotlight Panel must contain 6 to 8 genes; received {len(specifications)}."
        )

    ranked = _rank_category_candidates(records)
    rank_lookup: dict[tuple[str, str], dict[str, Any]] = {}
    for cat, rows in ranked.items():
        for r in rows:
            rank_lookup[(cat, r["locus_tag"])] = r

    panel_rows: list[dict[str, Any]] = []
    seen_loci: set[str] = set()
    for idx, spec in enumerate(specifications, start=1):
        lt = spec.locus_tag
        if lt in seen_loci:
            raise ValueError(f"Duplicate locus_tag in Spotlight Panel specifications: {lt}")
        seen_loci.add(lt)

        if lt not in records:
            raise KeyError(f"Requested Spotlight gene '{lt}' not found in matched Stage 4 records.")
        if spec.selection_category not in CANDIDATE_CATEGORY_LABELS:
            raise ValueError(f"Invalid selection_category: {spec.selection_category}")

        rec = records[lt]
        cat_match = rank_lookup.get((spec.selection_category, lt))
        cds = cds_info.get(lt, {})
        if spec.proposed_for_stage6_dna and not cds.get("cds_valid_for_stage6", False):
            raise ValueError(
                f"Gene '{lt}' is proposed for Stage 6 DNA mutations but failed CDS verification."
            )

        panel_rows.append(
            {
                "panel_order": idx,
                "locus_tag": lt,
                "gene_id": rec["gene_id"],
                "gene_symbol": rec["gene_symbol"],
                "annotated_function": rec["annotated_product"],
                "selection_category": spec.selection_category,
                "selection_category_label": CANDIDATE_CATEGORY_LABELS[spec.selection_category],
                "category_rank": cat_match["category_rank"] if cat_match else "",
                "category_pool_size": cat_match["category_pool_size"] if cat_match else "",
                "exp_lb_score": rec["exp_lb_score"],
                "exp_lb_category": rec["exp_lb_category"],
                "exp_m9_score": rec["exp_m9_score"],
                "exp_m9_category": rec["exp_m9_category"],
                "model_lb_relative_growth": rec["model_lb_relative_growth"],
                "model_lb_category": rec["model_lb_category"],
                "model_m9_relative_growth": rec["model_m9_relative_growth"],
                "model_m9_category": rec["model_m9_category"],
                "agreement_lb": rec["agreement_lb"],
                "agreement_m9": rec["agreement_m9"],
                "num_model_reactions": rec["num_model_reactions"],
                "gpr_categories": rec["gpr_categories"],
                "subsystems": rec["subsystems"],
                "reaction_gpr_summary": rec["reaction_gpr_summary"],
                "reaction_equations_sample": rec["reaction_equations_sample"],
                "cds_valid_for_stage6": cds.get("cds_valid_for_stage6", False),
                "cds_length_bp": cds.get("cds_length_bp", rec["genome_length_bp"]),
                "protein_length_aa": cds.get("protein_length_aa", ""),
                "strand": cds.get("strand", rec["genome_strand"]),
                "start_codon": cds.get("start_codon", ""),
                "translation_matches_genbank": cds.get("translation_matches_genbank", False),
                "proposed_for_stage6_dna": spec.proposed_for_stage6_dna,
                "stage6_suitability_note": spec.stage6_suitability_note,
                "selection_reason": spec.selection_reason,
                "pathway_interpretation": spec.pathway_interpretation,
                "caveats": spec.caveats,
            }
        )

    return panel_rows
