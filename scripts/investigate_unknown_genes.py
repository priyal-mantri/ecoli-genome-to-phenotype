"""CLI entrypoint for Stage 10 poorly characterized gene investigation.

Screens MG1655 CDS loci across annotation tiers, prioritizes poorly
characterized candidates with Rousset et al. CRISPRi data, integrates genomic
neighborhoods with UniProtKB, InterPro, MMseqs2, PDB, and AlphaFold DB
evidence, writes individual gene detective profiles under
results/reports/gene_profiles/, CSV summaries, and
results/reports/stages/stage_10_unknown_gene_report.md.

Run from the repository root:
    python3 scripts/investigate_unknown_genes.py
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
from pathlib import Path
import sys
from typing import Any

_SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if _SRC_DIR.is_dir() and str(_SRC_DIR) not in sys.path:
    sys.path.insert(0, str(_SRC_DIR))

from ecoli_project.annotation import (
    DEFAULT_STAGE8_TARGETS,
    investigate_target_genes,
    screen_unknown_gene_candidates,
)
from ecoli_project.config import REFSEQ_ACCESSION, ROUSSET_PAPER_DOI, ROUSSET_PAPER_PMID, get_project_paths
from ecoli_project.io_utils import write_csv_rows


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser for Stage 8 unknown-gene investigation."""
    paths = get_project_paths()
    parser = argparse.ArgumentParser(
        description="Investigate poorly characterized E. coli K-12 MG1655 genes (Stage 10)."
    )
    parser.add_argument(
        "--genbank",
        type=Path,
        default=paths.data_raw / f"{REFSEQ_ACCESSION}.gbff",
    )
    parser.add_argument(
        "--mg1655-genes",
        type=Path,
        default=paths.data_processed / "mg1655_genes.csv",
    )
    parser.add_argument(
        "--rousset-lb",
        type=Path,
        default=paths.data_processed / "rousset_mg1655_lb.csv",
    )
    parser.add_argument(
        "--rousset-m9",
        type=Path,
        default=paths.data_processed / "rousset_mg1655_m9_glucose.csv",
    )
    parser.add_argument(
        "--mapping",
        type=Path,
        default=paths.data_processed / "gene_model_mapping.csv",
    )
    parser.add_argument(
        "--external-dir",
        type=Path,
        default=paths.data_external / "stage8",
        help="Directory holding saved external UniProt/InterPro/MMseqs2/AlphaFold outputs.",
    )
    parser.add_argument("--tables-dir", type=Path, default=paths.results_tables)
    parser.add_argument("--reports-dir", type=Path, default=paths.results_reports / "stages")
    parser.add_argument("--profiles-dir", type=Path, default=paths.results_reports / "gene_profiles")
    return parser


def _format_gene_profile_md(profile: dict[str, Any]) -> str:
    lt = profile["locus_tag"]
    sym = profile["gene_symbol"]
    acc = profile["uniprot_accession"]
    up = profile["uniprot"]
    ipr = profile["interpro"]
    mm = profile["mmseqs2"]
    af = profile["alphafold"]

    lb_disp = f"{profile['exp_lb_score']:.4f} (`{profile['exp_lb_category']}`)" if profile["exp_lb_score"] is not None else "unavailable"
    m9_disp = f"{profile['exp_m9_score']:.4f} (`{profile['exp_m9_category']}`)" if profile["exp_m9_score"] is not None else "unavailable"

    lines: list[str] = [
        f"# Gene Investigation Profile — `{lt}` (`{sym}`)",
        "",
        f"External Evidence Snapshot: `{profile['retrieval_timestamp']}`",
        "",
        "> **Caution:** Computational sequence, domain, neighborhood, and predicted structure analyses generate hypotheses only and do not establish biochemical or cellular function.",
        "",
        "## 1. Documented Gene & Project Integration",
        "",
        f"- **Locus tag / Symbol:** `{lt}` / `{sym}` (`UniProtKB: {acc}`, `RefSeq Protein: {profile['protein_id']}`)",
        f"- **Coordinates (`NC_000913.3`):** `{profile['genomic_coords']}`, `{profile['cds_length_bp']}` bp CDS / `{profile['protein_length_aa']}` aa",
        f"- **GenBank Product Annotation:** {profile['genbank_product']}",
        f"- **iML1515 Metabolic Model Status:** `in_iml1515 = {profile['in_iml1515']}` (`{profile['model_knockout_phenotype']}` — absent genes cannot be assigned a model knockout phenotype)",
        f"- **Rousset et al. (2021) CRISPRi Fitness Scores (`DOI:{ROUSSET_PAPER_DOI}`):** `MG1655_LB` = {lb_disp}; `MG1655_M9` = {m9_disp}",
        f"- **Selection Rationale:** {profile['selection_rationale']}",
        "",
        "## 2. Genomic Neighborhood (`NC_000913.3` Window ±2 Loci)",
        "",
        "| Locus Tag | Symbol | Coords (`NC_000913.3`) | Strand | Gap (bp) | `iML1515` | CRISPRi LB | CRISPRi M9 | Product |",
        "| --- | --- | --- | --- | ---: | --- | ---: | ---: | --- |",
    ]
    for nb in profile["neighborhood"]:
        marker = "**" if nb["locus_tag"] == lt else ""
        lines.append(
            f"| {marker}`{nb['locus_tag']}`{marker} | `{nb['gene_symbol']}` | "
            f"`{nb['start']}..{nb['end']}` | `{nb['strand']}` | {nb['gap_bp_to_target']} | "
            f"`{nb['in_iml1515']}` | {nb['exp_lb_score']} | {nb['exp_m9_score']} | {nb['product']} |"
        )

    lines.extend(["", "## 3. External Annotation & Homology Evidence", ""])
    if up.get("available"):
        lines.extend(
            [
                f"- **UniProtKB (`{acc}`):** `{up['recommended_name']}` (Annotation score: `{up['annotation_score']}/5`; curated `FUNCTION` comment present: `{up['has_function_comment']}`)",
                f"  - Similarity note: {'; '.join(up['similarity_comments']) if up['similarity_comments'] else 'None'}",
                f"  - GO terms: {'; '.join(up['go_terms']) if up['go_terms'] else 'None'}",
                f"  - UniProt PubMed references: {', '.join(up['pubmed_ids']) if up['pubmed_ids'] else 'None'}",
            ]
        )
    else:
        lines.append(f"- **UniProtKB:** Unavailable ({up.get('reason', '')})")

    if ipr.get("available"):
        lines.append(f"- **InterProScan / InterPro Member Matches (`{ipr['count']}` entries):**")
        for e in ipr["entries"]:
            lines.append(
                f"  - `{e['accession']}` (`{e['source_database']}`, `{e['entry_type']}`): {e['name']} (aa `{e['coordinates']}`)"
            )
    else:
        lines.append(f"- **InterPro:** Unavailable ({ipr.get('reason', '')})")

    if mm.get("available"):
        lines.append(
            f"- **Sequence Similarity (`{mm['method']}`):** `{mm['total_hits']:,}` bacterial homologues retrieved (top 5 shown below):"
        )
        lines.extend(["", "| Target ID | Query Coverage | E-value | Seq Identity | Alignment Length |", "| --- | ---: | ---: | ---: | ---: |"])
        for h in mm["top_hits"]:
            lines.append(
                f"| `{h['target_id']}` | {h['query_coverage']} | `{h['e_value']}` | {h['seq_identity_pct']} | {h['alignment_length']} |"
            )
    else:
        lines.append(f"- **Sequence Similarity:** Unavailable ({mm.get('reason', '')})")

    lines.extend(["", "## 4. Structural Evidence (PDB & AlphaFold DB)", ""])
    lines.append(f"- **Experimental PDB context:** {profile['ortholog_pdb_notes']}")
    if af.get("available"):
        lines.append(
            f"- **AlphaFold DB (`{af['entry_id']}`, v{af['latest_version']}):** Global pLDDT = `{af['global_plddt']}` "
            f"(`Very High >90`: {af['fraction_very_high']*100:.1f}%, `Confident 70-90`: {af['fraction_confident']*100:.1f}%, "
            f"`Low 50-70`: {af['fraction_low']*100:.1f}%, `Very Low <50`: {af['fraction_very_low']*100:.1f}%)"
        )
        if "pae_mean_error_angstrom" in af:
            lines.append(
                f"  - Predicted Aligned Error (PAE): Mean = `{af['pae_mean_error_angstrom']} Å`, residue pairs `<5 Å` = `{af['pae_lt_5a_fraction']*100:.1f}%`."
            )
    else:
        lines.append(f"- **AlphaFold DB:** Unavailable ({af.get('reason', '')})")

    lines.extend(["", "## 5. Cautious Hypotheses & Proposed Validation Experiments", ""])
    for hyp in profile["hypotheses"]:
        lines.extend(
            [
                f"### {hyp['id']}: {hyp['title']} (Confidence: `{hyp['confidence']}`)",
                f"- **Supporting evidence:** {hyp['supporting_evidence']}",
                f"- **Alternative explanations / caveats:** {hyp['alternative_explanations']}",
                f"- **Test experiment:** {hyp['validation_experiment']}",
                "",
            ]
        )

    lines.append("**Summary of Next Experimental Steps (Not Performed Here):**")
    for exp in profile["recommended_experiments"]:
        lines.append(f"- {exp}")
    lines.append("")
    return "\n".join(lines)


def _format_stage8_report(
    *,
    tier_counts: dict[str, int],
    candidates: list[dict[str, Any]],
    profiles: list[dict[str, Any]],
    profile_paths: list[Path],
    repo_root: Path,
) -> str:
    timestamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    selected_set = {p["locus_tag"] for p in profiles}
    strong_unknowns = [c for c in candidates if c["has_strong_defect_lt_minus3"]]

    lines: list[str] = [
        "# Stage 10 Report — Poorly Characterized Gene Investigation",
        "",
        f"Generated (UTC): `{timestamp}`",
        "",
        "> **Scope & Interpretation Caveat:** This computational investigation integrates local *E. coli* K-12 MG1655 (`NC_000913.3`) annotations, `iML1515` mapping, Rousset et al. (2021) CRISPRi scores, and external UniProtKB, InterPro, MMseqs2, RCSB PDB, and AlphaFold DB records. It proposes **cautious hypotheses**, not confirmed biochemical functions or experimental discoveries.",
        "",
        "## 1. Candidate Screening Methodology",
        "",
        "All protein-coding `CDS` records in `data/processed/mg1655_genes.csv` (`is_pseudo=False` unless noted) were categorized into four annotation tiers based on product description keywords (explicitly avoiding treating every `y`-prefixed gene symbol as uncharacterized):",
        "",
        "| Annotation Tier | CDS Count | Criteria / Examples |",
        "| --- | ---: | --- |",
        f"| `well_characterized` | {tier_counts['well_characterized']:,} | Specific biochemical enzyme/transporter/regulator annotation |",
        f"| `partially_characterized` | {tier_counts['partially_characterized']:,} | Putative/probable/family-protein annotations |",
        f"| `unknown_hypothetical_duf` | {tier_counts['unknown_hypothetical_duf']:,} | Uncharacterized, hypothetical, `DUF`, or `UPF` product label |",
        f"| `pseudogene_or_artifact` | {tier_counts['pseudogene_or_artifact']:,} | Reference pseudogene CDS flags |",
        "",
        f"Within the **`{tier_counts['unknown_hypothetical_duf']}`** `unknown_hypothetical_duf` genes, **`{len(strong_unknowns)}`** exhibit a strong CRISPRi fitness defect (`score < -3.0` in at least one medium) and are absent from `iML1515`. Screening candidate records against UniProtKB and InterPro filtered out:",
        "- `b1088` (`yceD`, `P0AB28`): labeled `DUF177` in GenBank but already annotated in UniProtKB (`annotationScore=3.0/5`) with a curated 23S rRNA maturation `FUNCTION` comment (`partially_characterized`).",
        "- `b2941` (`yqgD`, `P46879`): flagged in InterPro by AntiFam `ANF00069` (*'Translation of predicted DNA regulatory sequence'*) adjacent to `metK` (excluded as a potential annotation artifact).",
        "- `b2187` (`yejL`, `P0AD24`) & `b0024` (`yaaY`, `P75620`): short ORFs (`75` aa and `72` aa) positioned `19` bp and `7` bp upstream of strongly essential co-directional genes (`lapC` and `ribF`/`ileS`); `yaaY` also lacks InterPro domains.",
        "",
        "### Top Screened Unknown/DUF Candidates (`score < -3.0` in at least one medium)",
        "",
        "| Rank | Locus (`Symbol`) | Length (aa) | `iML1515` | CRISPRi LB | CRISPRi M9 | Downstream Same-Strand Essentiality / Screening Notes | Selected |",
        "| ---: | --- | ---: | --- | ---: | ---: | --- | --- |",
    ]
    for c in strong_unknowns:
        sel = "Yes" if c["locus_tag"] in selected_set else "No"
        lines.append(
            f"| {c['candidate_rank']} | `{c['locus_tag']}` (`{c['gene_symbol']}`) | {c['protein_length_aa_est']} | "
            f"`{c['in_iml1515']}` | {c['exp_lb_score']} | {c['exp_m9_score']} | {c['screening_notes']} | {sel} |"
        )

    lines.extend(
        [
            "",
            "## 2. Candidate Selection Rationale (`2` Selected Genes)",
            "",
        ]
    )
    for p in profiles:
        lines.append(f"- **`{p['locus_tag']}` (`{p['gene_symbol']}`, UniProt `{p['uniprot_accession']}`):** {p['selection_rationale']}")

    def _fmt_score(val: float | None) -> str:
        return f"{val:.3f}" if val is not None else "unavailable"

    def _fmt_interpro(prof: dict[str, Any]) -> str:
        ipr = prof.get("interpro", {})
        if not ipr.get("available"):
            return "unavailable"
        entries = ipr.get("entries", [])
        key_entries = [e for e in entries if e.get("source_database") in {"interpro", "pfam"}]
        chosen = key_entries[:3] or entries[:3]
        if not chosen:
            return "none"
        return "; ".join(f"`{e['accession']}` ({e['name']}, aa {e['coordinates']})" for e in chosen)

    def _fmt_mmseqs(prof: dict[str, Any]) -> str:
        mm = prof.get("mmseqs2", {})
        if not mm.get("available"):
            return "unavailable"
        hits = mm.get("total_hits", 0)
        top = mm.get("top_hits", [])
        top_eval = top[0]["e_value"] if top else "NA"
        return f"`{hits:,}` homologues (top E={top_eval})"

    def _fmt_af(prof: dict[str, Any]) -> str:
        af = prof.get("alphafold", {})
        if not af.get("available"):
            return "unavailable"
        vh = af.get("fraction_very_high")
        vh_str = f" (`{vh*100:.1f}%` >90)" if vh is not None else ""
        return f"`{af.get('global_plddt', 'NA')}`{vh_str}"

    headers = ["Feature"] + [f"`{p['locus_tag']}` (`{p['gene_symbol']}`)" for p in profiles]
    lines.extend(
        [
            "",
            "## 3. Integrated Investigation Summary (Annotation, Domains, Homology & Structure)",
            "",
            "| " + " | ".join(headers) + " |",
            "| " + " | ".join(["---"] * len(headers)) + " |",
        ]
    )
    summary_rows = [
        ("UniProt Accession & Annotation Score", [f"`{p['uniprot_accession']}` (`{p['uniprot'].get('annotation_score', 'unavailable')}/5`)" for p in profiles]),
        ("Coordinates & Length", [f"`{p['genomic_coords']}`, {p['protein_length_aa']} aa" for p in profiles]),
        ("iML1515 Representation", [f"`{p['in_iml1515']}` (`{p['model_knockout_phenotype']}`)" for p in profiles]),
        ("Rousset CRISPRi LB / M9", [f"`{_fmt_score(p['exp_lb_score'])}` / `{_fmt_score(p['exp_m9_score'])}`" for p in profiles]),
        ("Primary InterPro / Pfam", [_fmt_interpro(p) for p in profiles]),
        ("MMseqs2 UniRef100 Hits", [_fmt_mmseqs(p) for p in profiles]),
        ("AlphaFold Global pLDDT (v6)", [_fmt_af(p) for p in profiles]),
        ("Direct / Ortholog PDB", [p["ortholog_pdb_notes"] for p in profiles]),
    ]
    for label, vals in summary_rows:
        lines.append("| " + " | ".join([label] + vals) + " |")

    lines.extend(["", "## 4. Functional Hypotheses & Confidence", ""])
    for p in profiles:
        lines.append(f"### `{p['locus_tag']}` (`{p['gene_symbol']}`)")
        lines.append("")
        for h in p["hypotheses"]:
            lines.append(f"- **{h['id']} ({h['confidence']} confidence):** {h['title']}. *Evidence:* {h['supporting_evidence']} *Caveat/Alternative:* {h['alternative_explanations']}")
        lines.append("")

    lines.extend(
        [
            "## 5. Limitations, Database Provenance & Future Work",
            "",
            f"- **External databases & citations (`{profiles[0]['retrieval_timestamp']}`):**",
            f"  - Reference Genome: NCBI RefSeq `{REFSEQ_ACCESSION}` (`U00096.3`).",
            f"  - Experimental CRISPRi Data: Rousset et al. (2021) *Nat. Microbiol.* (`DOI:{ROUSSET_PAPER_DOI}`, `PMID:{ROUSSET_PAPER_PMID}`).",
            "  - UniProtKB (`https://rest.uniprot.org/`): `P0A8W5` (`yqgE`), `P0A8J4` (`ybeD`), plus `489` reviewed Swiss-Prot family orthologs (none with curated `FUNCTION` annotations); `PMID:15547281` (Kozlov et al., 2004 *J. Bacteriol.* for `YbeD` NMR fold); `PMID:8444795` (`lipAB` locus).",
            "  - InterPro (`https://www.ebi.ac.uk/interpro/`): `IPR003774`, `PF02622`, `IPR007454`, `IPR027471`, `PF04359`, and `ANF00069`.",
            "  - Sequence Similarity: ColabFold MMseqs2 API (`UniRef100`). Note: EBI NCBI BLAST API (`uniprotkb_swissprot`) was not executed because `USER_EMAIL` is unset in the workspace environment; instead, all `489` reviewed Swiss-Prot entries across `IPR003774` and `IPR007454` were queried directly via UniProtKB.",
            "  - Structural Data: AlphaFold DB (`AF-P0A8W5-F1` & `AF-P0A8J4-F1`, v6) and RCSB PDB (`1RWU`, `2MUI`, `2AJ2`).",
            "- **Methodological boundaries:** CRISPRi knockdowns do not separate intrinsic gene essentiality from operon polarity without non-polar genetic deletions; absence from `iML1515` means metabolic FBA cannot assign a predicted knockout phenotype; homology to uncharacterized structural-genomics PDB structures restricts annotation to fold classification rather than biochemical catalysis.",
            "",
            "## 6. Generated Stage 10 Outputs",
            "",
            "- `results/tables/unknown_gene_candidates.csv`",
            "- `results/tables/unknown_gene_evidence.csv`",
            "- `results/tables/unknown_gene_neighborhood.csv`",
        ]
    )
    for pp in profile_paths:
        try:
            rel = str(pp.relative_to(repo_root))
        except ValueError:
            rel = str(pp)
        lines.append(f"- `{rel}`")
    lines.append("- `results/reports/stages/stage_10_unknown_gene_report.md`")
    lines.append("")
    return "\n".join(lines)


def run_stage8_investigation(args: argparse.Namespace) -> dict[str, Any]:
    """Execute Stage 8 candidate screening, profile assembly, tables, and report writing."""
    tier_counts, candidates = screen_unknown_gene_candidates(
        mg1655_genes_path=args.mg1655_genes,
        rousset_lb_path=args.rousset_lb,
        rousset_m9_path=args.rousset_m9,
        mapping_path=args.mapping,
        known_antifam_loci={"b2941"},
        known_characterized_overrides={"b1088"},
    )
    profiles = investigate_target_genes(
        genbank_path=args.genbank,
        mg1655_genes_path=args.mg1655_genes,
        rousset_lb_path=args.rousset_lb,
        rousset_m9_path=args.rousset_m9,
        mapping_path=args.mapping,
        external_dir=args.external_dir,
        targets=DEFAULT_STAGE8_TARGETS,
    )

    candidates_csv = write_csv_rows(args.tables_dir / "unknown_gene_candidates.csv", candidates)

    evidence_rows = []
    for p in profiles:
        ipr_accs = ";".join(e["accession"] for e in p["interpro"].get("entries", []))
        evidence_rows.append(
            {
                "locus_tag": p["locus_tag"],
                "gene_symbol": p["gene_symbol"],
                "uniprot_accession": p["uniprot_accession"],
                "genomic_coords": p["genomic_coords"],
                "cds_length_bp": p["cds_length_bp"],
                "protein_length_aa": p["protein_length_aa"],
                "genbank_product": p["genbank_product"],
                "in_iml1515": p["in_iml1515"],
                "model_knockout_phenotype": p["model_knockout_phenotype"],
                "exp_lb_score": p["exp_lb_score"] if p["exp_lb_score"] is not None else "",
                "exp_lb_category": p["exp_lb_category"],
                "exp_m9_score": p["exp_m9_score"] if p["exp_m9_score"] is not None else "",
                "exp_m9_category": p["exp_m9_category"],
                "uniprot_annotation_score": p["uniprot"].get("annotation_score", ""),
                "uniprot_has_function_comment": p["uniprot"].get("has_function_comment", False),
                "interpro_accessions": ipr_accs,
                "mmseqs2_total_hits": p["mmseqs2"].get("total_hits", ""),
                "alphafold_global_plddt": p["alphafold"].get("global_plddt", ""),
                "direct_pdb_ids": ";".join(p["known_pdb_ids"]),
                "top_hypothesis": p["hypotheses"][0]["title"] if p["hypotheses"] else "",
                "top_hypothesis_confidence": p["hypotheses"][0]["confidence"] if p["hypotheses"] else "",
                "retrieval_timestamp": p["retrieval_timestamp"],
            }
        )
    evidence_csv = write_csv_rows(args.tables_dir / "unknown_gene_evidence.csv", evidence_rows)

    neighborhood_rows = []
    for p in profiles:
        for nb in p["neighborhood"]:
            neighborhood_rows.append(
                {
                    "target_locus_tag": p["locus_tag"],
                    "target_gene_symbol": p["gene_symbol"],
                    "locus_tag": nb["locus_tag"],
                    "gene_symbol": nb["gene_symbol"],
                    "start": nb["start"],
                    "end": nb["end"],
                    "strand": nb["strand"],
                    "gap_bp_to_target": nb["gap_bp_to_target"],
                    "in_iml1515": nb["in_iml1515"],
                    "exp_lb_score": nb["exp_lb_score"],
                    "exp_m9_score": nb["exp_m9_score"],
                    "product": nb["product"],
                }
            )
    neighborhood_csv = write_csv_rows(args.tables_dir / "unknown_gene_neighborhood.csv", neighborhood_rows)

    profiles_dir = args.profiles_dir
    profiles_dir.mkdir(parents=True, exist_ok=True)
    profile_paths: list[Path] = []
    for p in profiles:
        pp = profiles_dir / f"{p['locus_tag']}_{p['gene_symbol']}_profile.md"
        pp.write_text(_format_gene_profile_md(p), encoding="utf-8")
        profile_paths.append(pp)

    args.reports_dir.mkdir(parents=True, exist_ok=True)
    report_path = args.reports_dir / "stage_10_unknown_gene_report.md"
    report_path.write_text(
        _format_stage8_report(
            tier_counts=tier_counts,
            candidates=candidates,
            profiles=profiles,
            profile_paths=profile_paths,
            repo_root=get_project_paths().root,
        ),
        encoding="utf-8",
    )

    return {
        "tier_counts": tier_counts,
        "unknown_pool_size": len(candidates),
        "investigated": [p["locus_tag"] for p in profiles],
        "candidates_csv": str(candidates_csv),
        "evidence_csv": str(evidence_csv),
        "neighborhood_csv": str(neighborhood_csv),
        "profile_paths": [str(p) for p in profile_paths],
        "report_path": str(report_path),
    }


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    summary = run_stage8_investigation(args)
    print(f"Annotation tiers: {summary['tier_counts']}")
    print(f"Unknown/DUF CDS pool: {summary['unknown_pool_size']}")
    print(f"Selected candidates investigated: {summary['investigated']}")
    print(f"Candidates CSV: {summary['candidates_csv']}")
    print(f"Evidence CSV: {summary['evidence_csv']}")
    print(f"Profiles: {summary['profile_paths']}")
    print(f"Report: {summary['report_path']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
