"""CLI entrypoint for Stage 8 DNA-to-protein mutation experiments.

Extracts verified CDS annotations for lpxD (b0179), murI (b3967), and purE (b0523)
from NC_000913.3.gbff, simulates silent, missense, nonsense, and frameshift
mutations, writes FASTA sequence files, CSV summary/comparison tables, and builds
results/reports/stages/stage_08_dna_mutation_report.md.

Run from the repository root:
    python3 scripts/run_mutation_experiments.py
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
from pathlib import Path
import sys
from typing import Any

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

_SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if _SRC_DIR.is_dir() and str(_SRC_DIR) not in sys.path:
    sys.path.insert(0, str(_SRC_DIR))

from ecoli_project.config import REFSEQ_ACCESSION, get_project_paths
from ecoli_project.genome import (
    DEFAULT_STAGE6_MUTATIONS,
    MutationOutcome,
    ReferenceCDS,
    extract_verified_cds_map,
    outcome_to_sequence_comparison_row,
    outcome_to_summary_row,
    run_mutation_suite,
)
from ecoli_project.io_utils import write_csv_rows


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser for Stage 6 mutation experiments."""
    paths = get_project_paths()
    parser = argparse.ArgumentParser(
        description="Run Stage 8 DNA-to-protein mutation experiments on approved MG1655 genes."
    )
    parser.add_argument(
        "--genbank",
        type=Path,
        default=paths.data_raw / f"{REFSEQ_ACCESSION}.gbff",
        help="Path to NC_000913.3 GenBank reference file.",
    )
    parser.add_argument("--tables-dir", type=Path, default=paths.results_tables)
    parser.add_argument(
        "--sequences-dir",
        type=Path,
        default=paths.root / "results" / "sequences",
    )
    parser.add_argument("--reports-dir", type=Path, default=paths.results_reports / "stages")
    return parser


def _write_gene_fastas(
    ref: ReferenceCDS,
    gene_outcomes: list[MutationOutcome],
    sequences_dir: Path,
) -> list[Path]:
    """Write reference + mutated DNA, mRNA, and protein FASTA files for a single gene."""
    sequences_dir.mkdir(parents=True, exist_ok=True)
    stem = f"{ref.locus_tag}_{ref.gene_symbol}"

    dna_records = [
        SeqRecord(
            Seq(ref.cds_dna),
            id=f"{ref.locus_tag}|{ref.gene_symbol}|reference|dna",
            description=(
                f"strand={ref.strand} coords={ref.genomic_start_1based}..{ref.genomic_end_1based} "
                f"len={ref.cds_length_bp}bp"
            ),
        )
    ]
    mrna_records = [
        SeqRecord(
            Seq(ref.mrna),
            id=f"{ref.locus_tag}|{ref.gene_symbol}|reference|mrna",
            description=f"strand={ref.strand} len={len(ref.mrna)}nt",
        )
    ]
    prot_records = [
        SeqRecord(
            Seq(ref.protein),
            id=f"{ref.locus_tag}|{ref.gene_symbol}|reference|protein",
            description=f"protein_id={ref.protein_id} len={ref.protein_length_aa}aa",
        )
    ]

    for out in gene_outcomes:
        tag = f"{out.locus_tag}|{out.gene_symbol}|{out.mutation_category}|{out.hgvs_like_cdna}"
        dna_records.append(
            SeqRecord(
                Seq(out.mut_dna),
                id=f"{tag}|dna",
                description=f"cds_len={out.mut_cds_length_bp}bp codon={out.original_codon}->{out.mutated_codon}",
            )
        )
        mrna_records.append(
            SeqRecord(
                Seq(out.mut_mrna),
                id=f"{tag}|mrna",
                description=(
                    f"mrna_len={len(out.mut_mrna)}nt "
                    f"codon={out.original_mrna_codon}->{out.mutated_mrna_codon}"
                ),
            )
        )
        prot_records.append(
            SeqRecord(
                Seq(out.mut_protein),
                id=f"{tag}|protein",
                description=(
                    f"aa_len={out.mut_protein_length_aa}aa "
                    f"frame_preserved={out.reading_frame_preserved} "
                    f"first_diff={out.first_aa_diff_detail}"
                ),
            )
        )

    dna_path = sequences_dir / f"{stem}_dna.fasta"
    mrna_path = sequences_dir / f"{stem}_mrna.fasta"
    prot_path = sequences_dir / f"{stem}_protein.fasta"

    SeqIO.write(dna_records, str(dna_path), "fasta")
    SeqIO.write(mrna_records, str(mrna_path), "fasta")
    SeqIO.write(prot_records, str(prot_path), "fasta")
    return [dna_path, mrna_path, prot_path]


def _format_stage6_report(
    *,
    cds_map: dict[str, ReferenceCDS],
    outcomes: list[MutationOutcome],
    fasta_files: list[Path],
    repo_root: Path,
) -> str:
    timestamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    outcomes_by_gene: dict[str, list[MutationOutcome]] = {}
    for out in outcomes:
        outcomes_by_gene.setdefault(out.locus_tag, []).append(out)

    lines: list[str] = [
        "# Stage 8 Report — DNA-to-Protein Mutation Experiments",
        "",
        f"Generated (UTC): `{timestamp}`",
        "",
        "> **Scope & Interpretation Caveat:** Stage 8 is a dry-lab sequence-analysis study using the reference genome `NC_000913.3` (`data/raw/NC_000913.3.gbff`) and NCBI bacterial genetic code (`transl_table=11`). These analyses quantify sequence-level DNA, mRNA, and amino-acid changes only; they do **not** simulate wet-lab mutagenesis or establish organism-level viability or cellular phenotypes.",
        "",
        "## 1. Objective & Methodology",
        "",
        "Three Stage 7 Spotlight Panel genes (`lpxD` / `b0179`, `murI` / `b3967`, and `purE` / `b0523`) were extracted directly from `data/raw/NC_000913.3.gbff` using `Bio.SeqIO` and `FeatureLocation.extract`, ensuring negative-strand features (`purE`) are reverse-complemented to their 5'→3' coding strand prior to mutation.",
        "",
        "Conventions and validation checks enforced programmatically:",
        "- **Coordinate system:** All mutation positions use **1-based CDS coordinates** along the 5'→3' coding strand (`c.<pos>`), paired with exact 1-based `NC_000913.3` genomic coordinates.",
        "- **Reference validation:** Verified CDS length divisibility by 3, canonical ACGT composition, intact start/stop codons, and exact equality between `translate(table=11, cds=True)` and GenBank `/translation`.",
        "- **Mutation categories (4 per gene, avoiding the start codon):**",
        "  1. `silent`: synonymous substitution preserving encoded amino acid and full length.",
        "  2. `missense`: non-synonymous sense-to-sense substitution altering one amino acid while preserving reading frame.",
        "  3. `nonsense`: single-nucleotide substitution converting a sense codon into `TAA`/`TAG`/`TGA`, introducing premature termination.",
        "  4. `frameshift_deletion`: 1-nucleotide deletion shifting all downstream codons until an out-of-frame stop codon or CDS end.",
        "- **Translation rule:** Incomplete trailing bases after a frameshift deletion are trimmed before `translate(table=11)` and truncated at the first in-frame stop (`*`).",
        "",
        "## 2. Reference Gene Information",
        "",
        "| Locus Tag | Symbol | Product | Protein ID | Genomic Coordinates (`NC_000913.3`) | CDS Length | Protein Length | Start / Stop | GenBank Match |",
        "| --- | --- | --- | --- | --- | ---: | ---: | --- | --- |",
    ]
    for lt, ref in cds_map.items():
        lines.append(
            f"| `{lt}` | `{ref.gene_symbol}` | {ref.product} | `{ref.protein_id}` | "
            f"`{ref.genomic_start_1based}..{ref.genomic_end_1based}` (`{ref.strand}`) | "
            f"{ref.cds_length_bp:,} bp | {ref.protein_length_aa} aa | `{ref.start_codon}` / `{ref.stop_codon}` | "
            f"`{ref.matches_genbank_translation}` |"
        )

    lines.extend(
        [
            "",
            "## 3. Summary of Mutation Design and Protein Consequences",
            "",
            "| Locus (`Symbol`) | Category | Mutation (`cDNA`) | Genomic Pos | Codon Index | DNA Codon | mRNA Codon | AA Change | Mut Length | Frame Preserved | First AA Diff | Early Stop Pos |",
            "| --- | --- | --- | ---: | ---: | --- | --- | --- | ---: | --- | --- | ---: |",
        ]
    )
    for out in outcomes:
        stop_disp = str(out.premature_stop_pos_1based) if out.premature_stop_pos_1based is not None else "—"
        lines.append(
            f"| `{out.locus_tag}` (`{out.gene_symbol}`) | `{out.mutation_category}` | `{out.hgvs_like_cdna}` | "
            f"{out.genomic_position_1based:,} | {out.codon_index_1based} | `{out.original_codon}→{out.mutated_codon}` | "
            f"`{out.original_mrna_codon}→{out.mutated_mrna_codon}` | `{out.original_aa}→{out.mutated_aa}` | "
            f"{out.mut_protein_length_aa} aa (ref {out.ref_protein_length_aa}) | `{out.reading_frame_preserved}` | "
            f"`{out.first_aa_diff_detail}` | {stop_disp} |"
        )

    lines.extend(
        [
            "",
            "## 4. Gene-by-Gene DNA, mRNA, and Protein Sequence Comparisons",
            "",
        ]
    )
    for lt, ref in cds_map.items():
        lines.extend(
            [
                f"### `{lt}` (`{ref.gene_symbol}`) — `{ref.genomic_start_1based}..{ref.genomic_end_1based}` (`{ref.strand}` strand, {ref.cds_length_bp:,} bp / {ref.protein_length_aa} aa)",
                "",
            ]
        )
        for out in outcomes_by_gene.get(lt, []):
            lines.extend(
                [
                    f"- **`{out.mutation_category}` (`{out.hgvs_like_cdna}`, genomic pos `{out.genomic_position_1based}`):** {out.consequence_summary}",
                    f"  - DNA window: `ref {out.dna_window_ref}` → `mut {out.dna_window_mut}`",
                    f"  - mRNA window: `ref {out.mrna_window_ref}` → `mut {out.mrna_window_mut}`",
                    f"  - Protein window: `ref {out.protein_window_ref}` → `mut {out.protein_window_mut}`",
                ]
            )
        lines.append("")

    lines.extend(
        [
            "## 5. Relation to Metabolic Essentiality & Interpretation by Mutation Category",
            "",
            "| Gene (`Locus`) | `iML1515` Model Classification | Rousset CRISPRi (LB / M9) | Mutation Classes Tested | Sequence-Level Consequence Range |",
            "| --- | --- | --- | --- | --- |",
            "| `lpxD` (`b0179`, `+`) | Core essential (`0.000` in LB & M9) | `-9.78` / `-9.25` | `silent`, `missense`, `nonsense`, `frameshift_deletion` | `341` aa unchanged (`A10A`), single `E16K` substitution (`341` aa), or truncated `10` / `50` aa |",
            "| `murI` (`b3967`, `+`) | Core essential (`0.000` in LB & M9) | `-8.86` / `-8.80` | `silent`, `missense`, `nonsense`, `frameshift_deletion` | `285` aa unchanged (`T10T`), single `A14E` substitution (`285` aa), or truncated `18` / `123` aa |",
            "| `purE` (`b0523`, `-`) | M9-specific essential (`1.000` LB / `0.000` M9) | `-0.35` / `-9.23` | `silent`, `missense`, `nonsense`, `frameshift_deletion` | `169` aa unchanged (`A11A`), single `D19N` substitution (`169` aa), or truncated `23` / `32` aa |",
            "",
            "Whereas single-gene FBA deletions represent binary absence of reaction flux, coding-sequence analysis shows why different point mutations diverge sharply in molecular outcome:",
            "",
            "- **Silent mutations:** Alter the third ('wobble') position of a codon (`GCG→GCA`, `ACA→ACG`, `GCC→GCT`) without changing the decoded amino acid or reading frame.",
            "- **Missense mutations:** Substitute a single amino acid (`Glu16Lys` in `lpxD`; `Ala14Glu` in `murI`; `Asp19Asn` in `purE`) while leaving the remainder of the polypeptide frame and length intact (whose catalytic effect cannot be predicted from primary sequence alone).",
            "- **Nonsense mutations:** Convert an internal sense codon directly into an amber/ochre stop (`CAG→TAG`, `GAA→TAA`), prematurely terminating translation (`10`–`23` aa, removing >86% of native polypeptide length) and modelling a severe loss-of-function allele analogous in severity to metabolic gene knockout.",
            "- **Frameshift deletions:** Removing 1 nucleotide disrupts every downstream codon triad from the deletion site onward, altering amino-acid sequence and rapidly encountering an out-of-frame stop codon (`32`–`123` aa).",
            "",
            "These sequence-level consequences illustrate the genetic basis of loss-of-function vs. benign substitutions without claiming experimental validation of *in vivo* fitness.",
            "",
            "## 6. Limitations",
            "",
            "1. **Sequence-level scope:** Sequence changes do not evaluate mRNA folding/stability, ribosome binding kinetics, folding energetics, protein degradation, or *in vivo* fitness.",
            "2. **Illustrative interior sites:** Selected codons (`10`–`24`) demonstrate clean genetic-code effects away from start/stop codons and do not imply active-site specificity.",
            "3. **Single-locus focus:** No operon polarity, CRISPRi knockdown dynamics, or FBA flux effects are modeled here.",
            "",
            "## 7. Generated Outputs",
            "",
            "- `results/tables/mutation_summary.csv`",
            "- `results/tables/mutation_sequence_comparison.csv`",
        ]
    )
    for fp in fasta_files:
        try:
            rel = fp.relative_to(repo_root)
        except ValueError:
            rel = fp
        lines.append(f"- `{rel}`")
    lines.append("- `results/reports/stages/stage_08_dna_mutation_report.md`")
    lines.append("")
    return "\n".join(lines)


def run_stage6_mutations(args: argparse.Namespace) -> dict[str, Any]:
    """Execute Stage 6 extraction, mutations, FASTA/CSV exports, and report writing."""
    target_loci = list(dict.fromkeys(spec.locus_tag for spec in DEFAULT_STAGE6_MUTATIONS))
    cds_map = extract_verified_cds_map(args.genbank, target_loci)
    outcomes = run_mutation_suite(cds_map, DEFAULT_STAGE6_MUTATIONS, avoid_start_codon=True)

    summary_rows = [outcome_to_summary_row(o) for o in outcomes]
    comp_rows = [outcome_to_sequence_comparison_row(o) for o in outcomes]

    summary_csv = write_csv_rows(args.tables_dir / "mutation_summary.csv", summary_rows)
    comp_csv = write_csv_rows(args.tables_dir / "mutation_sequence_comparison.csv", comp_rows)

    fasta_files: list[Path] = []
    for lt, ref in cds_map.items():
        gene_outcomes = [o for o in outcomes if o.locus_tag == lt]
        fasta_files.extend(_write_gene_fastas(ref, gene_outcomes, args.sequences_dir))

    args.reports_dir.mkdir(parents=True, exist_ok=True)
    report_path = args.reports_dir / "stage_08_dna_mutation_report.md"
    repo_root = get_project_paths().root
    report_path.write_text(
        _format_stage6_report(
            cds_map=cds_map,
            outcomes=outcomes,
            fasta_files=fasta_files,
            repo_root=repo_root,
        ),
        encoding="utf-8",
    )

    return {
        "genes": target_loci,
        "mutation_count": len(outcomes),
        "summary_csv": str(summary_csv),
        "comparison_csv": str(comp_csv),
        "fasta_count": len(fasta_files),
        "report_path": str(report_path),
    }


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    summary = run_stage6_mutations(args)
    print(f"Verified target genes: {summary['genes']}")
    print(f"Validated mutations run: {summary['mutation_count']}")
    print(f"Summary CSV: {summary['summary_csv']}")
    print(f"Sequence comparison CSV: {summary['comparison_csv']}")
    print(f"FASTA files written: {summary['fasta_count']}")
    print(f"Report written: {summary['report_path']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
