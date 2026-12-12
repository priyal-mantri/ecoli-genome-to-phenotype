"""CLI entrypoint for Stage 9 small-RNA sequence and secondary-structure experiments.

Extracts annotated MG1655 sRNAs (micA / b4442 and ryhB / b4451) from
NC_000913.3.gbff, designs stem, loop, and compensatory nucleotide substitutions,
predicts MFE and partition-function structures with ViennaRNA, generates
dot-bracket structure files, FASTA files, summary CSVs, visual comparisons,
and results/reports/stages/stage_09_rna_folding_report.md.

Run from the repository root:
    python3 scripts/run_rna_folding_experiments.py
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
from ecoli_project.io_utils import write_csv_rows
from ecoli_project.rna import (
    DEFAULT_STAGE7_MUTATIONS,
    DEFAULT_STAGE7_SRNAS,
    RNAMutationComparison,
    RNAFoldResult,
    ReferenceRNA,
    compare_rna_structures,
    comparison_to_csv_row,
    extract_verified_rna_map,
    fold_rna_sequence,
)
from ecoli_project.visualization import plot_rna_structure_comparison


SRNA_BIOLOGICAL_CONTEXT: dict[str, dict[str, str]] = {
    "b4442": {
        "rationale": (
            "MicA (73 nt, + strand) is a compact, well-characterized Hfq-dependent trans-acting "
            "sRNA induced by sigma-E envelope stress (Udekwu et al., 2005; Rasmussen et al., 2005) "
            "that base-pairs with ompA mRNA and terminates at a canonical 3' Rho-independent hairpin."
        ),
        "reference": "NC_000913.3 ncRNA annotation (b4442 / micA); Udekwu et al. (2005) Genes Dev 19:2355-2366.",
    },
    "b4451": {
        "rationale": (
            "RyhB (95 nt, - strand) is a Fur-repressed, Hfq-dependent sRNA central to E. coli "
            "iron homeostasis (Masse & Gottesman, 2002 PNAS 99:4620-4625); it exercises "
            "reverse-strand 5'->3' extraction and exhibits an intermediate CRISPRi score in Rousset M9 (-1.219)."
        ),
        "reference": "NC_000913.3 ncRNA annotation (b4451 / ryhB); Masse & Gottesman (2002) PNAS 99:4620-4625.",
    },
}


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser for Stage 7 RNA folding experiments."""
    paths = get_project_paths()
    parser = argparse.ArgumentParser(
        description="Run Stage 9 ViennaRNA folding experiments on selected E. coli MG1655 sRNAs."
    )
    parser.add_argument(
        "--genbank",
        type=Path,
        default=paths.data_raw / f"{REFSEQ_ACCESSION}.gbff",
        help="Path to NC_000913.3 GenBank reference file.",
    )
    parser.add_argument("--temperature", type=float, default=37.0, help="Folding temperature (C).")
    parser.add_argument("--tables-dir", type=Path, default=paths.results_tables)
    parser.add_argument("--sequences-dir", type=Path, default=paths.root / "results" / "sequences")
    parser.add_argument("--structures-dir", type=Path, default=paths.root / "results" / "structures")
    parser.add_argument("--figures-dir", type=Path, default=paths.results_figures / "mutations")
    parser.add_argument("--reports-dir", type=Path, default=paths.results_reports / "stages")
    return parser


def _write_rna_fastas_and_dotbracket(
    ref_rna: ReferenceRNA,
    ref_fold: RNAFoldResult,
    gene_comparisons: list[RNAMutationComparison],
    sequences_dir: Path,
    structures_dir: Path,
) -> tuple[Path, Path]:
    """Write RNA FASTA sequences and ViennaRNA dot-bracket structure outputs."""
    sequences_dir.mkdir(parents=True, exist_ok=True)
    structures_dir.mkdir(parents=True, exist_ok=True)

    stem = f"{ref_rna.locus_tag}_{ref_rna.gene_symbol}"
    fasta_path = sequences_dir / f"{stem}_rna.fasta"
    db_path = structures_dir / f"{stem}_structures.dbn"

    records = [
        SeqRecord(
            Seq(ref_rna.rna_sequence),
            id=f"{ref_rna.locus_tag}|{ref_rna.gene_symbol}|reference|rna",
            description=(
                f"strand={ref_rna.strand} coords={ref_rna.genomic_start_1based}..{ref_rna.genomic_end_1based} "
                f"len={ref_rna.length_nt}nt MFE={ref_fold.mfe_kcal_mol:.2f}kcal/mol"
            ),
        )
    ]
    db_lines = [
        f">WT_{ref_rna.gene_symbol} ({ref_rna.locus_tag}, strand {ref_rna.strand}, len={ref_rna.length_nt})",
        ref_rna.rna_sequence,
        f"{ref_fold.mfe_structure} ({ref_fold.mfe_kcal_mol:6.2f}) [centroid={ref_fold.centroid_structure}; ens_dG={ref_fold.ensemble_free_energy_kcal_mol:.2f}; div={ref_fold.ensemble_diversity:.2f}]",
        "",
    ]

    for comp in gene_comparisons:
        records.append(
            SeqRecord(
                Seq(comp.mut_sequence),
                id=f"{comp.locus_tag}|{comp.gene_symbol}|{comp.variant_id}",
                description=(
                    f"{comp.mutation_notation} len={comp.length_nt}nt "
                    f"MFE={comp.mut_mfe_kcal_mol:.2f}kcal/mol bp_dist={comp.bp_distance}"
                ),
            )
        )
        db_lines.extend(
            [
                f">{comp.variant_id} [{comp.mutation_notation}] ({comp.mutation_category})",
                comp.mut_sequence,
                f"{comp.mut_mfe_structure} ({comp.mut_mfe_kcal_mol:6.2f}) [dMFE={comp.mfe_diff_kcal_mol:+.2f}; bp_dist={comp.bp_distance}; tree_dist={comp.tree_edit_distance:.1f}; effect={comp.structural_effect}]",
                "",
            ]
        )

    SeqIO.write(records, str(fasta_path), "fasta")
    db_path.write_text("\n".join(db_lines), encoding="utf-8")
    return fasta_path, db_path


def _format_stage7_report(
    *,
    rna_map: dict[str, ReferenceRNA],
    ref_folds: dict[str, RNAFoldResult],
    comparisons: list[RNAMutationComparison],
    fasta_paths: list[Path],
    db_paths: list[Path],
    figure_paths: list[Path],
    repo_root: Path,
    temperature_c: float,
) -> str:
    timestamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    first_fold = next(iter(ref_folds.values()))
    comp_by_locus: dict[str, list[RNAMutationComparison]] = {}
    for c in comparisons:
        comp_by_locus.setdefault(c.locus_tag, []).append(c)

    def _rel(p: Path) -> str:
        try:
            return str(p.relative_to(repo_root))
        except ValueError:
            return str(p)

    lines: list[str] = [
        "# Stage 9 Report — Small-RNA Sequence and Secondary-Structure Experiments",
        "",
        f"Generated (UTC): `{timestamp}`",
        "",
        "> **Scope & Interpretation Caveat:** Predictions below use computational free-energy minimization (`ViennaRNA` v"
        f"`{first_fold.viennarna_version}` at `{temperature_c:.1f} °C`). Predicted MFE values and dot-bracket folds are "
        "model-derived estimates, **not** experimentally determined 3D structures, and do not prove altered *in vivo* "
        "RNA stability, Hfq/mRNA target binding, or gene regulation.",
        "",
        "## 1. Objective",
        "",
        "Evaluate how targeted nucleotide substitutions in paired stem positions, unpaired apical loops, and compensatory "
        "base-pair double mutants alter computationally predicted secondary structures of well-characterized *E. coli* "
        "K-12 MG1655 small regulatory RNAs (sRNAs).",
        "",
        "## 2. sRNA Selection Rationale",
        "",
    ]
    for lt, ref_rna in rna_map.items():
        ctx = SRNA_BIOLOGICAL_CONTEXT.get(lt, {})
        lines.extend(
            [
                f"- **`{lt}` (`{ref_rna.gene_symbol}`, `{ref_rna.strand}` strand, {ref_rna.length_nt} nt):** {ctx.get('rationale', ref_rna.product)}",
                f"  - Reference annotation & context: {ctx.get('reference', ref_rna.product)}",
            ]
        )

    lines.extend(
        [
            "",
            "## 3. Reference Sequence Extraction and Validation",
            "",
            "| Locus Tag | Symbol | Feature | Coordinates (`NC_000913.3`) | Length (nt) | GC Fraction | MFE (kcal/mol) | Ensemble ΔG (kcal/mol) | Ensemble Diversity | Base Pairs |",
            "| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |",
        ]
    )
    for lt, ref_rna in rna_map.items():
        rf = ref_folds[lt]
        lines.append(
            f"| `{lt}` | `{ref_rna.gene_symbol}` | `{ref_rna.feature_type}` | "
            f"`{ref_rna.genomic_start_1based}..{ref_rna.genomic_end_1based}` (`{ref_rna.strand}`) | "
            f"{ref_rna.length_nt} | {ref_rna.gc_content:.4f} | {rf.mfe_kcal_mol:.2f} | "
            f"{rf.ensemble_free_energy_kcal_mol:.2f} | {rf.ensemble_diversity:.2f} | {len(rf.base_pairs)} |"
        )

    lines.extend(
        [
            "",
            "## 4. RNAfold Methodology",
            "",
            f"- **Engine:** `ViennaRNA` Python API (`RNA` v`{first_fold.viennarna_version}`, Zuker/McCaskill thermodynamic folding at `{temperature_c:.1f} °C`).",
            "- **Metrics computed per WT and variant sequence:** MFE dot-bracket structure and ΔG (`fc.mfe()`), McCaskill partition-function ensemble free energy (`fc.pf()`), mean pairwise base-pair distance / ensemble diversity (`fc.mean_bp_distance()`), centroid structure (`fc.centroid()`), base-pair probabilities (`fc.bpp()`), base-pair distance (`RNA.bp_distance()`), and full tree-edit distance (`RNA.tree_edit_distance()`).",
            "- **Length preservation:** All variants use single- or double-nucleotide substitutions (`A/U/G/C`) on the 5'→3' oriented RNA strand so sequence length matches WT identically.",
            "",
            "## 5. Mutation Design and Predicted Structural Changes",
            "",
            "| Gene | Variant ID | Category | Mutation (1-based RNA) | Region Context | MFE (kcal/mol) | ΔMFE | `bp_distance` | `tree_dist` | Pairs (Shared/WT) | Structural Effect |",
            "| --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- | --- |",
        ]
    )
    for c in comparisons:
        lines.append(
            f"| `{c.gene_symbol}` | `{c.variant_id}` | `{c.mutation_category}` | `{c.mutation_notation}` | "
            f"{c.region_context} | {c.mut_mfe_kcal_mol:.2f} | {c.mfe_diff_kcal_mol:+.2f} | "
            f"{c.bp_distance} | {c.tree_edit_distance:.1f} | {c.mut_num_pairs} ({c.shared_pairs_count}/{c.ref_num_pairs}) | `{c.structural_effect}` |"
        )

    lines.extend(["", "## 6. Dot-Bracket Alignment & Compensatory Comparisons", ""])
    for lt, ref_rna in rna_map.items():
        rf = ref_folds[lt]
        lines.extend(
            [
                f"### `{ref_rna.gene_symbol}` (`{lt}`, `{ref_rna.strand}` strand, {ref_rna.length_nt} nt)",
                "",
                "```text",
                f"WT_seq : {ref_rna.rna_sequence}",
                f"WT_MFE : {rf.mfe_structure}  ({rf.mfe_kcal_mol:.2f} kcal/mol)",
            ]
        )
        for c in comp_by_locus.get(lt, []):
            lines.append(
                f"{c.variant_id:<24}: {c.mut_mfe_structure}  ({c.mut_mfe_kcal_mol:6.2f}, d={c.mfe_diff_kcal_mol:+.2f}, bp={c.bp_distance})"
            )
        lines.extend(["```", ""])
        for c in comp_by_locus.get(lt, []):
            lines.append(f"- **`{c.variant_id}` (`{c.mutation_notation}`):** {c.interpretation}")
        lines.append("")

    lines.extend(
        [
            "## 7. Visual Comparisons",
            "",
            "Base-pair arc diagrams and partition-function pairing probability profiles were generated for both sRNAs:",
            "",
        ]
    )
    for fig in figure_paths:
        rel_fig = _rel(fig)
        stem = fig.stem.replace("rna_structure_", "")
        lines.append(f"![{stem} secondary-structure comparison](../../figures/mutations/{fig.name})")
        lines.append("")
    for fig in figure_paths:
        lines.append(f"- `{_rel(fig)}`")

    lines.extend(
        [
            "",
            "## 8. Limitations and Interpretation",
            "",
            "1. **Computational prediction vs. physical structure:** `ViennaRNA` MFE and partition-function outputs are thermodynamic nearest-neighbor predictions, not experimentally solved crystal, cryo-EM, or SHAPE-probed structures.",
            "2. **MFE ΔG is an estimate:** Nearest-neighbor energy parameters omit pseudoknots, Mg2+ coordination details, co-transcriptional folding kinetics, and cellular protein chaperones (especially **Hfq**, which stabilizes both `MicA` and `RyhB` *in vivo*).",
            "3. **Terminator-stem vs. target-seed region scope:** All tested substitutions target predicted internal or 3' Rho-independent structural terminator hairpins (`53C-66G` / loop `59` in `micA`; `71C-85G` / loop `39` in `ryhB`) and do **not** directly mutate or assay the target-mRNA base-pairing seed regions (e.g., the `ompA` interaction region of `MicA`).",
            "4. **Structural shift does not prove biological loss of function:** Even a high `bp_distance` rearrangement or MFE shift does not prove altered target mRNA pairing, RNase E turnover, or cellular growth phenotype without wet-lab validation.",
            "5. **Compensatory interpretation boundary:** Restoration of predicted WT dot-bracket structure and MFE demonstrates base-pair complementarity *in silico*, not experimental rescue of sRNA regulatory activity.",
            "",
            "## 9. Generated Outputs",
            "",
            "- `results/tables/rna_folding_summary.csv`",
            "- `results/tables/rna_mutation_comparison.csv`",
        ]
    )
    for fp in fasta_paths + db_paths + figure_paths:
        lines.append(f"- `{_rel(fp)}`")
    lines.append("- `results/reports/stages/stage_09_rna_folding_report.md`")
    lines.append("")
    return "\n".join(lines)


def run_stage7_rna_folding(args: argparse.Namespace) -> dict[str, Any]:
    """Execute Stage 7 extraction, folding, mutation comparisons, visuals, and report."""
    rna_map = extract_verified_rna_map(args.genbank, DEFAULT_STAGE7_SRNAS, feature_type="ncRNA")

    ref_folds: dict[str, RNAFoldResult] = {
        lt: fold_rna_sequence(ref.rna_sequence, temperature_c=args.temperature)
        for lt, ref in rna_map.items()
    }

    comparisons: list[RNAMutationComparison] = []
    for spec in DEFAULT_STAGE7_MUTATIONS:
        ref = rna_map[spec.locus_tag]
        comparisons.append(
            compare_rna_structures(
                ref,
                spec,
                ref_fold=ref_folds[spec.locus_tag],
                temperature_c=args.temperature,
            )
        )

    summary_rows = []
    for lt, ref in rna_map.items():
        rf = ref_folds[lt]
        summary_rows.append(
            {
                "locus_tag": lt,
                "gene_symbol": ref.gene_symbol,
                "product": ref.product,
                "strand": ref.strand,
                "genomic_coords": f"{ref.genomic_start_1based}..{ref.genomic_end_1based}",
                "length_nt": ref.length_nt,
                "gc_content": ref.gc_content,
                "viennarna_version": rf.viennarna_version,
                "temperature_c": rf.temperature_c,
                "mfe_kcal_mol": rf.mfe_kcal_mol,
                "ensemble_free_energy_kcal_mol": rf.ensemble_free_energy_kcal_mol,
                "ensemble_diversity": rf.ensemble_diversity,
                "centroid_mean_distance": rf.centroid_mean_distance,
                "num_base_pairs": len(rf.base_pairs),
                "unpaired_positions": rf.unpaired_positions,
                "mfe_structure": rf.mfe_structure,
                "centroid_structure": rf.centroid_structure,
            }
        )

    summary_csv = write_csv_rows(args.tables_dir / "rna_folding_summary.csv", summary_rows)
    mut_csv = write_csv_rows(
        args.tables_dir / "rna_mutation_comparison.csv",
        [comparison_to_csv_row(c) for c in comparisons],
    )

    specs_pos = {
        s.variant_id: tuple(p for p, _, _ in s.substitutions)
        for s in DEFAULT_STAGE7_MUTATIONS
    }
    fasta_paths: list[Path] = []
    db_paths: list[Path] = []
    figure_paths: list[Path] = []

    for lt, ref in rna_map.items():
        gene_comps = [c for c in comparisons if c.locus_tag == lt]
        fpath, dpath = _write_rna_fastas_and_dotbracket(
            ref, ref_folds[lt], gene_comps, args.sequences_dir, args.structures_dir
        )
        fasta_paths.append(fpath)
        db_paths.append(dpath)

        fig_path = plot_rna_structure_comparison(
            ref,
            ref_folds[lt],
            gene_comps,
            specs_pos,
            args.figures_dir / f"rna_structure_{ref.gene_symbol}.png",
        )
        figure_paths.append(fig_path)

    args.reports_dir.mkdir(parents=True, exist_ok=True)
    report_path = args.reports_dir / "stage_09_rna_folding_report.md"
    report_path.write_text(
        _format_stage7_report(
            rna_map=rna_map,
            ref_folds=ref_folds,
            comparisons=comparisons,
            fasta_paths=fasta_paths,
            db_paths=db_paths,
            figure_paths=figure_paths,
            repo_root=get_project_paths().root,
            temperature_c=args.temperature,
        ),
        encoding="utf-8",
    )

    return {
        "srnas": list(rna_map.keys()),
        "variants_folded": len(comparisons),
        "summary_csv": str(summary_csv),
        "comparison_csv": str(mut_csv),
        "figure_paths": [str(p) for p in figure_paths],
        "report_path": str(report_path),
    }


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    summary = run_stage7_rna_folding(args)
    print(f"Selected sRNAs folded: {summary['srnas']}")
    print(f"Variants evaluated: {summary['variants_folded']}")
    print(f"Summary CSV: {summary['summary_csv']}")
    print(f"Comparison CSV: {summary['comparison_csv']}")
    print(f"Figures written: {summary['figure_paths']}")
    print(f"Report written: {summary['report_path']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
