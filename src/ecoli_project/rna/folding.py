"""Small-RNA extraction, substitution design, and ViennaRNA secondary-structure comparison (Stage 7).

Computational RNA secondary-structure analysis only: predicted MFE values,
dot-bracket structures, and base-pairing probabilities do not represent
experimentally determined 3D structures or confirmed in vivo regulation/stability.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from Bio.Seq import Seq

from ecoli_project.genome.sequence_analysis import load_genome_record

_CANONICAL_RNA = frozenset("AUGC")
VALID_RNA_MUTATION_CATEGORIES = (
    "stem_disruption",
    "loop_substitution",
    "compensatory_double",
)


def _import_rna() -> Any:
    """Import ViennaRNA Python bindings with an actionable installation message."""
    try:
        import RNA  # type: ignore[import-not-found]
    except ImportError as exc:
        raise ImportError(
            "ViennaRNA Python bindings ('RNA') are required for Stage 9 RNA folding. "
            "Install with: pip install '.[rna]' (or pip install ViennaRNA)"
        ) from exc
    return RNA


@dataclass(frozen=True)
class ReferenceRNA:
    """Validated reference sRNA sequence and annotation extracted from GenBank."""

    locus_tag: str
    gene_symbol: str
    product: str
    feature_type: str
    genomic_start_1based: int
    genomic_end_1based: int
    strand: str
    rna_sequence: str
    length_nt: int
    gc_content: float


@dataclass(frozen=True)
class RNAMutationSpec:
    """One or more 1-based nucleotide substitutions on a single RNA molecule."""

    locus_tag: str
    variant_id: str
    mutation_category: str
    substitutions: tuple[tuple[int, str, str], ...]  # (pos_1based, ref_rna_base, alt_rna_base)
    region_context: str
    rationale: str


@dataclass(frozen=True)
class RNAFoldResult:
    """ViennaRNA MFE and partition-function folding predictions for an RNA sequence."""

    rna_sequence: str
    length_nt: int
    temperature_c: float
    viennarna_version: str
    mfe_structure: str
    mfe_kcal_mol: float
    ensemble_structure: str
    ensemble_free_energy_kcal_mol: float
    centroid_structure: str
    centroid_mean_distance: float
    ensemble_diversity: float
    base_pairs: tuple[tuple[int, int], ...]  # 1-based (i < j)
    unpaired_positions: int
    positional_pairing_prob: tuple[float, ...]  # length_nt probabilities


@dataclass(frozen=True)
class RNAMutationComparison:
    """Comparison of a mutated sRNA folding outcome against its reference sRNA."""

    locus_tag: str
    gene_symbol: str
    strand: str
    variant_id: str
    mutation_category: str
    mutation_notation: str
    num_substitutions: int
    region_context: str
    rationale: str
    length_nt: int
    ref_sequence: str
    mut_sequence: str
    ref_mfe_structure: str
    mut_mfe_structure: str
    ref_mfe_kcal_mol: float
    mut_mfe_kcal_mol: float
    mfe_diff_kcal_mol: float
    ref_ensemble_kcal_mol: float
    mut_ensemble_kcal_mol: float
    ref_ensemble_diversity: float
    mut_ensemble_diversity: float
    bp_distance: int
    tree_edit_distance: float
    ref_num_pairs: int
    mut_num_pairs: int
    shared_pairs_count: int
    lost_pairs: tuple[tuple[int, int], ...]
    gained_pairs: tuple[tuple[int, int], ...]
    structural_effect: str
    interpretation: str
    ref_fold: RNAFoldResult
    mut_fold: RNAFoldResult


DEFAULT_STAGE7_SRNAS: tuple[str, ...] = ("b4442", "b4451")

DEFAULT_STAGE7_MUTATIONS: tuple[RNAMutationSpec, ...] = (
    # micA (b4442, + strand, 73 nt) — Rho-independent terminator stem (51-57 / 62-68) & apical loop (58-61)
    RNAMutationSpec(
        locus_tag="b4442",
        variant_id="micA_stem_53C>G",
        mutation_category="stem_disruption",
        substitutions=((53, "C", "G"),),
        region_context="Terminator stem 5' arm (paired 53C-66G)",
        rationale="Single substitution disrupting the 53C-66G Watson-Crick pair in the 3' terminator stem.",
    ),
    RNAMutationSpec(
        locus_tag="b4442",
        variant_id="micA_stem_66G>C",
        mutation_category="stem_disruption",
        substitutions=((66, "G", "C"),),
        region_context="Terminator stem 3' arm (paired 53C-66G)",
        rationale="Partner substitution on the opposite terminator arm disrupting 53C-66G.",
    ),
    RNAMutationSpec(
        locus_tag="b4442",
        variant_id="micA_comp_53C>G_66G>C",
        mutation_category="compensatory_double",
        substitutions=((53, "C", "G"), (66, "G", "C")),
        region_context="Terminator stem pair (53G-66C restoration)",
        rationale="Combined compensatory double substitution flipping 53C-66G to 53G-66C.",
    ),
    RNAMutationSpec(
        locus_tag="b4442",
        variant_id="micA_loop_59A>U",
        mutation_category="loop_substitution",
        substitutions=((59, "A", "U"),),
        region_context="Terminator apical loop (unpaired pos 58-61 CACG)",
        rationale="Unpaired apical-loop substitution expected not to disrupt surrounding stem base pairs.",
    ),
    # ryhB (b4451, - strand, 95 nt) — 3' terminator stem (69-75 / 81-87) & stem-loop II apical loop (37-42)
    RNAMutationSpec(
        locus_tag="b4451",
        variant_id="ryhB_stem_71C>G",
        mutation_category="stem_disruption",
        substitutions=((71, "C", "G"),),
        region_context="3' terminator stem 5' arm (paired 71C-85G)",
        rationale="Single substitution disrupting the 71C-85G pair in the terminator hairpin.",
    ),
    RNAMutationSpec(
        locus_tag="b4451",
        variant_id="ryhB_stem_85G>C",
        mutation_category="stem_disruption",
        substitutions=((85, "G", "C"),),
        region_context="3' terminator stem 3' arm (paired 71C-85G)",
        rationale="Partner substitution on the opposite terminator arm disrupting 71C-85G.",
    ),
    RNAMutationSpec(
        locus_tag="b4451",
        variant_id="ryhB_comp_71C>G_85G>C",
        mutation_category="compensatory_double",
        substitutions=((71, "C", "G"), (85, "G", "C")),
        region_context="3' terminator stem pair (71G-85C restoration)",
        rationale="Combined compensatory double substitution flipping 71C-85G to 71G-85C.",
    ),
    RNAMutationSpec(
        locus_tag="b4451",
        variant_id="ryhB_loop_39A>U",
        mutation_category="loop_substitution",
        substitutions=((39, "A", "U"),),
        region_context="Stem-loop II apical loop (unpaired pos 37-42 CGACAU)",
        rationale="Single unpaired-loop substitution testing tolerance outside paired helices.",
    ),
)


def validate_rna_sequence(rna_sequence: str) -> str:
    """Normalize and strictly validate a canonical RNA sequence (A/U/G/C)."""
    if not isinstance(rna_sequence, str):
        raise TypeError("rna_sequence must be a string.")
    cleaned = "".join(rna_sequence.split()).upper()
    if not cleaned:
        raise ValueError("RNA sequence must not be empty.")
    invalid = sorted(set(cleaned) - _CANONICAL_RNA)
    if invalid:
        raise ValueError(
            f"RNA sequence contains non-canonical RNA nucleotides: {', '.join(invalid)}"
        )
    return cleaned


def extract_verified_rna_map(
    genbank_path: Path | str,
    locus_tags: list[str] | tuple[str, ...],
    *,
    feature_type: str = "ncRNA",
) -> dict[str, ReferenceRNA]:
    """Extract 5'->3' transcribed sRNA sequences for requested loci from GenBank."""
    record = load_genome_record(genbank_path, file_format="genbank")
    wanted = set(locus_tags)
    extracted: dict[str, ReferenceRNA] = {}

    for feat in record.features:
        if feat.type != feature_type:
            continue
        lt = (feat.qualifiers.get("locus_tag") or [""])[0]
        if lt not in wanted:
            continue
        if "pseudo" in feat.qualifiers or "pseudogene" in feat.qualifiers:
            raise ValueError(f"Feature for '{lt}' is marked pseudogene.")

        dna_seq: Seq = feat.extract(record.seq).upper()
        rna_str = validate_rna_sequence(str(dna_seq.transcribe()))
        gc = (rna_str.count("G") + rna_str.count("C")) / len(rna_str)
        strand_val = feat.location.strand
        if strand_val not in (1, -1):
            raise ValueError(f"Invalid strand '{strand_val}' for RNA feature '{lt}'.")

        extracted[lt] = ReferenceRNA(
            locus_tag=lt,
            gene_symbol=(feat.qualifiers.get("gene") or [""])[0],
            product=(feat.qualifiers.get("product") or [""])[0],
            feature_type=feat.type,
            genomic_start_1based=int(feat.location.start) + 1,
            genomic_end_1based=int(feat.location.end),
            strand="+" if strand_val == 1 else "-",
            rna_sequence=rna_str,
            length_nt=len(rna_str),
            gc_content=round(gc, 6),
        )

    missing = [lt for lt in locus_tags if lt not in extracted]
    if missing:
        raise KeyError(
            f"Locus tags not found as valid '{feature_type}' features in GenBank: {missing}"
        )
    return {lt: extracted[lt] for lt in locus_tags}


def apply_rna_substitutions(ref_rna: ReferenceRNA, spec: RNAMutationSpec) -> str:
    """Apply validated substitutions to ReferenceRNA, preserving sequence length."""
    if spec.locus_tag != ref_rna.locus_tag:
        raise ValueError(
            f"RNAMutationSpec locus_tag '{spec.locus_tag}' != ReferenceRNA '{ref_rna.locus_tag}'."
        )
    if spec.mutation_category not in VALID_RNA_MUTATION_CATEGORIES:
        raise ValueError(f"Unsupported RNA mutation category: {spec.mutation_category}")
    if not spec.substitutions:
        raise ValueError("RNAMutationSpec must specify at least one substitution.")

    seq_chars = list(ref_rna.rna_sequence)
    seen_pos: set[int] = set()
    for pos1, expected_ref, alt_base in spec.substitutions:
        if pos1 < 1 or pos1 > ref_rna.length_nt:
            raise ValueError(
                f"RNA coordinate {pos1} out of bounds for {ref_rna.locus_tag} (1..{ref_rna.length_nt})."
            )
        if pos1 in seen_pos:
            raise ValueError(f"Duplicate mutation coordinate {pos1} in {spec.variant_id}.")
        seen_pos.add(pos1)

        ref_u = expected_ref.upper()
        alt_u = alt_base.upper()
        if ref_u not in _CANONICAL_RNA or alt_u not in _CANONICAL_RNA:
            raise ValueError(
                f"RNA substitution bases must be canonical A/U/G/C; got '{expected_ref}'->'{alt_base}'."
            )
        if alt_u == ref_u:
            raise ValueError(f"Substitution at RNA pos {pos1} is a no-op ({ref_u}->{alt_u}).")

        actual = seq_chars[pos1 - 1]
        if actual != ref_u:
            raise ValueError(
                f"Reference base mismatch at {ref_rna.locus_tag} r.{pos1}: "
                f"expected '{ref_u}', found '{actual}'."
            )
        seq_chars[pos1 - 1] = alt_u

    mutated = "".join(seq_chars)
    assert len(mutated) == ref_rna.length_nt
    return mutated


def _extract_base_pairs(RNA: Any, dot_bracket: str) -> tuple[tuple[int, int], ...]:
    pt = RNA.ptable(dot_bracket)
    return tuple((i, pt[i]) for i in range(1, len(pt)) if pt[i] > i)


def fold_rna_sequence(rna_sequence: str, *, temperature_c: float = 37.0) -> RNAFoldResult:
    """Predict RNA secondary structure and partition-function metrics using ViennaRNA."""
    RNA = _import_rna()
    cleaned = validate_rna_sequence(rna_sequence)

    md = RNA.md()
    md.temperature = float(temperature_c)
    fc = RNA.fold_compound(cleaned, md)
    mfe_struct, mfe_val = fc.mfe()
    fc.exp_params_rescale(mfe_val)
    ens_struct, ens_val = fc.pf()
    cent_struct, cent_dist = fc.centroid()
    ens_div = fc.mean_bp_distance()
    bpp = fc.bpp()

    n = len(cleaned)
    pairing_probs: list[float] = []
    for i in range(1, n + 1):
        p_sum = sum(bpp[j][i] for j in range(1, i)) + sum(bpp[i][j] for j in range(i + 1, n + 1))
        pairing_probs.append(round(min(1.0, max(0.0, float(p_sum))), 6))

    pairs = _extract_base_pairs(RNA, mfe_struct)
    return RNAFoldResult(
        rna_sequence=cleaned,
        length_nt=n,
        temperature_c=float(temperature_c),
        viennarna_version=str(getattr(RNA, "__version__", "unknown")),
        mfe_structure=mfe_struct,
        mfe_kcal_mol=round(float(mfe_val), 4),
        ensemble_structure=ens_struct,
        ensemble_free_energy_kcal_mol=round(float(ens_val), 4),
        centroid_structure=cent_struct,
        centroid_mean_distance=round(float(cent_dist), 4),
        ensemble_diversity=round(float(ens_div), 4),
        base_pairs=pairs,
        unpaired_positions=n - (2 * len(pairs)),
        positional_pairing_prob=tuple(pairing_probs),
    )


def format_mutation_notation(spec: RNAMutationSpec) -> str:
    """Return compact human-readable RNA substitution notation (e.g. 'r.53C>G; r.66G>C')."""
    return "; ".join(f"r.{p}{r.upper()}>{a.upper()}" for p, r, a in spec.substitutions)


def compare_rna_structures(
    ref_rna: ReferenceRNA,
    spec: RNAMutationSpec,
    *,
    ref_fold: RNAFoldResult | None = None,
    temperature_c: float = 37.0,
) -> RNAMutationComparison:
    """Fold mutated sRNA and quantify structural differences relative to ReferenceRNA."""
    RNA = _import_rna()
    if ref_fold is None:
        ref_fold = fold_rna_sequence(ref_rna.rna_sequence, temperature_c=temperature_c)

    mut_seq = apply_rna_substitutions(ref_rna, spec)
    mut_fold = fold_rna_sequence(mut_seq, temperature_c=temperature_c)

    bp_dist = int(RNA.bp_distance(ref_fold.mfe_structure, mut_fold.mfe_structure))
    t_ref = RNA.make_tree(RNA.expand_Full(ref_fold.mfe_structure))
    t_mut = RNA.make_tree(RNA.expand_Full(mut_fold.mfe_structure))
    tree_dist = round(float(RNA.tree_edit_distance(t_ref, t_mut)), 4)

    ref_set = set(ref_fold.base_pairs)
    mut_set = set(mut_fold.base_pairs)
    shared = len(ref_set & mut_set)
    lost = tuple(sorted(ref_set - mut_set))
    gained = tuple(sorted(mut_set - ref_set))
    mfe_diff = round(mut_fold.mfe_kcal_mol - ref_fold.mfe_kcal_mol, 4)

    if spec.mutation_category == "compensatory_double" and bp_dist == 0:
        effect = "compensatory_restoration"
        interp = (
            "Compensatory pair restores the exact WT MFE base-pairing topology "
            f"(bp_distance=0, delta_MFE={mfe_diff:+.2f} kcal/mol)."
        )
    elif bp_dist == 0 and abs(mfe_diff) < 1e-6:
        effect = "structure_preserved"
        interp = (
            "Predicted MFE base-pairing topology and free energy are unchanged "
            f"(bp_distance=0, delta_MFE={mfe_diff:+.2f} kcal/mol)."
        )
    elif bp_dist <= 3 and len(gained) == 0:
        effect = "local_stem_destabilization"
        interp = (
            f"Local loss of {len(lost)} base pair(s) without broader stem rearrangement "
            f"(bp_distance={bp_dist}, delta_MFE={mfe_diff:+.2f} kcal/mol)."
        )
    else:
        effect = "disruptive_rearrangement"
        interp = (
            f"Substantial MFE structural shift (lost {len(lost)} / gained {len(gained)} base pairs; "
            f"bp_distance={bp_dist}, tree_edit_distance={tree_dist:.1f}, "
            f"delta_MFE={mfe_diff:+.2f} kcal/mol)."
        )

    return RNAMutationComparison(
        locus_tag=ref_rna.locus_tag,
        gene_symbol=ref_rna.gene_symbol,
        strand=ref_rna.strand,
        variant_id=spec.variant_id,
        mutation_category=spec.mutation_category,
        mutation_notation=format_mutation_notation(spec),
        num_substitutions=len(spec.substitutions),
        region_context=spec.region_context,
        rationale=spec.rationale,
        length_nt=ref_rna.length_nt,
        ref_sequence=ref_rna.rna_sequence,
        mut_sequence=mut_seq,
        ref_mfe_structure=ref_fold.mfe_structure,
        mut_mfe_structure=mut_fold.mfe_structure,
        ref_mfe_kcal_mol=ref_fold.mfe_kcal_mol,
        mut_mfe_kcal_mol=mut_fold.mfe_kcal_mol,
        mfe_diff_kcal_mol=mfe_diff,
        ref_ensemble_kcal_mol=ref_fold.ensemble_free_energy_kcal_mol,
        mut_ensemble_kcal_mol=mut_fold.ensemble_free_energy_kcal_mol,
        ref_ensemble_diversity=ref_fold.ensemble_diversity,
        mut_ensemble_diversity=mut_fold.ensemble_diversity,
        bp_distance=bp_dist,
        tree_edit_distance=tree_dist,
        ref_num_pairs=len(ref_fold.base_pairs),
        mut_num_pairs=len(mut_fold.base_pairs),
        shared_pairs_count=shared,
        lost_pairs=lost,
        gained_pairs=gained,
        structural_effect=effect,
        interpretation=interp,
        ref_fold=ref_fold,
        mut_fold=mut_fold,
    )


def comparison_to_csv_row(comp: RNAMutationComparison) -> dict[str, Any]:
    """Flatten RNAMutationComparison into a tabular summary dictionary."""
    return {
        "locus_tag": comp.locus_tag,
        "gene_symbol": comp.gene_symbol,
        "strand": comp.strand,
        "variant_id": comp.variant_id,
        "mutation_category": comp.mutation_category,
        "mutation_notation": comp.mutation_notation,
        "region_context": comp.region_context,
        "length_nt": comp.length_nt,
        "ref_mfe_kcal_mol": comp.ref_mfe_kcal_mol,
        "mut_mfe_kcal_mol": comp.mut_mfe_kcal_mol,
        "mfe_diff_kcal_mol": comp.mfe_diff_kcal_mol,
        "ref_ensemble_kcal_mol": comp.ref_ensemble_kcal_mol,
        "mut_ensemble_kcal_mol": comp.mut_ensemble_kcal_mol,
        "ref_ensemble_diversity": comp.ref_ensemble_diversity,
        "mut_ensemble_diversity": comp.mut_ensemble_diversity,
        "bp_distance": comp.bp_distance,
        "tree_edit_distance": comp.tree_edit_distance,
        "ref_num_pairs": comp.ref_num_pairs,
        "mut_num_pairs": comp.mut_num_pairs,
        "shared_pairs_count": comp.shared_pairs_count,
        "lost_pairs": ";".join(f"{i}-{j}" for i, j in comp.lost_pairs),
        "gained_pairs": ";".join(f"{i}-{j}" for i, j in comp.gained_pairs),
        "structural_effect": comp.structural_effect,
        "ref_mfe_structure": comp.ref_mfe_structure,
        "mut_mfe_structure": comp.mut_mfe_structure,
        "interpretation": comp.interpretation,
    }
