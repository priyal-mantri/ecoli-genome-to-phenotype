"""CDS extraction, validation, and DNA-to-protein mutation experiments (Stage 6).

Dry-lab sequence-level analysis only: computes exact DNA, mRNA, and protein
changes from NC_000913.3 GenBank CDS annotations without predicting or claiming
in vivo organism viability or functional phenotypes.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from Bio.Data import CodonTable
from Bio.Seq import Seq

from ecoli_project.genome.sequence_analysis import load_genome_record

_CANONICAL_DNA = frozenset("ATGC")
VALID_MUTATION_CATEGORIES = (
    "silent",
    "missense",
    "nonsense",
    "frameshift_deletion",
)


@dataclass(frozen=True)
class ReferenceCDS:
    """Validated reference coding sequence and annotation from GenBank."""

    locus_tag: str
    gene_symbol: str
    product: str
    protein_id: str
    genomic_start_1based: int
    genomic_end_1based: int
    strand: str
    cds_dna: str
    mrna: str
    protein: str
    cds_length_bp: int
    protein_length_aa: int
    start_codon: str
    stop_codon: str
    transl_table: int
    matches_genbank_translation: bool


@dataclass(frozen=True)
class MutationSpec:
    """Specification of a single DNA-level mutation in 1-based CDS coordinates."""

    locus_tag: str
    mutation_category: str
    cds_position_1based: int
    ref_base: str
    alt_base: str = ""
    deletion_length: int = 0
    rationale: str = ""


@dataclass(frozen=True)
class MutationOutcome:
    """Validated DNA, mRNA, and protein consequences of a coding-sequence mutation."""

    locus_tag: str
    gene_symbol: str
    strand: str
    genomic_coords: str
    genomic_position_1based: int
    mutation_category: str
    hgvs_like_cdna: str
    cds_position_1based: int
    codon_index_1based: int
    position_in_codon_1based: int
    original_codon: str
    mutated_codon: str
    original_mrna_codon: str
    mutated_mrna_codon: str
    original_aa: str
    mutated_aa: str
    ref_cds_length_bp: int
    mut_cds_length_bp: int
    ref_protein_length_aa: int
    mut_protein_length_aa: int
    reading_frame_preserved: bool
    first_aa_diff_pos_1based: int | None
    first_aa_diff_detail: str
    premature_stop_introduced: bool
    premature_stop_pos_1based: int | None
    dna_window_ref: str
    dna_window_mut: str
    mrna_window_ref: str
    mrna_window_mut: str
    protein_window_ref: str
    protein_window_mut: str
    ref_dna: str
    mut_dna: str
    ref_mrna: str
    mut_mrna: str
    ref_protein: str
    mut_protein: str
    consequence_summary: str
    rationale: str


DEFAULT_STAGE6_MUTATIONS: tuple[MutationSpec, ...] = (
    # b0179 (lpxD, + strand, 1,026 bp / 341 aa)
    MutationSpec("b0179", "silent", 30, "G", "A", 0, "Wobble substitution at Ala10 (GCG->GCA)."),
    MutationSpec("b0179", "missense", 46, "G", "A", 0, "Charge-reversing substitution Glu16Lys (GAA->AAA)."),
    MutationSpec("b0179", "nonsense", 31, "C", "T", 0, "Premature termination at Gln11* (CAG->TAG)."),
    MutationSpec("b0179", "frameshift_deletion", 58, "G", "", 1, "Single-nucleotide deletion at codon 20 (Asp20, delG)."),
    # b3967 (murI, + strand, 858 bp / 285 aa)
    MutationSpec("b3967", "silent", 30, "A", "G", 0, "Wobble substitution at Thr10 (ACA->ACG)."),
    MutationSpec("b3967", "missense", 41, "C", "A", 0, "Polarity/charge change Ala14Glu (GCA->GAA)."),
    MutationSpec("b3967", "nonsense", 55, "G", "T", 0, "Premature termination at Glu19* (GAA->TAA)."),
    MutationSpec("b3967", "frameshift_deletion", 70, "G", "", 1, "Single-nucleotide deletion at codon 24 (Val24, delG)."),
    # b0523 (purE, - strand, 510 bp / 169 aa)
    MutationSpec("b0523", "silent", 33, "C", "T", 0, "Wobble substitution at Ala11 (GCC->GCT) on - strand CDS."),
    MutationSpec("b0523", "missense", 55, "G", "A", 0, "Acidic-to-polar substitution Asp19Asn (GAC->AAC) on - strand CDS."),
    MutationSpec("b0523", "nonsense", 70, "C", "T", 0, "Premature termination at Gln24* (CAG->TAG) on - strand CDS."),
    MutationSpec("b0523", "frameshift_deletion", 46, "T", "", 1, "Single-nucleotide deletion at codon 16 (Ser16, delT) on - strand CDS."),
)


def extract_verified_cds_map(
    genbank_path: Path | str,
    locus_tags: list[str] | tuple[str, ...],
) -> dict[str, ReferenceCDS]:
    """Extract and validate coding sequences for selected locus tags from GenBank."""
    record = load_genome_record(genbank_path, file_format="genbank")
    wanted = set(locus_tags)
    extracted: dict[str, ReferenceCDS] = {}

    for feat in record.features:
        if feat.type != "CDS":
            continue
        lt = (feat.qualifiers.get("locus_tag") or [""])[0]
        if lt not in wanted:
            continue
        if "pseudo" in feat.qualifiers or "pseudogene" in feat.qualifiers:
            raise ValueError(f"Feature for '{lt}' is annotated as a pseudogene, not a valid CDS.")
        if len(feat.location.parts) != 1:
            raise ValueError(
                f"Expected single-interval bacterial CDS for '{lt}', found {len(feat.location.parts)} parts."
            )

        cds_seq = feat.extract(record.seq).upper()
        cds_str = str(cds_seq)
        if len(cds_str) % 3 != 0 or len(cds_str) < 6:
            raise ValueError(f"CDS for '{lt}' has invalid length {len(cds_str)} bp.")

        invalid = set(cds_str) - _CANONICAL_DNA
        if invalid:
            raise ValueError(f"CDS for '{lt}' contains non-ACGT bases: {sorted(invalid)}")

        transl_table = int((feat.qualifiers.get("transl_table") or ["11"])[0])
        gb_trans = (feat.qualifiers.get("translation") or [""])[0]
        if not gb_trans:
            raise ValueError(f"GenBank CDS for '{lt}' is missing /translation qualifier.")

        calc_trans = str(cds_seq.translate(table=transl_table, cds=True))
        if calc_trans != gb_trans:
            raise ValueError(
                f"Computed translation for '{lt}' does not match GenBank /translation."
            )

        strand_val = feat.location.strand
        if strand_val not in (1, -1):
            raise ValueError(f"Unsupported strand value '{strand_val}' for '{lt}'.")

        extracted[lt] = ReferenceCDS(
            locus_tag=lt,
            gene_symbol=(feat.qualifiers.get("gene") or [""])[0],
            product=(feat.qualifiers.get("product") or [""])[0],
            protein_id=(feat.qualifiers.get("protein_id") or [""])[0],
            genomic_start_1based=int(feat.location.start) + 1,
            genomic_end_1based=int(feat.location.end),
            strand="+" if strand_val == 1 else "-",
            cds_dna=cds_str,
            mrna=str(cds_seq.transcribe()),
            protein=calc_trans,
            cds_length_bp=len(cds_str),
            protein_length_aa=len(calc_trans),
            start_codon=cds_str[:3],
            stop_codon=cds_str[-3:],
            transl_table=transl_table,
            matches_genbank_translation=True,
        )

    missing = [lt for lt in locus_tags if lt not in extracted]
    if missing:
        raise KeyError(f"Locus tags not found as valid CDS in GenBank: {missing}")
    return {lt: extracted[lt] for lt in locus_tags}


def _translate_coding_dna(dna_seq: str, transl_table: int) -> tuple[str, str]:
    """Translate coding DNA cleanly without partial-codon warnings.

    Returns ``(protein_to_stop, protein_full_frame_with_stops)``.
    """
    usable_len = (len(dna_seq) // 3) * 3
    trimmed = Seq(dna_seq[:usable_len])
    full_frame = str(trimmed.translate(table=transl_table, to_stop=False))
    to_stop = full_frame.split("*", 1)[0]
    return to_stop, full_frame


def _first_aa_difference(ref_prot: str, mut_prot: str) -> tuple[int | None, str]:
    """Return 1-based position and short description of the first AA difference."""
    min_len = min(len(ref_prot), len(mut_prot))
    for idx in range(min_len):
        if ref_prot[idx] != mut_prot[idx]:
            return idx + 1, f"{ref_prot[idx]}{idx + 1}{mut_prot[idx]}"
    if len(mut_prot) < len(ref_prot):
        pos = len(mut_prot) + 1
        return pos, f"{ref_prot[pos - 1]}{pos}* (truncated)"
    if len(mut_prot) > len(ref_prot):
        pos = len(ref_prot) + 1
        return pos, f"extension starting at aa {pos}"
    return None, "None (identical protein)"


def _window(seq: str, center_0based: int, radius: int) -> str:
    start = max(0, center_0based - radius)
    end = min(len(seq), center_0based + radius + 1)
    prefix = "..." if start > 0 else ""
    suffix = "..." if end < len(seq) else ""
    return f"{prefix}{seq[start:end]}{suffix}"


def _cds_pos_to_genomic_pos(ref: ReferenceCDS, cds_pos_1based: int) -> int:
    if ref.strand == "+":
        return ref.genomic_start_1based + cds_pos_1based - 1
    return ref.genomic_end_1based - cds_pos_1based + 1


def apply_and_verify_mutation(
    ref: ReferenceCDS,
    spec: MutationSpec,
    *,
    avoid_start_codon: bool = True,
) -> MutationOutcome:
    """Apply a single DNA mutation and strictly validate its mRNA and protein consequences."""
    if spec.locus_tag != ref.locus_tag:
        raise ValueError(
            f"MutationSpec locus_tag '{spec.locus_tag}' does not match ReferenceCDS '{ref.locus_tag}'."
        )
    if spec.mutation_category not in VALID_MUTATION_CATEGORIES:
        raise ValueError(f"Unsupported mutation category: {spec.mutation_category}")

    pos = spec.cds_position_1based
    if pos < 1 or pos > ref.cds_length_bp:
        raise ValueError(
            f"CDS position {pos} out of bounds for {ref.locus_tag} (1..{ref.cds_length_bp})."
        )
    if avoid_start_codon and pos <= 3:
        raise ValueError(
            f"CDS position {pos} modifies the start codon; main demonstrations avoid positions 1..3."
        )

    observed_ref = ref.cds_dna[pos - 1]
    if spec.ref_base.upper() != observed_ref:
        raise ValueError(
            f"Reference base mismatch at {ref.locus_tag} c.{pos}: expected '{spec.ref_base}', "
            f"found '{observed_ref}'."
        )

    idx0 = pos - 1
    codon_idx0 = idx0 // 3
    codon_index_1based = codon_idx0 + 1
    pos_in_codon_1based = (idx0 % 3) + 1
    c_start = codon_idx0 * 3
    orig_codon = ref.cds_dna[c_start : c_start + 3]

    if spec.mutation_category == "frameshift_deletion":
        dlen = spec.deletion_length
        if dlen < 1 or dlen % 3 == 0:
            raise ValueError(
                f"Frameshift deletion length must be positive and not divisible by 3; got {dlen}."
            )
        if idx0 + dlen > ref.cds_length_bp:
            raise ValueError("Deletion extends beyond CDS end.")
        if spec.alt_base:
            raise ValueError("Deletion MutationSpec should not specify alt_base.")

        deleted_seq = ref.cds_dna[idx0 : idx0 + dlen]
        mut_dna = ref.cds_dna[:idx0] + ref.cds_dna[idx0 + dlen :]
        mut_codon = mut_dna[c_start : min(c_start + 3, len(mut_dna))]
        if dlen == 1:
            hgvs_label = f"c.{pos}del{deleted_seq}"
        else:
            hgvs_label = f"c.{pos}_{pos + dlen - 1}del{deleted_seq}"
        reading_frame_preserved = False
    else:
        alt = spec.alt_base.upper()
        if spec.deletion_length != 0:
            raise ValueError("Point substitutions must have deletion_length == 0.")
        if alt not in _CANONICAL_DNA:
            raise ValueError(f"Invalid mutated nucleotide '{spec.alt_base}'; must be A/T/G/C.")
        if alt == observed_ref:
            raise ValueError(
                f"Substitution alt_base '{alt}' is identical to reference '{observed_ref}' at c.{pos}."
            )
        mut_dna = ref.cds_dna[:idx0] + alt + ref.cds_dna[idx0 + 1 :]
        mut_codon = mut_dna[c_start : c_start + 3]
        hgvs_label = f"c.{pos}{observed_ref}>{alt}"
        reading_frame_preserved = True

    table = CodonTable.unambiguous_dna_by_id[ref.transl_table]
    orig_aa = "*" if orig_codon in table.stop_codons else table.forward_table[orig_codon]
    if len(mut_codon) == 3:
        mut_aa = "*" if mut_codon in table.stop_codons else table.forward_table[mut_codon]
    else:
        mut_aa = "-"

    mut_mrna = str(Seq(mut_dna).transcribe())
    mut_protein_to_stop, mut_full_frame = _translate_coding_dna(mut_dna, ref.transl_table)

    premature_stop_pos = None
    if "*" in mut_full_frame:
        first_stop_idx0 = mut_full_frame.index("*")
        # Premature stop if earlier than the wild-type stop (position ref.protein_length_aa + 1)
        if first_stop_idx0 < ref.protein_length_aa:
            premature_stop_pos = first_stop_idx0 + 1
    premature_stop_introduced = premature_stop_pos is not None

    first_diff_pos, first_diff_detail = _first_aa_difference(ref.protein, mut_protein_to_stop)

    # Category-specific scientific validation
    cat = spec.mutation_category
    if cat == "silent":
        if orig_aa == "*" or mut_aa != orig_aa or mut_protein_to_stop != ref.protein:
            raise ValueError(
                f"Silent mutation validation failed for {ref.locus_tag} {hgvs_label}: "
                f"{orig_codon}({orig_aa}) -> {mut_codon}({mut_aa})."
            )
        consequence = (
            f"Synonymous codon change {orig_codon}->{mut_codon}; protein sequence remains "
            f"unchanged ({ref.protein_length_aa} aa) with preserved reading frame."
        )
    elif cat == "missense":
        if orig_aa == "*" or mut_aa == "*" or mut_aa == orig_aa:
            raise ValueError(
                f"Missense mutation validation failed for {ref.locus_tag} {hgvs_label}: "
                f"{orig_codon}({orig_aa}) -> {mut_codon}({mut_aa})."
            )
        consequence = (
            f"Single amino-acid substitution {orig_aa}{codon_index_1based}{mut_aa} "
            f"({orig_codon}->{mut_codon}); protein length preserved at {len(mut_protein_to_stop)} aa."
        )
    elif cat == "nonsense":
        if orig_aa == "*" or mut_aa != "*" or not premature_stop_introduced:
            raise ValueError(
                f"Nonsense mutation validation failed for {ref.locus_tag} {hgvs_label}: "
                f"{orig_codon}({orig_aa}) -> {mut_codon}({mut_aa})."
            )
        consequence = (
            f"Premature stop codon at aa position {premature_stop_pos} ({orig_aa}{codon_index_1based}* via "
            f"{orig_codon}->{mut_codon}); truncates predicted polypeptide from {ref.protein_length_aa} aa "
            f"to {len(mut_protein_to_stop)} aa."
        )
    else:  # frameshift_deletion
        if first_diff_pos is None or mut_protein_to_stop == ref.protein:
            raise ValueError(
                f"Frameshift mutation {ref.locus_tag} {hgvs_label} did not alter the translated sequence."
            )
        stop_note = (
            f"encounters an out-of-frame stop codon at aa {premature_stop_pos}"
            if premature_stop_introduced
            else "reaches end of sequence without an early stop"
        )
        consequence = (
            f"Reading frame disrupted starting at codon {codon_index_1based} (first AA change {first_diff_detail}); "
            f"{stop_note}, yielding a {len(mut_protein_to_stop)} aa predicted product "
            f"(vs. {ref.protein_length_aa} aa reference)."
        )

    aa_center = max(0, codon_index_1based - 1)
    return MutationOutcome(
        locus_tag=ref.locus_tag,
        gene_symbol=ref.gene_symbol,
        strand=ref.strand,
        genomic_coords=f"{ref.genomic_start_1based}..{ref.genomic_end_1based} ({ref.strand})",
        genomic_position_1based=_cds_pos_to_genomic_pos(ref, pos),
        mutation_category=cat,
        hgvs_like_cdna=hgvs_label,
        cds_position_1based=pos,
        codon_index_1based=codon_index_1based,
        position_in_codon_1based=pos_in_codon_1based,
        original_codon=orig_codon,
        mutated_codon=mut_codon,
        original_mrna_codon=orig_codon.replace("T", "U"),
        mutated_mrna_codon=mut_codon.replace("T", "U"),
        original_aa=orig_aa,
        mutated_aa=mut_aa,
        ref_cds_length_bp=ref.cds_length_bp,
        mut_cds_length_bp=len(mut_dna),
        ref_protein_length_aa=ref.protein_length_aa,
        mut_protein_length_aa=len(mut_protein_to_stop),
        reading_frame_preserved=reading_frame_preserved,
        first_aa_diff_pos_1based=first_diff_pos,
        first_aa_diff_detail=first_diff_detail,
        premature_stop_introduced=premature_stop_introduced,
        premature_stop_pos_1based=premature_stop_pos,
        dna_window_ref=_window(ref.cds_dna, idx0, 9),
        dna_window_mut=_window(mut_dna, idx0, 9),
        mrna_window_ref=_window(ref.mrna, idx0, 9),
        mrna_window_mut=_window(mut_mrna, idx0, 9),
        protein_window_ref=_window(ref.protein, aa_center, 6),
        protein_window_mut=_window(mut_protein_to_stop, min(aa_center, max(0, len(mut_protein_to_stop) - 1)), 6),
        ref_dna=ref.cds_dna,
        mut_dna=mut_dna,
        ref_mrna=ref.mrna,
        mut_mrna=mut_mrna,
        ref_protein=ref.protein,
        mut_protein=mut_protein_to_stop,
        consequence_summary=consequence,
        rationale=spec.rationale,
    )


def run_mutation_suite(
    cds_map: dict[str, ReferenceCDS],
    specs: list[MutationSpec] | tuple[MutationSpec, ...] = DEFAULT_STAGE6_MUTATIONS,
    *,
    avoid_start_codon: bool = True,
) -> list[MutationOutcome]:
    """Run all mutation experiments over validated ReferenceCDS objects."""
    outcomes: list[MutationOutcome] = []
    for spec in specs:
        if spec.locus_tag not in cds_map:
            raise KeyError(f"Mutation target '{spec.locus_tag}' missing from reference CDS map.")
        outcomes.append(
            apply_and_verify_mutation(
                cds_map[spec.locus_tag],
                spec,
                avoid_start_codon=avoid_start_codon,
            )
        )
    return outcomes


def outcome_to_summary_row(outcome: MutationOutcome) -> dict[str, Any]:
    """Convert MutationOutcome to a concise metadata/consequence CSV row."""
    return {
        "locus_tag": outcome.locus_tag,
        "gene_symbol": outcome.gene_symbol,
        "strand": outcome.strand,
        "genomic_coords": outcome.genomic_coords,
        "genomic_position_1based": outcome.genomic_position_1based,
        "mutation_category": outcome.mutation_category,
        "hgvs_like_cdna": outcome.hgvs_like_cdna,
        "cds_position_1based": outcome.cds_position_1based,
        "codon_index_1based": outcome.codon_index_1based,
        "position_in_codon_1based": outcome.position_in_codon_1based,
        "original_codon": outcome.original_codon,
        "mutated_codon": outcome.mutated_codon,
        "original_mrna_codon": outcome.original_mrna_codon,
        "mutated_mrna_codon": outcome.mutated_mrna_codon,
        "original_aa": outcome.original_aa,
        "mutated_aa": outcome.mutated_aa,
        "ref_cds_length_bp": outcome.ref_cds_length_bp,
        "mut_cds_length_bp": outcome.mut_cds_length_bp,
        "ref_protein_length_aa": outcome.ref_protein_length_aa,
        "mut_protein_length_aa": outcome.mut_protein_length_aa,
        "reading_frame_preserved": outcome.reading_frame_preserved,
        "first_aa_diff_pos_1based": outcome.first_aa_diff_pos_1based if outcome.first_aa_diff_pos_1based is not None else "",
        "first_aa_diff_detail": outcome.first_aa_diff_detail,
        "premature_stop_introduced": outcome.premature_stop_introduced,
        "premature_stop_pos_1based": outcome.premature_stop_pos_1based if outcome.premature_stop_pos_1based is not None else "",
        "consequence_summary": outcome.consequence_summary,
        "rationale": outcome.rationale,
    }


def outcome_to_sequence_comparison_row(outcome: MutationOutcome) -> dict[str, Any]:
    """Convert MutationOutcome to focused DNA, mRNA, and protein comparison CSV row."""
    return {
        "locus_tag": outcome.locus_tag,
        "gene_symbol": outcome.gene_symbol,
        "strand": outcome.strand,
        "mutation_category": outcome.mutation_category,
        "hgvs_like_cdna": outcome.hgvs_like_cdna,
        "dna_window_ref": outcome.dna_window_ref,
        "dna_window_mut": outcome.dna_window_mut,
        "mrna_window_ref": outcome.mrna_window_ref,
        "mrna_window_mut": outcome.mrna_window_mut,
        "protein_window_ref": outcome.protein_window_ref,
        "protein_window_mut": outcome.protein_window_mut,
        "ref_cds_length_bp": outcome.ref_cds_length_bp,
        "mut_cds_length_bp": outcome.mut_cds_length_bp,
        "ref_protein_length_aa": outcome.ref_protein_length_aa,
        "mut_protein_length_aa": outcome.mut_protein_length_aa,
        "first_aa_diff_detail": outcome.first_aa_diff_detail,
    }
