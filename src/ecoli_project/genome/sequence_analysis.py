"""Sequence-level analysis for the E. coli K-12 MG1655 reference genome (Phase 1)."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
import hashlib
from itertools import product
from pathlib import Path
from typing import Any

_CANONICAL_BASES = ("A", "T", "G", "C")
_VALID_IUPAC_DNA = frozenset("ATGCNRYSWKMBDHV")


@dataclass(frozen=True)
class SequenceSummary:
    """Summary metrics for a single genome sequence record."""

    record_id: str
    length: int
    nucleotide_counts: dict[str, int]
    gc_content: float
    nucleotide_percentages: dict[str, float] | None = None
    ambiguous_count: int = 0
    ambiguous_percentage: float = 0.0
    ambiguous_breakdown: dict[str, int] | None = None
    description: str = ""


def _normalize_dna_sequence(sequence: str) -> str:
    """Validate and uppercase a DNA sequence string."""
    if not isinstance(sequence, str):
        raise TypeError("sequence must be a string.")

    cleaned = "".join(sequence.split()).upper()
    if not cleaned:
        raise ValueError("DNA sequence must not be empty.")

    invalid_chars = sorted(set(cleaned) - _VALID_IUPAC_DNA)
    if invalid_chars:
        raise ValueError(
            f"Sequence contains non-IUPAC DNA characters: {', '.join(invalid_chars)}"
        )
    return cleaned


def _compute_composition(cleaned_seq: str) -> dict[str, Any]:
    """Compute base counts, percentages, ambiguous base counts, and GC fraction."""
    counts = Counter(cleaned_seq)
    length = len(cleaned_seq)

    nucleotide_counts = {base: counts.get(base, 0) for base in _CANONICAL_BASES}
    nucleotide_percentages = {
        base: (nucleotide_counts[base] / length) * 100.0 for base in _CANONICAL_BASES
    }
    ambiguous_breakdown = {
        base: count for base, count in sorted(counts.items()) if base not in _CANONICAL_BASES
    }
    ambiguous_count = sum(ambiguous_breakdown.values())
    ambiguous_percentage = (ambiguous_count / length) * 100.0
    gc_content = (nucleotide_counts["G"] + nucleotide_counts["C"]) / length

    return {
        "length": length,
        "nucleotide_counts": nucleotide_counts,
        "nucleotide_percentages": nucleotide_percentages,
        "ambiguous_count": ambiguous_count,
        "ambiguous_percentage": ambiguous_percentage,
        "ambiguous_breakdown": ambiguous_breakdown,
        "gc_content": gc_content,
    }


def load_genome_record(file_path: Path | str, file_format: str = "fasta") -> Any:
    """Load and validate a single genome record from FASTA or GenBank format.

    Parameters
    ----------
    file_path:
        Path to the input sequence file.
    file_format:
        Biopython SeqIO format string (``"fasta"``, ``"genbank"``, or ``"gb"``).
    """
    from Bio import SeqIO
    from Bio.Seq import UndefinedSequenceError

    path = Path(file_path)
    if not path.is_file():
        raise FileNotFoundError(f"Genome file not found: {path}")

    if path.stat().st_size == 0:
        raise ValueError(f"Genome file is empty: {path}")

    fmt = file_format.lower()
    if fmt not in {"fasta", "genbank", "gb"}:
        raise ValueError(
            f"Unsupported genome file format '{file_format}'. Expected 'fasta' or 'genbank'."
        )
    seqio_fmt = "genbank" if fmt == "gb" else fmt

    records = list(SeqIO.parse(str(path), seqio_fmt))
    if not records:
        raise ValueError(f"No valid {seqio_fmt} records found in: {path}")
    if len(records) > 1:
        raise ValueError(
            f"Expected a single reference record in {path}, found {len(records)}."
        )

    record = records[0]
    try:
        seq_str = str(record.seq)
    except UndefinedSequenceError as exc:
        raise ValueError(
            f"Record '{record.id}' in {path} has no nucleotide sequence data."
        ) from exc

    if not seq_str:
        raise ValueError(f"Record '{record.id}' in {path} has an empty sequence.")

    return record


def file_sha256(file_path: Path | str) -> str:
    """Compute the hexadecimal SHA-256 digest of a file."""
    path = Path(file_path)
    if not path.is_file():
        raise FileNotFoundError(f"File not found: {path}")

    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(65536), b""):
            digest.update(chunk)
    return digest.hexdigest()


def validate_genome_pair(
    fasta_path: Path | str,
    genbank_path: Path | str,
    expected_accession: str = "NC_000913.3",
) -> dict[str, Any]:
    """Validate that FASTA and GenBank files are readable, match the accession, and share identical sequence."""
    fasta_rec = load_genome_record(fasta_path, file_format="fasta")
    gb_rec = load_genome_record(genbank_path, file_format="genbank")

    fasta_seq = _normalize_dna_sequence(str(fasta_rec.seq))
    gb_seq = _normalize_dna_sequence(str(gb_rec.seq))

    gb_accessions = set(gb_rec.annotations.get("accessions", []))
    seq_version = gb_rec.annotations.get("sequence_version")
    gb_versioned_name = f"{gb_rec.name}.{seq_version}" if seq_version else gb_rec.name
    base_accession = expected_accession.split(".")[0]

    fasta_matches_acc = (
        expected_accession in fasta_rec.id
        or fasta_rec.name == expected_accession
        or fasta_rec.id.startswith(base_accession)
    )
    gb_matches_acc = (
        gb_rec.id == expected_accession
        or gb_versioned_name == expected_accession
        or base_accession in gb_accessions
    )

    if not fasta_matches_acc:
        raise ValueError(
            f"FASTA accession mismatch: expected '{expected_accession}', found '{fasta_rec.id}'."
        )
    if not gb_matches_acc:
        raise ValueError(
            f"GenBank accession mismatch: expected '{expected_accession}', found '{gb_rec.id}'."
        )

    if len(fasta_seq) != len(gb_seq) or fasta_seq != gb_seq:
        raise ValueError(
            f"Sequence mismatch between FASTA ({len(fasta_seq)} bp) and GenBank ({len(gb_seq)} bp)."
        )

    if not gb_rec.features:
        raise ValueError(f"GenBank record '{gb_rec.id}' contains no annotated features.")

    return {
        "expected_accession": expected_accession,
        "fasta_id": fasta_rec.id,
        "fasta_description": fasta_rec.description,
        "genbank_id": gb_rec.id,
        "genbank_accessions": list(gb_rec.annotations.get("accessions", [])),
        "organism": gb_rec.annotations.get("organism", ""),
        "length_bp": len(fasta_seq),
        "sequences_identical": True,
        "sequence_sha256": hashlib.sha256(fasta_seq.encode("ascii")).hexdigest(),
        "fasta_file_sha256": file_sha256(fasta_path),
        "genbank_file_sha256": file_sha256(genbank_path),
        "feature_count": len(gb_rec.features),
    }


def compute_gc_content(sequence: str) -> float:
    """Compute fractional GC content in ``[0.0, 1.0]`` for a DNA sequence string."""
    cleaned = _normalize_dna_sequence(sequence)
    return _compute_composition(cleaned)["gc_content"]


def compute_gc_skew_windows(
    sequence: str,
    window_size: int = 10_000,
    step_size: int = 5_000,
) -> list[dict[str, Any]]:
    """Compute sliding-window GC skew ``(G - C) / (G + C)`` with genomic coordinates.

    For sequences shorter than ``window_size``, a single window spanning the full
    sequence is returned. Otherwise, fixed-width windows advance by ``step_size``.
    """
    if window_size <= 0 or step_size <= 0:
        raise ValueError("window_size and step_size must be positive integers.")

    cleaned = _normalize_dna_sequence(sequence)
    seq_len = len(cleaned)

    if seq_len < window_size:
        starts = [0]
        effective_window = seq_len
    else:
        starts = list(range(0, seq_len - window_size + 1, step_size))
        effective_window = window_size

    rows: list[dict[str, Any]] = []
    cumulative_skew = 0.0
    for idx, start in enumerate(starts):
        end = start + effective_window
        subseq = cleaned[start:end]
        g_count = subseq.count("G")
        c_count = subseq.count("C")
        gc_total = g_count + c_count
        skew = (g_count - c_count) / gc_total if gc_total > 0 else 0.0
        cumulative_skew += skew

        start_1based = start + 1
        end_1based = end
        midpoint_bp = (start_1based + end_1based) // 2

        rows.append(
            {
                "window_index": idx,
                "start_bp": start_1based,
                "end_bp": end_1based,
                "midpoint_bp": midpoint_bp,
                "g_count": g_count,
                "c_count": c_count,
                "gc_skew": skew,
                "cumulative_gc_skew": cumulative_skew,
            }
        )

    return rows


def compute_gc_skew(
    sequence: str,
    window_size: int = 10_000,
    step_size: int = 5_000,
) -> list[tuple[int, float]]:
    """Compute sliding-window GC skew ``(G - C) / (G + C)`` across a genome sequence."""
    rows = compute_gc_skew_windows(sequence, window_size=window_size, step_size=step_size)
    return [(int(row["midpoint_bp"]), float(row["gc_skew"])) for row in rows]


def compute_kmer_counts_and_frequencies(
    sequence: str,
    k: int = 3,
) -> list[dict[str, Any]]:
    """Compute counts and normalized frequencies of forward-strand A/T/G/C k-mers.

    Windows containing ambiguous IUPAC bases are excluded from k-mer counts.
    All ``4**k`` canonical A/C/G/T k-mers are returned in alphabetical order.
    """
    if k <= 0:
        raise ValueError("k must be a positive integer.")

    cleaned = _normalize_dna_sequence(sequence)
    if k > len(cleaned):
        raise ValueError(
            f"k ({k}) must not exceed sequence length ({len(cleaned)})."
        )

    valid_kmers = Counter(
        cleaned[i : i + k]
        for i in range(len(cleaned) - k + 1)
        if set(cleaned[i : i + k]).issubset(_CANONICAL_BASES)
    )
    total_valid = sum(valid_kmers.values())
    if total_valid == 0:
        raise ValueError("No unambiguous A/T/G/C k-mers found in sequence.")

    rows: list[dict[str, Any]] = []
    for kmer_tuple in product("ACGT", repeat=k):
        kmer = "".join(kmer_tuple)
        count = valid_kmers.get(kmer, 0)
        freq = count / total_valid
        rows.append(
            {
                "kmer": kmer,
                "count": count,
                "frequency": freq,
                "percentage": freq * 100.0,
            }
        )
    return rows


def compute_kmer_frequencies(sequence: str, k: int = 3) -> dict[str, float]:
    """Compute normalized frequencies of forward-strand A/T/G/C k-mers of length ``k``."""
    rows = compute_kmer_counts_and_frequencies(sequence, k=k)
    return {str(row["kmer"]): float(row["frequency"]) for row in rows}


def summarize_genome_sequence(
    file_path: Path | str,
    file_format: str = "fasta",
) -> SequenceSummary:
    """Compute summary statistics for a reference genome sequence file."""
    record = load_genome_record(file_path, file_format=file_format)
    cleaned = _normalize_dna_sequence(str(record.seq))
    comp = _compute_composition(cleaned)

    return SequenceSummary(
        record_id=record.id,
        description=record.description,
        length=comp["length"],
        nucleotide_counts=comp["nucleotide_counts"],
        nucleotide_percentages=comp["nucleotide_percentages"],
        ambiguous_count=comp["ambiguous_count"],
        ambiguous_percentage=comp["ambiguous_percentage"],
        ambiguous_breakdown=comp["ambiguous_breakdown"],
        gc_content=comp["gc_content"],
    )


def _format_strand(strand: int | None) -> str:
    """Convert Biopython strand integer to '+', '-', or '.'."""
    if strand == 1:
        return "+"
    if strand == -1:
        return "-"
    return "."


def _first_qualifier(qualifiers: dict[str, list[str]], key: str) -> str:
    """Return the first qualifier value as a string, or empty string if absent."""
    values = qualifiers.get(key)
    return str(values[0]) if values else ""


def extract_annotated_genes(genbank_path: Path | str) -> list[dict[str, Any]]:
    """Extract annotated gene and CDS metadata from a GenBank genome record.

    Combines ``gene`` features with matching ``CDS`` / RNA product features by
    ``locus_tag`` while preserving standalone ``CDS`` features that lack a
    corresponding ``gene`` feature.
    """
    record = load_genome_record(genbank_path, file_format="genbank")
    if not record.features:
        raise ValueError(f"No feature annotations found in GenBank file: {genbank_path}")

    product_features_by_locus: dict[str, list[Any]] = {}
    gene_features: list[Any] = []
    cds_features: list[Any] = []

    for feature in record.features:
        if feature.type == "gene":
            gene_features.append(feature)
        elif feature.type in {"CDS", "rRNA", "tRNA", "ncRNA", "tmRNA"}:
            if feature.type == "CDS":
                cds_features.append(feature)
            locus_tag = _first_qualifier(feature.qualifiers, "locus_tag")
            if locus_tag:
                product_features_by_locus.setdefault(locus_tag, []).append(feature)

    if not gene_features and not cds_features:
        raise ValueError(
            f"GenBank file '{genbank_path}' contains no 'gene' or 'CDS' annotations."
        )

    extracted: list[dict[str, Any]] = []
    seen_gene_loci: set[str] = set()

    def _build_entry(primary: Any, linked: list[Any] | None = None) -> dict[str, Any]:
        qualifiers = primary.qualifiers
        locus_tag = _first_qualifier(qualifiers, "locus_tag")
        old_locus_tag = _first_qualifier(qualifiers, "old_locus_tag")
        gene_symbol = _first_qualifier(qualifiers, "gene")
        is_pseudo = "pseudo" in qualifiers or "pseudogene" in qualifiers

        linked_list = linked or []
        feature_types = [primary.type]
        products: list[str] = []
        protein_ids: list[str] = []
        db_xrefs: list[str] = list(qualifiers.get("db_xref", []))

        if primary.type != "gene":
            p_prod = _first_qualifier(qualifiers, "product")
            if p_prod:
                products.append(p_prod)
            p_prot = _first_qualifier(qualifiers, "protein_id")
            if p_prot:
                protein_ids.append(p_prot)

        for lf in linked_list:
            if lf.type not in feature_types:
                feature_types.append(lf.type)
            lq = lf.qualifiers
            if not gene_symbol:
                gene_symbol = _first_qualifier(lq, "gene")
            if not old_locus_tag:
                old_locus_tag = _first_qualifier(lq, "old_locus_tag")
            if "pseudo" in lq or "pseudogene" in lq:
                is_pseudo = True
            prod = _first_qualifier(lq, "product")
            if prod and prod not in products:
                products.append(prod)
            prot = _first_qualifier(lq, "protein_id")
            if prot and prot not in protein_ids:
                protein_ids.append(prot)
            for xref in lq.get("db_xref", []):
                if xref not in db_xrefs:
                    db_xrefs.append(xref)

        start_1based = int(primary.location.start) + 1
        end_1based = int(primary.location.end)
        length_bp = len(primary.location)

        return {
            "locus_tag": locus_tag,
            "old_locus_tag": old_locus_tag,
            "gene_symbol": gene_symbol,
            "feature_types": ";".join(feature_types),
            "has_cds": "CDS" in feature_types,
            "start": start_1based,
            "end": end_1based,
            "length_bp": length_bp,
            "strand": _format_strand(primary.location.strand),
            "is_pseudo": is_pseudo,
            "product": "; ".join(products),
            "protein_id": "; ".join(protein_ids),
            "db_xref": "; ".join(db_xrefs),
        }

    for gene_feat in gene_features:
        locus_tag = _first_qualifier(gene_feat.qualifiers, "locus_tag")
        if locus_tag:
            seen_gene_loci.add(locus_tag)
        linked = product_features_by_locus.get(locus_tag, []) if locus_tag else []
        extracted.append(_build_entry(gene_feat, linked))

    # Preserve standalone CDS annotations if they have no parent gene feature
    for cds_feat in cds_features:
        locus_tag = _first_qualifier(cds_feat.qualifiers, "locus_tag")
        if locus_tag and locus_tag in seen_gene_loci:
            continue
        extracted.append(_build_entry(cds_feat))

    extracted.sort(key=lambda row: (row["start"], row["end"]))
    return extracted
