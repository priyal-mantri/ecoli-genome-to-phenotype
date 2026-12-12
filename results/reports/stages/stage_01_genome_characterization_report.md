# Stage 1 Genome Sequence Analysis Report — *E. coli* K-12 MG1655

Generated (UTC): `2026-12-02T17:14:39Z`

## 1. Objective

Characterize the complete reference genome sequence and gene-level annotations of *Escherichia coli* str. K-12 substr. MG1655 (`NC_000913.3`) as the genomic foundation for metabolic model mapping in Stage 2.

## 2. Input Data & Validation

- **Organism:** Escherichia coli str. K-12 substr. MG1655
- **RefSeq Accession:** `NC_000913.3` (FASTA ID: `NC_000913.3`, GenBank ID: `NC_000913.3`)
- **GenBank Accessions:** `NC_000913`
- **Sequence Consistency Check:** FASTA and GenBank sequences are identical (`4,641,652` bp; `sequences_identical = True`)
- **Sequence SHA-256:** `e999dceccb76562d40e49a10d9e6d4cf1c05d184f4f80b92bb32d4a2420c11d0`
- **FASTA File SHA-256:** `6b195feda4c66140f6762742eb8b30c2652f02b45878b174f5b00ef85ecc95d7`
- **GenBank File SHA-256:** `313752bfe10d4aaf04abdb541a1309bce9a6b66f059e75fe215898e736a5a8a5`

## 3. Methods & Parameters

- **Parsing:** Both FASTA and GenBank flat-file records were parsed with Biopython (`Bio.SeqIO`).
- **Base Composition & GC Content:** Counted `A`, `T`, `G`, `C`, and any ambiguous IUPAC DNA bases across the full chromosome; GC content was computed as `(G + C) / genome_length`.
- **Sliding-Window GC Skew:** Computed `(G - C) / (G + C)` using fixed-width `window_size = 10,000` bp and `step_size = 5,000` bp (`927` full windows spanning `1`–`4,640,000` bp; the trailing `1,652` bp shorter than one full window are omitted by fixed-width stepping), along with cumulative GC skew. A 10 kb window with 5 kb step (~0.22% of the 4.64 Mb chromosome) smooths local gene-level compositional noise while preserving chromosome-scale replication asymmetry.
- **k-mer Frequencies:** Computed overlapping forward-strand trinucleotide (`k = 3`) frequencies across all `64` standard `A/C/G/T` words (excluding any window containing ambiguous bases).
- **Gene/CDS Extraction:** Extracted one record per unique genomic locus (`locus_tag`) by combining each `gene` feature with matching child `CDS` and RNA product features (preserving multiple CDS/RNA annotations per locus as `;`-separated values, and retaining any standalone `CDS` records lacking a parent `gene` feature).

## 4. Computed Genome Sequence Results

| Metric | Count | Percentage / Value |
| --- | ---: | ---: |
| Total genome length (bp) | 4,641,652 | 100.0000% |
| Adenine (`A`) | 1,142,742 | 24.6193% |
| Thymine (`T`) | 1,141,382 | 24.5900% |
| Guanine (`G`) | 1,177,437 | 25.3668% |
| Cytosine (`C`) | 1,180,091 | 25.4239% |
| Ambiguous bases | 0 | 0.0000% |
| **GC content** | 2,357,528 | **50.7907%** (fraction `0.507907`) |

### Sliding-Window GC Skew Summary

- **Number of windows:** 927 (`window_size = 10,000` bp, `step_size = 5,000` bp)
- **Cumulative GC skew minimum:** `-5.5965` at midpoint `3,925,000` bp (window `3,920,001`–`3,930,000` bp)
- **Cumulative GC skew maximum:** `9.9591` at midpoint `1,550,000` bp (window `1,545,001`–`1,555,000` bp)

In circular bacterial chromosomes, cumulative GC skew extrema typically correspond to the replication origin (`oriC`) and terminus (`ter`) regions due to strand-biased mutational and replicative asymmetry; for *E. coli* K-12 MG1655, `oriC` is located near ~3.92 Mb and `ter` near ~1.59 Mb.

### Trinucleotide (`k = 3`) Frequency Highlights

**Most frequent `3`-mers:**

| k-mer | Count | Frequency | Percentage |
| --- | ---: | ---: | ---: |
| `CGC` | 115,734 | 0.024934 | 2.493% |
| `GCG` | 114,670 | 0.024705 | 2.470% |
| `TTT` | 109,862 | 0.023669 | 2.367% |
| `AAA` | 108,964 | 0.023475 | 2.348% |
| `CAG` | 104,850 | 0.022589 | 2.259% |

**Least frequent `3`-mers:**

| k-mer | Count | Frequency | Percentage |
| --- | ---: | ---: | ---: |
| `GGG` | 47,515 | 0.010237 | 1.024% |
| `CTC` | 42,746 | 0.009209 | 0.921% |
| `GAG` | 42,503 | 0.009157 | 0.916% |
| `TAG` | 27,254 | 0.005872 | 0.587% |
| `CTA` | 26,770 | 0.005767 | 0.577% |

## 5. Annotated Gene & CDS Metadata Summary

- **Total extracted unique gene loci (`locus_tag`s):** 4,651
- **Loci linked to a `CDS` feature (`has_cds = True`):** 4,308 (note: individual loci with multiple annotated CDS isoforms are merged into one locus row)
- **Loci flagged as `pseudo`/`pseudogene`:** 145 (`18` with a linked `CDS` feature and `127` without a `CDS` feature)
- **Loci with a gene symbol (`gene` qualifier):** 4,651
- **Loci with a product description:** 4,523
- **Strand distribution:** `+` strand = 2,299; `-` strand = 2,352

## 6. Output Files Generated

- `data/processed/mg1655_genes.csv`
- `results/tables/sequence_summary.csv`
- `results/tables/gc_skew.csv`
- `results/tables/kmer_frequencies.csv`
- `results/figures/overview/gc_skew.png`
- `results/figures/overview/kmer_distribution.png`
- `results/reports/stages/stage_01_genome_characterization_report.md`

## 7. Assumptions & Limitations

- All annotations reflect the NCBI RefSeq `NC_000913.3` flat-file release; newly proposed ORFs or post-release re-annotations are not reflected unless updated from RefSeq.
- Sequence composition, GC skew, and *k*-mer profiles describe genomic organization rather than gene expression levels, enzyme activity, or metabolic flux.
- Functional metabolic roles and gene–protein–reaction (GPR) mappings are analyzed in Stage 2 (`iML1515`).
