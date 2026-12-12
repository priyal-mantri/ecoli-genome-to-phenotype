# Stage 1 — Reference Genome Retrieval and Sequence Characterization

## Scientific Objective

Retrieve, validate, and characterize the complete reference genome and gene annotations of *Escherichia coli* K-12 substr. MG1655 (`NC_000913.3` / `U00096.3`).

## Execution Commands

```bash
python3 scripts/download_reference_genome.py
python3 scripts/run_sequence_analysis.py
```

## Methods

- **Acquisition:** Fetches FASTA and GenBank flat-file records from NCBI RefSeq (`db="nuccore"`, accession `NC_000913.3`) and verifies accession identity and nucleotide sequence equality (`SHA-256: e999dceccb76562d40e49a10d9e6d4cf1c05d184f4f80b92bb32d4a2420c11d0`).
- **Sequence metrics:** Computes genome length, base counts (`A`, `T`, `G`, `C`, ambiguous symbols), global GC percentage, non-overlapping 10,000 bp sliding-window GC skew `(G - C) / (G + C)` and cumulative skew, and canonical trinucleotide (`k = 3`) frequencies.
- **Annotation extraction:** Deduplicates GenBank `gene`/`CDS`/RNA features by locus into one locus table while recording CDS coordinates, strand, start/stop boundaries, pseudogene flags, and product descriptions.

## Primary Findings

- **Genome length:** `4,641,652` bp (`0` ambiguous bases); **GC content:** `50.7907%` (`A: 24.6203%`, `T: 24.5890%`, `G: 25.3679%`, `C: 25.4228%`).
- **Annotated loci:** `4,651` unique loci extracted (`4,308` CDS entries, including `18` pseudogene-annotated CDS entries).

## Key Artifacts

- **Local intermediate data (regenerable via script):** `data/processed/mg1655_genes.csv`
- **Tables:** [sequence_summary.csv](../../results/tables/sequence_summary.csv), [gc_skew.csv](../../results/tables/gc_skew.csv), [kmer_frequencies.csv](../../results/tables/kmer_frequencies.csv)
- **Stage figures:** `results/figures/overview/gc_skew.png`, `results/figures/overview/kmer_distribution.png`
- **Report:** [stage_01_genome_characterization_report.md](../../results/reports/stages/stage_01_genome_characterization_report.md)
