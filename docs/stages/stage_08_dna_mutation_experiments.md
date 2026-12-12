# Stage 8 — DNA-to-Protein Mutation Experiments

## Scientific Objective

Quantify *in silico* DNA, mRNA, and translated polypeptide consequences across four canonical mutation classes in three validated Stage 7 genes (`lpxD`, `murI`, `purE`).

## Execution Command

```bash
python3 scripts/run_mutation_experiments.py
```

## Methods

- Extracts 5'->3' reference CDS directly from `data/raw/NC_000913.3.gbff` (reverse-complementing `-` strand `purE` prior to variant placement) and validates exact GenBank `/translation` identity (`transl_table=11`).
- Generates four variants per gene (`12` total): `silent`, `missense`, `nonsense`, and 1-bp `frameshift_deletion`, recording 1-based cDNA and genomic coordinates, codon transitions, and truncated polypeptide lengths.

## Primary Findings

- **`lpxD` (`b0179`, `iML1515` core essential, ref `341` aa):** `c.30G>A` (`A10A`, `341` aa), `c.46G>A` (`E16K`, `341` aa), `c.31C>T` (`Q11*`, `10` aa), `c.58delG` (`D20M` frameshift, early stop at `51`, `50` aa).
- **`murI` (`b3967`, `iML1515` core essential, ref `285` aa):** `c.30A>G` (`T10T`, `285` aa), `c.41C>A` (`A14E`, `285` aa), `c.55G>T` (`E19*`, `18` aa), `c.70delG` (`V24C` frameshift, early stop at `124`, `123` aa).
- **`purE` (`b0523`, `iML1515` M9-specific essential, ref `169` aa):** `c.33C>T` (`A11A`, `169` aa), `c.55G>A` (`D19N`, `169` aa), `c.70C>T` (`Q24*`, `23` aa), `c.46delT` (`S16P` frameshift, early stop at `33`, `32` aa).
- **Relation to metabolic knockout model:** While single-gene FBA deletions assume total loss of catalytic activity (`0` flux), these early nonsense (`10`–`23` aa) and frameshift (`32`–`123` aa) truncations illustrate at coding-sequence resolution how severe loss-of-function alleles eliminate >56%–97% of the native polypeptide whereas synonymous wobble variants leave the encoded enzyme unaltered. Sequence predictions alone do not constitute experimental validation of *in vivo* fitness.

## Key Artifacts

- **Tables & figure:** [mutation_summary.csv](../../results/tables/mutation_summary.csv), [mutation_sequence_comparison.csv](../../results/tables/mutation_sequence_comparison.csv), [dna_rna_mutation_summary.png](../../results/figures/mutations/dna_rna_mutation_summary.png)
- **Sequences & report:** `results/sequences/b*_{dna,mrna,protein}.fasta`, [stage_08_dna_mutation_report.md](../../results/reports/stages/stage_08_dna_mutation_report.md)
