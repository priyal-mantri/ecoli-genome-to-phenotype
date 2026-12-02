# Data Sources and Provenance

This file tracks the exact source, version, identifier, retrieval date, and storage location of every external dataset and model used in this project.

> **Data Policy:** Raw genome files, metabolic model files, and external experimental datasets are stored locally in `data/raw/` and `data/external/` and are excluded from Git tracking via `.gitignore`. Do not invent download URLs or dataset availability; record only verified sources once retrieved.

## 1. Reference Genome (Phase 1)

| Item | Identifier / Version | Official Source | Retrieval Date (UTC) | Local Path & Format | File Size | Status |
| --- | --- | --- | --- | --- | ---: | --- |
| *E. coli* K-12 MG1655 RefSeq genome | `NC_000913.3` (GenBank `U00096.3`) | NCBI RefSeq via Entrez E-utilities (`efetch`, `db="nuccore"`, `rettype="fasta"`) | `2026-12-02T15:26:53Z` | `data/raw/NC_000913.3.fasta` (FASTA) | 4,708,035 bytes | Retrieved & validated |
| *E. coli* K-12 MG1655 complete annotation | `NC_000913.3` (GenBank `U00096.3`) | NCBI RefSeq via Entrez E-utilities (`efetch`, `db="nuccore"`, `rettype="gbwithparts"`) | `2026-12-02T15:26:53Z` | `data/raw/NC_000913.3.gbff` (GenBank flat file) | 11,450,917 bytes | Retrieved & validated |

### Phase 1 Validation Details

- **Reproducible retrieval script:** `scripts/download_reference_genome.py`
- **Organism:** *Escherichia coli* str. K-12 substr. MG1655
- **Accession check:** Verified FASTA record ID (`NC_000913.3`) and GenBank record ID (`NC_000913.3`) match `NC_000913.3`.
- **Sequence consistency:** FASTA and GenBank nucleotide sequences are byte-for-byte identical (`4,641,652` bp; `0` ambiguous bases; `9,285` GenBank features).
- **Sequence SHA-256:** `e999dceccb76562d40e49a10d9e6d4cf1c05d184f4f80b92bb32d4a2420c11d0`
- **FASTA File SHA-256:** `6b195feda4c66140f6762742eb8b30c2652f02b45878b174f5b00ef85ecc95d7`
- **GenBank File SHA-256:** `313752bfe10d4aaf04abdb541a1309bce9a6b66f059e75fe215898e736a5a8a5`

## 2. Genome-Scale Metabolic Model (Phase 2)

| Item | Identifier / Version | Source | Retrieval Date | Local Path | Status |
| --- | --- | --- | --- | --- | --- |
| *E. coli* K-12 MG1655 GEM (`iML1515`) | `iML1515` (exact file format & version to be recorded) | BiGG Models / Monk et al. (2017) supplementary or verified repository | *Pending Phase 2* | `data/raw/` | Not yet retrieved |

## 3. Experimental Knockout Datasets (Phase 4)

Candidate public *E. coli* single-gene knockout growth/fitness datasets will be audited in Phase 4 for:
- Exact strain background (e.g., MG1655 vs. BW25113)
- Exact growth media and environmental conditions
- Gene identifier schema (`b`-number, gene symbol, EcoGene/ECK ID)
- Phenotype measurement and essentiality/fitness thresholds

| Dataset | Strain | Conditions | Reference | Retrieval Date | Local Path | Status |
| --- | --- | --- | --- | --- | --- | --- |
| *To be selected and verified in Phase 4* | — | — | — | — | `data/external/` | Pending selection |
