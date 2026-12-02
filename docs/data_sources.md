# Data Sources and Provenance

This file tracks the exact source, version, identifier, retrieval date, and storage location of every external dataset and model used in this project.

> **Data Policy:** Raw genome files, metabolic model files, and external experimental datasets are stored locally in `data/raw/` and `data/external/` and are excluded from Git tracking via `.gitignore`. Do not invent download URLs or dataset availability; record only verified sources once retrieved.

## 1. Reference Genome (Phase 1)

| Item | Identifier / Version | Source | Retrieval Date | Local Path | Status |
| --- | --- | --- | --- | --- | --- |
| *E. coli* K-12 MG1655 RefSeq genome (FASTA) | `NC_000913.3` | NCBI RefSeq / Entrez (to be verified upon retrieval) | *Pending Phase 1* | `data/raw/` | Not yet retrieved |
| *E. coli* K-12 MG1655 GenBank record (GBFF/GB) | `U00096.3` / `NC_000913.3` | NCBI GenBank / RefSeq (to be verified upon retrieval) | *Pending Phase 1* | `data/raw/` | Not yet retrieved |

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
