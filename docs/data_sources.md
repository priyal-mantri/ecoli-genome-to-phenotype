# Data Sources and Provenance

This register documents the authoritative sources, version identifiers, retrieval timestamps, file sizes, and SHA-256 checksums for all primary datasets, metabolic reconstructions, and external annotation queries used across Stages 1–10.

> **Data Policy:** Primary raw files under `data/raw/` (~50 MB) and external API caches under `data/external/` remain excluded from Git tracking via `.gitignore` and must be acquired via the download scripts to re-run Stages 1–4 from scratch. Lightweight derived summary tables (`results/tables/*.csv`) alongside per-gene knockout and matched comparison datasets (`data/processed/knockout_sweep_1515_genes.csv`, `data/processed/comparison_lb.csv`, and `data/processed/comparison_m9_glucose.csv`) are committed so all reported findings, downstream GPR/polarity analyses, exploratory notebooks `04`–`05`, and summary visualizations can be inspected and reproduced directly from a fresh clone.

## 1. Reference Genome (Stage 1)

| Item | Identifier / Version | Official Source | Retrieval Date (UTC) | Local Path & Format | File Size | Status |
| --- | --- | --- | --- | --- | ---: | --- |
| *E. coli* K-12 MG1655 RefSeq genome | `NC_000913.3` (GenBank `U00096.3`) | NCBI RefSeq via Entrez E-utilities (`efetch`, `db="nuccore"`, `rettype="fasta"`) | `2026-12-02T15:26:53Z` | `data/raw/NC_000913.3.fasta` (FASTA) | 4,708,035 bytes | Retrieved & validated |
| *E. coli* K-12 MG1655 complete annotation | `NC_000913.3` (GenBank `U00096.3`) | NCBI RefSeq via Entrez E-utilities (`efetch`, `db="nuccore"`, `rettype="gbwithparts"`) | `2026-12-02T15:26:53Z` | `data/raw/NC_000913.3.gbff` (GenBank flat file) | 11,450,917 bytes | Retrieved & validated |

### Stage 1 Validation Details

- **Retrieval script:** `scripts/download_reference_genome.py`
- **Organism:** *Escherichia coli* str. K-12 substr. MG1655
- **Accession & consistency check:** FASTA and GenBank record IDs match `NC_000913.3`; parsed nucleotide sequences are byte-for-byte identical (`4,641,652` bp; `0` ambiguous bases; `9,285` GenBank features).
- **Sequence SHA-256:** `e999dceccb76562d40e49a10d9e6d4cf1c05d184f4f80b92bb32d4a2420c11d0`
- **FASTA File SHA-256:** `6b195feda4c66140f6762742eb8b30c2652f02b45878b174f5b00ef85ecc95d7`
- **GenBank File SHA-256:** `313752bfe10d4aaf04abdb541a1309bce9a6b66f059e75fe215898e736a5a8a5`

---

## 2. Genome-Scale Metabolic Model (Stage 2)

| Item | Identifier / Version | Official Source | Retrieval Date (UTC) | Local Path & Format | File Size | Status |
| --- | --- | --- | --- | --- | ---: | --- |
| *E. coli* K-12 MG1655 GEM (`iML1515` SBML) | `iML1515` (Monk et al., 2017, PMID `29020004`; BiGG updated `Oct 31, 2019`) | `https://bigg.ucsd.edu/static/models/iML1515.xml` (BiGG Models v2 API: `https://bigg.ucsd.edu/api/v2/models/iML1515`) | `2026-12-07T06:52:13Z` | `data/raw/iML1515.xml` (SBML Level 3 XML) | 11,412,293 bytes | Retrieved & verified |
| *E. coli* K-12 MG1655 GEM (`iML1515` companion JSON) | `iML1515.json` (read-only curated subsystem reference) | `https://bigg.ucsd.edu/static/models/iML1515.json` | `2026-12-07T06:52:13Z` | `data/raw/iML1515.json` (COBRA JSON) | 3,062,491 bytes | Retrieved & cross-checked |

### Stage 2 Verification Details

- **Retrieval script:** `scripts/download_metabolic_model.py`
- **Organism & Reference Genome Match:** BiGG API reports `Escherichia coli str. K-12 substr. MG1655`, `ncbi_accession:NC_000913.3` (`genome_name: NC_000913.3`).
- **Model Dimensions:** `1,516` genes (`1,515` biological ORFs + `s0001` spontaneous pseudo-gene), `2,712` reactions, `1,877` metabolites, `3` compartments (`c`, `e`, `p`).
- **`iML1515.xml` SHA-256:** `9c772d44ca43350e40dc7ee86c7aa148796856be1eea45e5406c6df8f7dcde28` (preserved unmodified).
- **`iML1515.json` SHA-256:** `b0f9199f048779bb08a14dfa6c09ec56d35b8750d2f99681980d0f098355fbf5` (2,712 reaction IDs match `iML1515.xml`; used read-only for pathway `subsystem` labels omitted from the SBML export).

---

## 3. Experimental CRISPRi Datasets (Stage 3)

| Item | Identifier / Version | Official Source | Retrieval Date (UTC) | Local Path & Format | File Size | Status |
| --- | --- | --- | --- | --- | ---: | --- |
| Rousset et al. (2021) Supplementary Tables 1–11 | DOI `10.1038/s41564-020-00839-y`, PMID `33462433` | `https://static-content.springer.com/esm/art%3A10.1038%2Fs41564-020-00839-y/MediaObjects/41564_2020_839_MOESM4_ESM.xlsx` | `2026-12-12T10:29:40Z` | `data/raw/41564_2020_839_MOESM4_ESM.xlsx` (Excel `.xlsx`) | 20,449,991 bytes | Retrieved & processed |

### Stage 3 Verification & Processing Notes

- **Retrieval & processing scripts:** `scripts/download_rousset_data.py`, `scripts/process_rousset_data.py`
- **`41564_2020_839_MOESM4_ESM.xlsx` SHA-256:** `aead9541d1be07fbec9ffb91729895af5904cbd330de32d56a4a6c4b3b52abb3` (preserved unmodified).
- **Target strain & conditions extracted:** *E. coli* K-12 MG1655 (`MG1655_LB` and `MG1655_M9` columns from `Table S4`; sgRNA `log2FC` completeness cross-checked in `Table S3`).
- **Intervention distinction:** CRISPRi transcriptional repression (knockdown), not complete gene deletion.
- **Processed outputs:** `data/processed/rousset_mg1655_lb.csv`, `data/processed/rousset_mg1655_m9_glucose.csv`, `results/tables/rousset_mg1655_summary.csv`, `results/reports/stages/stage_03_rousset_data_note.md`.

---

## 4. External Annotation, Homology, and Structure APIs (Stage 10)

For candidate screening and profiling of `yqgE` (`b2948`) and `ybeD` (`b0631`), external protein records were retrieved on **`2026-12-12T11:56:46Z`** via `scripts/investigate_unknown_genes.py`:

| Resource | Endpoint / Query Scope | Identifiers / Scope Retrieved | Local Snapshot / Outputs |
| --- | --- | --- | --- |
| **UniProtKB REST API** | `https://rest.uniprot.org/` | `P0A8W5` (`yqgE`), `P0A8J4` (`ybeD`), plus `489` reviewed Swiss-Prot entries across `IPR003774` & `IPR007454` | `results/tables/unknown_gene_evidence.csv`, `results/reports/gene_profiles/` |
| **InterPro API** | `https://www.ebi.ac.uk/interpro/` | `IPR003774`, `PF02622`, `IPR007454`, `IPR027471`, `PF04359`, `ANF00069` (`yqgD` artifact check) | `results/tables/unknown_gene_candidates.csv`, `results/tables/unknown_gene_evidence.csv` |
| **MMseqs2 (ColabFold API)** | UniRef100 sequence search | `5,099` hits for `P0A8W5`; `2,612` hits for `P0A8J4` | `results/tables/unknown_gene_evidence.csv`, `results/reports/gene_profiles/` |
| **AlphaFold DB** | Predicted structures (`v6`) | `AF-P0A8W5-F1` (pLDDT `90.38`), `AF-P0A8J4-F1` (pLDDT `86.06`) | `results/tables/unknown_gene_evidence.csv`, `results/reports/gene_profiles/` |
| **RCSB PDB** | Experimental structures | `1RWU` (direct *E. coli* `YbeD` NMR), `2AJ2`, `2HAF`, `2GZO`, `2MUI` (`UPF0301` orthologs) | `results/tables/unknown_gene_evidence.csv`, `results/reports/gene_profiles/` |
