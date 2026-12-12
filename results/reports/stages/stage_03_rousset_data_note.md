# Stage 3 Experimental Data Note — Rousset et al. (2021) MG1655 CRISPRi Screens

Generated (UTC): `2026-12-12T10:32:44Z`

## 1. Source & Provenance

- **Publication:** Rousset, F., Cabezas-Caballero, J., Piastra-Facon, F., *et al.* (2021). *The impact of genetic diversity on gene essentiality within the Escherichia coli species.* Nature Microbiology, DOI: `10.1038/s41564-020-00839-y`, PMID: `33462433`.
- **Official Supplementary File:** `https://static-content.springer.com/esm/art%3A10.1038%2Fs41564-020-00839-y/MediaObjects/41564_2020_839_MOESM4_ESM.xlsx`
- **Local Unmodified File:** `data/raw/41564_2020_839_MOESM4_ESM.xlsx` (20,449,991 bytes, SHA-256 `aead9541d1be07fbec9ffb91729895af5904cbd330de32d56a4a6c4b3b52abb3`)
- **Workbook Sheets (`11`):** `Table S1, Table S2, Table S3, Table S4, Table S5, Table S6, Table S7, Table S8, Table S9, Table S10, Table S11`

## 2. Sheet & Column Structure

- **`Table S3` (`Supplementary Table S3 | log2FC values of sgRNAs in each strain and condition`):** `12,190` sgRNA rows across `60` columns (`log2FC` per sgRNA). MG1655 columns: `MG1665 locus_tag, MG1655_GMM, MG1655_LB, MG1655_M9` (note: the original workbook header spells the locus column `MG1665 locus_tag`; valid MG1655 sgRNAs: `12,127` in LB, `12,127` in M9-glucose).
- **`Table S4` (`Supplementary Table 4 | Gene scores in each strain and condition`):** `3,424` rows across `58` columns (gene-level CRISPRi fitness scores). MG1655 score columns: `MG1655_LB`, `MG1655_M9` (M9-glucose), and `MG1655_GMM`, keyed by `locus_tag in MG1655` and `gene`.
- **`Table S1` K12-MG1655 Reference Summary:** Genome accession `GCF_000005845.2 / GCA_904425475`, published count of protein-coding (`CDS`) genes with gene score `< -3`: LB = `369`, M9-glucose = `430`.

## 3. Experimental Method Distinction & Score Interpretation

- **CRISPRi vs. Gene Deletion:** This dataset measures **CRISPRi transcriptional repression** (knockdown via dCas9 + sgRNA), **not** complete physical gene deletion. Knockdown efficiency, polarity across operons, and partial repression can produce scores that differ from complete knockout phenotypes.
- **Score Interpretation (continuous `gene_score` values preserved verbatim):**
  - `gene_score < -3`: **essential / strong fitness defect** (`essential_strong_defect`)
  - `-3 <= gene_score <= -1`: **intermediate effect** (`intermediate_effect`)
  - `gene_score > -1`: **no substantial fitness defect** (`no_substantial_defect`)

## 4. Processing Summary & Data Quality Findings

| Metric | LB Aerobic (`MG1655_LB`) | M9-Glucose Aerobic (`MG1655_M9`) |
| --- | ---: | ---: |
| Total `Table S4` rows | 3,424 | 3,424 |
| Non-targeting `control` rows (`has_usable_measurement = False`) | 1 | 1 |
| Biological rows (`CDS`, `ncRNA`, `tRNA`, `rRNA`) | 3,423 | 3,423 |
| Unique biological `locus_tag`s | 3,421 | 3,421 |
| Missing/`NaN` measurement rows | 3 | 3 |
| Usable biological rows | 3,420 | 3,420 |
| Unique usable biological loci (`duplicate_occurrence == 1`) | 3,418 | 3,418 |
| `essential_strong_defect` (`score < -3`, unique loci / all rows) | 459 / 460 | 518 / 519 |
| `intermediate_effect` (`-3 <= score <= -1`, unique loci / all rows) | 159 / 159 | 149 / 149 |
| `no_substantial_defect` (`score > -1`, unique loci / all rows) | 2,800 / 2,801 | 2,751 / 2,752 |
| `CDS` rows with `score < -3` (cross-check with `Table S1`) | 369 (unique: 368) | 430 (unique: 429) |

### Specific Data Anomalies Documented

1. **Duplicate `locus_tag`s (`b0470, b4616`):**
   - `b0470` (`dnaX`) appears twice (`DNA polymerase III subunit tau` and `DNA polymerase III subunit gamma`) with identical scores (`LB = -6.365632`, `M9 = -6.307418`).
   - `b4616` (`istR`) appears twice (`small RNA IstR-2` and `small regulatory RNA IstR-1`) with identical scores (`LB = -0.037697`, `M9 = 0.052985`).
   - Both occurrences are preserved in the processed CSVs and flagged with `is_duplicate_locus = True` and `duplicate_occurrence` (`1` or `2`). Note that `Table S1`'s published `CDS < -3` totals (`369` LB, `430` M9) count both `b0470` rows (`368` and `429` unique CDS loci).
2. **Genes without usable measurements (`b3560, b1210, b1212`):**
   - `b1210` (`hemA`), `b1212` (`prmC`), and `b3560` (`glyQ`) have `NaN` across all sgRNAs in `Table S3` and `NaN` gene scores in `Table S4` for both `MG1655_LB` and `MG1655_M9`. They are retained with `has_usable_measurement = False` and `score_category = missing_measurement`.
3. **Non-targeting control row (`control`):**
   - Row 349 (`gene = control`, `locus_tag = control`, `gene_type = control`) carries near-zero median control values (`LB = 2.78e-17`, `M9 = -1.39e-17`) and is flagged `is_control = True`, `has_usable_measurement = False`.

## 5. Generated Processed Files

- `data/processed/rousset_mg1655_lb.csv`
- `data/processed/rousset_mg1655_m9_glucose.csv`
- `results/tables/rousset_mg1655_summary.csv`
- `results/reports/stages/stage_03_rousset_data_note.md`
