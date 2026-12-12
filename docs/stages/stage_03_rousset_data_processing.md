# Stage 3 — Experimental CRISPRi Data Acquisition and Processing

## Scientific Objective

Retrieve and process the published *E. coli* K-12 MG1655 genome-wide CRISPRi essentiality measurements from Rousset et al. (2021) for rich (`LB`) and minimal (`M9-glucose`) aerobic growth.

## Execution Commands

```bash
python3 scripts/download_rousset_data.py
python3 scripts/process_rousset_data.py
```

## Methods

- **Authoritative source:** Downloads Springer Nature supplementary workbook `41564_2020_839_MOESM4_ESM.xlsx` (`SHA-256: aead9541d1be07fbec9ffb91729895af5904cbd330de32d56a4a6c4b3b52abb3`) directly into `data/raw/`.
- **MG1655 isolation:** Extracts `MG1655_LB` and `MG1655_M9` median sgRNA fitness scores (`Table S4`, verified against `Table S3`), excluding non-MG1655 strains.
- **Filtering & thresholds:** Preserves continuous scores alongside duplicate occurrence flags (`b0470` `dnaX` duplicate flagged), feature types (`3,276` CDS, `147` RNA features, `1` control), and three documented score classes: `< -3.0` (`essential_strong_defect`), `-3.0` to `-1.0` (`intermediate_effect`), and `> -1.0` (`no_substantial_defect`).

## Primary Findings

- Out of `3,424` raw rows (`3,276` CDS rows), filtering out the duplicate `b0470` isoform and `3` `NaN` entries leaves **`3,272` usable non-duplicate CDS measurements** in both `LB` and `M9-glucose`.
- **Assay caveat:** Pooled CRISPRi measures transcriptional knockdown (dCas9 repression), not complete genetic deletion, and can reflect operon polarity on co-transcribed downstream genes.

## Key Artifacts

- **Processed datasets:** [rousset_mg1655_lb.csv](../../data/processed/rousset_mg1655_lb.csv), [rousset_mg1655_m9_glucose.csv](../../data/processed/rousset_mg1655_m9_glucose.csv)
- **Summary & note:** [rousset_mg1655_summary.csv](../../results/tables/rousset_mg1655_summary.csv), [stage_03_rousset_data_note.md](../../results/reports/stages/stage_03_rousset_data_note.md)
