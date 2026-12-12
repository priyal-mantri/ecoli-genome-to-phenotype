# Stage 7 — Evidence-Based Spotlight Panel Selection

## Scientific Objective

Select a curated eight-gene panel from the `1,298` benchmarked loci representing core essentials, condition-specific minimal-medium essentials, model–experiment disagreements, and `OR`-rule non-essential pairs.

## Execution Command

```bash
python3 scripts/select_spotlight_panel.py
```

## Methods

Screens matched genes into five defined selection pools ranked by CRISPRi scores, condition contrast, GPR topology (`iML1515`), pathway clarity, and verified `NC_000913.3` CDS boundaries:
- **A. Core essential (`n = 74`):** `lpxD` (`b0179`), `murI` (`b3967`).
- **B. M9-specific essential (`n = 57`):** `ilvD` (`b3771`), `purE` (`b0523`).
- **C1. Model dispensable / experimental defect (`n = 31`):** `fbaA` (`b2925`, unweighted `fbaA or fbaB` GPR rule).
- **C2. Model essential / experimental neutral (`n = 7`):** `luxS` (`b2687`, un-sunk `rhcys_c` steady-state constraint).
- **D. Non-essential `OR`-rule candidate (`n = 298`):** `pfkB` (`b1723`), `talB` (`b0008`).

## DNA Mutagenesis Selection

`lpxD` (`b0179`, `+` strand, `1,026` bp), `murI` (`b3967`, `+` strand, `858` bp), and `purE` (`b0523`, `-` strand, `510` bp) carry verified `transl_table=11` CDS entries and advance to Stage 8.

## Key Artifacts

- **Tables:** [spotlight_candidate_shortlist.csv](../../results/tables/spotlight_candidate_shortlist.csv), [spotlight_panel.csv](../../results/tables/spotlight_panel.csv)
- **Report:** [stage_07_spotlight_panel_report.md](../../results/reports/stages/stage_07_spotlight_panel_report.md)
