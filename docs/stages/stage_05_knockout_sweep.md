# Stage 5 — Genome-Scale Single-Gene Knockout Sweep

## Scientific Objective

Simulate independent single-gene knockouts across all `1,515` biological genes in `iML1515` (excluding `s0001`) under `LB_aerobic` and `M9_glucose_aerobic` using COBRApy FBA while preserving GPR Boolean rules.

## Execution Command

```bash
python3 scripts/run_knockout_sweep.py
```

## Methods

- **Knockout protocol:** Executes `cobra.flux_analysis.single_gene_deletion` within isolated model contexts so deletions never accumulate across runs, followed by a post-sweep verification confirming wild-type growth returns unchanged.
- **Phenotype classification:** Evaluates continuous relative growth ratio `r = v_KO / v_WT`:
  - `essential_no_growth`: `r < 1e-6`
  - `strong_growth_impairment`: `1e-6 <= r < 0.5`
  - `moderate_growth_impairment`: `0.5 <= r < 0.95`
  - `no_substantial_effect`: `r >= 0.95`

## Primary Findings

- **`LB_aerobic` (`1,515` genes):** `103` `essential_no_growth`, `8` `strong_growth_impairment`, `25` `moderate_growth_impairment`, `1,379` `no_substantial_effect`.
- **`M9_glucose_aerobic` (`1,515` genes):** `195` `essential_no_growth`, `8` `strong_growth_impairment`, `20` `moderate_growth_impairment`, `1,292` `no_substantial_effect`.
- **Condition shift:** `92` additional genes become model-essential in minimal glucose medium relative to rich LB medium.

## Key Artifacts

- **Processed tables:** [knockout_lb_aerobic.csv](../../data/processed/knockout_lb_aerobic.csv), [knockout_m9_glucose_aerobic.csv](../../data/processed/knockout_m9_glucose_aerobic.csv), [knockout_sweep_1515_genes.csv](../../data/processed/knockout_sweep_1515_genes.csv)
- **Summary table & overview plot:** [knockout_phenotype_summary.csv](../../results/tables/knockout_phenotype_summary.csv), [knockout_sweep_summary.png](../../results/figures/overview/knockout_sweep_summary.png)
- **Report:** [stage_05_knockout_sweep_report.md](../../results/reports/stages/stage_05_knockout_sweep_report.md)
