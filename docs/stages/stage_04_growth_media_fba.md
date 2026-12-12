# Stage 4 — Growth Media Configuration and Baseline FBA

## Scientific Objective

Define reproducible *in silico* aerobic `M9_glucose_aerobic` and `LB_aerobic` media configurations on an unmodified copy of `iML1515` and establish wild-type Flux Balance Analysis (FBA) baseline growth rates.

## Execution Command

```bash
python3 scripts/configure_growth_media.py
```

## Methods

- **Minimal medium (`M9_glucose_aerobic`):** Supplies inorganic salts, trace metals, `EX_o2_e` (`1000.0`), and `EX_glc__D_e` (`10.0 mmol/gDW/h`), maximizing `BIOMASS_Ec_iML1515_core_75p37M`.
- **Rich medium approximation (`LB_aerobic`):** Supplies M9 inorganic salts and trace metals plus 20 L-amino acids (`5.0`), purine/pyrimidine nucleobases and nucleosides (`2.0`), and vitamins (`0.1 mmol/gDW/h`), with glucose uptake closed (`0.0`).
- **Validation:** Evaluates feasibility, optimal solver status, non-zero growth, and unaltered original model bounds.

## Primary Findings

- **`M9_glucose_aerobic` wild-type growth rate:** `0.876997 h^-1` (solver status `optimal`).
- **`LB_aerobic` wild-type growth rate:** `2.147542 h^-1` (solver status `optimal`).
- **Assumption caveat:** `LB_aerobic` approximates nutrient availability via defined monomeric transport bounds rather than unmodeled Miller's LB oligopeptides.

## Key Artifacts

- **Tables:** [media_exchange_bounds.csv](../../results/tables/media_exchange_bounds.csv), [wildtype_baseline_growth.csv](../../results/tables/wildtype_baseline_growth.csv)
- **Report:** [stage_04_growth_media_report.md](../../results/reports/stages/stage_04_growth_media_report.md)
