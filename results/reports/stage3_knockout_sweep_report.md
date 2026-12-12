# Stage 3 Single-Gene Knockout Sweep Report — `iML1515`

Generated (UTC): `2026-12-12T11:11:00Z`

## 1. Objective & Scope

Perform independent in-silico single-gene deletions across all **1,515 biological genes** in `data/raw/iML1515.xml` (explicitly excluding `s0001`) under both Stage 2 aerobic environments (`LB_aerobic` and `M9_glucose_aerobic`). No Stage 4 experimental comparisons or Spotlight selections were performed in this stage.

## 2. Methods & Classification Thresholds

- **GPR Logic & State Isolation:** Each gene was knocked out individually inside a COBRApy context manager (`with model: gene.knock_out()`) using COBRApy's GPR Boolean evaluation (`AND`/`OR`). Context exit restored `gene.functional = True` and all reaction bounds before the next gene.
- **Optimization:** `slim_optimize()` maximizing `BIOMASS_Ec_iML1515_core_75p37M`. When a deletion prevented satisfying steady-state maintenance (`ATPM` lower bound `6.86` mmol/gDW/h), the LP became `infeasible` and was recorded explicitly as `knockout_status = evaluated_infeasible_no_growth`, `mutant_growth = 0.0`, and `predicted_phenotype = essential_no_growth`.
- **Phenotype Thresholds (on `relative_growth = mutant_growth / wildtype_growth`):**
  - `essential_no_growth`: `relative_growth <= 1e-06` or `solver_status == 'infeasible'`
  - `strong_growth_impairment`: `1e-06 < relative_growth < 0.50` (>50% reduction, nonzero growth)
  - `moderate_growth_impairment`: `0.50 <= relative_growth < 0.95` (5%–50% reduction)
  - `no_substantial_effect`: `relative_growth >= 0.95` (<5% reduction)

## 3. Baseline & Sweep Validation

- **Genes simulated per condition:** `1,515` (`LB_aerobic`) and `1,515` (`M9_glucose_aerobic`); `s0001` excluded.
- **Wild-type baselines:** `LB_aerobic` = `2.147542` h^-1, `M9_glucose_aerobic` = `0.876997` h^-1.
- **Original model state post-sweep:** `optimization_status = optimal`, `objective_value = 0.876997` h^-1 (unchanged).
- **Solver infeasible counts (zero growth due to maintenance constraint):** `LB_aerobic` = `0`, `M9_glucose_aerobic` = `0`.
- **Unexpected solver errors:** `LB_aerobic` = `0`, `M9_glucose_aerobic` = `0`.

## 4. Per-Condition Predicted Phenotype Counts

| Predicted Category | `LB_aerobic` | `M9_glucose_aerobic` |
| --- | ---: | ---: |
| `essential_no_growth` | 103 | 195 |
| `strong_growth_impairment` | 8 | 8 |
| `moderate_growth_impairment` | 25 | 20 |
| `no_substantial_effect` | 1,379 | 1,292 |
| `solver_error` | 0 | 0 |
| **Total biological genes** | **1,515** | **1,515** |

## 5. Cross-Condition Comparison (`LB_aerobic` vs. `M9_glucose_aerobic`)

| Combined Phenotype Category | Gene Count |
| --- | ---: |
| `no_substantial_effect_both` | 1,285 |
| `essential_both` | 103 |
| `m9_specific_essential` | 92 |
| `impaired_both` | 25 |
| `condition_dependent_impairment` | 10 |

Sample `m9_specific_essential` genes (auxotrophic/minimal-medium essential in FBA): `b0003` (thrB), `b0004` (thrC), `b0052` (pdxA), `b0071` (leuD), `b0072` (leuC), `b0074` (leuA), `b0109` (nadC), `b0131` (panD).

## 6. Generated Files

- `data/processed/knockout_lb_aerobic.csv`
- `data/processed/knockout_m9_glucose_aerobic.csv`
- `data/processed/knockout_sweep_1515_genes.csv`
- `results/tables/knockout_phenotype_summary.csv`
- `results/reports/stage3_knockout_sweep_report.md`

## 7. Limitations

- Model-predicted essentiality reflects stoichiometric biomass feasibility under the Stage 2 `M9_glucose_aerobic` and approximate `LB_aerobic` bounds, **not** experimentally established essentiality.
- Static FBA assumes metabolic steady state and optimal biomass yield without transcriptional regulation, kinetics, or non-metabolic cellular processes.
