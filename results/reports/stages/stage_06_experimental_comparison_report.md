# Stage 6 Experimental Comparison Report — `iML1515` vs. Rousset et al. MG1655 CRISPRi

Generated (UTC): `2026-12-12T11:16:12Z`

## 1. Objective & Experimental Context

Compare Stage 5 single-gene knockout predictions (`iML1515`, 1,515 biological genes) against Stage 3 *E. coli* K-12 MG1655 CRISPRi scores (`MG1655_LB` and `MG1655_M9`) from Rousset et al. (2021) independently in both growth environments.

> **Methodological distinction:** Rousset et al. measured **CRISPRi transcriptional repression** (knockdown via dCas9 + sgRNA), whereas COBRApy FBA simulates **complete metabolic gene deletion** at steady state. Disagreements therefore reflect both modelling assumptions and experimental assay differences rather than proving either dataset "wrong".

## 2. Filtering & Gene-Matching Funnel

| Filtering / Matching Step | `LB_aerobic` | `M9_glucose_aerobic` |
| --- | ---: | ---: |
| Raw Rousset `Table S4` rows | 3,424 | 3,424 |
| Excluded non-targeting `control` rows | 1 | 1 |
| Excluded non-CDS RNA rows (`ncRNA`, `tRNA`, `rRNA`) | 147 | 147 |
| Total `CDS` rows | 3,276 | 3,276 |
| Excluded duplicate `CDS` isoform rows (`b0470` `dnaX` dup) | 1 | 1 |
| Excluded missing/`NaN` `CDS` rows (`b1210` `hemA`, `b1212` `prmC`, `b3560` `glyQ`) | 3 | 3 |
| **Usable unique experimental CDS loci** | **3,272** | **3,272** |
| `iML1515` biological genes simulated (excluding `s0001`) | 1,515 | 1,515 |
| **Matched model <-> usable CDS (primary `locus_tag` join)** | **1,298** | **1,298** |
| Unmatched model genes (total) | 217 | 217 |
| - Missing/`NaN` experimental score (`b1210` `hemA`) | 1 | 1 |
| - Unmapped in `NC_000913.3` (`b4104` `phnE` pseudogene split) | 1 | 1 |
| - Reference pseudogene not in Rousset CDS (`b2092` `gatC`) | 1 | 1 |
| - Model CDS absent from Rousset Table S4 | 214 | 214 |
| Usable Rousset CDS loci absent from `iML1515` | 1,974 | 1,974 |

## 3. Multi-Category Phenotype Confusion Matrices (`n = 1,298` per condition)

### `LB_aerobic` vs. `MG1655_LB` (3x4 Matrix)

| Experimental Category \ Model Prediction | `essential_no_growth` | `strong_growth_impairment` | `moderate_growth_impairment` | `no_substantial_effect` | Row Total |
| --- | ---: | ---: | ---: | ---: | ---: |
| `essential_strong_defect` | 80 | 0 | 1 | 65 | 146 |
| `intermediate_effect` | 7 | 7 | 13 | 45 | 72 |
| `no_substantial_defect` | 15 | 1 | 11 | 1,053 | 1,080 |
| `column_total` | 102 | 8 | 25 | 1,163 | 1,298 |

### `M9_glucose_aerobic` vs. `MG1655_M9` (3x4 Matrix)

| Experimental Category \ Model Prediction | `essential_no_growth` | `strong_growth_impairment` | `moderate_growth_impairment` | `no_substantial_effect` | Row Total |
| --- | ---: | ---: | ---: | ---: | ---: |
| `essential_strong_defect` | 154 | 0 | 3 | 69 | 226 |
| `intermediate_effect` | 13 | 0 | 0 | 47 | 60 |
| `no_substantial_defect` | 27 | 8 | 17 | 960 | 1,012 |
| `column_total` | 194 | 8 | 20 | 1,076 | 1,298 |

## 4. Binary Essentiality Summary (`model essential_no_growth` vs. `CRISPRi score < -3`)

| Condition | TP | FP | TN | FN | Precision | Recall | Specificity | Balanced Acc. | Bal. Acc. (excl. intermediate) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `LB_aerobic` | 80 | 22 | 1,130 | 66 | 0.7843 | 0.5479 | 0.9809 | 0.7644 | 0.7670 |
| `M9_glucose_aerobic` | 154 | 40 | 1,032 | 72 | 0.7938 | 0.6814 | 0.9627 | 0.8221 | 0.8274 |

## 5. Agreement & Disagreement Breakdown

| Agreement / Disagreement Category | `LB_aerobic` | `M9_glucose_aerobic` |
| --- | ---: | ---: |
| `agree_non_essential` | 1,053 | 960 |
| `agree_essential` | 80 | 154 |
| `partial_impairment_agreement` | 28 | 16 |
| `disagree_model_dispensable_exp_defect` | 65 | 69 |
| `disagree_model_essential_exp_no_defect` | 15 | 27 |
| `intermediate_or_graded_mismatch` | 57 | 72 |

- **Sample model-dispensable / experimentally essential (`disagree_model_dispensable_exp_defect`):** `b4041` (plsB, LB_aerobic, score=-9.09), `b3640` (dut, LB_aerobic, score=-8.87), `b1779` (gapA, LB_aerobic, score=-8.81), `b1097` (yceG, LB_aerobic, score=-8.59), `b0474` (adk, LB_aerobic, score=-8.52), `b2533` (suhB, LB_aerobic, score=-8.39), `b3385` (gph, LB_aerobic, score=-8.32), `b2323` (fabB, LB_aerobic, score=-8.31).
- **Sample model-essential / experimentally neutral (`disagree_model_essential_exp_no_defect`):** `b3058` (folB, LB_aerobic, score=-0.80), `b3041` (ribB, LB_aerobic, score=-0.67), `b0908` (aroA, LB_aerobic, score=-0.59), `b1693` (aroD, LB_aerobic, score=-0.54), `b3199` (lptC, LB_aerobic, score=-0.45), `b3196` (yrbG, LB_aerobic, score=-0.35), `b0142` (folK, LB_aerobic, score=-0.35), `b2329` (aroC, LB_aerobic, score=-0.31).

## 6. Condition-Dependent Effects (`LB` vs. `M9-glucose`)

Total matched genes showing a category change across conditions in either experiment or model: **244** (see `results/tables/comparison_condition_dependent.csv`).

| Shift Pattern | Gene Count |
| --- | ---: |
| `experimental_only_condition_shift` | 142 |
| `concordant_m9_specific_essential` | 57 |
| `model_only_condition_shift` | 32 |
| `both_condition_dependent` | 13 |

- **Sample concordant M9-specific essentials (`concordant_m9_specific_essential`):** `b0003` (thrB: LB=0.11, M9=-4.90), `b0004` (thrC: LB=0.06, M9=-6.47), `b0052` (pdxA: LB=-0.07, M9=-5.57), `b0071` (leuD: LB=-0.23, M9=-3.57), `b0072` (leuC: LB=0.03, M9=-5.58), `b0074` (leuA: LB=0.32, M9=-7.17), `b0109` (nadC: LB=0.02, M9=-6.51), `b0131` (panD: LB=-0.02, M9=-5.48), `b0133` (panC: LB=0.03, M9=-4.05), `b0134` (panB: LB=-0.05, M9=-5.59).

## 7. Scientific Interpretation of Discrepancies

Disagreements between `iML1515` FBA knockouts and Rousset et al. CRISPRi screens arise from distinct biological and methodological factors:
1. **CRISPRi repression vs. physical deletion:** CRISPRi reduces transcription rather than eliminating protein; partial residual expression can allow growth when a gene is FBA-essential, while **operon polarity** (downstream co-transcribed essential genes repressed by a single sgRNA) can produce a strong CRISPRi defect for a gene that is FBA-dispensable.
2. **Metabolic bypasses & unexpressed isoenzymes:** `iML1515` allows flux through any thermodynamically feasible alternative enzyme (`OR` rules) or bypass route even if that alternative is transcriptionally repressed or kinetically insufficient *in vivo*.
3. **Model scope & regulatory/kinetic omissions:** FBA omits enzyme kinetics, cofactor/metabolite toxicity, allosteric regulation, and non-metabolic roles of metabolic enzymes ("moonlighting" functions).
4. **Approximate LB medium constraints:** `LB_aerobic` models defined free amino acids, nucleobases/nucleosides, and vitamins; unmodeled oligopeptides, trace micronutrients, or uptake rate limits in real Miller's LB broth can shift essentiality boundaries.
5. **Steady-state optimality vs. dynamic fitness:** FBA maximizes steady-state biomass yield (`c^T v`), whereas CRISPRi pooled competition reflects exponential growth rate, lag-phase dynamics, and cell viability over ~15 generations.

## 8. Generated Stage 6 Outputs

- `data/processed/comparison_lb.csv`
- `data/processed/comparison_m9_glucose.csv`
- `data/processed/comparison_unmatched.csv`
- `results/tables/comparison_summary.csv`
- `results/tables/confusion_matrix_lb_2x2.csv` & `confusion_matrix_lb_3x4.csv`
- `results/tables/confusion_matrix_m9_glucose_2x2.csv` & `confusion_matrix_m9_glucose_3x4.csv`
- `results/tables/comparison_condition_dependent.csv`
- `results/tables/comparison_key_disagreements.csv`
- `results/reports/stages/stage_06_experimental_comparison_report.md`
