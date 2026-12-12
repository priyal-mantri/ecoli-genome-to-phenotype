# Stage 6 — Experimental Benchmarking and Error Analysis

## Scientific Objective

Evaluate single-gene knockout predictions from `iML1515` against isogenic *E. coli* K-12 MG1655 CRISPRi fitness measurements (`MG1655_LB` and `MG1655_M9`) and characterize systematic prediction discrepancies.

## Execution Command

```bash
python3 scripts/run_experimental_comparison.py
```

## Methods

- **Primary `locus_tag` matching:** Joins `1,515` Stage 5 biological model genes with `3,272` Stage 3 usable non-duplicate CDS records (`1,298` matched pairs per medium; `217` unmatched model genes including `b1210`/`hemA`, `b4104`/`phnE`, and `b2092`/`gatC`; `1,974` experimental CDS absent from `iML1515`).
- **Evaluation:** Builds 3×4 multi-category phenotype confusion matrices and binary essentiality metrics (`model essential_no_growth` vs. `CRISPRi score < -3.0`).
- **Condition-shift analysis:** Catalogs `244` matched genes exhibiting category transitions between `LB` and `M9-glucose` (`57` concordant M9-specific essentials, `142` experimental-only shifts, `32` model-only shifts, `13` both).

## Primary Findings

- **`LB_aerobic` vs. `MG1655_LB` (`n = 1,298`):** Precision `0.7843`, Recall `0.5479`, Specificity `0.9809`, Balanced Accuracy `0.7644` (`80 TP, 22 FP, 1,130 TN, 66 FN`).
- **`M9_glucose_aerobic` vs. `MG1655_M9` (`n = 1,298`):** Precision `0.7938`, Recall `0.6814`, Specificity `0.9627`, Balanced Accuracy `0.8221` (`154 TP, 40 FP, 1,032 TN, 72 FN`).
- **Discrepancy drivers:** Unconstrained `OR`-rule isoenzyme bypasses (false negatives such as `fbaA` and `pfkA`), dead-end mass-balance sinks (false positives such as `luxS`), partial CRISPRi knockdown vs. complete deletion, and operon polarity.

## Key Artifacts

- **Processed datasets:** [comparison_lb.csv](../../data/processed/comparison_lb.csv), [comparison_m9_glucose.csv](../../data/processed/comparison_m9_glucose.csv), [comparison_unmatched.csv](../../data/processed/comparison_unmatched.csv)
- **Tables & validation plot:** [comparison_summary.csv](../../results/tables/comparison_summary.csv), [confusion_matrix_lb_3x4.csv](../../results/tables/confusion_matrix_lb_3x4.csv), [confusion_matrix_m9_glucose_3x4.csv](../../results/tables/confusion_matrix_m9_glucose_3x4.csv), [experimental_validation.png](../../results/figures/overview/experimental_validation.png)
- **Report:** [stage_06_experimental_comparison_report.md](../../results/reports/stages/stage_06_experimental_comparison_report.md)
