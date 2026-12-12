# Stage 6 — Experimental Benchmarking and Error Analysis

## Scientific Objective

Evaluate single-gene knockout predictions from `iML1515` against *E. coli* K-12 MG1655 CRISPRi fitness measurements (`MG1655_LB` and `MG1655_M9`, Rousset et al., 2021) and characterize systematic prediction discrepancies across GPR categories and genomic operon-polarity context.

## Execution Commands

```bash
python3 scripts/run_experimental_comparison.py
python3 scripts/run_gpr_and_polarity_analysis.py
```

## Methods

- **Primary `locus_tag` matching:** Joins `1,515` Stage 5 biological model genes with `3,272` Stage 3 usable non-duplicate CDS records (`1,298` matched pairs per medium; `217` unmatched model genes including `b1210`/`hemA`, `b4104`/`phnE`, and `b2092`/`gatC`; `1,974` experimental CDS absent from `iML1515`).
- **Evaluation:** Builds 3×4 multi-category phenotype confusion matrices and binary essentiality metrics (`model essential_no_growth` vs. `CRISPRi score < -3.0`).
- **Condition-shift analysis:** Catalogs `244` matched genes exhibiting category transitions between `LB` and `M9-glucose` (`57` concordant M9-specific essentials, `142` experimental-only shifts, `32` model-only shifts, `13` both).

## Primary Findings

- **`LB_aerobic` vs. `MG1655_LB` (`n = 1,298`):** Precision `0.7843`, Recall `0.5479`, Specificity `0.9809`, Balanced Accuracy `0.7644` (`80 TP, 22 FP, 1,130 TN, 66 FN`).
- **`M9_glucose_aerobic` vs. `MG1655_M9` (`n = 1,298`):** Precision `0.7938`, Recall `0.6814`, Specificity `0.9627`, Balanced Accuracy `0.8221` (`154 TP, 40 FP, 1,032 TN, 72 FN`).
- **GPR stratification:** Pure `single_gene` loci (`n = 502`) achieve the highest recall (`0.7176` LB, `0.8529` M9) and balanced accuracy (`0.8348` LB, `0.8910` M9). For `isoenzymes_or` loci (`n = 260`), single-gene deletion can leave an alternative Boolean `OR` enzyme branch available (`model+ = 0`, `recall = 0.0000`, `precision = NA`) despite `13` LB and `19` M9 CRISPRi strong defects; this structural modelling limitation does not indicate biological non-essentiality.
- **Operon-polarity context (`gap <= 100 bp`):** `19/65` (`29.2%`) LB and `20/69` (`29.0%`) M9 discordant false-negative genes precede a co-directional downstream locus with `score < -3.0` within `100 bp`, compared with `30/80` (`37.5%` LB, `OR = 0.69, p = 0.38`) and `57/154` (`37.0%` M9, `OR = 0.69, p = 0.29`) among concordant essential genes (`1.0%` LB and `1.2%` M9 descriptively among `agree_non_essential` genes). The comparison does not show enrichment among false negatives relative to concordant essentials.

## Key Artifacts

- **Committed comparison datasets:** [comparison_lb.csv](../../data/processed/comparison_lb.csv), [comparison_m9_glucose.csv](../../data/processed/comparison_m9_glucose.csv) (`comparison_unmatched.csv` generated locally)
- **Tables & plots:** [comparison_summary.csv](../../results/tables/comparison_summary.csv), [confusion_matrix_lb_3x4.csv](../../results/tables/confusion_matrix_lb_3x4.csv), [confusion_matrix_m9_glucose_3x4.csv](../../results/tables/confusion_matrix_m9_glucose_3x4.csv), [gpr_category_evaluation.csv](../../results/tables/gpr_category_evaluation.csv), [operon_polarity_summary.csv](../../results/tables/operon_polarity_summary.csv), [operon_polarity_flagged_cases.csv](../../results/tables/operon_polarity_flagged_cases.csv), [experimental_validation.png](../../results/figures/overview/experimental_validation.png), [gpr_category_performance.png](../../results/figures/overview/gpr_category_performance.png), [operon_polarity_analysis.png](../../results/figures/overview/operon_polarity_analysis.png)
- **Reports:** [stage_06_experimental_comparison_report.md](../../results/reports/stages/stage_06_experimental_comparison_report.md), [stage_06_gpr_and_polarity_report.md](../../results/reports/stages/stage_06_gpr_and_polarity_report.md)
