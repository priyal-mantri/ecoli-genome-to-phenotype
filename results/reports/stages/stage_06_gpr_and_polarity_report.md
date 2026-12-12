# Stage 6 Supplement — Stratified GPR-Category Performance & Operon-Polarity Context

Generated (UTC): `2026-12-12T16:19:59Z`

## 1. Performance by Boolean GPR Category (`n = 1,298` Matched CDS per Condition)

Using existing project binary essentiality thresholds (`FBA relative_growth < 1e-6` vs. `CRISPRi score < -3.0`), performance differs substantially across gene-level GPR categories:

| Condition | Primary GPR Tier | `n` | TP | FP | TN | FN | Precision | Recall | Specificity | Balanced Acc. | Sufficiency |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `LB_aerobic` | `single_gene` | 502 | 61 | 20 | 397 | 24 | 0.7531 | 0.7176 | 0.9520 | 0.8348 | `sufficient` |
| `LB_aerobic` | `isoenzymes_or` | 260 | 0 | 0 | 247 | 13 | NA | 0.0000 | 1.0000 | 0.5000 | `degenerate_class_distribution` |
| `LB_aerobic` | `complex_and` | 210 | 13 | 1 | 187 | 9 | 0.9286 | 0.5909 | 0.9947 | 0.7928 | `sufficient` |
| `LB_aerobic` | `mixed_and_or` | 152 | 5 | 0 | 141 | 6 | 1.0000 | 0.4545 | 1.0000 | 0.7273 | `sufficient` |
| `LB_aerobic` | `isoenzymes_or;single_gene` | 91 | 1 | 1 | 79 | 10 | 0.5000 | 0.0909 | 0.9875 | 0.5392 | `sufficient` |
| `LB_aerobic` | `complex_and;mixed_and_or` | 64 | 0 | 0 | 62 | 2 | NA | 0.0000 | 1.0000 | 0.5000 | `degenerate_class_distribution` |
| `LB_aerobic` | `other_multi_gpr_pleiotropic` | 19 | 0 | 0 | 17 | 2 | NA | 0.0000 | 1.0000 | 0.5000 | `degenerate_class_distribution` |
| `M9_glucose_aerobic` | `single_gene` | 502 | 116 | 26 | 340 | 20 | 0.8169 | 0.8529 | 0.9290 | 0.8910 | `sufficient` |
| `M9_glucose_aerobic` | `isoenzymes_or` | 260 | 0 | 0 | 241 | 19 | NA | 0.0000 | 1.0000 | 0.5000 | `degenerate_class_distribution` |
| `M9_glucose_aerobic` | `complex_and` | 210 | 23 | 8 | 165 | 14 | 0.7419 | 0.6216 | 0.9538 | 0.7877 | `sufficient` |
| `M9_glucose_aerobic` | `mixed_and_or` | 152 | 6 | 1 | 136 | 9 | 0.8571 | 0.4000 | 0.9927 | 0.6964 | `sufficient` |
| `M9_glucose_aerobic` | `isoenzymes_or;single_gene` | 91 | 5 | 4 | 74 | 8 | 0.5556 | 0.3846 | 0.9487 | 0.6667 | `sufficient` |
| `M9_glucose_aerobic` | `complex_and;mixed_and_or` | 64 | 2 | 0 | 60 | 2 | 1.0000 | 0.5000 | 1.0000 | 0.7500 | `sufficient` |
| `M9_glucose_aerobic` | `other_multi_gpr_pleiotropic` | 19 | 2 | 1 | 16 | 0 | 0.6667 | 1.0000 | 0.9412 | 0.9706 | `sufficient` |

- **Single-gene vs. Boolean complexes (`AND`) vs. isoenzymes (`OR`):** Genes participating solely in `single_gene` rules achieve the highest recall (`0.7176` LB, `0.8529` M9) and balanced accuracy (`0.8348` LB, `0.8910` M9). For `isoenzymes_or` (`n = 260`), single-gene deletion yields zero FBA-essential predictions (`model_positive_count = 0`, recall `0.0000`, precision undefined) despite `13` (LB) and `19` (M9) strong CRISPRi defects. Under a Boolean `OR` rule, single-gene deletion can leave an alternative enzyme branch available, which is a structural limitation of this modelling approach; zero recall must not be interpreted as evidence that these genes are biologically non-essential.
- **Small / degenerate strata:** Individual pleiotropic signatures with `n < 10` (`complex_and;single_gene` `n=7`, and six combinations with `n=1..4`) are reported separately under `scope='exact_gpr_signature'` in `results/tables/gpr_category_evaluation.csv` with explicit `insufficient_small_sample` or `degenerate_class_distribution` flags.

## 2. Operon-Polarity Context (Primary Threshold `gap <= 100 bp`)

A matched gene is assigned a **genomic-context polarity risk indicator** if its immediate adjacent downstream locus on the same strand in `NC_000913.3` lies within `<= 100 bp` (including overlapping start/stop junctions) and shows a strong CRISPRi fitness defect (`gene_score < -3.0`) in the same medium. Proximity and strand orientation alone do not establish operon membership, co-transcription, or causal polarity.

To test whether this polarity indicator distinguishes discordant false negatives (`disagree_model_dispensable_exp_defect`) from true-positive essential predictions (`agree_essential`), false negatives are compared primarily against **concordant essential genes**. Concordant non-essential genes (`agree_non_essential`) are shown only as a descriptive observation and are not an appropriate primary control because essential bacterial genes can cluster in functional operons independently of knockdown artifacts.

| Condition | Stratum | Flagged / `n` | Proportion | 95% Wilson CI | Role / Comparison | Odds Ratio | Fisher `p`-value |
| --- | --- | ---: | ---: | --- | --- | ---: | ---: |
| `LB_aerobic` | `disagree_model_dispensable_exp_defect` | 19/65 | 29.2% | [19.6%, 41.2%] | `vs_agree_essential` | 0.69 | 0.3776 |
| `LB_aerobic` | `agree_essential` | 30/80 | 37.5% | [27.7%, 48.5%] | `primary_control_concordant_essential` | — | — |
| `LB_aerobic` | `agree_non_essential` | 11/1053 | 1.0% | [0.6%, 1.9%] | `descriptive_non_essential_reference` | — | — |
| `LB_aerobic` | `all_non_discordant` | 44/1233 | 3.6% | [2.7%, 4.8%] | `descriptive_all_non_discordant_summary` | — | — |
| `LB_aerobic` | `partial_impairment_agreement` | 0/28 | 0.0% | [0.0%, 12.1%] | `additional_agreement_stratum` | — | — |
| `LB_aerobic` | `disagree_model_essential_exp_no_defect` | 2/15 | 13.3% | [3.7%, 37.9%] | `additional_agreement_stratum` | — | — |
| `LB_aerobic` | `intermediate_or_graded_mismatch` | 1/57 | 1.8% | [0.3%, 9.3%] | `additional_agreement_stratum` | — | — |
| `M9_glucose_aerobic` | `disagree_model_dispensable_exp_defect` | 20/69 | 29.0% | [19.6%, 40.6%] | `vs_agree_essential` | 0.69 | 0.2871 |
| `M9_glucose_aerobic` | `agree_essential` | 57/154 | 37.0% | [29.8%, 44.9%] | `primary_control_concordant_essential` | — | — |
| `M9_glucose_aerobic` | `agree_non_essential` | 12/960 | 1.2% | [0.7%, 2.2%] | `descriptive_non_essential_reference` | — | — |
| `M9_glucose_aerobic` | `all_non_discordant` | 80/1229 | 6.5% | [5.3%, 8.0%] | `descriptive_all_non_discordant_summary` | — | — |
| `M9_glucose_aerobic` | `partial_impairment_agreement` | 2/16 | 12.5% | [3.5%, 36.0%] | `additional_agreement_stratum` | — | — |
| `M9_glucose_aerobic` | `disagree_model_essential_exp_no_defect` | 2/27 | 7.4% | [2.1%, 23.4%] | `additional_agreement_stratum` | — | — |
| `M9_glucose_aerobic` | `intermediate_or_graded_mismatch` | 7/72 | 9.7% | [4.8%, 18.7%] | `additional_agreement_stratum` | — | — |

- **Primary conclusion (`false negatives vs. concordant essentials`):** Approximately 29% of model-dispensable but experimentally strongly defective genes (`19/65 = 29.2%` LB; `20/69 = 29.0%` M9-glucose) have a strongly defective same-strand downstream neighbour within `100 bp`. However, the corresponding proportion among concordant essential genes is approximately 37% in both media (`30/80 = 37.5%` LB; `57/154 = 37.0%` M9-glucose; two-sided Fisher's exact `OR = 0.69`, `p = 0.38` in LB; `OR = 0.69`, `p = 0.29` in M9-glucose). The comparison does not demonstrate enrichment among false negatives. These results cannot establish that operon polarity explains the observed false negatives, nor rule out polarity as a contributing factor in individual cases.
- **Descriptive observation (`concordant non-essential genes`):** Only `1.0%` (`11/1,053`) in LB and `1.2%` (`12/960`) in M9-glucose of `agree_non_essential` genes carry the proximity indicator, reflecting chromosomal clustering of essential operons rather than specific polarity bias in false negatives.
- **Unflagged discordant loci (`~71%`):** Most discordant genes (`46/65` LB, `49/69` M9; e.g., `plsB`, `dut`, `gapA`, `fbaA`) lack an immediate same-strand essential neighbor within `100 bp`, pointing instead to isozyme/flux limitations, kinetics, or regulation.
- **Representative flagged discordant pairs (`LB`):** `b1097` (`yceG` `-8.59` -> `tmk` `-11 bp`, score `-8.36`), `b3385` (`gph` `-8.32` -> `trpS` `-8 bp`, score `-7.66`), `b3619` (`hldD` `-7.16` -> `waaF` `9 bp`, score `-3.32`), `b1091` (`fabH` `-7.12` -> `fabD` `15 bp`, score `-8.95`), `b0092` (`ddlB` `-7.06` -> `ftsQ` `1 bp`, score `-7.61`).
- **Representative flagged discordant pairs (`M9`):** `b3385` (`gph` `-8.58` -> `trpS` `-8 bp`, score `-7.41`), `b0032` (`carA` `-8.42` -> `carB` `17 bp`, score `-7.29`), `b0726` (`sucA` `-8.32` -> `sucB` `14 bp`, score `-7.08`), `b3390` (`aroK` `-8.04` -> `aroB` `56 bp`, score `-7.83`), `b0907` (`serC` `-7.30` -> `aroA` `70 bp`, score `-6.66`).

## 3. Outputs

- `results/tables/gpr_category_evaluation.csv`
- `results/tables/operon_polarity_summary.csv`
- `results/tables/operon_polarity_flagged_cases.csv`
- `results/figures/overview/gpr_category_performance.png`
- `results/figures/overview/operon_polarity_analysis.png`
- `results/reports/stages/stage_06_gpr_and_polarity_report.md`
