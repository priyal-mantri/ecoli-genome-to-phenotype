# Stage 6 Supplement — Stratified GPR-Category Performance & Quantitative Operon-Polarity Audit

Generated (UTC): `2026-12-12T14:16:14Z`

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

- **Single-gene vs. Boolean complexes (`AND`) vs. isoenzymes (`OR`):** Genes participating solely in `single_gene` rules achieve the highest recall (`0.7176` LB, `0.8529` M9) and balanced accuracy (`0.8348` LB, `0.8910` M9). By contrast, genes participating exclusively in `isoenzymes_or` reactions (`n = 260`) cannot become essential in single-gene FBA deletions because an alternative `OR` branch remains unconstrained (`TP = 0, FP = 0`; precision undefined; recall `0.0000` despite `13` LB and `19` M9 experimental defects).
- **Small / degenerate strata:** Individual pleiotropic signatures with `n < 10` (`complex_and;single_gene` `n=7`, and six combinations with `n=1..4`) are reported separately under `scope='exact_gpr_signature'` in `results/tables/gpr_category_evaluation.csv` with explicit `insufficient_small_sample` or `degenerate_class_distribution` flags.

## 2. Quantitative Operon-Polarity Risk Indicator (Primary Threshold `gap <= 100 bp`)

A matched gene is assigned a **genomic-context polarity flag** if its immediate adjacent downstream locus on the same strand in `NC_000913.3` lies within `<= 100 bp` (including overlapping start/stop junctions) and shows a strong CRISPRi fitness defect (`gene_score < -3.0`) in the same medium. **This flag identifies a potential polarity candidate rather than proving operon transcription or causal polarity.**

| Condition | Stratum | Flagged / `n` | Proportion | 95% Wilson CI | Comparison | Odds Ratio | Fisher `p`-value |
| --- | --- | ---: | ---: | --- | --- | ---: | ---: |
| `LB_aerobic` | `disagree_model_dispensable_exp_defect` | 19/65 | 29.2% | [19.6%, 41.2%] | `vs_agree_non_essential` | 39.13 | 7.328e-18 |
| `LB_aerobic` | `agree_non_essential` | 11/1053 | 1.0% | [0.6%, 1.9%] | `reference_model_dispensable_control` | — | — |
| `LB_aerobic` | `all_non_discordant` | 44/1233 | 3.6% | [2.7%, 4.8%] | `vs_disagree_model_dispensable_exp_defect` | 11.16 | 1.565e-11 |
| `LB_aerobic` | `agree_essential` | 30/80 | 37.5% | [27.7%, 48.5%] | `additional_agreement_stratum` | — | — |
| `LB_aerobic` | `partial_impairment_agreement` | 0/28 | 0.0% | [0.0%, 12.1%] | `additional_agreement_stratum` | — | — |
| `LB_aerobic` | `disagree_model_essential_exp_no_defect` | 2/15 | 13.3% | [3.7%, 37.9%] | `additional_agreement_stratum` | — | — |
| `LB_aerobic` | `intermediate_or_graded_mismatch` | 1/57 | 1.8% | [0.3%, 9.3%] | `additional_agreement_stratum` | — | — |
| `M9_glucose_aerobic` | `disagree_model_dispensable_exp_defect` | 20/69 | 29.0% | [19.6%, 40.6%] | `vs_agree_non_essential` | 32.24 | 2.440e-17 |
| `M9_glucose_aerobic` | `agree_non_essential` | 12/960 | 1.2% | [0.7%, 2.2%] | `reference_model_dispensable_control` | — | — |
| `M9_glucose_aerobic` | `all_non_discordant` | 80/1229 | 6.5% | [5.3%, 8.0%] | `vs_disagree_model_dispensable_exp_defect` | 5.86 | 4.461e-08 |
| `M9_glucose_aerobic` | `agree_essential` | 57/154 | 37.0% | [29.8%, 44.9%] | `additional_agreement_stratum` | — | — |
| `M9_glucose_aerobic` | `partial_impairment_agreement` | 2/16 | 12.5% | [3.5%, 36.0%] | `additional_agreement_stratum` | — | — |
| `M9_glucose_aerobic` | `disagree_model_essential_exp_no_defect` | 2/27 | 7.4% | [2.1%, 23.4%] | `additional_agreement_stratum` | — | — |
| `M9_glucose_aerobic` | `intermediate_or_graded_mismatch` | 7/72 | 9.7% | [4.8%, 18.7%] | `additional_agreement_stratum` | — | — |

- **Interpretation:** In both media, ~`29%` of model-dispensable / experimentally essential discordant genes (`19/65 = 29.2%` in `LB_aerobic`, `20/69 = 29.0%` in `M9_glucose_aerobic`) precede a strongly defective co-directional neighbor within `100 bp`, compared with `1.0%` (`11/1,053` LB) and `1.2%` (`12/960` M9) among concordant non-essential genes (two-sided Fisher's exact `OR = 39.1`, `p = 7.33e-18` in LB; `OR = 32.2`, `p = 2.44e-17` in M9).
- **Co-essential operon caveat:** Concordant essential genes (`agree_essential`) also show elevated downstream essential-neighbor adjacency (`37.5%` LB, `37.0%` M9) because essential metabolic operons cluster on the chromosome. Conversely, `~71%` (`46/65` LB, `49/69` M9) of discordant genes show no immediate same-strand downstream essential neighbor within `100 bp`, indicating that unflagged factors (dominant isozymes, kinetic/regulatory limits, non-metabolic roles) account for the majority of false negatives.
- **Representative flagged discordant pairs (`LB`):** `b1097` (`yceG` `-8.59` -> `tmk` `-11 bp`, score `-8.36`), `b3385` (`gph` `-8.32` -> `trpS` `-8 bp`, score `-7.66`), `b3619` (`hldD` `-7.16` -> `waaF` `9 bp`, score `-3.32`), `b1091` (`fabH` `-7.12` -> `fabD` `15 bp`, score `-8.95`), `b0092` (`ddlB` `-7.06` -> `ftsQ` `1 bp`, score `-7.61`).
- **Representative flagged discordant pairs (`M9`):** `b3385` (`gph` `-8.58` -> `trpS` `-8 bp`, score `-7.41`), `b0032` (`carA` `-8.42` -> `carB` `17 bp`, score `-7.29`), `b0726` (`sucA` `-8.32` -> `sucB` `14 bp`, score `-7.08`), `b3390` (`aroK` `-8.04` -> `aroB` `56 bp`, score `-7.83`), `b0907` (`serC` `-7.30` -> `aroA` `70 bp`, score `-6.66`).

## 3. Outputs

- `results/tables/gpr_category_evaluation.csv`
- `results/tables/operon_polarity_summary.csv`
- `results/tables/operon_polarity_flagged_cases.csv`
- `results/figures/overview/gpr_category_performance.png`
- `results/figures/overview/operon_polarity_analysis.png`
- `results/reports/stages/stage_06_gpr_and_polarity_report.md`
