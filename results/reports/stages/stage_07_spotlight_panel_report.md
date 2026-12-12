# Stage 7 Report — Evidence-Based Spotlight Panel Selection

Generated (UTC): `2026-12-12T11:23:45Z`

## 1. Selection Methodology

Candidate screening was performed programmatically across all **1,298** matched genes present in both `data/processed/comparison_lb.csv` and `data/processed/comparison_m9_glucose.csv`, enriched with `data/processed/mg1655_genes.csv`, `data/processed/gene_model_mapping.csv`, and `data/processed/iml1515_reactions.csv`, and validated against coding-sequence annotations in `data/raw/NC_000913.3.gbff`.

Screening rules and transparent within-category rankings:
- **Category A (`core_essential`):** FBA `essential_no_growth` in both LB and M9-glucose AND Rousset CRISPRi `essential_strong_defect` (`score < -3`) in both media; ranked by most negative mean CRISPRi score.
- **Category B (`condition_specific_m9`):** FBA `essential_no_growth` + CRISPRi `essential_strong_defect` in M9-glucose AND FBA `no_substantial_effect` + CRISPRi `no_substantial_defect` (`score > -1`) in LB; ranked by `(LB score - M9 score)` contrast.
- **Category C1 (`disagreement_model_dispensable_exp_defect`):** FBA `no_substantial_effect` in both media AND CRISPRi `essential_strong_defect` in both media; ranked by most negative mean CRISPRi score.
- **Category C2 (`disagreement_model_essential_exp_no_defect`):** FBA `essential_no_growth` in both media AND CRISPRi `no_substantial_defect` in both media; ranked by highest mean CRISPRi score.
- **Category D (`non_essential_redundant_gpr`):** FBA `no_substantial_effect` and CRISPRi `no_substantial_defect` in both media with at least one `isoenzymes_or` GPR rule; ranked by proximity of mean CRISPRi score to `0.0` (with panel selection prioritizing well-annotated central-carbon pathways).

Selection was guided by biological interpretability, clear GPR/pathway context, clean locus mapping, and verified CDS reading frames in `NC_000913.3.gbff`, without forcing equal counts where candidate pool sizes differed markedly.

## 2. Candidate Screening Results

| Screening Category | Pool Size | Selected in Final Panel |
| --- | ---: | ---: |
| A. Core essential (both media, model + experiment) | 74 | 2 |
| B. Condition-specific (M9-glucose essential, LB neutral) | 57 | 2 |
| C1. Disagreement (model dispensable, experimental strong defect) | 31 | 1 |
| C2. Disagreement (model essential, experimental neutral) | 7 | 1 |
| D. Non-essential with OR-rule GPR / candidate redundancy | 298 | 2 |

## 3. Ranked Candidate Shortlist (Top 5 per Category)

> **Note:** Where the final panel selects a gene outside the raw score top-5 (`fbaA` rank 15/31; `pfkB` rank 13/298; `talB` rank 239/298), selection prioritized central-carbon pathway clarity (`Glycolysis/Gluconeogenesis`, `Pentose Phosphate Pathway`) and well-characterized `OR`-rule isozyme pairs over raw numerical score alone.

| Category | Rank | Locus Tag | Symbol | Exp LB | Exp M9 | Mod LB Rel | Mod M9 Rel | GPR Categories | Selected |
| --- | ---: | --- | --- | ---: | ---: | ---: | ---: | --- | --- |
| `core_essential` | 1 | `b0179` | `lpxD` | -9.781 | -9.251 | 0.000 | 0.000 | `single_gene` | Yes |
| `core_essential` | 2 | `b2585` | `pssA` | -8.929 | -8.871 | 0.000 | 0.000 | `single_gene` | No |
| `core_essential` | 3 | `b3648` | `gmk` | -9.170 | -8.607 | 0.000 | 0.000 | `single_gene` | No |
| `core_essential` | 4 | `b3967` | `murI` | -8.863 | -8.805 | 0.000 | 0.000 | `single_gene` | Yes |
| `core_essential` | 5 | `b1093` | `fabG` | -8.775 | -8.177 | 0.000 | 0.000 | `single_gene` | No |
| `condition_specific_m9` | 1 | `b3771` | `ilvD` | 0.021 | -9.137 | 1.000 | 0.000 | `single_gene` | Yes |
| `condition_specific_m9` | 2 | `b3770` | `ilvE` | -0.036 | -9.127 | 1.000 | 0.000 | `isoenzymes_or;single_gene` | No |
| `condition_specific_m9` | 3 | `b0523` | `purE` | -0.348 | -9.230 | 1.000 | 0.000 | `single_gene` | Yes |
| `condition_specific_m9` | 4 | `b2764` | `cysJ` | -0.102 | -8.575 | 1.000 | 0.000 | `complex_and;mixed_and_or` | No |
| `condition_specific_m9` | 5 | `b4005` | `purD` | 0.027 | -8.088 | 1.000 | 0.000 | `single_gene` | No |
| `disagreement_model_dispensable_exp_defect` | 1 | `b3640` | `dut` | -8.867 | -8.808 | 1.000 | 1.000 | `isoenzymes_or` | No |
| `disagreement_model_dispensable_exp_defect` | 2 | `b2411` | `ligA` | -8.198 | -9.025 | 1.000 | 1.000 | `isoenzymes_or` | No |
| `disagreement_model_dispensable_exp_defect` | 3 | `b3385` | `gph` | -8.317 | -8.580 | 1.000 | 1.000 | `single_gene` | No |
| `disagreement_model_dispensable_exp_defect` | 4 | `b0474` | `adk` | -8.517 | -7.982 | 0.999 | 1.000 | `isoenzymes_or;single_gene` | No |
| `disagreement_model_dispensable_exp_defect` | 5 | `b1097` | `yceG` | -8.586 | -7.016 | 1.000 | 1.000 | `isoenzymes_or` | No |
| `disagreement_model_essential_exp_no_defect` | 1 | `b3040` | `zupT` | -0.031 | 0.122 | 0.000 | 0.000 | `isoenzymes_or;single_gene` | No |
| `disagreement_model_essential_exp_no_defect` | 2 | `b2687` | `luxS` | 0.046 | 0.005 | 0.000 | 0.000 | `single_gene` | Yes |
| `disagreement_model_essential_exp_no_defect` | 3 | `b4040` | `ubiA` | -0.161 | 0.028 | 0.000 | 0.000 | `single_gene` | No |
| `disagreement_model_essential_exp_no_defect` | 4 | `b3196` | `yrbG` | -0.348 | -0.143 | 0.000 | 0.000 | `single_gene` | No |
| `disagreement_model_essential_exp_no_defect` | 5 | `b3729` | `glmS` | 0.015 | -0.547 | 0.000 | 0.000 | `single_gene` | No |
| `non_essential_redundant_gpr` | 1 | `b1278` | `pgpB` | -0.017 | 0.017 | 1.000 | 1.000 | `isoenzymes_or;single_gene` | No |
| `non_essential_redundant_gpr` | 2 | `b3125` | `garR` | -0.147 | 0.141 | 1.000 | 1.000 | `isoenzymes_or` | No |
| `non_essential_redundant_gpr` | 3 | `b3715` | `yieH` | -0.010 | 0.017 | 1.000 | 1.000 | `isoenzymes_or` | No |
| `non_essential_redundant_gpr` | 4 | `b1216` | `chaA` | -0.019 | 0.012 | 1.000 | 1.000 | `isoenzymes_or;single_gene` | No |
| `non_essential_redundant_gpr` | 5 | `b2458` | `eutD` | -0.107 | 0.114 | 1.000 | 1.000 | `isoenzymes_or` | No |

## 4. Final Spotlight Panel (8 Genes)

| # | Locus Tag | Symbol | Category | Exp LB | Exp M9 | Mod LB Rel | Mod M9 Rel | CDS (bp / aa / strand) | Stage 8 DNA |
| ---: | --- | --- | --- | ---: | ---: | ---: | ---: | --- | --- |
| 1 | `b0179` | `lpxD` | `core_essential` | -9.781 | -9.251 | 0.000 | 0.000 | 1026 bp / 341 aa (+) | Proposed |
| 2 | `b3967` | `murI` | `core_essential` | -8.863 | -8.805 | 0.000 | 0.000 | 858 bp / 285 aa (+) | Proposed |
| 3 | `b3771` | `ilvD` | `condition_specific_m9` | 0.021 | -9.137 | 1.000 | 0.000 | 1851 bp / 616 aa (+) | No |
| 4 | `b0523` | `purE` | `condition_specific_m9` | -0.348 | -9.230 | 1.000 | 0.000 | 510 bp / 169 aa (-) | Proposed |
| 5 | `b2925` | `fbaA` | `disagreement_model_dispensable_exp_defect` | -3.939 | -7.487 | 1.000 | 1.000 | 1080 bp / 359 aa (-) | No |
| 6 | `b2687` | `luxS` | `disagreement_model_essential_exp_no_defect` | 0.046 | 0.005 | 0.000 | 0.000 | 516 bp / 171 aa (-) | No |
| 7 | `b1723` | `pfkB` | `non_essential_redundant_gpr` | 0.014 | -0.000 | 1.000 | 1.000 | 930 bp / 309 aa (+) | No |
| 8 | `b0008` | `talB` | `non_essential_redundant_gpr` | -0.264 | -0.025 | 1.000 | 1.000 | 954 bp / 317 aa (+) | No |

## 5. Evidence for Each Selected Gene

### 1. `b0179` (`lpxD`) — UDP-3-O-(3-hydroxymyristoyl)glucosamine N-acyltransferase

- **Selection category:** A. Core essential (both media, model + experiment) (shortlist rank 1 of 74)
- **Experimental CRISPRi evidence:** `MG1655_LB` = `-9.7814` (`essential_strong_defect`); `MG1655_M9` = `-9.2506` (`essential_strong_defect`)
- **Computational FBA evidence:** `LB_aerobic` relative growth = `0.0000` (`essential_no_growth`, `agree_essential`); `M9_glucose_aerobic` relative growth = `0.0000` (`essential_no_growth`, `agree_essential`)
- **Metabolic pathway & GPR context:** Subsystems `Lipopolysaccharide Biosynthesis / Recycling`; 1 reaction(s) [`single_gene`]: `U23GAAT [b0179]`
- **Reaction equation sample:** `U23GAAT: 3hmrsACP_c + u3hga_c --> ACP_c + h_c + u23ga_c`
- **Why selected:** Strongest combined CRISPRi fitness defect among matched core essentials with complete FBA growth loss in both LB and M9-glucose.
- **Biological interpretation:** Single-gene GPR for U23GAAT (lipid A biosynthesis) in the outer-membrane lipopolysaccharide pathway; indispensable in both rich and minimal media.
- **Caveats:** In NC_000913.3, lpxD lies directly upstream of fabZ (b0180) and lpxA (b0181) on the + strand, so CRISPRi knockdown may exert downstream operon polarity in addition to direct lpxD repression.

### 2. `b3967` (`murI`) — glutamate racemase

- **Selection category:** A. Core essential (both media, model + experiment) (shortlist rank 4 of 74)
- **Experimental CRISPRi evidence:** `MG1655_LB` = `-8.8628` (`essential_strong_defect`); `MG1655_M9` = `-8.8046` (`essential_strong_defect`)
- **Computational FBA evidence:** `LB_aerobic` relative growth = `0.0000` (`essential_no_growth`, `agree_essential`); `M9_glucose_aerobic` relative growth = `0.0000` (`essential_no_growth`, `agree_essential`)
- **Metabolic pathway & GPR context:** Subsystems `Cell Envelope Biosynthesis`; 1 reaction(s) [`single_gene`]: `GLUR [b3967]`
- **Reaction equation sample:** `GLUR: glu__D_c <=> glu__L_c`
- **Why selected:** Clean single-reaction peptidoglycan biosynthesis essential gene with strong CRISPRi defect and zero FBA growth in both media.
- **Biological interpretation:** Single-gene GPR for GLUR (glutamate racemase), supplying D-glutamate needed for peptidoglycan cross-linking without an exogenous or metabolic bypass in iML1515.
- **Caveats:** CRISPRi causes transcriptional knockdown rather than a null allele, and D-glutamate is omitted from both the model LB bounds and standard unsupplemented media.

### 3. `b3771` (`ilvD`) — dihydroxy-acid dehydratase

- **Selection category:** B. Condition-specific (M9-glucose essential, LB neutral) (shortlist rank 1 of 57)
- **Experimental CRISPRi evidence:** `MG1655_LB` = `0.0210` (`no_substantial_defect`); `MG1655_M9` = `-9.1365` (`essential_strong_defect`)
- **Computational FBA evidence:** `LB_aerobic` relative growth = `1.0000` (`no_substantial_effect`, `agree_non_essential`); `M9_glucose_aerobic` relative growth = `0.0000` (`essential_no_growth`, `agree_essential`)
- **Metabolic pathway & GPR context:** Subsystems `Valine, Leucine, and Isoleucine Metabolism`; 2 reaction(s) [`single_gene`]: `DHAD1 [b3771]; DHAD2 [b3771]`
- **Reaction equation sample:** `DHAD1: 23dhmb_c --> 3mob_c + h2o_c; DHAD2: 23dhmp_c --> 3mop_c + h2o_c`
- **Why selected:** High-contrast concordant M9-glucose-specific essential gene with neutral behavior in LB in both CRISPRi and FBA.
- **Biological interpretation:** Single-gene GPR for DHAD1/DHAD2 (dihydroxy-acid dehydratase) in de novo branched-chain amino acid synthesis; bypassed by amino acid uptake in LB.
- **Caveats:** Located inside the ilvGMEDA cluster upstream of ilvA (b3772, 3 bp downstream on + strand), so CRISPRi polarity may co-repress downstream ilvA in M9-glucose.

### 4. `b0523` (`purE`) — N(5)-carboxyaminoimidazole ribonucleotide mutase

- **Selection category:** B. Condition-specific (M9-glucose essential, LB neutral) (shortlist rank 3 of 57)
- **Experimental CRISPRi evidence:** `MG1655_LB` = `-0.3483` (`no_substantial_defect`); `MG1655_M9` = `-9.2299` (`essential_strong_defect`)
- **Computational FBA evidence:** `LB_aerobic` relative growth = `1.0000` (`no_substantial_effect`, `agree_non_essential`); `M9_glucose_aerobic` relative growth = `0.0000` (`essential_no_growth`, `agree_essential`)
- **Metabolic pathway & GPR context:** Subsystems `Purine and Pyrimidine Biosynthesis`; 1 reaction(s) [`single_gene`]: `AIRC3 [b0523]`
- **Reaction equation sample:** `AIRC3: 5aizc_c <=> 5caiz_c`
- **Why selected:** Largest negative M9-glucose CRISPRi defect among concordant M9-specific essentials, contrasting with near-neutral growth in LB.
- **Biological interpretation:** Single-gene GPR for AIRC3 in de novo purine biosynthesis; bypassed by exogenous purine nucleobase/nucleoside salvage in LB but strictly required in M9-glucose.
- **Caveats:** Transcribed on the - strand directly upstream of purK (b0522, 4 bp overlap), so CRISPRi knockdown can simultaneously affect both purE and purK in the purEK operon.

### 5. `b2925` (`fbaA`) — fructose-bisphosphate aldolase class II

- **Selection category:** C1. Disagreement (model dispensable, experimental strong defect) (shortlist rank 15 of 31)
- **Experimental CRISPRi evidence:** `MG1655_LB` = `-3.9386` (`essential_strong_defect`); `MG1655_M9` = `-7.4869` (`essential_strong_defect`)
- **Computational FBA evidence:** `LB_aerobic` relative growth = `1.0000` (`no_substantial_effect`, `disagree_model_dispensable_exp_defect`); `M9_glucose_aerobic` relative growth = `1.0000` (`no_substantial_effect`, `disagree_model_dispensable_exp_defect`)
- **Metabolic pathway & GPR context:** Subsystems `Glycolysis/Gluconeogenesis;Pentose Phosphate Pathway`; 2 reaction(s) [`isoenzymes_or;single_gene`]: `FBA [b2925 or b2097]; FBA3 [b2925]`
- **Reaction equation sample:** `FBA: fdp_c <=> dhap_c + g3p_c; FBA3: s17bp_c <=> dhap_c + e4p_c`
- **Why selected:** Central glycolysis enzyme predicted fully dispensable in both media by FBA yet strongly defective by CRISPRi, especially in M9-glucose.
- **Biological interpretation:** FBA models reaction FBA via an OR rule (b2925 or b2097 [fbaB]), allowing unconstrained flux rerouting through class I aldolase fbaB even though fbaA provides dominant glycolytic capacity in vivo.
- **Caveats:** Downstream - strand neighbor mscS (b2924) shows no CRISPRi defect, making operon polarity an unlikely sole explanation; illustrates absent transcriptional/kinetic limits in FBA.

### 6. `b2687` (`luxS`) — S-ribosylhomocysteine lyase

- **Selection category:** C2. Disagreement (model essential, experimental neutral) (shortlist rank 2 of 7)
- **Experimental CRISPRi evidence:** `MG1655_LB` = `0.0461` (`no_substantial_defect`); `MG1655_M9` = `0.0053` (`no_substantial_defect`)
- **Computational FBA evidence:** `LB_aerobic` relative growth = `0.0000` (`essential_no_growth`, `disagree_model_essential_exp_no_defect`); `M9_glucose_aerobic` relative growth = `0.0000` (`essential_no_growth`, `disagree_model_essential_exp_no_defect`)
- **Metabolic pathway & GPR context:** Subsystems `Methionine Metabolism`; 1 reaction(s) [`single_gene`]: `RHCCE [b2687]`
- **Reaction equation sample:** `RHCCE: rhcys_c --> dhptd_c + hcys__L_c`
- **Why selected:** Cleanest model-essential / experimentally neutral disagreement (CRISPRi near zero in both media while FBA predicts zero growth).
- **Biological interpretation:** Single-gene GPR for RHCCE (S-ribosylhomocysteine cleavage); because intermediate rhcys_c has no alternate sink or export in iML1515, steady-state mass balance (Sv = 0) blocks methylation-linked SAH turnover and halts biomass.
- **Caveats:** Genomically isolated from essential neighbors; in vivo viability may reflect metabolite dilution/export not modeled at steady state or incomplete CRISPRi depletion.

### 7. `b1723` (`pfkB`) — 6-phosphofructokinase 2

- **Selection category:** D. Non-essential with OR-rule GPR / candidate redundancy (shortlist rank 13 of 298)
- **Experimental CRISPRi evidence:** `MG1655_LB` = `0.0142` (`no_substantial_defect`); `MG1655_M9` = `-0.0002` (`no_substantial_defect`)
- **Computational FBA evidence:** `LB_aerobic` relative growth = `1.0000` (`no_substantial_effect`, `agree_non_essential`); `M9_glucose_aerobic` relative growth = `1.0000` (`no_substantial_effect`, `agree_non_essential`)
- **Metabolic pathway & GPR context:** Subsystems `Glycolysis/Gluconeogenesis`; 1 reaction(s) [`isoenzymes_or`]: `PFK [b3916 or b1723]`
- **Reaction equation sample:** `PFK: atp_c + f6p_c --> adp_c + fdp_c + h_c`
- **Why selected:** Asymmetric glycolytic OR-rule pair: pfkB is dispensable in both model and experiment while its isozyme partner pfkA (b3916) shows an M9 CRISPRi defect.
- **Biological interpretation:** PFK carries GPR 'b3916 or b1723' (pfkA or pfkB). Loss of minor isozyme pfkB leaves flux through pfkA intact, whereas pfkA deletion reveals asymmetric in vivo dominance.
- **Caveats:** Dispensability of pfkB alone does not prove symmetric mutual compensation, as demonstrated by pfkA's strong experimental defect in M9-glucose despite FBA predicting relative growth 1.0.

### 8. `b0008` (`talB`) — transaldolase B

- **Selection category:** D. Non-essential with OR-rule GPR / candidate redundancy (shortlist rank 239 of 298)
- **Experimental CRISPRi evidence:** `MG1655_LB` = `-0.2639` (`no_substantial_defect`); `MG1655_M9` = `-0.0252` (`no_substantial_defect`)
- **Computational FBA evidence:** `LB_aerobic` relative growth = `1.0000` (`no_substantial_effect`, `agree_non_essential`); `M9_glucose_aerobic` relative growth = `1.0000` (`no_substantial_effect`, `agree_non_essential`)
- **Metabolic pathway & GPR context:** Subsystems `Pentose Phosphate Pathway`; 1 reaction(s) [`isoenzymes_or`]: `TALA [b0008 or b2464]`
- **Reaction equation sample:** `TALA: g3p_c + s7p_c <=> e4p_c + f6p_c`
- **Why selected:** Symmetric Pentose Phosphate Pathway OR-rule pair (talB or talA) where both isozymes are individually neutral in FBA and CRISPRi across both media.
- **Biological interpretation:** TALA carries GPR 'b0008 or b2464' (talB or talA), allowing non-oxidative PPP transaldolase activity to proceed via the alternate isozyme or redistributed PPP/glycolytic flux.
- **Caveats:** Single-gene non-essentiality in both model and CRISPRi is consistent with isozyme or pathway buffering, but double-knockout or flux data would be needed to prove redundancy.

## 6. Proposed Stage 8 DNA Mutation Candidates (3 Genes)

The following Spotlight Panel members are selected for Stage 8 DNA-to-protein mutation demonstrations (silent, missense, nonsense, and frameshift), based on confirmed essential or M9-specific roles and verified `transl_table=11` CDS annotations in `NC_000913.3.gbff`:

- **`b0179` (`lpxD`, core_essential):** `1026` bp (`341` aa, strand `+`, start `ATG`, `translation_matches_genbank=True`). Core essential (+ strand, 1,026 bp / 341 aa, ATG start, exact GenBank translation); well-suited for silent, missense, nonsense, and frameshift mutation demonstrations.
- **`b3967` (`murI`, core_essential):** `858` bp (`285` aa, strand `+`, start `ATG`, `translation_matches_genbank=True`). Core essential (+ strand, 858 bp / 285 aa, ATG start, exact GenBank translation); compact single-gene coding sequence ideal for Stage 8 mutation experiments.
- **`b0523` (`purE`, condition_specific_m9):** `510` bp (`169` aa, strand `-`, start `ATG`, `translation_matches_genbank=True`). M9-specific essential (- strand, 510 bp / 169 aa, ATG start, exact GenBank translation); compact CDS that also exercises reverse-complement strand translation in Biopython.

## 7. Limitations and Unresolved Questions

1. **CRISPRi repression is not physical deletion:** Rousset et al. scores measure sgRNA-targeted transcriptional knockdown; residual enzyme expression can allow growth even for FBA-essential steps, while **operon polarity** can produce strong defects for genes upstream of essential co-transcribed loci (noted explicitly for `lpxD`, `purE`, and `ilvD`).
2. **Unweighted `OR` rules in iML1515:** Boolean isozyme rules (e.g., `fbaA or fbaB`; `pfkA or pfkB`; `talB or talA`) treat isoenzymes as interchangeable at steady state without enzyme kinetics or regulatory expression constraints.
3. **Non-essentiality does not prove functional compensation:** Dispensability of `pfkB` or `talB` in single-gene screens is consistent with buffering by an alternate enzyme or pathway, but only double-knockout or flux measurements could confirm redundancy experimentally.
4. **Steady-state mass balance artifacts:** Under `Sv = 0`, any un-exported or un-sunk metabolic intermediate (`rhcys_c` for `luxS`) forces FBA growth to zero even if non-steady-state dilution or unmodeled clearance tolerates loss *in vivo*.
5. **Scope boundary:** Stage 7 covers candidate prioritization and selection only; downstream DNA mutagenesis, RNA secondary-structure folding, and poorly characterized gene profiling are documented separately in Stages 8–10.

## 8. Generated Stage 7 Outputs

- `results/tables/spotlight_candidate_shortlist.csv`
- `results/tables/spotlight_panel.csv`
- `results/reports/stages/stage_07_spotlight_panel_report.md`
