# Genome-to-Phenotype Computational Modelling in *Escherichia coli* K-12 MG1655

This study evaluates how accurately the **`iML1515`** genome-scale metabolic model predicts single-gene knockout growth phenotypes in *Escherichia coli* K-12 MG1655 across rich (`LB`) and minimal (`M9-glucose`) aerobic environments relative to genome-wide CRISPRi fitness measurements (Rousset et al., 2021). Combining constraint-based Flux Balance Analysis (FBA), stratified Boolean gene–protein–reaction (GPR) auditing, and chromosomal operon-polarity analysis isolates why model–experiment concordance improves from `LB` to `M9-glucose` and where stoichiometric assumptions or knockdown polarity diverge from *in vivo* fitness. Targeted DNA coding-sequence mutagenesis (`lpxD`, `murI`, `purE`), small-RNA secondary-structure folding (`micA`, `ryhB`), and functional profiling of uncharacterized essential-screen loci (`yqgE`, `ybeD`) link network-level predictions to sequence and structural features.

> **Central Research Question:** How accurately can the `iML1515` genome-scale metabolic model predict single-gene knockout growth effects in *E. coli* K-12 MG1655 across distinct nutrient environments, and which GPR structures, metabolic assumptions, or genomic-context factors explain systematic discrepancies?

### Highlights & Principal Quantitative Findings

- **Model vs. CRISPRi Benchmarking (`n = 1,298` matched protein-coding CDS per medium):** Using binary thresholds (`FBA relative_growth < 1e-6` vs. `CRISPRi score < -3.0`), `iML1515` achieves **Precision `0.7843`**, **Recall `0.5479`**, **Specificity `0.9809`**, and **Balanced Accuracy `0.7644`** in `LB_aerobic` (`80 TP, 22 FP, 1,130 TN, 66 FN`), rising in `M9_glucose_aerobic` to **Precision `0.7938`**, **Recall `0.6814`**, **Specificity `0.9627`**, and **Balanced Accuracy `0.8221`** (`154 TP, 40 FP, 1,032 TN, 72 FN`).
- **Metabolic Essentiality Across Conditions (`n = 1,515` biological genes):** Wild-type FBA growth increases from `0.876997 h^-1` (`M9_glucose_aerobic`) to `2.147542 h^-1` (`LB_aerobic`), with `103` genes predicted core essential in both media and `92` uniquely model-essential in `M9_glucose_aerobic` (predominantly *de novo* amino-acid and nucleotide biosynthesis).
- **Boolean GPR Stratification:** Genes restricted to `single_gene` rules (`n = 502`) achieve the highest balanced accuracy (`0.8348` LB, `0.8910` M9), whereas genes participating exclusively in `isoenzymes_or` reactions (`n = 260`) yield `0` FBA-essential predictions (`recall = 0.0000`, precision undefined) despite `13` (LB) and `19` (M9) strong CRISPRi defects.
- **Downstream Operon-Polarity Context:** Approximately `29%` of discordant model-dispensable / experimentally strongly defective genes (`19/65 = 29.2%` LB; `20/69 = 29.0%` M9) precede a strongly defective same-strand downstream neighbor within `100 bp`, compared with `37.5%` (`30/80` LB) and `37.0%` (`57/154` M9) among concordant essential genes (`OR = 0.69, p = 0.38` LB; `OR = 0.69, p = 0.29` M9), indicating no enrichment among false negatives relative to concordant essentials.

![Stage 6 experimental benchmarking confusion matrices](results/figures/overview/experimental_validation.png)
*Figure 1. Row-normalized 3×4 phenotype confusion matrices and binary essentiality metrics comparing steady-state `iML1515` FBA single-gene deletions against Rousset et al. (2021) MG1655 CRISPRi fitness scores across `LB` (`n = 1,298`, left) and `M9-glucose` (`n = 1,298`, right). Because CRISPRi measures transcriptional repression rather than physical gene deletion, mismatches reflect both FBA modelling idealizations and knockdown dynamics.*

![Stage 5 genome-scale single-gene knockout summary](results/figures/overview/knockout_sweep_summary.png)
*Figure 2. Predicted growth phenotypes across all `1,515` biological genes in `iML1515` (`s0001` excluded) under `LB_aerobic` and `M9_glucose_aerobic` (left) and cross-condition transitions (right). Values denote steady-state FBA model predictions (`BIOMASS_Ec_iML1515_core_75p37M`), not experimentally measured knockout viability.*

---

## 1. Research Motivation, Scope, and Strain Precision

Constraint-based genome-scale metabolic models (GEMs) map annotated enzyme-coding genes to cellular biomass synthesis via stoichiometric mass balance ($S v = 0$) and Boolean GPR logic. However, static stoichiometric networks omit transcriptional regulation, enzyme kinetics, operon co-transcription, and non-metabolic gene functions. Benchmarking *E. coli* K-12 MG1655 model predictions against MG1655-specific CRISPRi screens quantifies where constraint-based deletion models succeed and clarifies how Boolean isoenzymes, medium simplifications, and CRISPRi knockdown artifacts contribute to disagreement.

- **In scope:** Reference genome characterization (`NC_000913.3`), SBML model quality auditing and AST-based GPR classification (`iML1515`), MG1655 CRISPRi fitness dataset curation, `LB` and `M9-glucose` baseline and 1,515-gene knockout FBA sweeps, quantitative benchmarking across GPR tiers and downstream polarity context, spotlight selection, *in silico* CDS mutagenesis (`lpxD`, `murI`, `purE`), thermodynamic sRNA folding (`micA`, `ryhB`), and functional profiling of uncharacterized loci (`yqgE`, `ybeD`).
- **Out of scope:** Wet-lab experiments, strain engineering, molecular docking, machine learning / deep learning models, drug-target discovery, and cross-species comparative genomics.
- **Strain fidelity:** All genome, metabolic model, and CRISPRi datasets correspond to *E. coli* K-12 MG1655 (`NC_000913.3` / `GCF_000005845.2`). Distinct K-12 derivatives such as BW25113 (Keio deletion background) are never substituted or treated as interchangeable.

---

## 2. Unified Computational Workflow (Stages 1–10)

| Stage | Analysis Module | Scope & Key Outputs | Guide | Detailed Report |
| --- | --- | --- | --- | --- |
| **Stage 1** | Reference genome characterization | `NC_000913.3` validation (`4,641,652` bp), nucleotide composition, 10 kb GC skew, 3-mers, `4,651` unique loci | [Stage 1 Guide](docs/stages/stage_01_genome_characterization.md) | [Stage 1 Report](results/reports/stages/stage_01_genome_characterization_report.md) |
| **Stage 2** | Metabolic model & genome mapping | `iML1515` (`1,516` genes, `2,712` rxns, `1,877` mets), AST GPR audit, `12` metabolic areas, `1,514/1,516` locus map | [Stage 2 Guide](docs/stages/stage_02_metabolic_model_analysis.md) | [Stage 2 Report](results/reports/stages/stage_02_metabolic_model_report.md) |
| **Stage 3** | Experimental CRISPRi processing | Rousset et al. (2021) MG1655 `Table S4` extraction, duplicate/`NaN`/RNA filtering (`3,272` usable CDS) | [Stage 3 Guide](docs/stages/stage_03_rousset_data_processing.md) | [Stage 3 Note](results/reports/stages/stage_03_rousset_data_note.md) |
| **Stage 4** | Growth media & baseline FBA | `M9_glucose_aerobic` (`0.876997 h^-1`) and `LB_aerobic` (`2.147542 h^-1`) uptake constraints | [Stage 4 Guide](docs/stages/stage_04_growth_media_fba.md) | [Stage 4 Report](results/reports/stages/stage_04_growth_media_report.md) |
| **Stage 5** | Genome-scale knockout sweep | Independent FBA deletions for all `1,515` biological `iML1515` genes (excluding `s0001`) | [Stage 5 Guide](docs/stages/stage_05_knockout_sweep.md) | [Stage 5 Report](results/reports/stages/stage_05_knockout_sweep_report.md) |
| **Stage 6** | Experimental benchmarking & error audit | Primary `locus_tag` join (`n = 1,298`), confusion matrices, **GPR stratification**, **operon-polarity audit** | [Stage 6 Guide](docs/stages/stage_06_experimental_benchmarking.md) | [Stage 6 Report](results/reports/stages/stage_06_experimental_comparison_report.md) & [GPR/Polarity Supplement](results/reports/stages/stage_06_gpr_and_polarity_report.md) |
| **Stage 7** | Evidence-based spotlight panel | Ranked screening and selection of 8 loci spanning essential, M9-specific, discordant, and `OR`-rule classes | [Stage 7 Guide](docs/stages/stage_07_spotlight_panel.md) | [Stage 7 Report](results/reports/stages/stage_07_spotlight_panel_report.md) |
| **Stage 8** | DNA-to-protein sequence mutations | `12` verified CDS variants (silent, missense, nonsense, 1-bp frameshift) in `lpxD`, `murI`, `purE` | [Stage 8 Guide](docs/stages/stage_08_dna_mutation_experiments.md) | [Stage 8 Report](results/reports/stages/stage_08_dna_mutation_report.md) |
| **Stage 9** | Small-RNA thermodynamic folding | `ViennaRNA` MFE & ensemble analysis of terminator-stem, compensatory, and loop variants in `micA` and `ryhB` | [Stage 9 Guide](docs/stages/stage_09_rna_folding_experiments.md) | [Stage 9 Report](results/reports/stages/stage_09_rna_folding_report.md) |
| **Stage 10** | Uncharacterized gene profiling | Tiered screening (`337` unknown/DUF CDS) and multi-database profiles for `yqgE` (`b2948`) & `ybeD` (`b0631`) | [Stage 10 Guide](docs/stages/stage_10_unknown_gene_investigation.md) | [Stage 10 Report](results/reports/stages/stage_10_unknown_gene_report.md) |

---

## 3. Data Sources & Main Methodology

- **Reference Genome (`NC_000913.3` / `U00096.3`):** Retrieved from NCBI RefSeq (`4,641,652` bp, `50.7907%` GC, `4,651` unique loci, `4,308` CDS entries including `18` pseudogene-flagged CDS). Sequence composition and sliding-window GC skew `(G - C) / (G + C)` (`10,000` bp windows) are parsed with Biopython.
- **Metabolic Model (`iML1515`, Monk et al., 2017):** Loaded unmodified from BiGG `iML1515.xml` (`1,516` genes including spontaneous pseudo-gene `s0001`, `2,712` reactions, `1,877` metabolites across `c`, `p`, and `e` compartments) with read-only subsystem labels from `iML1515.json`. COBRApy's AST parser classifies all reactions (`2,266` with GPR rules: `1,302` `single_gene`, `221` `complex_and`, `651` `isoenzymes_or`, `92` `mixed_and_or`, plus `446` `no_gpr`). Exact `locus_tag` matching maps `1,514 / 1,516` (`99.87%`) model entries to `NC_000913.3`, leaving `s0001` and `b4104` (`phnE` reference pseudogene split) unmapped.
- **Experimental CRISPRi Dataset (Rousset et al., 2021):** `MG1655_LB` and `MG1655_M9` median sgRNA fitness scores extracted from `Table S4` (`3,424` rows). Filtering non-targeting controls (`1`), non-coding RNAs (`147`), duplicate CDS isoforms (`b0470` `dnaX`), and missing values (`b1210`, `b1212`, `b3560`) yields **`3,272` usable unique CDS measurements** per medium, categorized as `essential_strong_defect` (`score < -3.0`), `intermediate_effect` (`-3.0 <= score <= -1.0`), or `no_substantial_defect` (`> -1.0`).
- **Flux Balance Analysis & Benchmarking Thresholds:** Steady-state growth maximizes `BIOMASS_Ec_iML1515_core_75p37M` under `M9_glucose_aerobic` (`EX_glc__D_e` uptake `10.0 mmol/gDW/h`) and defined `LB_aerobic` monomeric nutrient bounds (`20` amino acids, nucleobases/nucleosides, vitamins, `0.0` glucose). Single-gene deletions exclude `s0001` and classify relative growth $r = v_{\mathrm{KO}}/v_{\mathrm{WT}}$ (`< 1e-6` essential, `< 0.5` strong impairment, `< 0.95` moderate impairment, `>= 0.95` no substantial effect).

---

## 4. Key Findings

### 4.1 Benchmarking by Condition & Boolean GPR Category (`Stage 6`)

Across the `1,298` matched protein-coding CDS loci (`217` model genes unmatched/missing; `1,974` usable CRISPRi CDS absent from `iML1515`), condition-specific nutrient availability shifts overall recall (`0.5479` LB vs. `0.6814` M9) alongside `244` loci changing category across media (`57` concordant M9-specific essentials such as `ilvD`, `purE`, `thrBC`, `leuACD`).

Stratifying the `1,298` matched loci by gene-level GPR category ([gpr_category_evaluation.csv](results/tables/gpr_category_evaluation.csv)) explains a substantial share of false negatives:

| Medium | Primary GPR Tier | `n` | TP | FP | TN | FN | Precision | Recall | Specificity | Balanced Acc. | Status |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `LB_aerobic` | `single_gene` | 502 | 61 | 20 | 397 | 24 | 0.7531 | 0.7176 | 0.9520 | 0.8348 | `sufficient` |
| `LB_aerobic` | `complex_and` | 210 | 13 | 1 | 187 | 9 | 0.9286 | 0.5909 | 0.9947 | 0.7928 | `sufficient` |
| `LB_aerobic` | `mixed_and_or` | 152 | 5 | 0 | 141 | 6 | 1.0000 | 0.4545 | 1.0000 | 0.7273 | `sufficient` |
| `LB_aerobic` | `isoenzymes_or` | 260 | 0 | 0 | 247 | 13 | NA | 0.0000 | 1.0000 | 0.5000 | `degenerate_class_distribution` |
| `LB_aerobic` | `isoenzymes_or;single_gene` | 91 | 1 | 1 | 79 | 10 | 0.5000 | 0.0909 | 0.9875 | 0.5392 | `sufficient` |
| `LB_aerobic` | `complex_and;mixed_and_or` | 64 | 0 | 0 | 62 | 2 | NA | 0.0000 | 1.0000 | 0.5000 | `degenerate_class_distribution` |
| `LB_aerobic` | `other_multi_gpr_pleiotropic` | 19 | 0 | 0 | 17 | 2 | NA | 0.0000 | 1.0000 | 0.5000 | `degenerate_class_distribution` |
| `M9_glucose_aerobic` | `single_gene` | 502 | 116 | 26 | 340 | 20 | 0.8169 | 0.8529 | 0.9290 | 0.8910 | `sufficient` |
| `M9_glucose_aerobic` | `complex_and` | 210 | 23 | 8 | 165 | 14 | 0.7419 | 0.6216 | 0.9538 | 0.7877 | `sufficient` |
| `M9_glucose_aerobic` | `mixed_and_or` | 152 | 6 | 1 | 136 | 9 | 0.8571 | 0.4000 | 0.9927 | 0.6964 | `sufficient` |
| `M9_glucose_aerobic` | `isoenzymes_or` | 260 | 0 | 0 | 241 | 19 | NA | 0.0000 | 1.0000 | 0.5000 | `degenerate_class_distribution` |
| `M9_glucose_aerobic` | `isoenzymes_or;single_gene` | 91 | 5 | 4 | 74 | 8 | 0.5556 | 0.3846 | 0.9487 | 0.6667 | `sufficient` |
| `M9_glucose_aerobic` | `complex_and;mixed_and_or` | 64 | 2 | 0 | 60 | 2 | 1.0000 | 0.5000 | 1.0000 | 0.7500 | `sufficient` |
| `M9_glucose_aerobic` | `other_multi_gpr_pleiotropic` | 19 | 2 | 1 | 16 | 0 | 0.6667 | 1.0000 | 0.9412 | 0.9706 | `sufficient` |

*Exact pleiotropic signatures (`n = 1..7`, flagged as `insufficient_small_sample`) are itemized separately under `scope = exact_gpr_signature` in `results/tables/gpr_category_evaluation.csv`.* Under a Boolean `OR` rule, single-gene deletion can leave an alternative enzyme branch available (`model+ = 0` for `isoenzymes_or`, yielding `precision = NA` and `recall = 0.0000`), which is a structural limitation of this modelling approach; zero recall must not be interpreted as evidence that these genes are biologically non-essential.

![Stratified FBA performance by GPR category](results/figures/overview/gpr_category_performance.png)
*Figure 3. Stratified binary essentiality metrics across Boolean GPR categories in `LB_aerobic` (left) and `M9_glucose_aerobic` (right). Pure `single_gene` loci achieve the highest balanced accuracy, whereas `isoenzymes_or` rules leave precision undefined (`NA`) and recall at zero due to structural Boolean `OR` buffering rather than biological dispensability.*

### 4.2 Operon-Polarity Context (`Stage 6`)

To evaluate whether genomic operon context explains false negatives (`disagree_model_dispensable_exp_defect`), matched loci are annotated with an operational genomic-context risk indicator: whether the immediate downstream locus in `NC_000913.3` on the same strand lies within `<= 100 bp` and shows CRISPRi `score < -3.0` in the matched medium ([operon_polarity_summary.csv](results/tables/operon_polarity_summary.csv)). Proximity and strand orientation alone do not establish operon membership, co-transcription, or causal polarity.

- **Primary comparison (`false negatives vs. concordant essential genes`):** Approximately `29%` of model-dispensable but experimentally strongly defective genes (`19/65 = 29.2%`, 95% CI `[19.6%, 41.2%]` in LB; `20/69 = 29.0%`, 95% CI `[19.6%, 40.6%]` in M9-glucose—including individual examples such as `yceG` `b1097` and `gph` `b3385`) have a strongly defective same-strand downstream neighbour within `100 bp`. However, the corresponding proportion among concordant essential genes (`agree_essential`) is approximately `37%` in both media (`30/80 = 37.5%`, 95% CI `[27.7%, 48.5%]` LB; `57/154 = 37.0%`, 95% CI `[29.8%, 44.9%]` M9-glucose; two-sided Fisher's exact `OR = 0.69, p = 0.38` in LB; `OR = 0.69, p = 0.29` in M9). The comparison does not demonstrate enrichment among false negatives. These results cannot establish that operon polarity explains the observed false negatives, nor rule out polarity as a contributing factor in individual cases.
- **Descriptive observation (`concordant non-essential genes`):** Among `agree_non_essential` loci, only `1.0%` (`11/1,053`) in LB and `1.2%` (`12/960`) in M9 carry the proximity indicator (`3.6%` and `6.5%` across all non-discordant loci). Because essential genes cluster together in functional bacterial operons regardless of FBA accuracy, concordant non-essential genes are not an appropriate primary control for testing whether polarity distinguishes false negatives from true positives.

![Operon-polarity context analysis](results/figures/overview/operon_polarity_analysis.png)
*Figure 4. Genomic-context operon-polarity risk indicator proportions with 95% Wilson confidence intervals at `<= 100 bp` (left) and cutoff sensitivity across `<= 50 bp` to any same-strand adjacent locus comparing false negatives against concordant essential genes (right).*

### 4.3 Connecting DNA Mutations (`Stage 8`) & sRNA Folding (`Stage 9`) to Metabolic Modelling

Eight spotlight loci selected in Stage 7 (`lpxD`, `murI`, `ilvD`, `purE`, `fbaA`, `luxS`, `pfkB`, `talB`) ground detailed molecular case studies:

| Gene (`Locus`) | `iML1515` Model KO Class | Rousset Score (LB / M9) | Mutation Classes Examined (`Stage 8`) | Predicted Sequence / Polypeptide Consequence |
| --- | --- | --- | --- | --- |
| `lpxD` (`b0179`, `+`) | Core essential (`0.000` LB & M9) | `-9.78` / `-9.25` | `silent` (`c.30G>A`), `missense` (`c.46G>A`), `nonsense` (`c.31C>T`), `frameshift` (`c.58delG`) | `341` aa unchanged (`A10A`), `E16K` substitution (`341` aa), or truncated `10` / `50` aa |
| `murI` (`b3967`, `+`) | Core essential (`0.000` LB & M9) | `-8.86` / `-8.80` | `silent` (`c.30A>G`), `missense` (`c.41C>A`), `nonsense` (`c.55G>T`), `frameshift` (`c.70delG`) | `285` aa unchanged (`T10T`), `A14E` substitution (`285` aa), or truncated `18` / `123` aa |
| `purE` (`b0523`, `-`) | M9-specific essential (`1.000` LB / `0.000` M9) | `-0.35` / `-9.23` | `silent` (`c.33C>T`), `missense` (`c.55G>A`), `nonsense` (`c.70C>T`), `frameshift` (`c.46delT`) | `169` aa unchanged (`A11A`), `D19N` substitution (`169` aa), or truncated `23` / `32` aa |

These coding-sequence experiments connect binary `iML1515` gene deletions back to genetic variant classes—showing how nonsense and frameshift alleles remove `56%`–`97%` of native coding length while synonymous mutations preserve the polypeptide—without treating *in silico* translations as experimental validation of *in vivo* fitness.

In **Stage 9**, `micA` (`b4442`, `+`, `73` nt, WT MFE `-20.50` kcal/mol) and `ryhB` (`b4451`, `-`, `95` nt, WT MFE `-24.10` kcal/mol) illustrate sequence-to-structure sensitivity in non-coding regulatory RNAs excluded from stoichiometric GEMs (`ryhB` also shows an intermediate M9 CRISPRi score `-1.219`). Targeted substitutions in the predicted 3' terminator stems (`micA` `53C-66G`; `ryhB` `71C-85G`) increase MFE (`+4.40` to `+6.70` kcal/mol) and induce pairing shifts (`bp_distance` `1`–`45`), whereas double compensatory variants restore WT MFE (`+0.00`) and `bp_distance = 0`. These perturbations test predicted structural stems rather than target-mRNA pairing seed regions (such as the 5' *ompA*-pairing site of `MicA`), and restored dot-bracket topology does not establish restored biological regulation.

![Stage 8 DNA and Stage 9 sRNA summary](results/figures/mutations/dna_rna_mutation_summary.png)
*Figure 5. Top (`Stage 8`): Translated polypeptide lengths across silent, missense, nonsense, and frameshift variants in `lpxD`, `murI`, and reverse-strand `purE` (`NC_000913.3` `transl_table=11`). Bottom (`Stage 9`): `ViennaRNA` $\Delta\text{MFE}$ destabilization and base-pair distances across single-arm stem, compensatory double, and loop substitutions in `micA` and `ryhB`.*

### 4.4 Poorly Characterized Essential-Screen Loci Absent from `iML1515` (`Stage 10`)

Screening all `337` `unknown_hypothetical_duf` CDS entries in `NC_000913.3` highlights two conserved genes absent from `iML1515`:
- **`yqgE` (`b2948`, `187` aa, `UniProt P0A8W5`):** Shows a **strong CRISPRi defect in `LB` (`-5.9741`, `< -3.0`)** and an **intermediate defect in `M9-glucose` (`-2.7972`, `-3.0 <= score <= -1.0`)**. Carries `IPR003774`/`PF02622` (AlgH-like) domains, `5,099` UniRef100 homologues, and high-confidence AlphaFold v6 fold (`pLDDT 90.38`), with `0` reviewed Swiss-Prot `FUNCTION` entries. Crucially, `yqgE` sits `0` bp upstream of strongly defective co-directional nuclease `yqgF` (`b2949`, LB `-4.9458`, M9 `-3.0497`), introducing an explicit **operon-polarity caveat**.
- **`ybeD` (`b0631`, `87` aa, `UniProt P0A8J4`):** Shows a **strong CRISPRi defect in `LB` (`-3.2975`, `< -3.0`)** but **no substantial defect in `M9-glucose` (`+0.0033`, `> -1.0`)**. Carries `IPR007454`/`PF04359` domains, `2,612` UniRef100 homologues, and an experimental *E. coli* NMR structure (PDB `1RWU`) sharing structural similarity with allosteric ACT-like regulatory domains, without confirmed *in vivo* biological function.

![Stage 10 unknown gene profiles](results/figures/unknown_genes/unknown_gene_profiles.png)
*Figure 6. Evidence cards for `yqgE` (`b2948`) and `ybeD` (`b0631`), explicitly separating observed annotations, CRISPRi scores, homology, structures, and `NC_000913.3` genomic neighborhoods (solid blue boxes) from unconfirmed hypotheses and interpretation caveats (dashed amber boxes).*

---

## 5. Repository Structure

```text
ecoli-genome-to-phenotype/
├── .github/workflows/        # CI workflows (core tests without ViennaRNA + RNA & lint checks)
├── CITATION.cff
├── LICENSE
├── README.md
├── pyproject.toml
├── requirements.txt
├── docs/
│   ├── overview.md
│   ├── methodology.md
│   ├── data_sources.md
│   ├── research_questions.md
│   ├── references.md
│   └── stages/               # Stage 1–10 technical guides
├── data/
│   ├── raw/                  # Large source files excluded from Git (FASTA, GBFF, iML1515, Rousset XLSX)
│   ├── processed/            # Tracks knockout_sweep_1515_genes.csv, comparison_lb.csv, comparison_m9_glucose.csv
│   └── external/
├── notebooks/                # 01–05 exploratory companions (04–05 run directly from committed tables)
├── src/ecoli_project/
│   ├── config.py
│   ├── io_utils.py
│   ├── annotation/           # Stage 10 screening & evidence integration (unknown_genes.py)
│   ├── benchmarking/         # Stage 3, 6, 7 data matching, GPR/polarity metrics, spotlight selection
│   ├── genome/               # Stage 1 & 8 sequence analysis (sequence_analysis.py, mutation.py)
│   ├── metabolic_model/      # Stage 2 SBML loading, GPR AST parsing, quality audit, locus mapping
│   ├── rna/                  # Stage 9 thermodynamic folding (lazy-imports optional ViennaRNA)
│   ├── simulation/           # Stage 4 & 5 growth media & COBRApy knockout sweep
│   └── visualization/        # Plots and publication summary figure generators
├── scripts/                  # Standalone CLI runners across Stages 1–10 and figure regeneration
├── tests/                    # Synthetic-fixture and integrity unit tests
└── results/
    ├── figures/
    │   ├── overview/         # Summary, validation, GPR, polarity, and Stage 1 sequence figures
    │   ├── metabolism/       # Stage 2 functional, GPR, and coverage figures
    │   ├── mutations/        # DNA/RNA summary plus micA and ryhB secondary-structure plots
    │   └── unknown_genes/    # Unknown-gene comparative profile card
    ├── tables/               # Committed lightweight derived CSV tables across all stages
    ├── sequences/            # Reference and mutant FASTA outputs
    ├── structures/           # ViennaRNA dot-bracket structure outputs
    └── reports/
        ├── stages/           # Stage 1–10 reports + Stage 6 GPR/polarity supplement
        └── gene_profiles/    # Detailed profiles for yqgE (b2948) and ybeD (b0631)
```

---

## 6. Installation, Optional `ViennaRNA`, and Execution

### Core Installation (Stages 1–8, Stage 10, GPR/Polarity Audit, Figures, Non-RNA Tests)

Requires Python `>=3.10`:

```bash
git clone https://github.com/priyal-mantri/ecoli-genome-to-phenotype.git
cd ecoli-genome-to-phenotype
python -m venv .venv
source .venv/bin/activate
pip install --upgrade pip
pip install -e ".[dev]"
```

### Optional `ViennaRNA` Dependency (Stage 9 Only)

`ViennaRNA` is isolated under `[project.optional-dependencies] rna` and imported lazily inside [folding.py](src/ecoli_project/rna/folding.py). Installing without `[rna]` runs the entire metabolic, genomic, benchmarking, and visualization stack cleanly; RNA-specific tests automatically skip via `pytest.importorskip("RNA")` when `ViennaRNA` is absent:

```bash
pip install -e ".[dev,rna]"
# Alternatively via conda/mamba if binary wheels are unavailable for your platform:
# conda install -c bioconda viennarna
```

Run tests:

```bash
MPLCONFIGDIR=/tmp/mpl pytest -v
```

### Reproduction Commands

In a **clean clone**, committed derived tables under [results/tables/](results/tables/) and [data/processed/](data/processed/) allow immediate inspection via notebooks `04`–`05`, summary inspection cells in `01`–`03`, and regenerating all summary figures (`MPLCONFIGDIR=/tmp/mpl python3 scripts/generate_summary_figures.py`). To regenerate raw-data-dependent stages from scratch, first execute the three download scripts (and Stage 2 script `scripts/run_phase2_analysis.py`, kept under its original CLI filename for backwards compatibility):

```bash
# Optional raw dataset acquisition (populates excluded data/raw/)
python3 scripts/download_reference_genome.py
python3 scripts/download_metabolic_model.py
python3 scripts/download_rousset_data.py

# Full stage pipeline
python3 scripts/run_sequence_analysis.py
python3 scripts/run_phase2_analysis.py
python3 scripts/process_rousset_data.py
python3 scripts/configure_growth_media.py
python3 scripts/run_knockout_sweep.py
python3 scripts/run_experimental_comparison.py
python3 scripts/run_gpr_and_polarity_analysis.py
python3 scripts/select_spotlight_panel.py
python3 scripts/run_mutation_experiments.py
python3 scripts/run_rna_folding_experiments.py      # requires optional [rna] extra
python3 scripts/investigate_unknown_genes.py
MPLCONFIGDIR=/tmp/mpl python3 scripts/generate_summary_figures.py
```

---

## 7. Data Availability, Provenance, and Limitations

| Raw File (`data/raw/`, excluded from Git) | Identifier / Version | Retrieval Timestamp (UTC) | SHA-256 Digest |
| --- | --- | --- | --- |
| `NC_000913.3.fasta` | RefSeq `NC_000913.3` (`U00096.3`) | `2026-12-02T15:26:53Z` | `6b195feda4c66140f6762742eb8b30c2652f02b45878b174f5b00ef85ecc95d7` |
| `NC_000913.3.gbff` | RefSeq `NC_000913.3` (`9,285` features) | `2026-12-02T15:26:53Z` | `313752bfe10d4aaf04abdb541a1309bce9a6b66f059e75fe215898e736a5a8a5` |
| `iML1515.xml` | BiGG `iML1515` (Oct 31, 2019) | `2026-12-07T06:52:13Z` | `9c772d44ca43350e40dc7ee86c7aa148796856be1eea45e5406c6df8f7dcde28` |
| `iML1515.json` | BiGG `iML1515.json` (`2,712` subsystems) | `2026-12-07T06:52:13Z` | `b0f9199f048779bb08a14dfa6c09ec56d35b8750d2f99681980d0f098355fbf5` |
| `41564_2020_839_MOESM4_ESM.xlsx` | Rousset et al. (2021) MOESM4 | `2026-12-12T10:29:40Z` | `aead9541d1be07fbec9ffb91729895af5904cbd330de32d56a4a6c4b3b52abb3` |

Full source URLs and Stage 10 database snapshot provenance (`2026-12-12T11:56:46Z`) are detailed in [docs/data_sources.md](docs/data_sources.md).

**Core Scientific Limitations:**
1. **CRISPRi repression vs. physical knockout:** Rousset et al. quantified pooled CRISPRi knockdown fitness, not clean genetic knockouts; incomplete knockdown generates apparent FBA false positives (`FP`), whereas transcriptional polarity across adjacent co-directional genes contributes to false negatives (`FN`).
2. **Steady-state stoichiometric idealization:** Standard FBA (`Sv = 0`, maximal biomass yield, unweighted `OR` rules) omits kinetics, gene expression, and non-metabolic moonlighting roles (`fbaA`/`fbaB`, `luxS`/`rhcys_c`).
3. **Approximate `LB_aerobic` composition:** Rich medium is modeled with defined monomeric amino-acid, nucleobase, and vitamin uptake bounds rather than complex Miller's LB oligopeptide mixtures.
4. **In-silico molecular scope:** Stage 8 CDS translations, Stage 9 thermodynamic MFE calculations (which omit Hfq and test structural stems rather than target-binding seed regions), and Stage 10 homology/PDB/AlphaFold comparisons generate testable hypotheses rather than experimental confirmation.

---

## 8. References & Citation

Literature, software, and database citations are listed in [docs/references.md](docs/references.md). Citation metadata is provided in [CITATION.cff](CITATION.cff). Released under the [MIT License](LICENSE).
