# Methodology

This document summarizes the computational methods, mathematical formulations, thresholds, outputs, and limitations across Stages 1–10. Detailed per-stage execution specifications are linked under [docs/stages/](stages/stage_01_genome_characterization.md).

---

## Stage 1 — Reference Genome Retrieval and Sequence Characterization

- **Inputs:** Official NCBI RefSeq `NC_000913.3` (`U00096.3`) FASTA (`data/raw/NC_000913.3.fasta`) and GenBank flat file (`data/raw/NC_000913.3.gbff`).
- **Methods:** Parsed via Biopython (`Bio.SeqIO`) to verify identical FASTA and GenBank sequence SHA-256 digests (`4,641,652` bp), compute nucleotide composition (`A`, `T`, `G`, `C`, ambiguous bases), global GC content (`50.7907%`), non-overlapping 10,000 bp sliding-window GC skew `(G - C) / (G + C)` and cumulative skew (tracking `oriC` and *ter* asymmetry), canonical 3-mer frequencies (`64` trinucleotides), and deduplicated locus annotations (`4,651` unique loci, `4,308` CDS entries including `18` pseudogene-annotated CDS).
- **Key Outputs:** `data/processed/mg1655_genes.csv`, `results/tables/sequence_summary.csv`, `kmer_frequencies.csv`, `gc_skew.csv`, `results/figures/overview/gc_skew.png`, `results/figures/overview/kmer_distribution.png`, `results/reports/stages/stage_01_genome_characterization_report.md`.
- **Limitations:** Feature annotations reflect the static `NC_000913.3` release; compositional metrics describe sequence structure rather than expression or flux.

---

## Stage 2 — Metabolic Model Characterization, GPR Parsing, and Mapping

- **Inputs:** BiGG `iML1515.xml` (SBML Level 3, preserved unmodified), read-only `iML1515.json` companion metadata (providing curated reaction `subsystem` labels omitted from the SBML file), and `data/processed/mg1655_genes.csv`.
- **Methods:** Loaded via `cobra.io.read_sbml_model` (`1,516` genes, `2,712` reactions, `1,877` metabolites, `3` compartments: `c`, `p`, `e`). Boolean GPR rules were classified via COBRApy's AST-based `GPR` parser into `single_gene` (`1,302`), `complex_and` (`221`), `isoenzymes_or` (`651`), `mixed_and_or` (`92`), and `no_gpr` (`446`), totaling `2,266` gene-associated reactions. Deterministic `locus_tag` matching linked `1,514 / 1,516` model genes to `NC_000913.3` (`s0001` spontaneous placeholder and `b4104`/`phnE` pseudogene split left explicitly unmapped). Structural, reaction-bound, and `check_mass_balance()` audits verified biomass objective `BIOMASS_Ec_iML1515_core_75p37M`.
- **Key Outputs:** `data/processed/iml1515_*.csv`, `data/processed/gene_model_mapping.csv`, `results/tables/model_summary.csv`, `gpr_metrics_summary.csv`, `gene_mapping_summary.csv`, `structural_checks_summary.csv`, `reaction_balance_summary.csv`, `results/figures/metabolism/*.png`, `results/reports/stages/stage_02_metabolic_model_report.md`.
- **Limitations:** Static Boolean GPR rules exclude transcriptional regulation, enzyme kinetics, and protein abundance.

---

## Stage 3 — Experimental CRISPRi Data Processing

- **Inputs:** Rousset et al. (2021) supplementary workbook `data/raw/41564_2020_839_MOESM4_ESM.xlsx` (`Table S3` and `Table S4`, DOI `10.1038/s41564-020-00839-y`).
- **Methods:** Extracted MG1655-specific gene fitness scores (`MG1655_LB` and `MG1655_M9` across `3,424` rows: `3,276` CDS, `147` noncoding RNAs, `1` non-targeting control). Tracked `duplicate_occurrence` (`b0470`/`dnaX` duplicate flagged) and `has_usable_measurement` (`3,272` non-duplicate usable CDS records after excluding `b1210`, `b1212`, `b3560` missing values). Classified scores using fixed documented thresholds: `< -3.0` (`essential_strong_defect`), `[-3.0, -1.0]` (`intermediate_effect`), and `> -1.0` (`no_substantial_defect`).
- **Key Outputs:** `data/processed/rousset_mg1655_lb.csv`, `data/processed/rousset_mg1655_m9_glucose.csv`, `results/tables/rousset_mg1655_summary.csv`, `results/reports/stages/stage_03_rousset_data_note.md`.
- **Limitations:** Pooled CRISPRi measures transcriptional repression across ~15 generations and is sensitive to partial knockdown and operon polarity.

---

## Stage 4 — Growth Media Configuration and Baseline FBA

- **Formulation:** Standard steady-state Flux Balance Analysis:
  $$\max_{v} \; c^{\top} v \quad \text{subject to} \quad S v = 0, \quad l \le v \le u$$
  maximizing `BIOMASS_Ec_iML1515_core_75p37M`.
- **Environments:**
  - `M9_glucose_aerobic`: defined minimal salts, inorganic phosphate/sulfate/ammonium, trace metals, aerobic `EX_o2_e` (`1000.0`), and `EX_glc__D_e` uptake `10.0 mmol/gDW/h`, yielding wild-type growth `0.876997 h^-1`.
  - `LB_aerobic`: curated rich-medium approximation (`M9` salts/trace ions plus 20 L-amino acids capped at `5.0`, purine/pyrimidine nucleobases/nucleosides capped at `2.0`, and vitamins at `0.1 mmol/gDW/h`, with glucose uptake `0.0`), yielding wild-type growth `2.147542 h^-1`.
- **Key Outputs:** `results/tables/media_exchange_bounds.csv`, `wildtype_baseline_growth.csv`, `results/reports/stages/stage_04_growth_media_report.md`.
- **Limitations:** `LB_aerobic` uses monomeric amino-acid/nucleobase bounds rather than unmodeled Miller's LB oligopeptides.

---

## Stage 5 — Genome-Scale Single-Gene Knockout Sweep

- **Methods:** Independent single-gene deletions via `cobra.flux_analysis.single_gene_deletion` across all `1,515` biological genes in `iML1515` (excluding `s0001`) under both `LB_aerobic` and `M9_glucose_aerobic`, preserving the unmodified model state (`with model:` context). Phenotypes classified by relative growth ratio `r = v_KO / v_WT`: `r < 1e-6` (`essential_no_growth`), `1e-6 <= r < 0.5` (`strong_growth_impairment`), `0.5 <= r < 0.95` (`moderate_growth_impairment`), and `r >= 0.95` (`no_substantial_effect`).
- **Key Outputs:** `data/processed/knockout_lb_aerobic.csv`, `knockout_m9_glucose_aerobic.csv`, `knockout_sweep_1515_genes.csv`, `results/tables/knockout_phenotype_summary.csv`, `results/reports/stages/stage_05_knockout_sweep_report.md`.

---

## Stage 6 — Experimental Benchmarking and Discrepancy Analysis

- **Methods:** Deterministic primary `locus_tag` join between the `1,515` Stage 5 biological model genes and the `3,272` usable non-duplicate CDS entries from Stage 3 yields **`1,298` matched genes** per medium (`217` model genes unmatched; `1,974` experimental non-metabolic CDS absent from `iML1515`). Generates 3x4 multi-category confusion matrices alongside binary essentiality statistics (`essential_no_growth` vs. `score < -3.0`: precision, recall, specificity, and balanced accuracy), condition-dependent shift classifications (`244` genes), stratified evaluation across Boolean GPR categories (`evaluate_by_gpr_category`), and an operon-polarity context comparison (`analyze_operon_polarity_risk`, comparing discordant false negatives against concordant essential controls using immediate same-strand downstream neighbors within `<= 100 bp` having CRISPRi `score < -3.0`).
- **Key Outputs:** `data/processed/comparison_lb.csv`, `comparison_m9_glucose.csv`, `comparison_unmatched.csv`, `results/tables/comparison_summary.csv`, `confusion_matrix_*`, `comparison_condition_dependent.csv`, `comparison_key_disagreements.csv`, `gpr_category_evaluation.csv`, `operon_polarity_summary.csv`, `operon_polarity_flagged_cases.csv`, `results/figures/overview/{experimental_validation,gpr_category_performance,operon_polarity_analysis}.png`, `results/reports/stages/stage_06_experimental_comparison_report.md`, and `stage_06_gpr_and_polarity_report.md`.

---

## Stage 7 — Evidence-Based Spotlight Panel Selection

- **Methods:** Programmatic candidate screening across the `1,298` matched genes into five defined categories (`core_essential`, `condition_specific_m9`, `disagreement_model_dispensable_exp_defect`, `disagreement_model_essential_exp_no_defect`, and `non_essential_redundant_gpr`), verified against `NC_000913.3.gbff` CDS boundaries and `iML1515` GPR/reaction tables, yielding an eight-gene panel (`lpxD`, `murI`, `ilvD`, `purE`, `fbaA`, `luxS`, `pfkB`, `talB`).
- **Key Outputs:** `results/tables/spotlight_candidate_shortlist.csv`, `results/tables/spotlight_panel.csv`, `results/reports/stages/stage_07_spotlight_panel_report.md`.

---

## Stage 8 — DNA-to-Protein Mutation Experiments

- **Methods:** Extracted 5'->3' coding sequences for `lpxD` (`b0179`, `+`), `murI` (`b3967`, `+`), and `purE` (`b0523`, `-` reverse-complemented) directly from `NC_000913.3.gbff`, verified exact `transl_table=11` translation identity, and introduced validated `silent`, `missense`, `nonsense`, and 1-bp `frameshift_deletion` variants (`12` variants total) avoiding the start codon.
- **Key Outputs:** `results/tables/mutation_summary.csv`, `mutation_sequence_comparison.csv`, `results/sequences/b*_{dna,mrna,protein}.fasta`, `results/reports/stages/stage_08_dna_mutation_report.md`.

---

## Stage 9 — Small-RNA Sequence and Secondary-Structure Experiments

- **Methods:** Extracted 5'->3' `ncRNA` sequences for `micA` (`b4442`, `73` nt, `+`) and `ryhB` (`b4451`, `95` nt, `-`) from `NC_000913.3.gbff`, converted `T -> U`, and predicted wild-type and variant MFE structures, McCaskill ensemble free energies, centroid structures, base-pair distances (`RNA.bp_distance`), and tree-edit distances using the optional `ViennaRNA` (`RNA` v`2.8.0`) package at `37.0 °C`. Four variants per sRNA tested 5'-arm stem disruption, 3'-arm stem disruption, compensatory double-mutant restoration, and apical loop substitution.
- **Key Outputs:** `results/tables/rna_folding_summary.csv`, `rna_mutation_comparison.csv`, `results/sequences/b*_rna.fasta`, `results/structures/b*_structures.dbn`, `results/figures/mutations/rna_structure_{micA,ryhB}.png`, `results/reports/stages/stage_09_rna_folding_report.md`.

---

## Stage 10 — Poorly Characterized Gene Investigation

- **Methods:** Screened all `4,308` CDS entries in `mg1655_genes.csv` into four annotation tiers (`337` `unknown_hypothetical_duf` loci), cross-referenced CRISPRi fitness defects and `iML1515` absence, excluded likely annotation artifacts (`ANF00069` on `yqgD`) and annotated ribosome-maturation genes (`yceD`), and queried UniProtKB, InterPro/Pfam, ColabFold MMseqs2 (`UniRef100`), RCSB PDB, and AlphaFold DB for `yqgE` (`b2948`) and `ybeD` (`b0631`).
- **Key Outputs:** `results/tables/unknown_gene_candidates.csv`, `unknown_gene_evidence.csv`, `results/reports/gene_profiles/b2948_yqgE_profile.md`, `b0631_ybeD_profile.md`, `results/reports/stages/stage_10_unknown_gene_report.md`.
