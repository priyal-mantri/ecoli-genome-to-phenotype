# Methodology

This document outlines the planned workflow, inputs, methods, outputs, assumptions, and limitations for each phase of the project. Implementation proceeds incrementally, one phase at a time.

---

## Phase 1 — Reference Genome Retrieval and Sequence Analysis

- **Objective:** Obtain and characterize the reference genome sequence and gene annotations of *E. coli* K-12 MG1655.
- **Input Data:**
  - Reference genome FASTA (`NC_000913.3` / `U00096.3`)
  - Reference genome annotation in GenBank format (`NC_000913.3` / `U00096.3`)
- **Processing Steps & Methods:**
  - Retrieve and verify checksums/metadata for the reference FASTA and GenBank files (stored under `data/raw/`).
  - Parse records with Biopython (`Bio.SeqIO`).
  - Compute genome length, nucleotide counts/fractions (`A`, `T`, `G`, `C`, and ambiguous bases if present), overall GC content, sliding-window GC skew `(G - C) / (G + C)`, and selected *k*-mer frequencies.
  - Extract annotated gene/CDS metadata (e.g., locus tag / `b`-number, gene symbol, genomic coordinates, strand, product description).
- **Planned Output Files:**
  - `data/processed/mg1655_genes.csv` (extracted gene-level table)
  - `results/tables/sequence_summary.csv` and k-mer/GC-skew tables
  - `results/figures/` sequence plots (GC skew, k-mer distributions)
  - `results/reports/phase1_sequence_analysis.md`
- **Assumptions & Limitations:**
  - Relies on the current RefSeq/GenBank annotation (`NC_000913.3` / `U00096.3`); unannotated ORFs or updated functional curations outside this release are not automatically reflected.
  - Sequence composition metrics characterize genomic structure rather than gene expression or metabolic flux.

---

## Phase 2 — Functional and Metabolic Model Analysis

- **Objective:** Characterize the iML1515 genome-scale metabolic model, its GPR associations, and its mapping to the MG1655 reference genome.
- **Input Data:**
  - Published iML1515 model file (SBML/XML or JSON; exact source, version, and retrieval date to be recorded in `docs/data_sources.md`).
  - Phase 1 extracted gene table (`NC_000913.3`).
- **Processing Steps & Methods:**
  - Load the model using COBRApy (`cobra.io.read_sbml_model` or `load_json_model`).
  - Summarize model dimensions (genes, reactions, metabolites, compartments, subsystems).
  - Parse GPR Boolean expressions to classify gene–reaction relationships (e.g., single-gene, `AND` complexes, `OR` isoenzymes, mixed rules).
  - Map model gene identifiers (typically Blattner `b`-numbers) to genome annotation locus tags without hardcoding unverified mappings.
  - Quantify model coverage across the annotated genome and document unmapped or non-metabolic genes.
- **Planned Output Files:**
  - `data/processed/iml1515_gene_mapping.csv`
  - `data/processed/iml1515_gpr_summary.csv`
  - `results/reports/phase2_model_analysis.md`
- **Assumptions & Limitations:**
  - GPR rules represent static Boolean logic and omit enzyme kinetics, transcriptional regulation, and protein abundance.
  - Identifier discrepancies between annotation releases require explicit provenance tracking.

---

## Phase 3 — Computational Modelling and In-Silico Gene Knockouts

- **Objective:** Predict single-gene deletion effects on biomass production across selected environmental conditions using Flux Balance Analysis (FBA).
- **Mathematical Formulation:**
  $$\max_{v} \; c^{\top} v \quad \text{subject to} \quad S v = 0, \quad l \le v \le u$$
  where $S$ is the stoichiometric matrix, $v$ is the vector of reaction fluxes, $c$ is the objective coefficient vector (biomass reaction), and $l, u$ are lower and upper flux bounds reflecting thermodynamic reversibility and nutrient uptake constraints.
- **Processing Steps & Methods:**
  - Define explicit exchange-reaction bounds for each selected growth medium/condition (e.g., aerobic minimal glucose medium and additional curated conditions selected before execution).
  - Compute wild-type baseline growth rate via FBA.
  - Perform systematic single-gene deletions (`cobra.flux_analysis.single_gene_deletion` or equivalent controlled knockout loop) under each condition.
  - Record solver status, mutant biomass flux, and relative growth ratio (`mutant_growth / wildtype_growth`).
- **Planned Output Files:**
  - `data/processed/knockout_predictions.csv` (or condition-indexed results table)
  - `results/tables/knockout_summary_by_condition.csv`
- **Assumptions & Limitations:**
  - FBA assumes metabolic steady state ($Sv = 0$) and optimality of biomass yield, which may not hold immediately after gene perturbation or under sub-optimal regulatory states.
  - Choice of exchange bounds and growth-viability threshold directly influences essentiality calls.

---

## Phase 4 — Experimental Comparison, Evaluation, and Error Analysis

- **Objective:** Benchmark FBA knockout predictions and a simpler GPR baseline against verified public experimental knockout datasets.
- **Processing Steps & Methods:**
  - Audit candidate experimental datasets for strain identity (explicitly distinguishing K-12 MG1655 vs. K-12 BW25113), growth medium, gene identifiers, and phenotype definitions.
  - Match model genes to experimental genes using verified identifier tables.
  - Implement a simple GPR-based baseline predictor (without stoichiometric flux optimization) for direct comparison.
  - Compute condition-specific confusion matrices, precision, recall, specificity, and balanced accuracy.
  - Categorize false positives and false negatives by GPR type, subsystem, model coverage, strain differences, and medium discrepancies, clearly separating established observations from explanatory hypotheses.
- **Planned Output Files:**
  - `results/tables/benchmark_metrics.csv`
  - `results/tables/error_analysis_cases.csv`
  - `results/figures/` ROC/confusion/comparison figures
  - `results/reports/phase4_benchmark_and_error_analysis.md`
- **Assumptions & Limitations:**
  - Experimental fitness screens often use BW25113 (e.g., Keio collection backgrounds) rather than MG1655; known strain-specific deletions/mutations must be accounted for rather than ignored.
  - Continuous experimental fitness measurements require transparent binarization thresholds when evaluating binary growth/no-growth accuracy.
