# Project Overview

## Title

**Genome-to-Phenotype Computational Modelling in *E. coli* K-12 MG1655**  
*A genome-informed evaluation of single-gene knockout predictions using a genome-scale metabolic model.*

## Scientific Background

Constraint-based genome-scale metabolic models (GEMs) link an organism's annotated genome to system-level metabolic phenotypes through gene–protein–reaction (GPR) associations and stoichiometric mass-balance constraints. For *Escherichia coli* K-12 MG1655, the **iML1515** reconstruction (Monk et al., 2017) is a widely used reference GEM.

Despite its breadth, a metabolic model captures only a subset of cellular biology—specifically annotated enzymatic and transport reactions under steady-state assumptions. Single-gene knockout phenotypes observed in laboratory experiments can diverge from model predictions due to incomplete gene coverage, simplified GPR Boolean logic, regulatory effects not captured in stoichiometric models, strain-level differences (e.g., MG1655 vs. BW25113), media formulation differences, and experimental variability.

## Project Objective

This project evaluates how accurately iML1515 predicts the growth effects of single-gene knockouts in *E. coli* K-12 MG1655 across distinct environmental conditions, compares Flux Balance Analysis (FBA) predictions against a simpler GPR-based baseline, and systematically investigates the causes of prediction errors.

## Project Phases

1. **Phase 1 — Reference Genome Retrieval and Sequence Analysis:** Retrieve the *E. coli* K-12 MG1655 reference genome (`NC_000913.3` / `U00096.3`), compute sequence-level properties (length, nucleotide composition, GC content, GC skew, k-mer frequencies), and extract annotated gene features.
2. **Phase 2 — Functional and Metabolic Model Analysis:** Obtain and inspect `iML1515` (`data/raw/iML1515.xml`), verify metabolic pathway coverage, parse GPR Boolean relationships, map genome locus identifiers (`NC_000913.3`) to model gene IDs (`1,514 / 1,516` matched), and audit structural/stoichiometric quality and baseline FBA feasibility.
3. **Phase 3 — Computational Modelling and In-Silico Gene Knockouts:** Configure baseline growth conditions and run single-gene knockout FBA simulations across selected nutrient/environmental conditions using COBRApy.
4. **Phase 4 — Experimental Comparison, Evaluation, and Error Analysis:** Benchmark FBA predictions and a simpler GPR baseline against verified public knockout datasets, evaluate condition-specific performance metrics, and analyze systematic error patterns.

## Project Scope & Constraints

- **In Scope:** Reference genome parsing and sequence analysis, metabolic network/GPR inspection, FBA single-gene knockout simulations, statistical evaluation, error analysis, and visualization.
- **Out of Scope:** Wet-lab experiments, DNA editing of living organisms, drug-target prediction, molecular docking, deep-learning model development, and multi-organism comparative genomics.
- **Scientific Guardrails:**
  - *E. coli* K-12 MG1655 and BW25113 are not treated as identical strains.
  - All external datasets, model files, and evaluation thresholds are explicitly verified and documented with source, version, and retrieval date.
  - Computational predictions are never presented as proof of *in vivo* biological behavior.
