# Research Questions

## Main Research Question

> **How accurately can the `iML1515` genome-scale metabolic model predict the growth effects of single-gene knockouts in *Escherichia coli* K-12 MG1655 under different environmental conditions?**

## Secondary Research Questions

1. **FBA vs. GPR Connectivity (Stages 2, 5, 6):**  
   How do steady-state Flux Balance Analysis (FBA) single-gene knockout predictions compare with simpler Boolean gene–protein–reaction (GPR) connectivity (`single_gene` vs. `isoenzymes_or` / `complex_and` rules) when benchmarked against experimental gene fitness scores?
2. **Condition Dependence (Stages 4, 5, 6):**  
   How does essentiality prediction accuracy shift between rich medium (`LB_aerobic`) and defined minimal glucose medium (`M9_glucose_aerobic`), particularly for conditionally essential biosynthetic pathways (such as amino-acid and de novo nucleotide biosynthesis)?
3. **Correlates of Model–Experiment Discrepancy (Stages 6, 7):**  
   Which metabolic subsystems, GPR structures (e.g., unweighted `OR` isoenzyme pairs such as `fbaA`/`fbaB` or `pfkA`/`pfkB`), dead-end mass-balance bottlenecks (e.g., `luxS` / `rhcys_c`), medium simplifications, and experimental factors (CRISPRi partial knockdown and operon polarity) explain observed false positives and false negatives?
4. **Sequence, RNA Structure, and Uncharacterized-Gene Context (Stages 8, 9, 10):**  
   How do point mutations and frameshifts alter reference coding sequences in validated essential genes (`lpxD`, `murI`, `purE`), how do targeted stem, loop, and compensatory substitutions reshape thermodynamic secondary-structure predictions in non-coding sRNAs (`micA`, `ryhB`), and what cautious hypotheses emerge when uncharacterized CRISPRi-defective loci absent from `iML1515` (`yqgE`, `ybeD`) are profiled across sequence, domain, genomic-neighborhood, and structural databases?

## Benchmarking Framing (Stage 6)

- Experimental comparison in Stage 6 evaluates matched protein-coding CDS loci (`n = 1,298` per medium) independently under `LB_aerobic` vs. `MG1655_LB` and `M9_glucose_aerobic` vs. `MG1655_M9`.
- Continuous variables are preserved alongside discrete 3×4 phenotype matrices and binary essentiality metrics (**Precision**, **Recall**, **Specificity**, and **Balanced Accuracy**) using documented thresholds: FBA relative growth `< 1e-6` (`essential_no_growth`) and Rousset CRISPRi score `< -3.0` (`essential_strong_defect`).
