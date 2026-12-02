# Research Questions

## Main Research Question

> **How accurately can the iML1515 genome-scale metabolic model predict the growth effects of single-gene knockouts in *E. coli* K-12 MG1655 under different environmental conditions?**

## Secondary Research Questions

1. **FBA vs. Simpler GPR Baseline:**  
   Does the FBA-based metabolic model provide better predictions than a simpler baseline based solely on gene–protein–reaction (GPR) relationships (for example, predicting essentiality directly from whether a gene appears as an unbuffered single-gene rule without solving network-level flux redistribution)?
2. **Condition Dependence:**  
   Does prediction accuracy change across different growth conditions (e.g., rich vs. minimal media, or distinct carbon sources and aerobic/anaerobic regimes)?
3. **Correlates of Misclassification:**  
   What types of genes, reactions, pathways, or GPR structures (e.g., isoenzymes vs. protein complexes, dead-end reactions, non-metabolic functions, or genes outside model coverage) are associated with incorrect predictions (false positives and false negatives)?
4. **Mechanistic Interpretation of Limitations:**  
   Can recurring patterns in the model's errors help explain structural or biological limitations of constraint-based metabolic modelling—while clearly distinguishing established findings from hypotheses?

## Evaluation Framing (Planned for Phase 4)

- Performance will be evaluated separately per environmental condition using metrics appropriate for potentially imbalanced growth/no-growth classes:
  - **Precision**
  - **Recall (Sensitivity)**
  - **Specificity**
  - **Balanced Accuracy**
- Exact binary phenotype thresholds (both for relative FBA growth rate ratios and for experimental growth/fitness scores) will be explicitly defined, justified, and documented before benchmarking is executed.
