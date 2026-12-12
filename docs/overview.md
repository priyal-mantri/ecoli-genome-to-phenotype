# Project Overview

**Genome-to-Phenotype Computational Modelling in *Escherichia coli* K-12 MG1655**  
*A multi-stage computational framework evaluating single-gene knockout predictions from the `iML1515` genome-scale metabolic model against genome-wide CRISPRi screens, paired with coding-sequence mutagenesis, small-RNA folding, and uncharacterized-gene profiling.*

## Scientific Context

Constraint-based genome-scale metabolic models (GEMs) connect annotated genes to cellular growth phenotypes through stoichiometric mass-balance constraints and Boolean gene–protein–reaction (GPR) rules. For *Escherichia coli* K-12 MG1655, the `iML1515` reconstruction encompasses 1,516 gene entries (1,515 biological ORFs plus the `s0001` spontaneous-reaction placeholder), 2,712 reactions, and 1,877 metabolites across cytosolic, periplasmic, and extracellular compartments.

Steady-state Flux Balance Analysis (FBA) captures annotated enzymatic and transport capacity while omitting enzyme kinetics, transcriptional regulation, operon co-transcription, and non-metabolic genes. Evaluating `iML1515` against *E. coli* K-12 MG1655 CRISPRi fitness measurements (Rousset et al., 2021) across rich (`LB`) and minimal (`M9-glucose`) media isolates both condition-specific biosynthetic dependencies and systematic discrepancies caused by regulatory dynamics, GPR simplifications, and CRISPRi knockdown polarity. Extending the analysis from network fluxes to reference coding sequences, trans-acting small RNAs, and poorly characterized genomic loci connects metabolic essentiality back to DNA, RNA, and structural-annotation evidence.

## Unified 10-Stage Workflow

| Stage | Scientific Scope | Detailed Guide | Stage Report |
| --- | --- | --- | --- |
| **Stage 1** | Reference genome retrieval and sequence characterization (`NC_000913.3`) | [stage_01_genome_characterization.md](stages/stage_01_genome_characterization.md) | [stage_01_genome_characterization_report.md](../results/reports/stages/stage_01_genome_characterization_report.md) |
| **Stage 2** | `iML1515` metabolic model characterization, GPR parsing, and genome mapping | [stage_02_metabolic_model_analysis.md](stages/stage_02_metabolic_model_analysis.md) | [stage_02_metabolic_model_report.md](../results/reports/stages/stage_02_metabolic_model_report.md) |
| **Stage 3** | Experimental MG1655 CRISPRi dataset retrieval and processing (Rousset et al., 2021) | [stage_03_rousset_data_processing.md](stages/stage_03_rousset_data_processing.md) | [stage_03_rousset_data_note.md](../results/reports/stages/stage_03_rousset_data_note.md) |
| **Stage 4** | Virtual aerobic growth media (`LB`, `M9-glucose`) and baseline wild-type FBA | [stage_04_growth_media_fba.md](stages/stage_04_growth_media_fba.md) | [stage_04_growth_media_report.md](../results/reports/stages/stage_04_growth_media_report.md) |
| **Stage 5** | Genome-scale 1,515-gene single-knockout FBA sweep across both media | [stage_05_knockout_sweep.md](stages/stage_05_knockout_sweep.md) | [stage_05_knockout_sweep_report.md](../results/reports/stages/stage_05_knockout_sweep_report.md) |
| **Stage 6** | Experimental benchmarking, confusion matrices, and discrepancy analysis | [stage_06_experimental_benchmarking.md](stages/stage_06_experimental_benchmarking.md) | [stage_06_experimental_comparison_report.md](../results/reports/stages/stage_06_experimental_comparison_report.md) |
| **Stage 7** | Evidence-based selection of an eight-gene spotlight panel | [stage_07_spotlight_panel.md](stages/stage_07_spotlight_panel.md) | [stage_07_spotlight_panel_report.md](../results/reports/stages/stage_07_spotlight_panel_report.md) |
| **Stage 8** | Reference CDS extraction and *in silico* DNA-to-protein mutation analysis (`lpxD`, `murI`, `purE`) | [stage_08_dna_mutation_experiments.md](stages/stage_08_dna_mutation_experiments.md) | [stage_08_dna_mutation_report.md](../results/reports/stages/stage_08_dna_mutation_report.md) |
| **Stage 9** | Small-RNA sequence variant design and thermodynamic secondary-structure folding (`micA`, `ryhB`) | [stage_09_rna_folding_experiments.md](stages/stage_09_rna_folding_experiments.md) | [stage_09_rna_folding_report.md](../results/reports/stages/stage_09_rna_folding_report.md) |
| **Stage 10** | Multi-source functional hypothesis profiling of poorly characterized genes (`yqgE`, `ybeD`) | [stage_10_unknown_gene_investigation.md](stages/stage_10_unknown_gene_investigation.md) | [stage_10_unknown_gene_report.md](../results/reports/stages/stage_10_unknown_gene_report.md) |

## Scope & Scientific Guardrails

- **Computational scope:** Reference sequence processing, stoichiometric metabolic modelling, single-gene knockout simulations, statistical comparison with published CRISPRi fitness data, targeted DNA/RNA variant analysis, and functional annotation profiling of uncharacterized proteins.
- **Explicit exclusions:** No wet-lab experiments, physical DNA editing, molecular docking, drug-target prediction, machine-learning model training, or multi-species comparative genomics.
- **Interpretation constraints:**
  - Strain identity is verified for every resource (`NC_000913.3` MG1655 genome, `iML1515` MG1655 reconstruction, and MG1655-specific columns from Rousset et al., 2021); distinct strains such as BW25113 are never treated as interchangeable.
  - CRISPRi transcriptional knockdown is not equivalent to complete gene deletion and is subject to partial depletion and operon polarity.
  - In-silico predictions, thermodynamic RNA folds, and homology/structure links generate testable hypotheses rather than proof of *in vivo* biological function.
