# Stage 2 — Metabolic Model Characterization, GPR Parsing, and Genome Mapping

## Scientific Objective

Inspect the published *E. coli* K-12 MG1655 genome-scale metabolic model (`iML1515`), classify its gene–protein–reaction (GPR) Boolean logic, audit stoichiometric and structural quality, verify functional pathway coverage, and map model gene identifiers onto the Stage 1 `NC_000913.3` locus table.

## Execution Commands

```bash
python3 scripts/download_metabolic_model.py
python3 scripts/run_phase2_analysis.py
```

## Methods

- **SBML inspection:** Loads unmodified `data/raw/iML1515.xml` via COBRApy and cross-references `data/raw/iML1515.json` read-only for curated pathway `subsystem` labels omitted from the SBML Level 3 export.
- **AST-based GPR analysis:** Uses COBRApy's parsed `GPR` trees to classify every reaction rule into `single_gene`, `complex_and`, `isoenzymes_or`, `mixed_and_or`, or `no_gpr`.
- **Genome mapping:** Matches model `b`-numbers to `NC_000913.3` `locus_tag` values deterministically without forcing unverified symbol-only matches.
- **Quality audit:** Runs duplicate-ID, bound-validity, mass/charge balance (`check_mass_balance()`), biomass objective, and default wild-type FBA feasibility checks.

## Primary Findings

- **Model dimensions:** `1,516` gene entries (`1,515` biological ORFs + spontaneous pseudo-gene `s0001`), `2,712` reactions, `1,877` metabolites, and `3` compartments (`c`, `p`, `e`).
- **GPR breakdown:** `1,210` `single_gene`, `490` `complex_and`, `378` `isoenzymes_or`, `121` `mixed_and_or`, and `513` `no_gpr` reactions (`2,199` gene-associated reactions total).
- **Reference genome mapping:** `1,514 / 1,516` model genes (`99.87%`) match exact `NC_000913.3` locus tags; `s0001` and `b4104` (`phnE` reference pseudogene split) remain explicitly unmapped.
- **Objective:** `BIOMASS_Ec_iML1515_core_75p37M` (`0.876997 h^-1` default baseline FBA).

## Key Artifacts

- **Processed tables:** [gene_model_mapping.csv](../../data/processed/gene_model_mapping.csv), [iml1515_genes.csv](../../data/processed/iml1515_genes.csv), [iml1515_reactions.csv](../../data/processed/iml1515_reactions.csv), [iml1515_metabolites.csv](../../data/processed/iml1515_metabolites.csv)
- **Reports:** [stage_02_metabolic_model_report.md](../../results/reports/stages/stage_02_metabolic_model_report.md), [stage_02_gpr_analysis_summary.md](../../results/reports/stages/stage_02_gpr_analysis_summary.md)
