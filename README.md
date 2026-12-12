# Genome-to-Phenotype Computational Modelling in *E. coli* K-12 MG1655

**Subtitle:** A genome-informed evaluation of single-gene knockout predictions using a genome-scale metabolic model.

[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/downloads/)

## Project Overview

This undergraduate computational biology research project investigates how accurately the **iML1515** genome-scale metabolic model (GEM) predicts the growth phenotypes of single-gene knockouts in *Escherichia coli* K-12 MG1655 across different environmental and nutrient conditions.

The workflow integrates:
1. **Reference genome sequence analysis** of *E. coli* K-12 MG1655 (`NC_000913.3` / `U00096.3`).
2. **Metabolic network and gene–protein–reaction (GPR) analysis** of the iML1515 model.
3. **In-silico single-gene knockout simulations** using Flux Balance Analysis (FBA) via COBRApy.
4. **Experimental benchmarking and error analysis** against published laboratory knockout growth/fitness datasets, compared against a simpler GPR-based baseline.

> **Scope note:** This is a purely computational research project. It does not involve wet-lab experiments, genetic engineering/DNA editing of living organisms, drug-target prediction, molecular docking, deep-learning model development, or multi-organism comparative genomics.

## Research Questions

- **Main Research Question:** How accurately can the iML1515 genome-scale metabolic model predict the growth effects of single-gene knockouts in *E. coli* K-12 MG1655 under different environmental conditions?
- **Secondary Research Questions:**
  1. Does the FBA-based metabolic model provide better predictions than a simpler baseline based on gene–reaction relationships?
  2. Does prediction accuracy change across different growth conditions?
  3. What types of genes or metabolic relationships are associated with incorrect predictions?
  4. Can patterns in the model's errors help explain its limitations?

See [docs/research_questions.md](docs/research_questions.md) for detailed framing and evaluation criteria.

## Project Phases & Current Status

| Phase / Stage | Title | Status |
| --- | --- | --- |
| **Setup** | Repository structure, documentation, package skeleton, and test harness | **Completed** |
| **Phase 1** | Reference Genome Retrieval and Sequence Analysis (`NC_000913.3` / `U00096.3`) | **Completed** |
| **Phase 2** | Functional and Metabolic Model Analysis (`iML1515` & GPR mapping) | **Completed** |
| **Stages 1–4** | Rousset MG1655 data extraction, media setup, 1,515-gene KO sweep & comparison | **Completed** |
| **Stage 5** | Evidence-based Spotlight Panel selection (`8` genes, `3` Stage 6 DNA candidates) | **Completed** |
| **Stage 6** | Dry-lab DNA-to-protein mutation experiments (`lpxD`, `murI`, `purE`) | **Completed** |
| **Stage 7** | Small-RNA sequence and ViennaRNA secondary-structure experiments (`micA`, `ryhB`) | **Completed** |
| **Stage 8** | Poorly characterized gene investigation (`yqgE` / `b2948`, `ybeD` / `b0631`) | **Completed** |

All planned computational stages (Phases 1–2 and Stages 1–8) are **completed**.

## Technologies

- **Core Python & Scientific Computing:** Python (3.10+), NumPy, Pandas, SciPy
- **Bioinformatics & Metabolic Modelling:** Biopython, COBRApy
- **Visualization & Exploration:** Matplotlib, Seaborn, Jupyter Notebook
- **Testing & Packaging:** pytest, setuptools (`pyproject.toml`)

## Repository Structure

```text
ecoli-genome-to-phenotype/
├── README.md
├── LICENSE
├── CITATION.cff
├── .gitignore
├── requirements.txt
├── pyproject.toml
├── docs/                       # Research design, methodology, data provenance, references
├── data/
│   ├── raw/                    # Untouched downloaded reference genomes and models (gitignored)
│   ├── processed/              # Cleaned/mapped intermediate tables (gitignored)
│   └── external/               # Public experimental knockout datasets (gitignored)
├── notebooks/                  # Exploratory and reporting Jupyter notebooks (Phases 1–4)
├── src/
│   └── ecoli_project/
│       ├── genome/             # Phase 1: FASTA/GenBank parsing & sequence metrics
│       ├── metabolic_model/    # Phase 2: Model loading, coverage & GPR analysis
│       ├── simulation/         # Phase 3: FBA setup & single-gene knockout simulations
│       ├── benchmarking/       # Phase 4: Experimental matching, metrics & error analysis
│       └── visualization/      # Plotting utilities
├── tests/                      # Unit tests (using small synthetic test fixtures)
├── results/                    # Generated figures, tables, and reports
└── scripts/                    # CLI entry points for reproducible workflows
```

## Setup & Installation

Create a virtual environment and install the project in editable mode:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install --upgrade pip
pip install -e ".[dev]"
```

Alternatively, install dependencies from `requirements.txt`:

```bash
pip install -r requirements.txt
pip install -e .
```

Run the test suite from the repository root:

```bash
pytest
```

## Running Phase 1 — Reference Genome Retrieval & Sequence Analysis

From the repository root:

1. **Download and validate the reference genome (`NC_000913.3` FASTA and GenBank):**

```bash
python3 scripts/download_reference_genome.py
```

2. **Run sequence composition, GC skew, *k*-mer (`k=3`), and gene annotation extraction:**

```bash
python3 scripts/run_sequence_analysis.py
```

Optional parameters:
- `--window-size 10000` and `--step-size 5000`: sliding-window GC skew parameters (in bp)
- `--kmer-size 3`: *k*-mer length for nucleotide word frequencies

Generated Phase 1 outputs:
- `data/processed/mg1655_genes.csv`
- `results/tables/sequence_summary.csv`
- `results/tables/gc_skew.csv`
- `results/tables/kmer_frequencies.csv`
- `results/figures/gc_skew.png`
- `results/figures/kmer_distribution.png`
- `results/reports/phase1_sequence_analysis.md`

## Running Phase 2 — Functional & Metabolic Model Analysis (`iML1515`)

From the repository root (after Phase 1 has generated `data/processed/mg1655_genes.csv`):

1. **Download and verify `iML1515.xml` (and companion `iML1515.json` for subsystem labels) from BiGG Models:**

```bash
python3 scripts/download_metabolic_model.py
```

2. **Run the complete Phase 2 pipeline (model inspection, GPR analysis, genome-to-model mapping, quality/balance checks, baseline feasibility, figures, and final report):**

```bash
python3 scripts/run_phase2_analysis.py
```

Individual Phase 2 steps can also be run standalone:
- `python3 scripts/inspect_metabolic_model.py`
- `python3 scripts/analyze_gpr_relationships.py`
- `python3 scripts/map_model_genes.py`
- `python3 scripts/validate_metabolic_model.py`

Primary Phase 2 reports and outputs:
- `data/processed/gene_model_mapping.csv`, `iml1515_genes.csv`, `iml1515_reactions.csv`, `iml1515_metabolites.csv`, `iml1515_gpr_summary.csv`
- `results/tables/` (model, compartment, subsystem, functional area, GPR, mapping, structural, balance, bounds, biomass, and feasibility summaries)
- `results/figures/` (`functional_subsystems.png`, `gpr_breakdown.png`, `genome_model_coverage.png`)
- `results/reports/gpr_analysis_summary.md` and `results/reports/phase2_metabolic_model_analysis.md`

## Running Stage 6 — DNA-to-Protein Mutation Experiments

From the repository root (requires `data/raw/NC_000913.3.gbff` from Phase 1):

```bash
python3 scripts/run_mutation_experiments.py
```

This extracts and validates CDS annotations for `b0179` (`lpxD`, `+` strand), `b3967` (`murI`, `+` strand), and `b0523` (`purE`, `-` strand), applies four verified mutations per gene (`silent`, `missense`, `nonsense`, and 1-nt `frameshift_deletion`), and writes:
- `results/tables/mutation_summary.csv` and `results/tables/mutation_sequence_comparison.csv`
- `results/sequences/` (`b0179_lpxD_*`, `b3967_murI_*`, `b0523_purE_*` FASTA files)
- `results/reports/stage6_mutation_experiments_report.md`

## Running Stage 7 — Small-RNA Secondary-Structure Experiments (`ViennaRNA`)

From the repository root (requires `data/raw/NC_000913.3.gbff` and `ViennaRNA`):

```bash
python3 scripts/run_rna_folding_experiments.py
```

This extracts 5'→3' RNA sequences for `b4442` (`micA`, `+` strand) and `b4451` (`ryhB`, `-` strand), applies stem, loop, and compensatory nucleotide substitutions, folds WT and mutant RNAs via ViennaRNA (`fc.mfe()`, `fc.pf()`, `fc.bpp()`), and writes:
- `results/tables/rna_folding_summary.csv` and `results/tables/rna_mutation_comparison.csv`
- `results/sequences/b4442_micA_rna.fasta` and `results/sequences/b4451_ryhB_rna.fasta`
- `results/structures/b4442_micA_structures.dbn` and `results/structures/b4451_ryhB_structures.dbn`
- `results/figures/rna_structure_micA.png` and `results/figures/rna_structure_ryhB.png`
- `results/reports/stage7_rna_folding_report.md`

## Running Stage 8 — Poorly Characterized Gene Investigation

From the repository root (integrating Phase 1 `NC_000913.3` annotations, Stage 1 Rousset CRISPRi scores, Phase 2 `iML1515` mapping, and saved UniProtKB/InterPro/MMseqs2/AlphaFold snapshots under `data/external/stage8/`):

```bash
python3 scripts/investigate_unknown_genes.py
```

This classifies all MG1655 CDS annotations into characterization tiers, prioritizes `b2948` (`yqgE`) and `b0631` (`ybeD`), and writes:
- `results/tables/unknown_gene_candidates.csv` and `results/tables/unknown_gene_evidence.csv`
- `results/reports/gene_profiles/b2948_yqgE_profile.md` and `results/reports/gene_profiles/b0631_ybeD_profile.md`
- `results/reports/stage8_unknown_gene_investigation_report.md`

## Scientific Integrity & Data Management

- Raw genome sequences, metabolic model files, and external experimental datasets are **not** committed to version control; provenance (source, version, and retrieval date) is tracked in [docs/data_sources.md](docs/data_sources.md).
- Strain distinctions (e.g., *E. coli* K-12 MG1655 vs. BW25113) and growth media definitions are explicitly verified and documented prior to benchmarking.
- Tests use small, clearly labeled synthetic fixtures and never represent scientific findings.

## License

This project is released under the [MIT License](LICENSE).
