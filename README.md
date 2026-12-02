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

| Phase | Title | Status |
| --- | --- | --- |
| **Setup** | Repository structure, documentation, package skeleton, and test harness | **Completed** |
| **Phase 1** | Reference Genome Retrieval and Sequence Analysis (`NC_000913.3` / `U00096.3`) | **Completed** |
| **Phase 2** | Functional and Metabolic Model Analysis (`iML1515` & GPR mapping) | Pending approval |
| **Phase 3** | Computational Modelling and In-Silico Gene Knockouts (FBA) | Pending |
| **Phase 4** | Experimental Comparison, Evaluation, and Error Analysis | Pending |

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

## Scientific Integrity & Data Management

- Raw genome sequences, metabolic model files, and external experimental datasets are **not** committed to version control; provenance (source, version, and retrieval date) is tracked in [docs/data_sources.md](docs/data_sources.md).
- Strain distinctions (e.g., *E. coli* K-12 MG1655 vs. BW25113) and growth media definitions are explicitly verified and documented prior to benchmarking.
- Tests use small, clearly labeled synthetic fixtures and never represent scientific findings.

## License

This project is released under the [MIT License](LICENSE).
