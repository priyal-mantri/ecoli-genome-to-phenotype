# Genome-to-Phenotype Computational Modelling in *Escherichia coli* K-12 MG1655

**A genome-informed evaluation of single-gene knockout predictions in *E. coli* K-12 MG1655 using the `iML1515` metabolic model, integrated with CRISPRi experimental benchmarking, coding-sequence mutagenesis, small-RNA folding, and poorly characterized gene profiling.**

---

## 1. Project Overview & Motivation

Constraint-based genome-scale metabolic models (GEMs) map annotated enzyme-coding genes to cellular biomass synthesis through stoichiometric mass balance ($S v = 0$) and Boolean gene–protein–reaction (GPR) rules. For *Escherichia coli* K-12 MG1655, the `iML1515` reconstruction links `1,515` metabolic ORFs (plus spontaneous placeholder `s0001`) to `2,712` reactions and `1,877` metabolites across cytosolic, periplasmic, and extracellular compartments.

Yet stoichiometric models omit gene regulation, enzyme kinetics, transcriptional operon polarity, metabolite toxicity, and ~two-thirds of the genome outside core metabolism. This repository evaluates how accurately `iML1515` predicts single-gene knockout growth phenotypes across rich (`LB`) and minimal (`M9-glucose`) aerobic environments relative to isogenic MG1655 CRISPRi fitness measurements (Rousset et al., 2021), explains recurring model–experiment discrepancies, and traces selected loci through coding-sequence mutations, small-RNA secondary-structure folding, and multi-source functional profiling of uncharacterized essential-screen hits.

---

## 2. Scientific Objectives & Research Questions

**Primary research question:**  
How accurately can the `iML1515` genome-scale metabolic model predict the growth effects of single-gene knockouts in *E. coli* K-12 MG1655 under rich (`LB`) and minimal (`M9-glucose`) aerobic conditions?

**Secondary research questions:**
1. How do steady-state Flux Balance Analysis (FBA) predictions compare across Boolean GPR categories (`single_gene`, `complex_and`, `isoenzymes_or`, `mixed_and_or`)?
2. How does predictive sensitivity and conditional essentiality shift between nutrient-rich `LB_aerobic` and minimal `M9_glucose_aerobic` media?
3. Which structural or biological factors—such as unconstrained `OR`-rule isoenzyme bypasses, dead-end intermediate accumulation under $Sv = 0$, partial CRISPRi depletion, or operon polarity—drive disagreements between FBA and experimental fitness scores?
4. At finer molecular resolution, how do synonymous, missense, nonsense, and frameshift variants alter validated reference CDS translations, how do stem/loop/compensatory substitutions alter predicted sRNA thermodynamics, and what evidence vs. hypotheses exist for strongly defective uncharacterized loci absent from `iML1515`?

---

## 3. Scope & Limitations

- **In scope:** Reference genome characterization (`NC_000913.3`), SBML model auditing and GPR parsing (`iML1515`), isogenic MG1655 CRISPRi data processing, aerobic `LB` and `M9-glucose` FBA baseline and 1,515-gene knockout simulations, quantitative benchmarking, eight-gene spotlight selection, *in silico* DNA-to-protein mutation analysis (`lpxD`, `murI`, `purE`), thermodynamic sRNA secondary-structure prediction (`micA`, `ryhB`), and database hypothesis profiling (`yqgE`, `ybeD`).
- **Out of scope:** Wet-lab experiments, genetic engineering of living strains, molecular docking, protein structure prediction training, drug-target discovery, machine learning / deep learning models, and multi-species comparative genomics.
- **Interpretation guardrails:** Strain K-12 MG1655 is never conflated with K-12 BW25113; CRISPRi knockdown is treated strictly as transcriptional repression rather than genetic deletion; and computational FBA fluxes, thermodynamic MFE folds, and homology links generate hypotheses rather than proof of *in vivo* biological function.

---

## 4. Unified Workflow Overview (Stages 1–10)

| Stage | Analysis Module | Scope & Deliverable | Stage Guide | Detailed Report |
| --- | --- | --- | --- | --- |
| **Stage 1** | Reference genome characterization | NCBI RefSeq `NC_000913.3` validation, nucleotide composition, GC skew, 3-mers, 4,651 unique loci | [Stage 1 Guide](docs/stages/stage_01_genome_characterization.md) | [Stage 1 Report](results/reports/stages/stage_01_genome_characterization_report.md) |
| **Stage 2** | Metabolic model & mapping | `iML1515` SBML/JSON inspection, AST GPR breakdown, 12 pathway areas, mass/charge audit, 1,514/1,516 locus map | [Stage 2 Guide](docs/stages/stage_02_metabolic_model_analysis.md) | [Stage 2 Report](results/reports/stages/stage_02_metabolic_model_report.md) |
| **Stage 3** | Experimental CRISPRi processing | Rousset et al. (2021) MG1655 `Table S4` extraction, duplicate/NaN filtering (`3,272` usable CDS) | [Stage 3 Guide](docs/stages/stage_03_rousset_data_processing.md) | [Stage 3 Note](results/reports/stages/stage_03_rousset_data_note.md) |
| **Stage 4** | Growth media & baseline FBA | `M9_glucose_aerobic` (`0.876997 h^-1`) and `LB_aerobic` (`2.147542 h^-1`) constraints and WT feasibility | [Stage 4 Guide](docs/stages/stage_04_growth_media_fba.md) | [Stage 4 Report](results/reports/stages/stage_04_growth_media_report.md) |
| **Stage 5** | Genome-scale knockout sweep | Independent FBA deletion sweep of all `1,515` biological `iML1515` genes (excluding `s0001`) in both media | [Stage 5 Guide](docs/stages/stage_05_knockout_sweep.md) | [Stage 5 Report](results/reports/stages/stage_05_knockout_sweep_report.md) |
| **Stage 6** | Experimental benchmarking | `locus_tag` join (`n = 1,298` matched CDS/medium), 3×4 matrices, binary metrics, error analysis | [Stage 6 Guide](docs/stages/stage_06_experimental_benchmarking.md) | [Stage 6 Report](results/reports/stages/stage_06_experimental_comparison_report.md) |
| **Stage 7** | Evidence-based spotlight panel | Ranked screening and selection of 8 genes across core essential, M9-specific, disagreement, and `OR`-rule classes | [Stage 7 Guide](docs/stages/stage_07_spotlight_panel.md) | [Stage 7 Report](results/reports/stages/stage_07_spotlight_panel_report.md) |
| **Stage 8** | DNA-to-protein mutations | 12 verified CDS mutations (silent, missense, nonsense, 1-bp frameshift) in `lpxD`, `murI`, `purE` | [Stage 8 Guide](docs/stages/stage_08_dna_mutation_experiments.md) | [Stage 8 Report](results/reports/stages/stage_08_dna_mutation_report.md) |
| **Stage 9** | Small-RNA secondary structure | `ViennaRNA` MFE & ensemble folding across stem, loop, and compensatory variants in `micA` and `ryhB` | [Stage 9 Guide](docs/stages/stage_09_rna_folding_experiments.md) | [Stage 9 Report](results/reports/stages/stage_09_rna_folding_report.md) |
| **Stage 10** | Uncharacterized gene profiling | Tiered screening (`337` DUF/unknown ORFs) and deep evidence/hypothesis profiles for `yqgE` (`b2948`) & `ybeD` (`b0631`) | [Stage 10 Guide](docs/stages/stage_10_unknown_gene_investigation.md) | [Stage 10 Report](results/reports/stages/stage_10_unknown_gene_report.md) |

---

## 5. Key Results & Quantitative Findings

- **Reference Genome (`NC_000913.3` / Stage 1):** Length **`4,641,652` bp** (`0` ambiguous bases), GC content **`50.7907%`** (`A: 24.6203%`, `T: 24.5890%`, `G: 25.3679%`, `C: 25.4228%`), **`4,651` unique loci** including **`4,308` CDS entries** (`18` annotated pseudogene CDS), and bidirectional replication-origin (`oriC`) vs. terminus (*ter*) asymmetry in 10 kb sliding-window cumulative GC skew.
- **Metabolic Reconstruction (`iML1515` / Stage 2):** **`1,516` genes** (`1,515` biological ORFs + spontaneous pseudo-gene `s0001`), **`2,712` reactions** (`2,199` with GPRs: `1,210` `single_gene`, `490` `complex_and`, `378` `isoenzymes_or`, `121` `mixed_and_or`), **`1,877` metabolites**, and **`3` compartments** (`c`, `p`, `e`). Deterministic `locus_tag` alignment maps **`1,514 / 1,516` (`99.87%`)** model genes to `NC_000913.3`, leaving `s0001` and the split pseudogene locus `b4104` (`phnE`) unmapped.
- **Virtual Growth & Single-Gene Knockouts (Stages 4–5):** Baseline FBA yields maximal biomass rates of **`2.147542 h^-1`** in `LB_aerobic` and **`0.876997 h^-1`** in `M9_glucose_aerobic`. Screening all **`1,515` biological genes** predicts:
  - **`LB_aerobic`:** `103` essential (`rel_growth < 1e-6`), `8` strong impairment, `25` moderate impairment, `1,379` no substantial effect (`91.0%`).
  - **`M9_glucose_aerobic`:** `195` essential (`12.9%`), `8` strong impairment, `20` moderate impairment, `1,292` no substantial effect (`85.3%`).
  - **`92` genes** are uniquely model-essential under `M9_glucose_aerobic` (predominantly *de novo* amino-acid and nucleotide biosynthesis), alongside `103` core model-essential genes required in both environments.
- **Experimental Benchmarking (`n = 1,298` Matched CDS / Stage 6):** Joining `1,515` simulated model genes with `3,272` usable non-duplicate `MG1655` CRISPRi CDS records yields `1,298` matched loci per medium (`217` model genes excluded/unmatched, including `b1210`/`hemA`, `b4104`/`phnE`, and `b2092`/`gatC`; `1,974` usable experimental CDS absent from `iML1515`). Binary essentiality (`FBA < 1e-6` vs. `CRISPRi score < -3.0`):
  - **`LB_aerobic`:** Precision `0.7843`, Recall `0.5479`, Specificity `0.9809`, Balanced Accuracy **`0.7644`** (`80 TP, 22 FP, 1,130 TN, 66 FN`).
  - **`M9_glucose_aerobic`:** Precision `0.7938`, Recall `0.6814`, Specificity `0.9627`, Balanced Accuracy **`0.8221`** (`154 TP, 40 FP, 1,032 TN, 72 FN`).
  - Cross-condition shifts occur in `244` genes (`57` concordant M9-specific essentials such as `thrBC`, `leuACD`, `ilvDE`, `purE`; `142` experimental-only; `32` model-only; `13` both). Key model–experiment discrepancies trace to unweighted `OR`-rule isoenzyme substitutions (`fbaA` vs. `fbaB`; `pfkA` vs. `pfkB`), un-sunk steady-state dead-ends (`luxS` / `rhcys_c`), partial knockdown, and operon polarity.
- **Spotlight Panel, Sequence Mutagenesis & sRNA Folding (Stages 7–9):** Eight evidence-selected loci (`lpxD`, `murI`, `ilvD`, `purE`, `fbaA`, `luxS`, `pfkB`, `talB`) anchor Stage 8 coding-sequence perturbations (`12` validated variants across `lpxD`, `murI`, and reverse-strand `purE`, spanning synonymous codon stability, E16K/A14E/D19N missense changes, Q11*/E19*/Q24* nonsense truncations, and 50/123/32 aa frameshifts). In Stage 9, 5'- and 3'-arm terminator stem substitutions in `micA` (`73` nt, WT MFE `-20.50` kcal/mol) and `ryhB` (`95` nt, WT MFE `-24.10` kcal/mol) increase MFE (`+4.40` to `+6.70` kcal/mol) and induce pairing rearrangements (`bp_distance` `1`–`45`), whereas compensatory double variants restore exact wild-type MFE (`+0.00` kcal/mol) and `bp_distance = 0`.
- **Poorly Characterized Essential-Screen Loci (Stage 10):** Screening `337` `unknown_hypothetical_duf` CDS loci highlights **`yqgE` (`b2948`, `187` aa, `UniProt P0A8W5`)** and **`ybeD` (`b0631`, `87` aa, `UniProt P0A8J4`)**, both absent from `iML1515`, broadly conserved across bacterial UniRef100 homologues (`5,099` and `2,612` MMseqs2 hits) without reviewed `FUNCTION` comments, and showing strong CRISPRi growth defects (`yqgE` LB `-5.974`, M9 `-2.797`; `ybeD` LB `-3.297`, M9 `+0.003`). `yqgE` is positioned `0` bp upstream of essential nuclease `yqgF` (`b2949`, introducing a major operon-polarity caveat), while `ybeD` carries a direct *E. coli* NMR structure (PDB `1RWU`) resembling allosteric ACT-like domains without confirmed *in vivo* function.

---

## 6. Summary Figures

### Genome-Scale Single-Gene Knockout Sweep (`iML1515`, $n = 1,515$)
![Stage 5 genome-scale single-gene knockout summary](results/figures/overview/knockout_sweep_summary.png)
*Figure 1. Distribution of steady-state COBRApy FBA single-gene knockout predictions across all `1,515` biological `iML1515` genes under `LB_aerobic` and `M9_glucose_aerobic` (left) and cross-condition phenotype transitions (right, highlighting `103` core essentials and `92` M9-specific essentials). Generated programmatically from `results/tables/knockout_phenotype_summary.csv`; represents model FBA predictions rather than experimental viability.*

### Experimental Benchmarking Against MG1655 CRISPRi (`n = 1,298`)
![Stage 6 experimental validation confusion matrices](results/figures/overview/experimental_validation.png)
*Figure 2. Row-normalized 3×4 phenotype confusion matrices and binary essentiality metrics comparing `iML1515` FBA knockouts against Rousset et al. (2021) MG1655 CRISPRi scores in rich `LB` (left, Balanced Accuracy `0.764`) and minimal `M9-glucose` (right, Balanced Accuracy `0.822`). Rousset et al. assayed pooled CRISPRi transcriptional repression, whereas FBA models complete metabolic gene deletion.*

### DNA-to-Protein Sequence Mutations & sRNA Secondary-Structure Folding
![Stage 8 DNA and Stage 9 sRNA summary figure](results/figures/mutations/dna_rna_mutation_summary.png)
*Figure 3. Top (`Stage 8`): Translated polypeptide lengths and amino-acid consequences for `silent`, `missense`, `nonsense`, and 1-bp `frameshift_deletion` variants across `lpxD` (`+`), `murI` (`+`), and `purE` (`-`, `NC_000913.3` `transl_table=11`). Bottom (`Stage 9`): `ViennaRNA` thermodynamic destabilization ($\Delta\text{MFE}$) and base-pair distances across single-arm stem, compensatory double, and apical-loop variants in `micA` and `ryhB`. Sequence and MFE outputs do not establish *in vivo* fitness or target-regulation phenotypes.*

### Poorly Characterized Gene Evidence vs. Cautious Hypotheses
![Stage 10 unknown gene profiles](results/figures/unknown_genes/unknown_gene_profiles.png)
*Figure 4. Comparative evidence cards for `yqgE` (`b2948`) and `ybeD` (`b0631`), visually separating documented experimental/annotation records (top solid blue boxes: CRISPRi scores, `iML1515` absence, InterPro/Pfam domains, MMseqs2 homology, PDB/AlphaFold structures, and local `NC_000913.3` gene neighborhoods) from unconfirmed hypotheses and interpretation caveats (bottom dashed amber boxes: `0`-bp upstream `yqgE–yqgF` polarity risk and `ybeD` rich-medium uncertainty).*

---

## 7. Technologies & Computational Methods

- **Genome & Sequence Handling:** `Biopython` (`Bio.SeqIO`, `FeatureLocation`, `transl_table=11`)
- **Constraint-Based Metabolic Modelling:** `COBRApy` (`read_sbml_model`, AST `GPR` parser, `check_mass_balance()`, `single_gene_deletion`, GLPK LP solver)
- **Numerical Processing & Statistical Evaluation:** `NumPy`, `SciPy`, `Pandas`, `openpyxl`, Python standard-library `csv`
- **Visualization:** `Matplotlib` (`Agg` publication backend, PNG + SVG output), `Seaborn`
- **Thermodynamic RNA Folding (Optional):** `ViennaRNA` (`RNA` Python bindings, Zuker MFE + McCaskill partition function at `37.0 °C`)
- **Testing & Reproducibility:** `pytest`, `Jupyter` notebooks (`01`–`05`), `scripts/` CLI workflows

---

## 8. Repository Structure

```text
ecoli-genome-to-phenotype/
├── README.md
├── LICENSE
├── CITATION.cff
├── pyproject.toml
├── requirements.txt
├── docs/
│   ├── overview.md
│   ├── methodology.md
│   ├── data_sources.md
│   ├── research_questions.md
│   ├── references.md
│   └── stages/
│       ├── stage_01_genome_characterization.md
│       ├── ...
│       └── stage_10_unknown_gene_investigation.md
├── data/
│   ├── raw/                  # Excluded from Git (FASTA, GBFF, iML1515 XML/JSON, Rousset XLSX)
│   ├── processed/            # Derived tables (genes, model exports, KO sweeps, comparisons)
│   └── external/
├── notebooks/                # Interactive notebooks (01–05 aligned to Stages 1, 2, 5, 6)
├── src/ecoli_project/
│   ├── config.py
│   ├── genome/
│   ├── metabolic_model/
│   ├── simulation/
│   ├── benchmarking/
│   ├── sequence_analysis/
│   ├── rna/                  # Lazy-imports optional ViennaRNA package
│   ├── annotation/
│   └── visualization/
├── scripts/                  # Standalone CLI runners for Stages 1–10 and summary figures
├── tests/                    # Synthetic-fixture and integrity unit tests
└── results/
    ├── figures/
    │   ├── overview/         # Figure 1, Figure 2, plus Stage 1 sequence plots
    │   ├── metabolism/       # Stage 2 functional, GPR, and genome-coverage plots
    │   ├── mutations/        # Figure 3, plus micA and ryhB arc/probability diagrams
    │   └── unknown_genes/    # Figure 4
    ├── tables/
    ├── sequences/
    ├── structures/
    └── reports/
        ├── stages/           # Stage 1–10 markdown reports + final repository audit
        └── gene_profiles/    # b2948 (yqgE) and b0631 (ybeD) detailed profiles
```

---

## 9. Installation & Dependencies

Core analyses (Stages 1–8 and Stage 10, plus figure reproduction and non-RNA tests) require Python `>=3.10`:

```bash
git clone https://github.com/priyal-mantri/ecoli-genome-to-phenotype.git
cd ecoli-genome-to-phenotype
python -m venv .venv
source .venv/bin/activate
pip install --upgrade pip
pip install -e ".[dev]"
```

### Optional `ViennaRNA` Dependency (Stage 9 Only)

`ViennaRNA` is isolated as an optional extra (`[rna]`) because Stage 9 secondary-structure prediction is the only module that requires compiled thermodynamic folding bindings; the rest of the package imports `RNA` lazily and runs without `ViennaRNA` installed:

```bash
# Install core package plus optional ViennaRNA (>=2.6.0)
pip install -e ".[dev,rna]"
# Alternatively, via conda/mamba if binary wheels are unavailable on your platform:
# conda install -c bioconda viennarna
```

Run the core test suite (note that Stage 9 `ViennaRNA`-specific tests automatically `importorskip("RNA")` when `ViennaRNA` is absent):

```bash
pytest -v
```

---

## 10. Reproduction Instructions

All pipeline stages can be executed sequentially from `data/raw/` inputs or regenerated individually:

```bash
# Stage 1: Reference genome retrieval & sequence characterization
python3 scripts/download_reference_genome.py
python3 scripts/run_sequence_analysis.py

# Stage 2: iML1515 model retrieval, characterization, GPR audit & genome mapping
python3 scripts/download_metabolic_model.py
python3 scripts/run_phase2_analysis.py

# Stage 3: Experimental Rousset et al. (2021) MG1655 CRISPRi retrieval & processing
python3 scripts/download_rousset_data.py
python3 scripts/process_rousset_data.py

# Stage 4: Growth media configuration & baseline wild-type FBA
python3 scripts/configure_growth_media.py

# Stage 5: 1,515-gene single-knockout FBA sweep (LB & M9-glucose)
python3 scripts/run_knockout_sweep.py

# Stage 6: Experimental benchmarking & discrepancy analysis
python3 scripts/run_experimental_comparison.py

# Stage 7: Evidence-based 8-gene spotlight panel selection
python3 scripts/select_spotlight_panel.py

# Stage 8: DNA-to-protein mutation experiments (lpxD, murI, purE)
python3 scripts/run_mutation_experiments.py

# Stage 9: Small-RNA thermodynamic folding experiments (requires optional [rna] extra)
python3 scripts/run_rna_folding_experiments.py

# Stage 10: Poorly characterized gene profiling (offline local mode skips live API fetch if cached)
python3 scripts/investigate_unknown_genes.py

# Summary Figures (PNG + SVG for Figures 1–4 from validated CSVs)
MPLCONFIGDIR=/tmp/mpl python3 scripts/generate_summary_figures.py
```

---

## 11. Data Provenance & Reproducibility

Primary raw files remain unmodified in `data/raw/` and excluded from Git tracking via `.gitignore`:

| Dataset / Model | Identifier / Version | Retrieval Timestamp (UTC) | Verified SHA-256 Digest |
| --- | --- | --- | --- |
| Reference Genome FASTA | `NC_000913.3` (`U00096.3`) | `2026-12-02T15:26:53Z` | `6b195feda4c66140f6762742eb8b30c2652f02b45878b174f5b00ef85ecc95d7` |
| Reference GenBank Annotation | `NC_000913.3` (`9,285` features) | `2026-12-02T15:26:53Z` | `313752bfe10d4aaf04abdb541a1309bce9a6b66f059e75fe215898e736a5a8a5` |
| Metabolic Model SBML | `iML1515` (BiGG Oct 31, 2019) | `2026-12-07T06:52:13Z` | `9c772d44ca43350e40dc7ee86c7aa148796856be1eea45e5406c6df8f7dcde28` |
| Companion Model JSON | `iML1515.json` (`2,712` subsystems) | `2026-12-07T06:52:13Z` | `b0f9199f048779bb08a14dfa6c09ec56d35b8750d2f99681980d0f098355fbf5` |
| Experimental CRISPRi Workbook | Rousset et al. (2021) MOESM4 | `2026-12-12T10:29:40Z` | `aead9541d1be07fbec9ffb91729895af5904cbd330de32d56a4a6c4b3b52abb3` |

Full source URLs, Stage 10 external database snapshot timestamps (`2026-12-12T11:56:46Z`), and mapping exceptions are cataloged in [docs/data_sources.md](docs/data_sources.md).

---

## 12. Scientific Limitations & Interpretation Cautions

1. **CRISPRi vs. Genetic Deletion:** Pooled CRISPRi screens measure transcriptional repression rather than clean null alleles; incomplete knockdown yields false FBA essentiality (`FP`), while co-transcribed **operon polarity** (exemplified by `yqgE` sitting `0` bp upstream of `yqgF`) can cause apparent fitness defects independent of the upstream gene product.
2. **Steady-State & Unweighted GPR Idealizations:** Standard FBA enforces $S v = 0$, maximum biomass yield, and unweighted Boolean `OR` rules without enzyme kinetics or regulation, producing both false negatives (`fbaA`/`fbaB`, `pfkA`/`pfkB`) and mass-balance dead-end artifacts (`luxS` / `rhcys_c`).
3. **Rich-Medium Constraints:** `LB_aerobic` captures defined monomeric amino-acid, nucleobase, and vitamin uptake bounds rather than complex Miller's LB oligopeptide mixtures.
4. **Molecular & Functional Inference Boundaries:** CDS mutations (Stage 8), thermodynamic MFE shifts (Stage 9), and AlphaFold/PDB/InterPro homology (Stage 10) provide sequence-level metrics and testable hypotheses; none substitute for wet-lab biochemical characterization or non-polar genetics.

---

## 13. References & Citation

Key references across genomics, constraint-based modelling, experimental essentiality, sRNA structure, and structural annotation are listed in [docs/references.md](docs/references.md). Software citation metadata is provided in [CITATION.cff](CITATION.cff).

## 14. License

Released under the **MIT License** — see [LICENSE](LICENSE).
