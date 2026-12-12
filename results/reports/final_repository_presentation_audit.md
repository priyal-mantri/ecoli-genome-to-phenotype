# Final Repository Presentation & Reproducibility Audit

Generated (UTC): `2026-12-12T12:35:00Z`  
Scope: Unified Stage 1–10 numbering alignment, structural organization, publication summary visualizations, root `README.md` presentation, optional `ViennaRNA` dependency verification, and repository integrity checks.

## 1. Unified Stage Numbering Migration

All project documentation (`README.md`, `docs/*.md`, `docs/stages/*.md`), notebooks (`notebooks/01`–`05`), CLI script descriptions/output defaults (`scripts/*.py`), stage reports (`results/reports/stages/*.md`), and report-path unit test assertions were aligned to a single sequential workflow:

| Unified Stage | Legacy Label | Scope | Canonical Report Path |
| --- | --- | --- | --- |
| Stage 1 | Phase 1 | Reference genome characterization (`NC_000913.3`) | `results/reports/stages/stage_01_genome_characterization_report.md` |
| Stage 2 | Phase 2 | `iML1515` metabolic model, GPR rules & locus mapping | `results/reports/stages/stage_02_metabolic_model_report.md`, `stage_02_gpr_analysis_summary.md` |
| Stage 3 | Stage 1 | Rousset et al. (2021) MG1655 CRISPRi processing | `results/reports/stages/stage_03_rousset_data_note.md` |
| Stage 4 | Stage 2 | Growth media configuration & baseline wild-type FBA | `results/reports/stages/stage_04_growth_media_report.md` |
| Stage 5 | Stage 3 | Genome-scale 1,515-gene single-knockout FBA sweep | `results/reports/stages/stage_05_knockout_sweep_report.md` |
| Stage 6 | Stage 4 | Experimental benchmarking & error analysis (`n = 1,298`) | `results/reports/stages/stage_06_experimental_comparison_report.md` |
| Stage 7 | Stage 5 | Evidence-based eight-gene spotlight panel selection | `results/reports/stages/stage_07_spotlight_panel_report.md` |
| Stage 8 | Stage 6 | DNA-to-protein mutation analysis (`lpxD`, `murI`, `purE`) | `results/reports/stages/stage_08_dna_mutation_report.md` |
| Stage 9 | Stage 7 | Small-RNA secondary-structure folding (`micA`, `ryhB`) | `results/reports/stages/stage_09_rna_folding_report.md` |
| Stage 10 | Stage 8 | Poorly characterized gene profiling (`yqgE`, `ybeD`) | `results/reports/stages/stage_10_unknown_gene_report.md` |

Public Python package symbol names and top-level CLI script filenames (`scripts/run_phase2_analysis.py`, internal helper names) were preserved for backwards compatibility. Automated scanning across `README.md`, `docs/`, `notebooks/`, and `results/reports/` found zero stray legacy `Phase` headings.

## 2. Structural Reorganization & Version-Control Hygiene

- **Documentation hierarchy:** Moved `docs/project_overview.md` to `docs/overview.md` and added 10 focused stage guides under `docs/stages/`.
- **Report hierarchy:** Consolidated all 11 narrative stage and GPR reports under `results/reports/stages/`, keeping `b2948_yqgE_profile.md` and `b0631_ybeD_profile.md` under `results/reports/gene_profiles/`.
- **Figure hierarchy:** Organized intermediate stage plots and publication summary figures under `results/figures/{overview,metabolism,mutations,unknown_genes}/`.
- **`.gitignore` policy:** `data/raw/`, intermediate plots, and SVG vector exports remain excluded from version control, while only the four root-README summary PNG figures (`knockout_sweep_summary.png`, `experimental_validation.png`, `dna_rna_mutation_summary.png`, `unknown_gene_profiles.png`) are unignored under `results/figures/`.
- **Commit policy:** All structural moves, edits, and additions remain unstaged/staged locally; no commit or push was performed.

## 3. Summary Visualizations (Generated From Validated CSVs)

Implemented in [summary_plots.py](../../src/ecoli_project/visualization/summary_plots.py) and executed via [generate_summary_figures.py](../../scripts/generate_summary_figures.py), loading required columns strictly from repository CSV outputs via Python's standard `csv` module:

1. **`results/figures/overview/knockout_sweep_summary.png` (+ `.svg`)** — Summarizes FBA single-knockout predictions across `1,515` biological `iML1515` genes under `LB_aerobic` and `M9_glucose_aerobic` alongside cross-condition shifts (`103` core essentials, `92` M9-specific essentials), clearly labeled as steady-state FBA model predictions.
2. **`results/figures/overview/experimental_validation.png` (+ `.svg`)** — Two-panel 3×4 row-normalized confusion matrices (`n = 1,298` matched CDS per condition) paired with exact binary essentiality metrics (`LB` Balanced Accuracy `0.764`, `M9` Balanced Accuracy `0.822`) and an explicit CRISPRi-vs-deletion caveat.
3. **`results/figures/mutations/dna_rna_mutation_summary.png` (+ `.svg`)** — Visually separated Part A (Stage 8 polypeptide length/amino-acid consequences across `lpxD`, `murI`, `purE`) and Part B (Stage 9 `ViennaRNA` $\Delta\text{MFE}$ and `bp_distance` shifts across `micA` and `ryhB` stem, compensatory, and loop variants).
4. **`results/figures/unknown_genes/unknown_gene_profiles.png` (+ `.svg`)** — Side-by-side comparative cards for `yqgE` (`b2948`) and `ybeD` (`b0631`) distinguishing solid-framed documented evidence (CRISPRi fitness, `iML1515` absence, InterPro/Pfam, MMseqs2 homology, PDB/AlphaFold, and `NC_000913.3` genomic neighborhood) from dashed-framed cautious hypotheses, including the `0`-bp `yqgE–yqgF` operon-polarity caveat.

## 4. `ViennaRNA` Optional Dependency Verification

- Declared `rna = ["ViennaRNA>=2.6.0"]` under `[project.optional-dependencies]` in `pyproject.toml` and documented optional installation in `requirements.txt` and `README.md`.
- Confirmed `src/ecoli_project/rna/folding.py` performs lazy import of `RNA` inside folding functions rather than at package import time.
- Added `pytest.importorskip("RNA")` guards to the two `ViennaRNA`-dependent tests in `tests/test_rna_folding.py`.
- Simulating a missing `RNA` module via `sys.meta_path` confirmed non-RNA test execution cleanly passes core unit tests (`52 passed, 2 skipped` when `ViennaRNA` is absent).

## 5. Verification Results Summary

| Verification Check | Command / Scope | Outcome |
| --- | --- | --- |
| Full pytest suite | `MPLCONFIGDIR=/tmp/mpl pytest -v` | `54 passed` (`0 failed`, `0 skipped`, includes `tests/test_summary_figures.py`) |
| Core suite without `ViennaRNA` | `pytest -q` with `RNA` import blocked | `52 passed, 2 skipped` (`test_viennarna_folding...`, `test_stage7_script...` skipped cleanly) |
| Summary figure reproduction | `MPLCONFIGDIR=/tmp/mpl python3 scripts/generate_summary_figures.py` | Generated all 4 PNG + 4 SVG figures from CSVs; visually inspected via PNG reads |
| Notebook JSON validation | `json.load` across `notebooks/*.ipynb` | All 5 notebooks valid JSON with non-empty cells |
| Markdown link & image audit | Link resolution across `README.md`, `docs/**/*.md`, `results/reports/**/*.md` | Zero broken links |
| Script CLI entrypoint audit | `python3 <script> --help` on all 14 scripts cited in `README.md` | All 14 exited `0` |
| Raw dataset SHA-256 verification | Digests computed across all 5 files under `data/raw/` | Byte-identical match to `docs/data_sources.md` provenance table |

## 6. Verified Raw Dataset SHA-256 Digests

- `data/raw/NC_000913.3.fasta`: `6b195feda4c66140f6762742eb8b30c2652f02b45878b174f5b00ef85ecc95d7` (`4,708,035` bytes)
- `data/raw/NC_000913.3.gbff`: `313752bfe10d4aaf04abdb541a1309bce9a6b66f059e75fe215898e736a5a8a5` (`11,450,917` bytes)
- `data/raw/iML1515.xml`: `9c772d44ca43350e40dc7ee86c7aa148796856be1eea45e5406c6df8f7dcde28` (`11,412,293` bytes)
- `data/raw/iML1515.json`: `b0f9199f048779bb08a14dfa6c09ec56d35b8750d2f99681980d0f098355fbf5` (`3,062,491` bytes)
- `data/raw/41564_2020_839_MOESM4_ESM.xlsx`: `aead9541d1be07fbec9ffb91729895af5904cbd330de32d56a4a6c4b3b52abb3` (`20,449,991` bytes)
