# Stage 9 — Small-RNA Sequence and Secondary-Structure Experiments

## Scientific Objective

Evaluate how single-nucleotide substitutions in predicted stem arms, apical loops, and compensatory base pairs affect thermodynamic Minimum Free Energy (MFE) secondary-structure predictions of two characterized *E. coli* small regulatory RNAs (`micA` and `ryhB`).

## Execution Command

Requires optional dependency `ViennaRNA`:

```bash
pip install ".[rna]"
python3 scripts/run_rna_folding_experiments.py
```

## Methods

- Extracts 5'->3' `ncRNA` coordinates from `NC_000913.3.gbff`, converts `T -> U` (`micA`: `b4442`, `73` nt, `+`; `ryhB`: `b4451`, `95` nt, `-`), and computes MFE folds, ensemble free energies, centroid structures, `bp_distance`, and tree-edit distances at `37.0 °C` via `ViennaRNA` (`RNA` v`2.8.0`).
- Evaluates four variants per sRNA: 5'-arm stem disruption, 3'-arm stem disruption, compensatory double mutant restoring Watson-Crick pairing, and an apical loop substitution.

## Primary Findings

- **`micA` (WT MFE `-20.50` kcal/mol, `19` bp):** `r.53C>G` (`ΔMFE +4.40`, `bp_dist 1`), `r.66G>C` (`ΔMFE +5.90`, `bp_dist 28`), compensatory `r.53C>G; r.66G>C` (`ΔMFE 0.00`, `bp_dist 0`, exact WT topology restored), and loop `r.59A>U` (`ΔMFE 0.00`, `bp_dist 0`).
- **`ryhB` (WT MFE `-24.10` kcal/mol, `23` bp):** `r.71C>G` (`ΔMFE +4.40`, `bp_dist 45`), `r.85G>C` (`ΔMFE +6.70`, `bp_dist 28`), compensatory `r.71C>G; r.85G>C` (`ΔMFE 0.00`, `bp_dist 0`, exact WT topology restored), and loop `r.39A>U` (`ΔMFE 0.00`, `bp_dist 0`).
- **Interpretation & target-seed caveat:** The tested substitutions probe predicted 3' structural terminator stems (`micA` `53C-66G`; `ryhB` `71C-85G`) and apical loops rather than the target-mRNA pairing seed regions (such as the 5' *ompA*-pairing region of `MicA`). Restoring predicted WT dot-bracket topology and MFE demonstrates secondary-structure complementarity *in silico*, not restored *in vivo* target regulation or Hfq/RNase E stability.

## Key Artifacts

- **Tables & figures:** [rna_folding_summary.csv](../../results/tables/rna_folding_summary.csv), [rna_mutation_comparison.csv](../../results/tables/rna_mutation_comparison.csv), [dna_rna_mutation_summary.png](../../results/figures/mutations/dna_rna_mutation_summary.png), [rna_structure_micA.png](../../results/figures/mutations/rna_structure_micA.png), [rna_structure_ryhB.png](../../results/figures/mutations/rna_structure_ryhB.png)
- **Structures, sequences & report:** `results/sequences/b*_rna.fasta`, `results/structures/b*_structures.dbn`, [stage_09_rna_folding_report.md](../../results/reports/stages/stage_09_rna_folding_report.md)
