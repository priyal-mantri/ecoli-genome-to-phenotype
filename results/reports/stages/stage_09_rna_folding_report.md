# Stage 9 Report — Small-RNA Sequence and Secondary-Structure Experiments

Generated (UTC): `2026-12-12T11:43:35Z`

> **Scope & Interpretation Caveat:** Predictions below use computational free-energy minimization (`ViennaRNA` v`2.8.0` at `37.0 °C`). Predicted MFE values and dot-bracket folds are model-derived estimates, **not** experimentally determined 3D structures, and do not prove altered *in vivo* RNA stability, Hfq/mRNA target binding, or gene regulation.

## 1. Objective

Evaluate how targeted nucleotide substitutions in paired stem positions, unpaired apical loops, and compensatory base-pair double mutants alter computationally predicted secondary structures of well-characterized *E. coli* K-12 MG1655 small regulatory RNAs (sRNAs).

## 2. sRNA Selection Rationale

- **`b4442` (`micA`, `+` strand, 73 nt):** MicA (73 nt, + strand) is a compact, well-characterized Hfq-dependent trans-acting sRNA induced by sigma-E envelope stress (Udekwu et al., 2005; Rasmussen et al., 2005) that base-pairs with ompA mRNA and terminates at a canonical 3' Rho-independent hairpin.
  - Reference annotation & context: NC_000913.3 ncRNA annotation (b4442 / micA); Udekwu et al. (2005) Genes Dev 19:2355-2366.
- **`b4451` (`ryhB`, `-` strand, 95 nt):** RyhB (95 nt, - strand) is a Fur-repressed, Hfq-dependent sRNA central to E. coli iron homeostasis (Masse & Gottesman, 2002 PNAS 99:4620-4625); it exercises reverse-strand 5'->3' extraction and exhibits an intermediate CRISPRi score in Rousset M9 (-1.219).
  - Reference annotation & context: NC_000913.3 ncRNA annotation (b4451 / ryhB); Masse & Gottesman (2002) PNAS 99:4620-4625.

## 3. Reference Sequence Extraction and Validation

| Locus Tag | Symbol | Feature | Coordinates (`NC_000913.3`) | Length (nt) | GC Fraction | MFE (kcal/mol) | Ensemble ΔG (kcal/mol) | Ensemble Diversity | Base Pairs |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `b4442` | `micA` | `ncRNA` | `2814802..2814874` (`+`) | 73 | 0.4247 | -20.50 | -21.80 | 4.92 | 19 |
| `b4451` | `ryhB` | `ncRNA` | `3580922..3581016` (`-`) | 95 | 0.5053 | -24.10 | -25.78 | 16.67 | 23 |

## 4. RNAfold Methodology

- **Engine:** `ViennaRNA` Python API (`RNA` v`2.8.0`, Zuker/McCaskill thermodynamic folding at `37.0 °C`).
- **Metrics computed per WT and variant sequence:** MFE dot-bracket structure and ΔG (`fc.mfe()`), McCaskill partition-function ensemble free energy (`fc.pf()`), mean pairwise base-pair distance / ensemble diversity (`fc.mean_bp_distance()`), centroid structure (`fc.centroid()`), base-pair probabilities (`fc.bpp()`), base-pair distance (`RNA.bp_distance()`), and full tree-edit distance (`RNA.tree_edit_distance()`).
- **Length preservation:** All variants use single- or double-nucleotide substitutions (`A/U/G/C`) on the 5'→3' oriented RNA strand so sequence length matches WT identically.

## 5. Mutation Design and Predicted Structural Changes

| Gene | Variant ID | Category | Mutation (1-based RNA) | Region Context | MFE (kcal/mol) | ΔMFE | `bp_distance` | `tree_dist` | Pairs (Shared/WT) | Structural Effect |
| --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- | --- |
| `micA` | `micA_stem_53C>G` | `stem_disruption` | `r.53C>G` | Terminator stem 5' arm (paired 53C-66G) | -16.10 | +4.40 | 1 | 4.0 | 18 (18/19) | `local_stem_destabilization` |
| `micA` | `micA_stem_66G>C` | `stem_disruption` | `r.66G>C` | Terminator stem 3' arm (paired 53C-66G) | -14.60 | +5.90 | 28 | 68.0 | 25 (8/19) | `disruptive_rearrangement` |
| `micA` | `micA_comp_53C>G_66G>C` | `compensatory_double` | `r.53C>G; r.66G>C` | Terminator stem pair (53G-66C restoration) | -20.50 | +0.00 | 0 | 0.0 | 19 (19/19) | `compensatory_restoration` |
| `micA` | `micA_loop_59A>U` | `loop_substitution` | `r.59A>U` | Terminator apical loop (unpaired pos 58-61 CACG) | -20.50 | +0.00 | 0 | 0.0 | 19 (19/19) | `structure_preserved` |
| `ryhB` | `ryhB_stem_71C>G` | `stem_disruption` | `r.71C>G` | 3' terminator stem 5' arm (paired 71C-85G) | -19.70 | +4.40 | 45 | 54.0 | 22 (0/23) | `disruptive_rearrangement` |
| `ryhB` | `ryhB_stem_85G>C` | `stem_disruption` | `r.85G>C` | 3' terminator stem 3' arm (paired 71C-85G) | -17.40 | +6.70 | 28 | 58.0 | 25 (10/23) | `disruptive_rearrangement` |
| `ryhB` | `ryhB_comp_71C>G_85G>C` | `compensatory_double` | `r.71C>G; r.85G>C` | 3' terminator stem pair (71G-85C restoration) | -24.10 | +0.00 | 0 | 0.0 | 23 (23/23) | `compensatory_restoration` |
| `ryhB` | `ryhB_loop_39A>U` | `loop_substitution` | `r.39A>U` | Stem-loop II apical loop (unpaired pos 37-42 CGACAU) | -24.10 | +0.00 | 0 | 0.0 | 23 (23/23) | `structure_preserved` |

## 6. Dot-Bracket Alignment & Compensatory Comparisons

### `micA` (`b4442`, `+` strand, 73 nt)

```text
WT_seq : GAAAGACGCGCAUUUGUUAUCAUCAUCCCUGAAUUCAGAGAUGAAAUUUUGGCCACUCACGAGUGGCCUUUUU
WT_MFE : ....((((......))))....(((((.(((....))).)))))......(((((((....))))))).....  (-20.50 kcal/mol)
micA_stem_53C>G         : ....((((......))))....(((((.(((....))).)))))......((.((((....)))).)).....  (-16.10, d=+4.40, bp=1)
micA_stem_66G>C         : .(((((.(.((((((((..((((((((.(((....))).))))).....)))......))))))))).)))))  (-14.60, d=+5.90, bp=28)
micA_comp_53C>G_66G>C   : ....((((......))))....(((((.(((....))).)))))......(((((((....))))))).....  (-20.50, d=+0.00, bp=0)
micA_loop_59A>U         : ....((((......))))....(((((.(((....))).)))))......(((((((....))))))).....  (-20.50, d=+0.00, bp=0)
```

- **`micA_stem_53C>G` (`r.53C>G`):** Local loss of 1 base pair(s) without broader stem rearrangement (bp_distance=1, delta_MFE=+4.40 kcal/mol).
- **`micA_stem_66G>C` (`r.66G>C`):** Substantial MFE structural shift (lost 11 / gained 17 base pairs; bp_distance=28, tree_edit_distance=68.0, delta_MFE=+5.90 kcal/mol).
- **`micA_comp_53C>G_66G>C` (`r.53C>G; r.66G>C`):** Compensatory pair restores the exact WT MFE base-pairing topology (bp_distance=0, delta_MFE=+0.00 kcal/mol).
- **`micA_loop_59A>U` (`r.59A>U`):** Predicted MFE base-pairing topology and free energy are unchanged (bp_distance=0, delta_MFE=+0.00 kcal/mol).

### `ryhB` (`b4451`, `-` strand, 95 nt)

```text
WT_seq : GCGAUCAGGAAGACCCUCGCGGAGAACCUGAAAGCACGACAUUGCUCACAUUGCUUCCAGUAUUACUUAGCCAGCCGGGUGCUGGCUUUUUUUUU
WT_MFE : ((((...((....)).))))((((....((..((((......))))..))....))))..........(((((((.....)))))))........  (-24.10 kcal/mol)
ryhB_stem_71C>G         : ((..(((((....((.....))....)))))..)).................((((..(((...))).))))((((((...))))))........  (-19.70, d=+4.40, bp=45)
ryhB_stem_85G>C         : ((((...((....)).))))((((.(((((..((((......))))......(((...(((...))).)))....))))).)).)).........  (-17.40, d=+6.70, bp=28)
ryhB_comp_71C>G_85G>C   : ((((...((....)).))))((((....((..((((......))))..))....))))..........(((((((.....)))))))........  (-24.10, d=+0.00, bp=0)
ryhB_loop_39A>U         : ((((...((....)).))))((((....((..((((......))))..))....))))..........(((((((.....)))))))........  (-24.10, d=+0.00, bp=0)
```

- **`ryhB_stem_71C>G` (`r.71C>G`):** Substantial MFE structural shift (lost 23 / gained 22 base pairs; bp_distance=45, tree_edit_distance=54.0, delta_MFE=+4.40 kcal/mol).
- **`ryhB_stem_85G>C` (`r.85G>C`):** Substantial MFE structural shift (lost 13 / gained 15 base pairs; bp_distance=28, tree_edit_distance=58.0, delta_MFE=+6.70 kcal/mol).
- **`ryhB_comp_71C>G_85G>C` (`r.71C>G; r.85G>C`):** Compensatory pair restores the exact WT MFE base-pairing topology (bp_distance=0, delta_MFE=+0.00 kcal/mol).
- **`ryhB_loop_39A>U` (`r.39A>U`):** Predicted MFE base-pairing topology and free energy are unchanged (bp_distance=0, delta_MFE=+0.00 kcal/mol).

## 7. Visual Comparisons

Base-pair arc diagrams and partition-function pairing probability profiles were generated for both sRNAs:

![MicA secondary-structure comparison](../../figures/mutations/rna_structure_micA.png)

![RyhB secondary-structure comparison](../../figures/mutations/rna_structure_ryhB.png)

- `results/figures/mutations/rna_structure_micA.png`
- `results/figures/mutations/rna_structure_ryhB.png`

## 8. Limitations and Interpretation

1. **Computational prediction vs. physical structure:** `ViennaRNA` MFE and partition-function outputs are thermodynamic nearest-neighbor predictions, not experimentally solved crystal, cryo-EM, or SHAPE-probed structures.
2. **MFE ΔG is an estimate:** Nearest-neighbor energy parameters omit pseudoknots, Mg2+ coordination details, co-transcriptional folding kinetics, and cellular protein chaperones (especially **Hfq**, which stabilizes both `MicA` and `RyhB` *in vivo*).
3. **Terminator-stem vs. target-seed region scope:** All tested substitutions target predicted internal or 3' Rho-independent structural terminator hairpins (`53C-66G` / loop `59` in `micA`; `71C-85G` / loop `39` in `ryhB`) and do **not** directly mutate or assay the target-mRNA base-pairing seed regions (e.g., the `ompA` interaction region of `MicA`).
4. **Structural shift does not prove biological loss of function:** Even a high `bp_distance` rearrangement or MFE shift does not prove altered target mRNA pairing, RNase E turnover, or cellular growth phenotype without wet-lab validation.
5. **Compensatory interpretation boundary:** Restoration of predicted WT dot-bracket structure and MFE demonstrates base-pair complementarity *in silico*, not experimental rescue of sRNA regulatory activity.

## 9. Generated Outputs

- `results/tables/rna_folding_summary.csv`
- `results/tables/rna_mutation_comparison.csv`
- `results/sequences/b4442_micA_rna.fasta`
- `results/sequences/b4451_ryhB_rna.fasta`
- `results/structures/b4442_micA_structures.dbn`
- `results/structures/b4451_ryhB_structures.dbn`
- `results/figures/mutations/rna_structure_micA.png`
- `results/figures/mutations/rna_structure_ryhB.png`
- `results/reports/stages/stage_09_rna_folding_report.md`
