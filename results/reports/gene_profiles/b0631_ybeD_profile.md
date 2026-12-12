# Gene Investigation Profile — `b0631` (`ybeD`)

External Evidence Snapshot: `Retrieved: 2026-12-12T11:56:46Z`

> **Caution:** Computational sequence, domain, neighborhood, and predicted structure analyses generate hypotheses only and do not establish biochemical or cellular function.

## 1. Documented Gene & Project Integration

- **Locus tag / Symbol:** `b0631` / `ybeD` (`UniProtKB: P0A8J4`, `RefSeq Protein: NP_415164.1`)
- **Coordinates (`NC_000913.3`):** `662379..662642 (-)`, `264` bp CDS / `87` aa
- **GenBank Product Annotation:** DUF493 domain-containing protein YbeD
- **iML1515 Metabolic Model Status:** `in_iml1515 = False` (`not_applicable_absent_from_iML1515` — absent genes cannot be assigned a model knockout phenotype)
- **Rousset et al. (2021) CRISPRi Fitness Scores (`DOI:10.1038/s41564-020-00839-y`):** `MG1655_LB` = -3.2975 (`essential_strong_defect`); `MG1655_M9` = 0.0033 (`no_substantial_defect`)
- **Selection Rationale:** Conserved bacterial DUF493 / UPF0250 protein (87 aa) with an LB-specific strong CRISPRi defect (-3.297) and neutral M9-glucose phenotype (+0.003), absent from iML1515, lacking any UniProtKB FUNCTION comment across the entire IPR007454 family, and supported by an experimental E. coli solution NMR structure (PDB 1RWU) plus AlphaFold prediction.

## 2. Genomic Neighborhood (`NC_000913.3` Window ±2 Loci)

| Locus Tag | Symbol | Coords (`NC_000913.3`) | Strand | Gap (bp) | `iML1515` | CRISPRi LB | CRISPRi M9 | Product |
| --- | --- | --- | --- | ---: | --- | ---: | ---: | --- |
| `b0629` | `ybeF` | `660425..661378` | `-` | 1000 | `False` | NA | NA | putative DNA-binding transcriptional regulator YbeF |
| `b0630` | `lipB` | `661637..662278` | `-` | 100 | `True` | -2.2335 | -1.7127 | lipoyl(octanoyl) transferase |
| **`b0631`** | `ybeD` | `662379..662642` | `-` | 0 | `False` | -3.2975 | 0.0033 | DUF493 domain-containing protein YbeD |
| `b0632` | `dacA` | `662752..663963` | `-` | 109 | `True` | 0.0165 | -0.9179 | D-alanyl-D-alanine carboxypeptidase DacA |
| `b0633` | `rlpA` | `664102..665190` | `-` | 1459 | `False` | 0.0725 | -0.5045 | rare lipoprotein RlpA |

## 3. External Annotation & Homology Evidence

- **UniProtKB (`P0A8J4`):** `UPF0250 protein YbeD` (Annotation score: `2.0/5`; curated `FUNCTION` comment present: `False`)
  - Similarity note: Belongs to the UPF0250 family
  - GO terms: GO:0005829 (C:cytosol); GO:0034605 (P:cellular response to heat)
  - UniProt PubMed references: 8444795, 8905232, 9278503, 16738553, 15547281
- **InterProScan / InterPro Member Matches (`8` entries):**
  - `G3DSA:3.30.70.260` (`cathgene3d`, `homologous_superfamily`): G3DSA:3.30.70.260 (aa `1-87`)
  - `IPR007454` (`interpro`, `family`): Uncharacterised protein family UPF0250, YbeD-like (aa `1-87`)
  - `IPR027471` (`interpro`, `homologous_superfamily`): YbeD-like domain superfamily (aa `1-87`)
  - `MF_00659` (`hamap`, `family`): UPF0250 protein YbeD [ybeD] (aa `1-87`)
  - `NF003447` (`ncbifam`, `family`): DUF493 family protein YbeD (aa `1-87`)
  - `PF04359` (`pfam`, `domain`): Protein of unknown function (DUF493) (aa `7-87`)
  - `PTHR38036` (`panther`, `family`): UPF0250 PROTEIN YBED (aa `1-87`)
  - `SSF117991` (`ssf`, `homologous_superfamily`): YbeD/HP0495-like (aa `1-87`)
- **Sequence Similarity (`MMseqs2 (ColabFold API / UniRef100)`):** `2,612` bacterial homologues retrieved (top 5 shown below):

| Target ID | Query Coverage | E-value | Seq Identity | Alignment Length |
| --- | ---: | ---: | ---: | ---: |
| `UniRef100_UPI002225F91D` | 100.0% | `1.17e-26` | 85.0% | 87 |
| `UniRef100_A0A1S1HVR0` | 100.0% | `2.20e-26` | 87.3% | 87 |
| `UniRef100_A0A4R1NBE0` | 100.0% | `3.02e-26` | 87.3% | 87 |
| `UniRef100_A0A0L7TDW9` | 100.0% | `1.47e-25` | 85.0% | 87 |
| `UniRef100_A0A4U1BE57` | 100.0% | `2.02e-25` | 59.7% | 87 |

## 4. Structural Evidence (PDB & AlphaFold DB)

- **Experimental PDB context:** Direct E. coli K-12 solution NMR structure PDB 1RWU (Northeast Structural Genomics Consortium; Kozlov et al., 2004 J. Bacteriol., PMID 15547281), noting structural similarity of the mixed alpha-beta fold to allosteric ACT-like regulatory domains; Helicobacter pylori ortholog HP_0495 (O25237, 20.7% global identity) also has NMR structures (PDB 2H9Z, 2JOQ) with unknown function.
- **AlphaFold DB (`AF-P0A8J4-F1`, v6):** Global pLDDT = `86.06` (`Very High >90`: 55.2%, `Confident 70-90`: 33.3%, `Low 50-70`: 10.3%, `Very Low <50`: 1.1%)
  - Predicted Aligned Error (PAE): Mean = `7.03 Å`, residue pairs `<5 Å` = `47.3%`.

## 5. Cautious Hypotheses & Proposed Validation Experiments

### H1: Small-molecule-binding allosteric regulatory module active during rapid rich-medium growth or cell-envelope/stress adaptation (Confidence: `moderate`)
- **Supporting evidence:** Experimental NMR fold (PDB 1RWU) reported as structurally homologous to allosteric regulatory domains (PMID 15547281); strong CRISPRi fitness defect restricted to rich LB medium (-3.297) vs. neutral M9 (+0.003); downstream lipB (-2.23 LB / -1.71 M9) does not easily explain an LB-only CRISPRi defect; UniProt GO heat-response / cytosol terms.
- **Alternative explanations / caveats:** LB-specific defect could arise from condition-dependent CRISPRi sgRNA efficiency, indirect transcriptional interference in the dacA-ybeD-lipB locus (note dacA peptidoglycan carboxypeptidase is 109 bp upstream on the - strand), or an unmodeled rich-medium stress sensitivity.
- **Test experiment:** Generate a clean delta-ybeD knockout in MG1655 and compare growth curves in LB vs. M9-glucose, complemented with wild-type ybeD vs. point variants in the putative ligand-binding pocket of PDB 1RWU.

### H2: Accessory factor modulating lipB / lipoyl-protein or cell-envelope homeostasis in nutrient-rich broth (Confidence: `low`)
- **Supporting evidence:** Proximity (100 bp) upstream of lipB (b0630, lipoyl(octanoyl) transferase) on the - strand and shared operon-region characterization literature (PMID 8444795).
- **Alternative explanations / caveats:** LipB is modeled in iML1515 (essential in M9 without exogenous lipoate), whereas ybeD has +0.003 in M9, indicating any ybeD effect is distinct from simple loss of lipB catalysis.
- **Test experiment:** Measure lipoate-dependent enzyme activities (PDH/OGDH) and lipB expression in delta-ybeD vs. WT grown in LB and M9-glucose.

**Summary of Next Experimental Steps (Not Performed Here):**
- Clean delta-ybeD growth-kinetics comparison in LB vs. M9-glucose (plus heat/envelope stress assays) with plasmid complementation.
- NMR titration / thermal shift ligand screening against amino acids and central metabolites using recombinant YbeD (guided by PDB 1RWU).
- Transcriptional reporter / RT-qPCR checks on flanking dacA and lipB under ybeD CRISPRi knockdown vs. delta-ybeD deletion.
