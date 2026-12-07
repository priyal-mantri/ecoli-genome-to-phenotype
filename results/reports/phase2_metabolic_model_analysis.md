# Phase 2 Metabolic Model Analysis Report — `iML1515`

Generated (UTC): `2026-12-07T07:06:07Z`

## 1. Model Identity and Provenance

- **Model Identifier:** `iML1515` (published reference: Monk et al., 2017, *Nature Biotechnology*, PMID `29020004`)
- **Target Organism & Genome:** *Escherichia coli* str. K-12 substr. MG1655 (`NC_000913.3`)
- **Authoritative SBML Source:** `https://bigg.ucsd.edu/static/models/iML1515.xml` (BiGG Models v2 API: `https://bigg.ucsd.edu/api/v2/models/iML1515`, BiGG last updated `Oct 31, 2019`)
- **Local SBML File:** `data/raw/iML1515.xml` (11,412,293 bytes, SHA-256 `9c772d44ca43350e40dc7ee86c7aa148796856be1eea45e5406c6df8f7dcde28`; preserved unmodified)
- **Companion Subsystem JSON (`iML1515.json`):** `https://bigg.ucsd.edu/static/models/iML1515.json` (3,062,491 bytes, SHA-256 `b0f9199f048779bb08a14dfa6c09ec56d35b8750d2f99681980d0f098355fbf5`); used strictly read-only for curated pathway/subsystem labels absent from the SBML export.
- **Published Description vs. Downloaded Model Note:** While the reconstruction name (`iML1515`) reflects 1,515 *E. coli* metabolic ORFs, the BiGG `iML1515` distribution contains **1,516 gene entries** because it includes the pseudo-gene identifier `s0001` used by BiGG for spontaneous/non-enzymatic reactions. Additionally, the BiGG SBML Level 3 export leaves `rxn.subsystem` and SBML `groups` empty across all 2,712 reactions (`0` populated in SBML directly), whereas the companion BiGG `iML1515.json` provides curated subsystem labels for 2,686 reactions (`26` remain `Unassigned`).

## 2. Model Structure and Statistics

| Component | Total Count | Unique Identifiers |
| --- | ---: | ---: |
| Genes | 1,516 | 1,516 |
| Reactions | 2,712 | 2,712 |
| Metabolites | 1,877 | 1,877 |
| Compartments | 3 | 3 |

### Compartments

| ID | Name | Metabolites | Associated Reactions |
| --- | --- | ---: | ---: |
| `c` | cytosol | 1,071 | 1,865 |
| `e` | extracellular space | 341 | 691 |
| `p` | periplasm | 465 | 1,024 |

## 3. Functional Metabolic Representation

All 12 target metabolic areas were verified directly against `iML1515` reactions and companion BiGG subsystem annotations (see `results/tables/subsystem_summary.csv`, `results/tables/functional_areas_summary.csv`, and `results/figures/functional_subsystems.png`).

| Functional Area | Reactions | Verification Basis | Sample Verified Landmarks |
| --- | ---: | --- | --- |
| Central carbon metabolism (combined core subsystems) | 72 | Curated subsystems: Glycolysis/Gluconeogenesis, PPP, Pyruvate, TCA, Anaplerotic, Glyoxylate | `HEX1;PFK;G6PDH2r;PDH;CS;MDH` |
| Glycolysis / Gluconeogenesis | 23 | Subsystem 'Glycolysis/Gluconeogenesis' | `HEX1;PGI;PFK;FBA;TPI;GAPD;PGK;PGM;ENO;PYK` |
| Pentose phosphate pathway | 12 | Subsystem 'Pentose Phosphate Pathway' | `G6PDH2r;PGL;GND;RPE;RPI;TKT1;TKT2;TALA` |
| Entner-Doudoroff pathway | 2 | Direct reaction verification (EDD, EDA); grouped under Pentose Phosphate Pathway | `EDD;EDA` |
| Pyruvate metabolism | 10 | Subsystem 'Pyruvate Metabolism' | `PDH;PFL;LDH_D;PPS` |
| TCA cycle (Citric Acid Cycle) | 14 | Subsystem 'Citric Acid Cycle' | `CS;ACONTa;ACONTb;ICDHyr;AKGDH;SUCOAS;SUCDi;FUM;MDH` |
| Energy metabolism (Oxidative Phosphorylation) | 52 | Subsystem 'Oxidative Phosphorylation' | `NADH16pp;CYTBO3_4pp;CYTBDpp;ATPS4rpp` |
| Amino acid metabolism / biosynthesis | 176 | 10 curated amino-acid metabolism subsystems | `ASPK;THRS;GLNS;TRPS1` |
| Nucleotide metabolism | 179 | Subsystems 'Nucleotide Salvage Pathway' + 'Purine and Pyrimidine Biosynthesis' | `ADK1;GLUPRT;PRPPS;TMDS` |
| Transport reactions (multi-compartment / SBO:0000185) | 833 | Non-boundary reactions spanning >1 compartment or annotated SBO:0000185 | `GLCptspp;O2tpp;H2Otpp;NH4tpp` |
| Exchange reactions | 331 | COBRApy model.exchanges (extracellular boundary reactions, SBO:0000627) | `EX_glc__D_e;EX_o2_e;EX_nh4_e;EX_pi_e` |
| Biomass and maintenance functions | 4 | Subsystem 'Biomass and maintenance functions' / SBO:0000629 biomass reactions | `BIOMASS_Ec_iML1515_core_75p37M;BIOMASS_Ec_iML1515_WT_75p37M;ATPM` |

### Landmark Pathway Reaction Verification

| Functional Area | Present / Checked | Verified Reactions in `iML1515` | Missing | BiGG Subsystem Label(s) |
| --- | ---: | --- | --- | --- |
| Glycolysis | 10/10 | `HEX1;PGI;PFK;FBA;TPI;GAPD;PGK;PGM;ENO;PYK` | `None` | Glycolysis/Gluconeogenesis |
| Pentose phosphate pathway | 8/8 | `G6PDH2r;PGL;GND;RPE;RPI;TKT1;TKT2;TALA` | `None` | Pentose Phosphate Pathway |
| Entner-Doudoroff pathway | 2/2 | `EDD;EDA` | `None` | Pentose Phosphate Pathway |
| Pyruvate metabolism | 4/4 | `PDH;PFL;LDH_D;PPS` | `None` | Glycolysis/Gluconeogenesis;Pyruvate Metabolism |
| TCA cycle | 9/9 | `CS;ACONTa;ACONTb;ICDHyr;AKGDH;SUCOAS;SUCDi;FUM;MDH` | `None` | Citric Acid Cycle;Oxidative Phosphorylation |
| Energy metabolism | 4/4 | `NADH16pp;CYTBO3_4pp;CYTBDpp;ATPS4rpp` | `None` | Oxidative Phosphorylation |
| Biomass synthesis | 3/3 | `BIOMASS_Ec_iML1515_core_75p37M;BIOMASS_Ec_iML1515_WT_75p37M;ATPM` | `None` | Biomass and maintenance functions |

- **Entner–Doudoroff Pathway Note:** Both canonical Entner–Doudoroff enzymes (`EDD`, 6-phosphogluconate dehydratase [`b1851`], and `EDA`, 2-dehydro-3-deoxy-phosphogluconate aldolase [`b1850`]) are present and functional in `iML1515.xml`; in BiGG subsystem annotations they are grouped under `Pentose Phosphate Pathway` rather than a separate subsystem name.
- **Boundary & Transport Summary:** `331` extracellular exchange reactions (`SBO:0000627`), `6` intracellular demand reactions (`SBO:0000628`), `0` sink reactions, and `833` non-boundary transport reactions.

## 4. Gene–Protein–Reaction (GPR) Relationships

Parsed using COBRApy's AST-based `GPR` parser (`cobra.core.gene.GPR`); see `data/processed/iml1515_gpr_summary.csv`, `results/reports/gpr_analysis_summary.md`, and `results/figures/gpr_breakdown.png`.

| GPR Metric | Count |
| --- | ---: |
| Reactions with GPR rules | 2,266 |
| Reactions without GPR rules | 446 |
| Single-gene rules | 1,302 |
| `AND`-only rules (obligate protein complexes) | 221 |
| `OR`-only rules (isoenzymes) | 651 |
| Combined `AND` + `OR` rules | 92 |
| All rules containing `AND` (pure + mixed) | 313 |
| All rules containing `OR` (pure + mixed) | 743 |
| Complex GPR expressions (mixed `AND`/`OR` or AST depth >= 2) | 106 |
| Reactions associated with multiple genes (`num_genes > 1`) | 964 |
| Model genes associated with >= 1 reaction | 1,516 |
| Model genes associated with > 1 reaction | 649 |

**Deletion semantics:** Under single-gene knockout, `AND` links require every subunit to remain intact (deleting any subunit disables the reaction), whereas `OR` links buffer single-gene deletions via alternative isoenzymes; combined `AND`/`OR` rules depend on whether the deleted gene is shared across all active branches.

## 5. Genome-to-Model Gene Mapping (`NC_000913.3` vs. `iML1515`)

`iML1515` uses Blattner `b`-number locus identifiers (`b0001`, `b0002`, ...), directly matching the `locus_tag` schema of Phase 1 `data/processed/mg1655_genes.csv` (see `data/processed/gene_model_mapping.csv` and `results/figures/genome_model_coverage.png`).

| Mapping Metric | Value | Denominator / Definition |
| --- | ---: | --- |
| Total reference genome loci | 4,651 | Unique `locus_tag` entries in `NC_000913.3` |
| Total reference CDS-linked loci | 4,308 | Reference loci with `has_cds = True` |
| Total model gene entries | 1,516 | All gene entries in `iML1515` |
| **Matched genes (exact `locus_tag`)** | **1,514** | Unambiguous 1-to-1 `locus_tag` matches |
| Unmatched model genes | 2 | Model IDs not present in `NC_000913.3` `locus_tag` |
| Reference loci absent from `iML1515` | 3,137 | `NC_000913.3` loci not represented in `iML1515` |
| Ambiguous / duplicate mappings | 0 | Duplicate IDs in genome or model |
| **Model gene mapping percentage** | **99.87%** | `1514 / 1516` model genes |
| Reference genome locus coverage | 32.55% | `1514 / 4651` reference loci |
| Reference CDS locus coverage | 35.12% | `1513 / 4308` CDS loci |

### Unmatched Model Genes (`b4104, s0001`)

- **`s0001`:** BiGG synthetic pseudo-gene identifier representing spontaneous / non-enzymatic reactions (not a chromosomal locus in `NC_000913.3`).
- **`b4104` (`phnE`):** Annotated as a phosphonate/phosphate ABC transporter membrane subunit in `iML1515`, whereas in RefSeq `NC_000913.3` *E. coli* K-12 MG1655 carries a frameshifted pseudogene split (annotated as `b4583` `phnE1` with `ECOCYC:EG11283` and `phnE2` rather than `b4104`). Preserved as unmatched rather than force-merged.
- **Matched pseudogene note (`b2092` / `gatC`):** Of the 1,514 matched loci, 1,513 are `has_cds = True` and 1 (`b2092` / `gatC`, linked to `GALTptspp`) is annotated as a pseudogene (`has_cds = False`, `is_pseudo = True`) in `NC_000913.3`.
- **Unmatched reference loci (3,137):** Reflect non-metabolic functions (transcription, translation, DNA replication, structural RNAs, mobile elements, regulation), uncharacterized ORFs, and pseudogenes outside metabolic model scope—not biological absence.

## 6. Model Quality Assessment

### Structural Integrity

- Duplicate gene / reaction / metabolite IDs: `0` / `0` / `0`
- Missing gene / reaction / metabolite IDs: `0` / `0` / `0`
- Reactions without metabolites: `0`
- Reactions with invalid stoichiometry / invalid bounds: `0` / `0`
- GPR gene references absent from `model.genes`: `0`
- Orphan genes (0 reactions) / orphan metabolites (0 reactions): `0` / `0`
- Metabolites missing formula / charge: `0` / `0`
- Reactions missing SBML `subsystem` attribute: `2,712` (documented SBML export limitation)

### Stoichiometric Mass & Charge Balance Audit

- **Total reactions:** 2,712
- **Excluded intentionally unbalanced reactions:** 337 boundary reactions (331 exchanges + 6 demands) + 2 biomass objective reactions
- **Checked internal metabolic/transport reactions:** 2,373 (uncheckable due to missing formula/charge: `0`)
- **Mass- and charge-balanced internal reactions:** 2,372
- **Imbalanced internal reactions:** 1 (`PUACGAMS`) — `PUACGAMS` (`puacgam_c + udp_c <=> uacgam_c`) shows `R: -1` because the polymer metabolite `puacgam_c` carries an abstract `R` group residue in its chemical formula while `uacgam_c` does not. No reactions were modified.

### Reaction Bounds Summary

- **All reactions (2,712):** `forward_only` = 2,048, `reversible` = 663, `reverse_only` = 0, `blocked_zero_bounds` = 1 (`FHL`), `invalid_bounds` = 0
- **Exchange reactions (331):** {"reversible": 24, "forward_only": 307}
- **Transport reactions (833):** {"reversible": 380, "forward_only": 453}

## 7. Biomass Objective

- **Objective direction:** `max`
- **Active objective expression:** `1.0*BIOMASS_Ec_iML1515_core_75p37M - 1.0*BIOMASS_Ec_iML1515_core_75p37M_reverse_35685`
- **Primary biomass reaction:** `BIOMASS_Ec_iML1515_core_75p37M` (`E. coli biomass objective function (iML1515) - core - with 75.37 GAM estimate`) with objective coefficient `1.0`, bounds `(0.0, 1000.0)`, and `70` stoichiometric species (`66` substrates, `4` products).
- **Additional biomass reaction in model (coeff 0.0):** `BIOMASS_Ec_iML1515_WT_75p37M`
- **Sample substrates:** `atp_c` (-75.5522), `h2o_c` (-70.0288), `gly_c` (-0.612638), `ala__L_c` (-0.513689), `leu__L_c` (-0.450531), `val__L_c` (-0.423162), `lys__L_c` (-0.343161), `arg__L_c` (-0.295792)
- **Sample products:** `ppi_c` (+0.773903), `pi_c` (+75.3732), `adp_c` (+75.3772), `h_c` (+75.3772)

## 8. Baseline Feasibility Check (Wild-Type Only, Unmodified Bounds)

- **COBRApy / Optlang / GLPK versions:** `cobra 0.32.1`, `optlang 1.9.1`, `GLPK 5.0` (`optlang.glpk_interface`)
- **Default medium open exchanges:** 24 of 331 exchange reactions allow uptake (including aerobic minimal D-glucose at `EX_glc__D_e = 10` mmol/gDW/h and `EX_o2_e = 1000` mmol/gDW/h; e.g. `EX_ca2_e` (1000), `EX_cl_e` (1000), `EX_co2_e` (1000), `EX_cobalt2_e` (1000), `EX_cu2_e` (1000), `EX_fe2_e` (1000), `EX_fe3_e` (1000), `EX_glc__D_e` (10), `EX_h2o_e` (1000), `EX_h_e` (1000), `EX_k_e` (1000), `EX_mg2_e` (1000), ...)
- **Optimization status:** `optimal`
- **Predicted wild-type biomass objective value:** `0.876997` h^-1 (`is_feasible = True`, `supports_positive_biomass_growth = True`)

## 9. Limitations & Unresolved Issues

1. **Empty SBML `subsystem` tags:** `iML1515.xml` omits reaction `subsystem` and SBML `groups`; subsystem-level pathway reporting requires cross-referencing BiGG's companion `iML1515.json`.
2. **Non-chromosomal & pseudogene discrepancies:** `s0001` (spontaneous reactions) and `b4104` (`phnE`, pseudogenized/split in `NC_000913.3`) do not match RefSeq MG1655 `locus_tag`s; strain differences (such as MG1655 vs. BW25113 in experimental datasets) must also be explicitly tracked in Phases 3–4.
3. **Static stoichiometric scope:** `iML1515` covers ~32.6% of all MG1655 annotated loci (~35.1% of CDS loci) and omits regulation, kinetics, and non-metabolic essential genes.
4. **Polymer mass imbalance (`PUACGAMS`):** Retained untouched per original model fidelity.

## 10. Readiness for Phase 3

- `iML1515.xml` loads cleanly, has zero duplicate/missing identifiers, is structurally sound, maps unambiguously to **1,514** MG1655 reference loci by `locus_tag`, has a verified active biomass objective (`BIOMASS_Ec_iML1515_core_75p37M`), and solves cleanly to wild-type optimal growth (`0.876997`).
- Phase 3 in-silico single-gene knockout simulations have **not** been started and can proceed upon approval.
