# Stage 10 Report — Poorly Characterized Gene Investigation

Generated (UTC): `2026-12-12T14:12:24Z`

> **Scope & Interpretation Caveat:** This computational investigation integrates local *E. coli* K-12 MG1655 (`NC_000913.3`) annotations, `iML1515` mapping, Rousset et al. (2021) CRISPRi scores, and external UniProtKB, InterPro, MMseqs2, RCSB PDB, and AlphaFold DB records. It proposes **cautious hypotheses**, not confirmed biochemical functions or experimental discoveries.

## 1. Candidate Screening Methodology

All protein-coding `CDS` records in `data/processed/mg1655_genes.csv` (`is_pseudo=False` unless noted) were categorized into four annotation tiers based on product description keywords (explicitly avoiding treating every `y`-prefixed gene symbol as uncharacterized):

| Annotation Tier | CDS Count | Criteria / Examples |
| --- | ---: | --- |
| `well_characterized` | 3,142 | Specific biochemical enzyme/transporter/regulator annotation |
| `partially_characterized` | 811 | Putative/probable/family-protein annotations |
| `unknown_hypothetical_duf` | 337 | Uncharacterized, hypothetical, `DUF`, or `UPF` product label |
| `pseudogene_or_artifact` | 18 | Reference pseudogene CDS flags |

Within the **`337`** `unknown_hypothetical_duf` genes, **`6`** exhibit a strong CRISPRi fitness defect (`score < -3.0` in at least one medium) and are absent from `iML1515`. Screening candidate records against UniProtKB and InterPro filtered out:
- `b1088` (`yceD`, `P0AB28`): labeled `DUF177` in GenBank but already annotated in UniProtKB (`annotationScore=3.0/5`) with a curated 23S rRNA maturation `FUNCTION` comment (`partially_characterized`).
- `b2941` (`yqgD`, `P46879`): flagged in InterPro by AntiFam `ANF00069` (*'Translation of predicted DNA regulatory sequence'*) adjacent to `metK` (excluded as a potential annotation artifact).
- `b2187` (`yejL`, `P0AD24`) & `b0024` (`yaaY`, `P75620`): short ORFs (`75` aa and `72` aa) positioned `19` bp and `7` bp upstream of strongly essential co-directional genes (`lapC` and `ribF`/`ileS`); `yaaY` also lacks InterPro domains.

### Top Screened Unknown/DUF Candidates (`score < -3.0` in at least one medium)

| Rank | Locus (`Symbol`) | Length (aa) | `iML1515` | CRISPRi LB | CRISPRi M9 | Downstream Same-Strand Essentiality / Screening Notes | Selected |
| ---: | --- | ---: | --- | ---: | ---: | --- | --- |
| 1 | `b2187` (`yejL`) | 75 | `False` | -8.9071 | -8.8489 | Co-directional downstream essential neighbor b2188 (lapC); possible polarity; Short peptide (<80 aa) | No |
| 2 | `b2948` (`yqgE`) | 187 | `False` | -5.9741 | -2.7972 | Co-directional downstream essential neighbor b2949 (yqgF); possible polarity | Yes |
| 3 | `b2941` (`yqgD`) | 83 | `False` | -0.4471 | -5.3729 | InterPro AntiFam ANF00069 flag (potential non-coding regulatory artifact) | No |
| 4 | `b1088` (`yceD`) | 173 | `False` | -4.5525 | -1.3078 | UniProtKB curated FUNCTION present (partially characterized despite DUF label); Co-directional downstream essential neighbor b1089 (rpmF); possible polarity | No |
| 5 | `b0024` (`yaaY`) | 72 | `False` | -4.2455 | -3.7697 | Co-directional downstream essential neighbor b0025 (ribF); possible polarity; Short peptide (<80 aa) | No |
| 6 | `b0631` (`ybeD`) | 87 | `False` | -3.2975 | 0.0033 |  | Yes |

## 2. Candidate Selection Rationale (`2` Selected Genes)

- **`b2948` (`yqgE`, UniProt `P0A8W5`):** Full-length 187-aa conserved bacterial DUF/UPF0301 protein (DUF179 / AlgH-like) with a strong LB CRISPRi fitness defect (-5.974) and intermediate M9 defect (-2.797), absent from iML1515, lacking any UniProtKB FUNCTION annotation or E. coli PDB structure, and paired at a 0-bp junction with RNase H-like nuclease yqgF (b2949).
- **`b0631` (`ybeD`, UniProt `P0A8J4`):** Conserved bacterial DUF493 / UPF0250 protein (87 aa) with an LB-specific strong CRISPRi defect (-3.297) and neutral M9-glucose phenotype (+0.003), absent from iML1515, lacking any UniProtKB FUNCTION comment across the entire IPR007454 family, and supported by an experimental E. coli solution NMR structure (PDB 1RWU) plus AlphaFold prediction.

## 3. Integrated Investigation Summary (Annotation, Domains, Homology & Structure)

| Feature | `b2948` (`yqgE`) | `b0631` (`ybeD`) |
| --- | --- | --- |
| UniProt Accession & Annotation Score | `P0A8W5` (`2.0/5`) | `P0A8J4` (`2.0/5`) |
| Coordinates & Length | `3092937..3093500 (+)`, 187 aa | `662379..662642 (-)`, 87 aa |
| iML1515 Representation | `False` (`not_applicable_absent_from_iML1515`) | `False` (`not_applicable_absent_from_iML1515`) |
| Rousset CRISPRi LB / M9 | `-5.974` / `-2.797` | `-3.297` / `0.003` |
| Primary InterPro / Pfam | `IPR003774` (AlgH-like, aa 1-187); `PF02622` (AlgH-like, aa 7-177) | `IPR007454` (Uncharacterised protein family UPF0250, YbeD-like, aa 1-87); `IPR027471` (YbeD-like domain superfamily, aa 1-87); `PF04359` (Protein of unknown function (DUF493), aa 7-87) |
| MMseqs2 UniRef100 Hits | `5,099` homologues (top E=1.64e-56) | `2,612` homologues (top E=1.17e-26) |
| AlphaFold Global pLDDT (v6) | `90.38` (`74.3%` >90) | `86.06` (`55.2%` >90) |
| Direct / Ortholog PDB | No direct E. coli experimental PDB structure; solved Proteobacteria UPF0301 orthologs in IPR003774 include Vibrio cholerae VC_0467 (PDB 2AJ2 X-ray, 2HAF, 46.5% global identity), Shewanella oneidensis SO_3346 (PDB 2GZO, 45.5% identity), and Pseudomonas aeruginosa AlgH (PDB 2MUI solution NMR, 43.9% identity), all deposited as 'UNKNOWN FUNCTION'. | Direct E. coli K-12 solution NMR structure PDB 1RWU (Northeast Structural Genomics Consortium; Kozlov et al., 2004 J. Bacteriol., PMID 15547281), noting structural similarity of the mixed alpha-beta fold to allosteric ACT-like regulatory domains; Helicobacter pylori ortholog HP_0495 (O25237, 20.7% global identity) also has NMR structures (PDB 2H9Z, 2JOQ) with unknown function. |

## 4. Functional Hypotheses & Confidence

### `b2948` (`yqgE`)

- **H1 (moderate confidence):** RNA-metabolism / nuclease-pathway accessory factor or transcriptional co-unit with yqgF. *Evidence:* Adjacent 0-bp co-directional gene junction with yqgF (b2949, ribonuclease H-like nuclease, LB=-4.946, M9=-3.050); UniProt GO cytosol (GO:0005829) and antibiotic-response term; highly ordered 180-aa single rigid structural domain (AlphaFold pLDDT 90.38). *Caveat/Alternative:* CRISPRi knockdown of yqgE on the + strand may exert strong downstream operon polarity onto essential yqgF rather than reflecting intrinsic essentiality of YqgE itself; co-transcription alone does not establish biochemical interaction with YqgF.
- **H2 (low confidence):** Conserved bacterial cytosolic stress/regulatory fold lacking an annotated metabolic reaction. *Evidence:* Universal Proteobacterial conservation (>5,000 MMseqs2 UniRef100 hits; IPR003774 / PF02622 AlgH-like two-subdomain VC0467 fold) despite complete absence from iML1515 and absence of known catalytic motifs across 343 reviewed Swiss-Prot IPR003774 family orthologs. *Caveat/Alternative:* Protein could function as a structural scaffold, protein-protein interaction adaptor, or ligand-binding regulator rather than an enzyme.

### `b0631` (`ybeD`)

- **H1 (moderate confidence):** Small-molecule-binding allosteric regulatory module active during rapid rich-medium growth or cell-envelope/stress adaptation. *Evidence:* Experimental NMR fold (PDB 1RWU) reported as structurally homologous to allosteric regulatory domains (PMID 15547281); strong CRISPRi fitness defect restricted to rich LB medium (-3.297) vs. neutral M9 (+0.003); downstream lipB (-2.23 LB / -1.71 M9) does not easily explain an LB-only CRISPRi defect; UniProt GO heat-response / cytosol terms. *Caveat/Alternative:* LB-specific defect could arise from condition-dependent CRISPRi sgRNA efficiency, indirect transcriptional interference in the dacA-ybeD-lipB locus (note dacA peptidoglycan carboxypeptidase is 109 bp upstream on the - strand), or an unmodeled rich-medium stress sensitivity.
- **H2 (low confidence):** Accessory factor modulating lipB / lipoyl-protein or cell-envelope homeostasis in nutrient-rich broth. *Evidence:* Proximity (100 bp) upstream of lipB (b0630, lipoyl(octanoyl) transferase) on the - strand and shared operon-region characterization literature (PMID 8444795). *Caveat/Alternative:* LipB is modeled in iML1515 (essential in M9 without exogenous lipoate), whereas ybeD has +0.003 in M9, indicating any ybeD effect is distinct from simple loss of lipB catalysis.

## 5. Limitations, Database Provenance & Future Work

- **External databases & citations (`Retrieved: 2026-12-12T11:56:46Z`):**
  - Reference Genome: NCBI RefSeq `NC_000913.3` (`U00096.3`).
  - Experimental CRISPRi Data: Rousset et al. (2021) *Nat. Microbiol.* (`DOI:10.1038/s41564-020-00839-y`, `PMID:33462433`).
  - UniProtKB (`https://rest.uniprot.org/`): `P0A8W5` (`yqgE`), `P0A8J4` (`ybeD`), plus `489` reviewed Swiss-Prot family orthologs (none with curated `FUNCTION` annotations); `PMID:15547281` (Kozlov et al., 2004 *J. Bacteriol.* for `YbeD` NMR fold); `PMID:8444795` (`lipAB` locus).
  - InterPro (`https://www.ebi.ac.uk/interpro/`): `IPR003774`, `PF02622`, `IPR007454`, `IPR027471`, `PF04359`, and `ANF00069`.
  - Sequence Similarity: ColabFold MMseqs2 API (`UniRef100`). Note: EBI NCBI BLAST API (`uniprotkb_swissprot`) was not executed because `USER_EMAIL` is unset in the workspace environment; instead, all `489` reviewed Swiss-Prot entries across `IPR003774` and `IPR007454` were queried directly via UniProtKB.
  - Structural Data: AlphaFold DB (`AF-P0A8W5-F1` & `AF-P0A8J4-F1`, v6) and RCSB PDB (`1RWU`, `2MUI`, `2AJ2`).
- **Methodological boundaries:** CRISPRi knockdowns do not separate intrinsic gene essentiality from operon polarity without non-polar genetic deletions; absence from `iML1515` means metabolic FBA cannot assign a predicted knockout phenotype; homology to uncharacterized structural-genomics PDB structures restricts annotation to fold classification rather than biochemical catalysis.

## 6. Generated Stage 10 Outputs

- `results/tables/unknown_gene_candidates.csv`
- `results/tables/unknown_gene_evidence.csv`
- `results/tables/unknown_gene_neighborhood.csv`
- `results/reports/gene_profiles/b2948_yqgE_profile.md`
- `results/reports/gene_profiles/b0631_ybeD_profile.md`
- `results/reports/stages/stage_10_unknown_gene_report.md`
