# Gene Investigation Profile — `b2948` (`yqgE`)

External Evidence Snapshot: `Retrieved: 2026-12-12T11:56:46Z`

> **Caution:** Computational sequence, domain, neighborhood, and predicted structure analyses generate hypotheses only and do not establish biochemical or cellular function.

## 1. Documented Gene & Project Integration

- **Locus tag / Symbol:** `b2948` / `yqgE` (`UniProtKB: P0A8W5`, `RefSeq Protein: NP_417423.4`)
- **Coordinates (`NC_000913.3`):** `3092937..3093500 (+)`, `564` bp CDS / `187` aa
- **GenBank Product Annotation:** DUF179 domain-containing protein YqgE
- **iML1515 Metabolic Model Status:** `in_iml1515 = False` (`not_applicable_absent_from_iML1515` — absent genes cannot be assigned a model knockout phenotype)
- **Rousset et al. (2021) CRISPRi Fitness Scores (`DOI:10.1038/s41564-020-00839-y`):** `MG1655_LB` = -5.9741 (`essential_strong_defect`); `MG1655_M9` = -2.7972 (`intermediate_effect`)
- **Selection Rationale:** Full-length 187-aa conserved bacterial DUF/UPF0301 protein (DUF179 / AlgH-like) with a strong LB CRISPRi fitness defect (-5.974) and intermediate M9 defect (-2.797), absent from iML1515, lacking any UniProtKB FUNCTION annotation or E. coli PDB structure, and paired at a 0-bp junction with RNase H-like nuclease yqgF (b2949).

## 2. Genomic Neighborhood (`NC_000913.3` Window ±2 Loci)

| Locus Tag | Symbol | Coords (`NC_000913.3`) | Strand | Gap (bp) | `iML1515` | CRISPRi LB | CRISPRi M9 | Product |
| --- | --- | --- | --- | ---: | --- | ---: | ---: | --- |
| `b2946` | `rsmE` | `3091134..3091865` | `+` | 1071 | `False` | -0.1084 | 0.3573 | 16S rRNA m(3)U1498 methyltransferase |
| `b2947` | `gshB` | `3091878..3092828` | `+` | 108 | `True` | -0.3628 | 0.8158 | glutathione synthetase |
| **`b2948`** | `yqgE` | `3092937..3093500` | `+` | 0 | `False` | -5.9741 | -2.7972 | DUF179 domain-containing protein YqgE |
| `b2949` | `yqgF` | `3093500..3093916` | `+` | 0 | `False` | -4.9458 | -3.0497 | ribonuclease H-like domain-containing nuclease |
| `b2950` | `yggR` | `3094100..3095080` | `-` | 599 | `False` | 0.0007 | 0.3422 | Type II/IV secretion system family protein |

## 3. External Annotation & Homology Evidence

- **UniProtKB (`P0A8W5`):** `UPF0301 protein YqgE` (Annotation score: `2.0/5`; curated `FUNCTION` comment present: `False`)
  - Similarity note: Belongs to the UPF0301 (AlgH) family
  - GO terms: GO:0005829 (C:cytosol); GO:0071236 (P:cellular response to antibiotic)
  - UniProt PubMed references: 9278503, 16738553, 10493123
- **InterProScan / InterPro Member Matches (`8` entries):**
  - `G3DSA:3.30.70.1300` (`cathgene3d`, `homologous_superfamily`): VC0467-like domains (aa `41-130`)
  - `G3DSA:3.40.1740.10` (`cathgene3d`, `homologous_superfamily`): VC0467-like (aa `6-40, 131-175`)
  - `IPR003774` (`interpro`, `family`): AlgH-like (aa `1-187`)
  - `MF_00758` (`hamap`, `family`): UPF0301 protein YqgE [yqgE] (aa `1-187`)
  - `NF001266` (`ncbifam`, `family`): YqgE/AlgH family protein (aa `1-187`)
  - `PF02622` (`pfam`, `domain`): AlgH-like (aa `7-177`)
  - `PTHR30327` (`panther`, `family`): UNCHARACTERIZED PROTEIN YQGE (aa `2-183`)
  - `SSF143456` (`ssf`, `homologous_superfamily`): VC0467-like (aa `1-187`)
- **Sequence Similarity (`MMseqs2 (ColabFold API / UniRef100)`):** `5,099` bacterial homologues retrieved (top 5 shown below):

| Target ID | Query Coverage | E-value | Seq Identity | Alignment Length |
| --- | ---: | ---: | ---: | ---: |
| `UniRef100_K8ACC5` | 100.0% | `1.64e-56` | 85.5% | 187 |
| `UniRef100_UPI0004E0F8E6` | 100.0% | `5.25e-55` | 82.8% | 187 |
| `UniRef100_A0A095UKF1` | 100.0% | `4.76e-54` | 67.3% | 187 |
| `UniRef100_A0A857EFI6` | 100.0% | `6.53e-54` | 69.5% | 187 |
| `UniRef100_A0A4R3YWF1` | 100.0% | `8.95e-54` | 70.5% | 187 |

## 4. Structural Evidence (PDB & AlphaFold DB)

- **Experimental PDB context:** No direct E. coli experimental PDB structure; solved Proteobacteria UPF0301 orthologs in IPR003774 include Vibrio cholerae VC_0467 (PDB 2AJ2 X-ray, 2HAF, 46.5% global identity), Shewanella oneidensis SO_3346 (PDB 2GZO, 45.5% identity), and Pseudomonas aeruginosa AlgH (PDB 2MUI solution NMR, 43.9% identity), all deposited as 'UNKNOWN FUNCTION'.
- **AlphaFold DB (`AF-P0A8W5-F1`, v6):** Global pLDDT = `90.38` (`Very High >90`: 74.3%, `Confident 70-90`: 21.4%, `Low 50-70`: 1.6%, `Very Low <50`: 2.7%)
  - Predicted Aligned Error (PAE): Mean = `6.67 Å`, residue pairs `<5 Å` = `47.4%`.

## 5. Cautious Hypotheses & Proposed Validation Experiments

### H1: RNA-metabolism / nuclease-pathway accessory factor or transcriptional co-unit with yqgF (Confidence: `moderate`)
- **Supporting evidence:** Adjacent 0-bp co-directional gene junction with yqgF (b2949, ribonuclease H-like nuclease, LB=-4.946, M9=-3.050); UniProt GO cytosol (GO:0005829) and antibiotic-response term; highly ordered 180-aa single rigid structural domain (AlphaFold pLDDT 90.38).
- **Alternative explanations / caveats:** CRISPRi knockdown of yqgE on the + strand may exert strong downstream operon polarity onto essential yqgF rather than reflecting intrinsic essentiality of YqgE itself; co-transcription alone does not establish biochemical interaction with YqgF.
- **Test experiment:** Construct a markerless non-polar in-frame delta-yqgE deletion (with native RBS preserved for yqgF) plus trans-complementation with plasmid-borne yqgE vs. yqgF to decouple polarity from intrinsic function.

### H2: Conserved bacterial cytosolic stress/regulatory fold lacking an annotated metabolic reaction (Confidence: `low`)
- **Supporting evidence:** Universal Proteobacterial conservation (>5,000 MMseqs2 UniRef100 hits; IPR003774 / PF02622 AlgH-like two-subdomain VC0467 fold) despite complete absence from iML1515 and absence of known catalytic motifs across 343 reviewed Swiss-Prot IPR003774 family orthologs.
- **Alternative explanations / caveats:** Protein could function as a structural scaffold, protein-protein interaction adaptor, or ligand-binding regulator rather than an enzyme.
- **Test experiment:** Co-immunoprecipitation / pull-down mass spectrometry of tagged YqgE in exponential MG1655 followed by targeted mutational disruption of conserved surface pockets seen in AF-P0A8W5 / 2AJ2.

**Summary of Next Experimental Steps (Not Performed Here):**
- Non-polar in-frame deletion of b2948 with yqgF transcript/protein quantification (RT-qPCR) to resolve CRISPRi polarity.
- Pull-down / affinity proteomics of epitope-tagged YqgE in LB and M9-glucose to identify physical partners.
- Differential scanning fluorimetry or metabolomic ligand screening guided by conserved cleft residues on AF-P0A8W5-F1 / PDB 2AJ2.
