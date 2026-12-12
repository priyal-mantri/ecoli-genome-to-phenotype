# Stage 8 Report — DNA-to-Protein Mutation Experiments

Generated (UTC): `2026-12-12T11:36:28Z`

> **Scope & Interpretation Caveat:** Stage 8 is a dry-lab sequence-analysis study using the reference genome `NC_000913.3` (`data/raw/NC_000913.3.gbff`) and NCBI bacterial genetic code (`transl_table=11`). These analyses quantify sequence-level DNA, mRNA, and amino-acid changes only; they do **not** simulate wet-lab mutagenesis or establish organism-level viability or cellular phenotypes.

## 1. Objective & Methodology

Three Stage 7 Spotlight Panel genes (`lpxD` / `b0179`, `murI` / `b3967`, and `purE` / `b0523`) were extracted directly from `data/raw/NC_000913.3.gbff` using `Bio.SeqIO` and `FeatureLocation.extract`, ensuring negative-strand features (`purE`) are reverse-complemented to their 5'→3' coding strand prior to mutation.

Conventions and validation checks enforced programmatically:
- **Coordinate system:** All mutation positions use **1-based CDS coordinates** along the 5'→3' coding strand (`c.<pos>`), paired with exact 1-based `NC_000913.3` genomic coordinates.
- **Reference validation:** Verified CDS length divisibility by 3, canonical ACGT composition, intact start/stop codons, and exact equality between `translate(table=11, cds=True)` and GenBank `/translation`.
- **Mutation categories (4 per gene, avoiding the start codon):**
  1. `silent`: synonymous substitution preserving encoded amino acid and full length.
  2. `missense`: non-synonymous sense-to-sense substitution altering one amino acid while preserving reading frame.
  3. `nonsense`: single-nucleotide substitution converting a sense codon into `TAA`/`TAG`/`TGA`, introducing premature termination.
  4. `frameshift_deletion`: 1-nucleotide deletion shifting all downstream codons until an out-of-frame stop codon or CDS end.
- **Translation rule:** Incomplete trailing bases after a frameshift deletion are trimmed before `translate(table=11)` and truncated at the first in-frame stop (`*`).

## 2. Reference Gene Information

| Locus Tag | Symbol | Product | Protein ID | Genomic Coordinates (`NC_000913.3`) | CDS Length | Protein Length | Start / Stop | GenBank Match |
| --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| `b0179` | `lpxD` | UDP-3-O-(3-hydroxymyristoyl)glucosamine N-acyltransferase | `NP_414721.1` | `200971..201996` (`+`) | 1,026 bp | 341 aa | `ATG` / `TAA` | `True` |
| `b3967` | `murI` | glutamate racemase | `NP_418402.2` | `4165428..4166285` (`+`) | 858 bp | 285 aa | `ATG` / `TGA` | `True` |
| `b0523` | `purE` | N(5)-carboxyaminoimidazole ribonucleotide mutase | `NP_415056.1` | `552591..553100` (`-`) | 510 bp | 169 aa | `ATG` / `TGA` | `True` |

## 3. Summary of Mutation Design and Protein Consequences

| Locus (`Symbol`) | Category | Mutation (`cDNA`) | Genomic Pos | Codon Index | DNA Codon | mRNA Codon | AA Change | Mut Length | Frame Preserved | First AA Diff | Early Stop Pos |
| --- | --- | --- | ---: | ---: | --- | --- | --- | ---: | --- | --- | ---: |
| `b0179` (`lpxD`) | `silent` | `c.30G>A` | 201,000 | 10 | `GCG→GCA` | `GCG→GCA` | `A→A` | 341 aa (ref 341) | `True` | `None (identical protein)` | — |
| `b0179` (`lpxD`) | `missense` | `c.46G>A` | 201,016 | 16 | `GAA→AAA` | `GAA→AAA` | `E→K` | 341 aa (ref 341) | `True` | `E16K` | — |
| `b0179` (`lpxD`) | `nonsense` | `c.31C>T` | 201,001 | 11 | `CAG→TAG` | `CAG→UAG` | `Q→*` | 10 aa (ref 341) | `True` | `Q11* (truncated)` | 11 |
| `b0179` (`lpxD`) | `frameshift_deletion` | `c.58delG` | 201,028 | 20 | `GAT→ATG` | `GAU→AUG` | `D→M` | 50 aa (ref 341) | `False` | `D20M` | 51 |
| `b3967` (`murI`) | `silent` | `c.30A>G` | 4,165,457 | 10 | `ACA→ACG` | `ACA→ACG` | `T→T` | 285 aa (ref 285) | `True` | `None (identical protein)` | — |
| `b3967` (`murI`) | `missense` | `c.41C>A` | 4,165,468 | 14 | `GCA→GAA` | `GCA→GAA` | `A→E` | 285 aa (ref 285) | `True` | `A14E` | — |
| `b3967` (`murI`) | `nonsense` | `c.55G>T` | 4,165,482 | 19 | `GAA→TAA` | `GAA→UAA` | `E→*` | 18 aa (ref 285) | `True` | `E19* (truncated)` | 19 |
| `b3967` (`murI`) | `frameshift_deletion` | `c.70delG` | 4,165,497 | 24 | `GTG→TGC` | `GUG→UGC` | `V→C` | 123 aa (ref 285) | `False` | `V24C` | 124 |
| `b0523` (`purE`) | `silent` | `c.33C>T` | 553,068 | 11 | `GCC→GCT` | `GCC→GCU` | `A→A` | 169 aa (ref 169) | `True` | `None (identical protein)` | — |
| `b0523` (`purE`) | `missense` | `c.55G>A` | 553,046 | 19 | `GAC→AAC` | `GAC→AAC` | `D→N` | 169 aa (ref 169) | `True` | `D19N` | — |
| `b0523` (`purE`) | `nonsense` | `c.70C>T` | 553,031 | 24 | `CAG→TAG` | `CAG→UAG` | `Q→*` | 23 aa (ref 169) | `True` | `Q24* (truncated)` | 24 |
| `b0523` (`purE`) | `frameshift_deletion` | `c.46delT` | 553,055 | 16 | `TCC→CCA` | `UCC→CCA` | `S→P` | 32 aa (ref 169) | `False` | `S16P` | 33 |

## 4. Gene-by-Gene DNA, mRNA, and Protein Sequence Comparisons

### `b0179` (`lpxD`) — `200971..201996` (`+` strand, 1,026 bp / 341 aa)

- **`silent` (`c.30G>A`, genomic pos `201000`):** Synonymous codon change GCG->GCA; protein sequence remains unchanged (341 aa) with preserved reading frame.
  - DNA window: `ref ...TGATTTAGCGCAGCAGTTG...` → `mut ...TGATTTAGCACAGCAGTTG...`
  - mRNA window: `ref ...UGAUUUAGCGCAGCAGUUG...` → `mut ...UGAUUUAGCACAGCAGUUG...`
  - Protein window: `ref ...IRLADLAQQLDAE...` → `mut ...IRLADLAQQLDAE...`
- **`missense` (`c.46G>A`, genomic pos `201016`):** Single amino-acid substitution E16K (GAA->AAA); protein length preserved at 341 aa.
  - DNA window: `ref ...TTGGATGCAGAACTACACG...` → `mut ...TTGGATGCAAAACTACACG...`
  - mRNA window: `ref ...UUGGAUGCAGAACUACACG...` → `mut ...UUGGAUGCAAAACUACACG...`
  - Protein window: `ref ...AQQLDAELHGDGD...` → `mut ...AQQLDAKLHGDGD...`
- **`nonsense` (`c.31C>T`, genomic pos `201001`):** Premature stop codon at aa position 11 (Q11* via CAG->TAG); truncates predicted polypeptide from 341 aa to 10 aa.
  - DNA window: `ref ...GATTTAGCGCAGCAGTTGG...` → `mut ...GATTTAGCGTAGCAGTTGG...`
  - mRNA window: `ref ...GAUUUAGCGCAGCAGUUGG...` → `mut ...GAUUUAGCGUAGCAGUUGG...`
  - Protein window: `ref ...RLADLAQQLDAEL...` → `mut ...IRLADLA`
- **`frameshift_deletion` (`c.58delG`, genomic pos `201028`):** Reading frame disrupted starting at codon 20 (first AA change D20M); encounters an out-of-frame stop codon at aa 51, yielding a 50 aa predicted product (vs. 341 aa reference).
  - DNA window: `ref ...CTACACGGTGATGGCGATA...` → `mut ...CTACACGGTATGGCGATAT...`
  - mRNA window: `ref ...CUACACGGUGAUGGCGAUA...` → `mut ...CUACACGGUAUGGCGAUAU...`
  - Protein window: `ref ...DAELHGDGDIVIT...` → `mut ...DAELHGMAISSSP...`

### `b3967` (`murI`) — `4165428..4166285` (`+` strand, 858 bp / 285 aa)

- **`silent` (`c.30A>G`, genomic pos `4165457`):** Synonymous codon change ACA->ACG; protein sequence remains unchanged (285 aa) with preserved reading frame.
  - DNA window: `ref ...CGGGAATACACCTTGTCTG...` → `mut ...CGGGAATACGCCTTGTCTG...`
  - mRNA window: `ref ...CGGGAAUACACCUUGUCUG...` → `mut ...CGGGAAUACGCCUUGUCUG...`
  - Protein window: `ref ...KLQDGNTPCLAAT...` → `mut ...KLQDGNTPCLAAT...`
- **`missense` (`c.41C>A`, genomic pos `4165468`):** Single amino-acid substitution A14E (GCA->GAA); protein length preserved at 285 aa.
  - DNA window: `ref ...CTTGTCTGGCAGCTACACC...` → `mut ...CTTGTCTGGAAGCTACACC...`
  - mRNA window: `ref ...CUUGUCUGGCAGCUACACC...` → `mut ...CUUGUCUGGAAGCUACACC...`
  - Protein window: `ref ...GNTPCLAATPSEP...` → `mut ...GNTPCLEATPSEP...`
- **`nonsense` (`c.55G>T`, genomic pos `4165482`):** Premature stop codon at aa position 19 (E19* via GAA->TAA); truncates predicted polypeptide from 285 aa to 18 aa.
  - DNA window: `ref ...ACACCTTCTGAACCACGTC...` → `mut ...ACACCTTCTTAACCACGTC...`
  - mRNA window: `ref ...ACACCUUCUGAACCACGUC...` → `mut ...ACACCUUCUUAACCACGUC...`
  - Protein window: `ref ...LAATPSEPRPTVL...` → `mut ...CLAATPS`
- **`frameshift_deletion` (`c.70delG`, genomic pos `4165497`):** Reading frame disrupted starting at codon 24 (first AA change V24C); encounters an out-of-frame stop codon at aa 124, yielding a 123 aa predicted product (vs. 285 aa reference).
  - DNA window: `ref ...CGTCCCACCGTGCTGGTGT...` → `mut ...CGTCCCACCTGCTGGTGTT...`
  - mRNA window: `ref ...CGUCCCACCGUGCUGGUGU...` → `mut ...CGUCCCACCUGCUGGUGUU...`
  - Protein window: `ref ...SEPRPTVLVFDSG...` → `mut ...SEPRPTCWCLTPA...`

### `b0523` (`purE`) — `552591..553100` (`-` strand, 510 bp / 169 aa)

- **`silent` (`c.33C>T`, genomic pos `553068`):** Synonymous codon change GCC->GCT; protein sequence remains unchanged (169 aa) with preserved reading frame.
  - DNA window: `ref ...GCGTGTCGCCATCGTGATG...` → `mut ...GCGTGTCGCTATCGTGATG...`
  - mRNA window: `ref ...GCGUGUCGCCAUCGUGAUG...` → `mut ...GCGUGUCGCUAUCGUGAUG...`
  - Protein window: `ref ...NNPARVAIVMGSK...` → `mut ...NNPARVAIVMGSK...`
- **`missense` (`c.55G>A`, genomic pos `553046`):** Single amino-acid substitution D19N (GAC->AAC); protein length preserved at 169 aa.
  - DNA window: `ref ...TCCAAAAGCGACTGGGCTA...` → `mut ...TCCAAAAGCAACTGGGCTA...`
  - mRNA window: `ref ...UCCAAAAGCGACUGGGCUA...` → `mut ...UCCAAAAGCAACUGGGCUA...`
  - Protein window: `ref ...VMGSKSDWATMQF...` → `mut ...VMGSKSNWATMQF...`
- **`nonsense` (`c.70C>T`, genomic pos `553031`):** Premature stop codon at aa position 24 (Q24* via CAG->TAG); truncates predicted polypeptide from 169 aa to 23 aa.
  - DNA window: `ref ...GCTACCATGCAGTTCGCCG...` → `mut ...GCTACCATGTAGTTCGCCG...`
  - mRNA window: `ref ...GCUACCAUGCAGUUCGCCG...` → `mut ...GCUACCAUGUAGUUCGCCG...`
  - Protein window: `ref ...SDWATMQFAAEIF...` → `mut ...KSDWATM`
- **`frameshift_deletion` (`c.46delT`, genomic pos `553055`):** Reading frame disrupted starting at codon 16 (first AA change S16P); encounters an out-of-frame stop codon at aa 33, yielding a 32 aa predicted product (vs. 169 aa reference).
  - DNA window: `ref ...GTGATGGGGTCCAAAAGCG...` → `mut ...GTGATGGGGCCAAAAGCGA...`
  - mRNA window: `ref ...GUGAUGGGGUCCAAAAGCG...` → `mut ...GUGAUGGGGCCAAAAGCGA...`
  - Protein window: `ref ...VAIVMGSKSDWAT...` → `mut ...VAIVMGPKATGLP...`

## 5. Relation to Metabolic Essentiality & Interpretation by Mutation Category

| Gene (`Locus`) | `iML1515` Model Classification | Rousset CRISPRi (LB / M9) | Mutation Classes Tested | Sequence-Level Consequence Range |
| --- | --- | --- | --- | --- |
| `lpxD` (`b0179`, `+`) | Core essential (`0.000` in LB & M9) | `-9.78` / `-9.25` | `silent`, `missense`, `nonsense`, `frameshift_deletion` | `341` aa unchanged (`A10A`), single `E16K` substitution (`341` aa), or truncated `10` / `50` aa |
| `murI` (`b3967`, `+`) | Core essential (`0.000` in LB & M9) | `-8.86` / `-8.80` | `silent`, `missense`, `nonsense`, `frameshift_deletion` | `285` aa unchanged (`T10T`), single `A14E` substitution (`285` aa), or truncated `18` / `123` aa |
| `purE` (`b0523`, `-`) | M9-specific essential (`1.000` LB / `0.000` M9) | `-0.35` / `-9.23` | `silent`, `missense`, `nonsense`, `frameshift_deletion` | `169` aa unchanged (`A11A`), single `D19N` substitution (`169` aa), or truncated `23` / `32` aa |

Whereas single-gene FBA deletions represent binary absence of reaction flux, coding-sequence analysis shows why different point mutations diverge sharply in molecular outcome:

- **Silent mutations:** Alter the third ('wobble') position of a codon (`GCG→GCA`, `ACA→ACG`, `GCC→GCT`) without changing the decoded amino acid or reading frame.
- **Missense mutations:** Substitute a single amino acid (`Glu16Lys` in `lpxD`; `Ala14Glu` in `murI`; `Asp19Asn` in `purE`) while leaving the remainder of the polypeptide frame and length intact (whose catalytic effect cannot be predicted from primary sequence alone).
- **Nonsense mutations:** Convert an internal sense codon directly into an amber/ochre stop (`CAG→TAG`, `GAA→TAA`), prematurely terminating translation (`10`–`23` aa, removing >86% of native polypeptide length) and modelling a severe loss-of-function allele analogous in severity to metabolic gene knockout.
- **Frameshift deletions:** Removing 1 nucleotide disrupts every downstream codon triad from the deletion site onward, altering amino-acid sequence and rapidly encountering an out-of-frame stop codon (`32`–`123` aa).

These sequence-level consequences illustrate the genetic basis of loss-of-function vs. benign substitutions without claiming experimental validation of *in vivo* fitness.

## 6. Limitations

1. **Sequence-level scope:** Sequence changes do not evaluate mRNA folding/stability, ribosome binding kinetics, folding energetics, protein degradation, or *in vivo* fitness.
2. **Illustrative interior sites:** Selected codons (`10`–`24`) demonstrate clean genetic-code effects away from start/stop codons and do not imply active-site specificity.
3. **Single-locus focus:** No operon polarity, CRISPRi knockdown dynamics, or FBA flux effects are modeled here.

## 7. Generated Outputs

- `results/tables/mutation_summary.csv`
- `results/tables/mutation_sequence_comparison.csv`
- `results/sequences/b0179_lpxD_dna.fasta`
- `results/sequences/b0179_lpxD_mrna.fasta`
- `results/sequences/b0179_lpxD_protein.fasta`
- `results/sequences/b3967_murI_dna.fasta`
- `results/sequences/b3967_murI_mrna.fasta`
- `results/sequences/b3967_murI_protein.fasta`
- `results/sequences/b0523_purE_dna.fasta`
- `results/sequences/b0523_purE_mrna.fasta`
- `results/sequences/b0523_purE_protein.fasta`
- `results/reports/stages/stage_08_dna_mutation_report.md`
