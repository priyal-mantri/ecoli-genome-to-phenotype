# Stage 10 — Poorly Characterized Gene Investigation

## Scientific Objective

Screen `NC_000913.3` coding sequences for poorly characterized proteins exhibiting strong MG1655 CRISPRi fitness defects despite absence from `iML1515`, integrate homology, domain, structural, and neighborhood evidence, and formulate cautious, testable hypotheses.

## Execution Command

```bash
python3 scripts/investigate_unknown_genes.py
```

## Methods

- Classifies `4,308` CDS records into four annotation tiers (`337` `unknown_hypothetical_duf` loci), cross-references Stage 3 CRISPRi defects (`< -3.0`) and Stage 2 `iML1515` absence, and filters out known artifact flags (`b2941`/`yqgD` InterPro AntiFam `ANF00069`) and curated proteins (`b1088`/`yceD`).
- Integrates UniProtKB, InterPro/Pfam, ColabFold MMseqs2 (`UniRef100`), RCSB PDB, and AlphaFold DB (`v6`) records for `yqgE` (`b2948`) and `ybeD` (`b0631`).

## Primary Findings

- **`yqgE` (`b2948`, `187` aa, `UniProt P0A8W5`):** CRISPRi LB `-5.974`, M9 `-2.797`; `IPR003774`/`PF02622` AlgH-like fold (`5,099` MMseqs2 hits; AlphaFold global pLDDT `90.38`; ortholog PDB `2AJ2`/`2MUI` all unknown function). Sits `0` bp upstream of essential co-directional ribonuclease H-like nuclease `yqgF` (`b2949`, LB `-4.946`, M9 `-3.050`), introducing an explicit **operon-polarity caveat**.
- **`ybeD` (`b0631`, `87` aa, `UniProt P0A8J4`):** CRISPRi LB `-3.297`, M9 `+0.003`; `IPR007454`/`PF04359` UPF0250 fold (`2,612` MMseqs2 hits; AlphaFold global pLDDT `86.06`; direct *E. coli* solution NMR structure PDB `1RWU` sharing structural similarity with allosteric ACT-like regulatory domains). Hypothesized role in rich-medium regulation/stress remains unconfirmed experimentally.

## Key Artifacts

- **Tables & visual summary:** [unknown_gene_candidates.csv](../../results/tables/unknown_gene_candidates.csv), [unknown_gene_evidence.csv](../../results/tables/unknown_gene_evidence.csv), [unknown_gene_profiles.png](../../results/figures/unknown_genes/unknown_gene_profiles.png)
- **Gene profiles & report:** [b2948_yqgE_profile.md](../../results/reports/gene_profiles/b2948_yqgE_profile.md), [b0631_ybeD_profile.md](../../results/reports/gene_profiles/b0631_ybeD_profile.md), [stage_10_unknown_gene_report.md](../../results/reports/stages/stage_10_unknown_gene_report.md)
