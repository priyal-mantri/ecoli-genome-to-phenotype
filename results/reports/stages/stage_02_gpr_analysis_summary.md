# Stage 2 GPR Relationship Analysis — `iML1515`

Generated (UTC): `2026-12-07T07:06:01Z`

## 1. Boolean Parsing Method

All reaction GPR rules were parsed using COBRApy's AST-based `GPR` parser (`cobra.core.gene.GPR`) rather than string matching, allowing exact inspection of `ast.And`, `ast.Or`, nested Boolean depth, and gene set membership.

## 2. Summary Statistics

| Metric | Count | Share |
| --- | ---: | ---: |
| Total reactions | 2,712 | 100.0% |
| Reactions with GPR rules | 2,266 | 83.55% |
| Reactions without GPR rules | 446 | 16.45% |
| Single-gene GPR rules | 1,302 | 48.01% |
| `AND`-only rules (protein complexes) | 221 | 8.15% |
| `OR`-only rules (isoenzymes) | 651 | 24.00% |
| Combined `AND` + `OR` rules | 92 | 3.39% |
| All rules containing `AND` (pure + mixed) | 313 | — |
| All rules containing `OR` (pure + mixed) | 743 | — |
| Complex GPR expressions (mixed `AND`/`OR` or AST depth >= 2) | 106 | — |
| Reactions associated with multiple genes (`num_genes > 1`) | 964 | — |
| Total model genes | 1,516 | 100.0% |
| Genes associated with >= 1 reaction | 1,516 | — |
| Genes associated with > 1 reaction (pleiotropic) | 649 | — |
| Genes with 0 reactions | 0 | — |

## 3. How GPR Rules Govern Reaction Availability Under Gene Deletion

- **Single-gene (`g1`):** Knocking out `g1` disables the reaction directly (`eval({'g1'}) == False`).
- **`AND` relationships (`g1 and g2`):** Represent obligate multi-subunit enzyme complexes. Knocking out *any* constituent subunit sets the Boolean expression to `False`, blocking the reaction.
- **`OR` relationships (`g1 or g2`):** Represent alternative isoenzymes or functionally redundant paralogs. Knocking out `g1` alone leaves the reaction available (`True`) as long as `g2` remains intact; the reaction is disabled only if all `OR` branches are knocked out simultaneously.
- **Combined `AND`/`OR` rules (`(g1 and g2) or g3`):** Reaction availability depends on whether the deleted gene is required by *all* active branches (a cut set) or buffered by an intact alternative complex/isoenzyme.
- **Reactions without GPR (`""`):** Boundary exchanges, demands, biomass reactions, and non-gene-associated/spontaneous reactions have no gene dependency in the Boolean layer and remain unconstrained during single-gene deletions.

## 4. Examples of Multi-Gene / Complex GPR Rules

| Reaction ID | Category | Genes | AST Depth | GPR Rule (truncated to 90 chars) |
| --- | --- | ---: | ---: | --- |
| `FHL` | mixed_and_or | 17 | 3 | `(b4079 and (b2489 and b2487 and b2485 and b2482 and b2483 and b2486 and b2490 and b2488 an...` |
| `HYD1pp` | mixed_and_or | 13 | 2 | `(b0973 and b0974 and b0972) or (b2994 and b2997 and b2996 and b2995) or (b2722 and b2723 a...` |
| `NADH16pp` | complex_and | 13 | 1 | `b2279 and b2277 and b2284 and b2282 and b2278 and b2288 and b2276 and b2287 and b2283 and ...` |
| `NADH17pp` | complex_and | 13 | 1 | `b2279 and b2277 and b2284 and b2282 and b2278 and b2288 and b2276 and b2287 and b2283 and ...` |
| `NADH18pp` | complex_and | 13 | 1 | `b2279 and b2277 and b2284 and b2282 and b2278 and b2288 and b2276 and b2287 and b2283 and ...` |
| `PTRCabcpp` | mixed_and_or | 12 | 2 | `(b0854 and b0855 and b0857 and b0856) or (b1440 and b1442 and b1441 and b1443) or (b1125 a...` |
| `RIBabcpp` | mixed_and_or | 11 | 2 | `(b4230 and b4227 and b4485 and b4231) or (b3750 and b3751 and b3749 and b3748) or (b4088 a...` |
| `3PEPTabcpp` | mixed_and_or | 10 | 2 | `(b1245 and b1247 and b1244 and b1329 and b1246) or (b2177 and b2180 and b2178 and b2179) o...` |
