# Stage 4 Growth Media & Wild-Type Baseline FBA Report — `iML1515`

Generated (UTC): `2026-12-12T10:52:22Z`

## 1. Purpose

Configure two reproducible aerobic growth environments (`M9_glucose_aerobic` and `LB_aerobic`) on unmodified `data/raw/iML1515.xml` and verify wild-type baseline biomass production prior to Stage 5 single-gene knockouts.

## 2. Wild-Type Baseline FBA Results

- **Objective:** Maximize `BIOMASS_Ec_iML1515_core_75p37M` (`c^T v` subject to `S v = 0`, `l <= v <= u`)

| Condition | Open Uptake Exchanges | Solver Status | Wild-Type Growth (h^-1) | Doubling Time (min) | O2 Flux (mmol/gDW/h) | Glucose Flux (mmol/gDW/h) |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| `M9_glucose_aerobic` | 24 / 331 | `optimal` | 0.876997 | 47.42 | -22.132 | -10.000 |
| `LB_aerobic` | 66 / 331 | `optimal` | 2.147542 | 19.37 | -50.791 | 0.000 |

## 3. Configured Media & Exchange Constraints

All exchange reactions not listed as open below are explicitly constrained to `lower_bound = 0.0` (no uptake; secretion allowed up to `upper_bound = 1000.0`). Full reaction-by-reaction bounds and wild-type fluxes are recorded in `results/tables/media_exchange_bounds.csv`.

### `M9_glucose_aerobic`

- **Description:** Aerobic M9-glucose minimal medium approximation: D-glucose uptake <= 10 mmol/gDW/h, O2 uptake <= 1000 mmol/gDW/h, and 22 essential inorganic salts/ions.
- **Assumptions & Limitations:** Approximates defined M9 minimal medium with D-glucose as sole carbon/energy source. Thiamine is omitted because E. coli K-12 MG1655 is prototrophic in iML1515; all other 307 organic exchange uptakes are closed (lb = 0.0).
- **Open uptake exchanges (24):**
- **carbon_source** (1 exchanges, uptake <= 10 mmol/gDW/h): `EX_glc__D_e`
- **inorganic_salt_or_ion** (22 exchanges, uptake <= 1000 mmol/gDW/h): `EX_ca2_e`, `EX_cl_e`, `EX_co2_e`, `EX_cobalt2_e`, `EX_cu2_e`, `EX_fe2_e`, `EX_fe3_e`, `EX_h2o_e`, `EX_h_e`, `EX_k_e`, `EX_mg2_e`, `EX_mn2_e`, `EX_mobd_e`, `EX_na1_e`, `EX_nh4_e`, `EX_ni2_e`, `EX_pi_e`, `EX_sel_e`, `EX_slnt_e`, `EX_so4_e`, `EX_tungs_e`, `EX_zn2_e`
- **oxygen** (1 exchanges, uptake <= 1000 mmol/gDW/h): `EX_o2_e`

### `LB_aerobic`

- **Description:** Approximate aerobic LB rich medium: 23 base inorganic exchanges + O2, 20 L-amino acids (<= 2 mmol/gDW/h each), 13 nucleobases/nucleosides, and 10 vitamins/cofactors (<= 0.5 mmol/gDW/h each); glucose closed.
- **Assumptions & Limitations:** Model approximation of Miller's LB broth (casein peptone + yeast extract + NaCl), not an exact chemical reconstruction of complex oligopeptides or unmodeled media components. Finite organic uptake bounds prevent unphysical unbounded amino-acid oxidation while representing amino-acid/nucleoside/vitamin-rich growth without added glucose.
- **Open uptake exchanges (66):**
- **amino_acid** (20 exchanges, uptake <= 2 mmol/gDW/h): `EX_ala__L_e`, `EX_arg__L_e`, `EX_asn__L_e`, `EX_asp__L_e`, `EX_cys__L_e`, `EX_gln__L_e`, `EX_glu__L_e`, `EX_gly_e`, `EX_his__L_e`, `EX_ile__L_e`, `EX_leu__L_e`, `EX_lys__L_e`, `EX_met__L_e`, `EX_phe__L_e`, `EX_pro__L_e`, `EX_ser__L_e`, `EX_thr__L_e`, `EX_trp__L_e`, `EX_tyr__L_e`, `EX_val__L_e`
- **inorganic_salt_or_ion** (22 exchanges, uptake <= 1000 mmol/gDW/h): `EX_ca2_e`, `EX_cl_e`, `EX_co2_e`, `EX_cobalt2_e`, `EX_cu2_e`, `EX_fe2_e`, `EX_fe3_e`, `EX_h2o_e`, `EX_h_e`, `EX_k_e`, `EX_mg2_e`, `EX_mn2_e`, `EX_mobd_e`, `EX_na1_e`, `EX_nh4_e`, `EX_ni2_e`, `EX_pi_e`, `EX_sel_e`, `EX_slnt_e`, `EX_so4_e`, `EX_tungs_e`, `EX_zn2_e`
- **nucleobase_or_nucleoside** (13 exchanges, uptake <= 0.5 mmol/gDW/h): `EX_ade_e`, `EX_adn_e`, `EX_csn_e`, `EX_cytd_e`, `EX_gsn_e`, `EX_gua_e`, `EX_hxan_e`, `EX_ins_e`, `EX_thym_e`, `EX_thymd_e`, `EX_ura_e`, `EX_uri_e`, `EX_xan_e`
- **oxygen** (1 exchanges, uptake <= 1000 mmol/gDW/h): `EX_o2_e`
- **vitamin_or_cofactor** (10 exchanges, uptake <= 0.5 mmol/gDW/h): `EX_4abzglu_e`, `EX_adocbl_e`, `EX_btn_e`, `EX_lipoate_e`, `EX_nac_e`, `EX_pheme_e`, `EX_pnto__R_e`, `EX_pydx_e`, `EX_pydxn_e`, `EX_thm_e`

## 4. Scientific Limitations

- `LB_aerobic` is a stoichiometric approximation of rich medium using defined free amino acids, nucleobases/nucleosides, and vitamins/cofactors; it does not capture unmodeled oligopeptides, complex yeast-extract trace components, osmoregulation, or transcriptional regulation.
- Both environments share unconstrained aerobic oxygen (`EX_o2_e` lower bound `-1000.0`) so differences reflect nutrient composition rather than an arbitrary oxygen cap below M9's own demand (`~22.13` mmol/gDW/h).
- Single-gene knockouts are executed separately in Stage 5 under these validated baseline media bounds.
