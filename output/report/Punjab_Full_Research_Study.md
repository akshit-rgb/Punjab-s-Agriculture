# Power Subsidies, Aquifer Depletion, and Peri-Urban Industrial Growth in Punjab (2014–2026): A Block-Level Spatial Econometric and Earth Observation Analysis

## Abstract
**Background:** Punjab's FY 2026-27 budget allocates **₹15,550 Cr** to power subsidies (12.3% of state revenue receipts), including **₹7,715 Cr** for unmetered agricultural pumping (`16,353 MU`, within a CEA benchmark grid of `16,058 MW` peak demand / `77,423 MU` annual requirement) compared with **₹500 Cr** for industrial policy incentives—a **15.43x** fiscal asymmetry. Understanding whether this regime decouples groundwater depletion from rainfall, induces summer industrial power crowding-out, depresses multi-year industrial growth, and can be fiscally repurposed is critical for state energy and water policy.

**Methods:** We fuse 30 m Sentinel-1/2 paddy classification (`3,731,687 ha` across `141` blocks), CHIRPS monsoon anomalies (2014–2026 vs. 2000–2020 baseline), NASA GRACE MASCON water storage (`n = 106`), `1,687` CGWB monitoring stations (1996–2026) paired with the CGWB 2025 Dynamic GWRA compilation (`153` assessment units / `23` districts, tagging `5` canal-rehabilitated blocks), WorldPop 2020 UN-adjusted population density (`mean = 689.9 pop/km²`), `4,778,364` remote-sensed agricultural parcel geometries (`farmer of filde`), SHRUG v2.2 census/economic census baselines, and OpenStreetMap industrial zones (`1,419` polygons) and grid infrastructure (`748` substations; `7,316` NH-44/rail segments) in `EPSG:32643`. VIIRS DNB industrial radiance panels (balanced `2014–2026`, `N = 1,833` block-years) are winsorized at the top 1% per season and estimated with Mann-Kendall/Sen trends, Benjamini-Hochberg FDR-corrected zonal/ring comparisons, bivariate LISA (`999` permutations), Anselin-selected Spatial Lag (SLM) and Spatial Error (SEM) models (comparing collinear Full and orthogonal Low-VIF specifications), Two-Way Fixed Effects panels (plus a FY 2024–25 factory-definition threshold control), and an ICRIER 50:50 Centre-State crop-diversification simulation.

**Key Findings:** (1) **H1 (Anthropogenic Depletion) — Supported:** CGWB water tables deepened monotonically (`tau = 0.9402`, Sen's slope `+0.5374 m/yr`, `p = <0.0001***`) and GRACE mass declined (`tau = -0.6579`, `-0.4067 cm/yr`, `p = <0.0001***`), while CHIRPS monsoon rainfall showed no trend (`tau = 0.2051`, `p = 0.3601 ns`); controlling for rainfall, block paddy share correlates positively with mean depth (`r = 0.1799`, `95% CI [0.0144, 0.3358]`, `p = 0.0328**`). (2) **H2 (Seasonal Grid Crowding-Out) — Partially Supported:** Every block exhibits lower Jun–Jul than Feb–Mar VIIRS radiance (paired diff `= -0.5902`, `95% CI [-0.6591, -0.5214]`, `p = <0.0001***`), and dry monsoon shocks compress Jun–Jul radiance in Two-Way Panel FE (`beta = -0.1914`, `SE = 0.0596`, `p = 0.0013***`), yet the `Dry × AP Load` interaction is null (`beta = -0.0188`, `p = 0.4026`) and cross-sectional SEM absorbs AP subsidy effects (`beta = 0.0005`, `p = 0.8681`). (3) **H3 (Structural De-industrialization) — Not Supported:** Full specifications suffer severe collinearity (`Max VIF = 20.10`) because AP disaggregation incorporates depth and tubewell share; under Anselin `RLM-Lag`-preferred Low-VIF SLM (`Max VIF = 2.82`, `RLM-Lag p = <0.0001`), AP subsidy intensity associates positively with NTL growth (`beta = +0.0268`, `SE = 0.0063`, `p = <0.0001***`), reflecting spatial co-location of wealthy agrarian and industrial corridors (`Bivariate Moran I = 0.4332`, `p = 0.0010***`, `30` FDR-significant blocks). (4) **H4 (Fiscal Repurposing Viability) — Supported:** Diverting `30%` of paddy across the `36` highest-subsidy blocks (`245,112 ha`) at `₹35,000/ha` (50:50 Centre-State split = `₹428.95 Cr` state outlay) saves **`2,941.3 MCM`** of groundwater and **`1,501.6 MU`** (`₹923.51 Cr` avoided power subsidy), delivering a **`+₹494.56 Cr`** net state fiscal gain.

**Policy Implications:** Because farm subsidies and industrial clusters co-inhabit Punjab's Central Plains (`₹30,656/ha` mean AP subsidy vs. `₹6,571/ha` in the Southwest), geographically targeted 50:50 diversification incentives in top-quartile stressed blocks yield positive net fiscal returns for Punjab without relying on weak cross-sectional de-industrialization claims.

---

## 1. Introduction and Institutional Context
Unmetered agricultural electricity has anchored Punjab's rice-wheat cropping system since the late 1990s. By FY 2026-27, total budgeted power subsidies reached **₹15,550 Cr** (`12.3%` of state revenue receipts), with agricultural pumping absorbing **₹7,715 Cr** for an estimated **`16,353 MU`** load (PRS Budget Analysis 2026–27; PSERC Tariff Order CC-10/2026; CEA Punjab peak demand `16,058 MW` and energy requirement `77,423 MU`). Meanwhile, direct industrial policy incentives stand at **₹500 Cr** (`15.43:1` AP-to-industry fiscal ratio), while industrial consumers face energy charges of `₹5.82–₹5.95/kVAh` and an open-access cross-subsidy surcharge of `₹0.86/kWh` against PSPCL's average cost of supply (ACOS) of `₹6.15/kWh`.

## 2. Data, Validation Gate & Empirical Methodology
### 2.1 Multi-Source Spatial Data Fusion (`EPSG:32643`)
All vector and raster layers were harmonized to UTM Zone 43N (`EPSG:32643`) across all **141** Punjab Community Development Blocks (`punjab_blocks.gpkg` enriched with Census 2011 and LGD 153-unit CGWB crosswalk `punjab_lgd_153_crosswalk.csv`):
- **Earth Observation & Crop Validation:** 30 m Sentinel-1/2 + ESA WorldCover paddy mask (`3,731,686.9 ha`, block mean paddy share `94.64%`), cross-validated across districts against `GEE_ADM2_GAUL_Benchmark (External_DES_Not_Uploaded)` (`R² = 0.9741`, `RMSE = 17,946 ha`, `2` districts flagged >15% discrepancy — see `output/charts/chart_06_paddy_validation_and_audit.png`), CHIRPS Daily monsoon anomalies (Jun–Sep 2014–2026), NASA GRACE RL06 Mascons (`n = 106`), and winsorized NOAA VIIRS Monthly DNB (`top 1% capped` per season) masked to `1,419` OSM industrial polygons + `1 km` buffer.
- **Hydrogeology, WorldPop & Field Parcels:** `1,687` CGWB wells (`1996–2026`) interpolated via Ordinary Kriging / IDW (mean depth `15.49 m bgl`) paired with CGWB 2025 Dynamic GWRA (`118` Over-Exploited blocks mapped onto `141` geometries, `5` canal-rehabilitated blocks), WorldPop 2020 1 km population density (`mean = 689.9 pop/km²`), `4,778,364` delineated field polygons (`farmer of filde`), and SHRUG v2.2 Census/EC pre-period (`2005–2013`) covariates.
- **Automated Data Quality Gate (`02b_data_quality_audit.py`):**

| check_id | category | metric_value | threshold | status | details |
| --- | --- | --- | --- | --- | --- |
| BLOCKS_CRS_AND_COUNT | Geospatial | N=141, CRS=EPSG:32643 | N>=140 & EPSG:32643 | PASS | Canonical Punjab block polygons (141 blocks, EPSG:32643). |
| LGD_153_GWRA_MERGE | Crosswalk & GWRA | merge=100.0%, nan=0.0%, canal_rehab=5 | merge>=95%, nan<=5% | PASS | CGWB 2025 PDF (23 districts p.193, 136 stressed p.382-383, 317 total crosswalk rows, 5 canal_rehab blocks). |
| WORLDPOP_2020_BLOCKS | Population Raster | pop=29.64M, nan=0.0% | nan<=5% & 20M<=pop<=40M | PASS | WorldPop 2020 UN-adj 1km clipped & summed in EPSG:32643. |
| FARMER_FIELD_PARQUETS | Field Boundaries | parcels=4,778,364, cov=97.9% | cov>=95% | PASS | Aggregated from farmer of filde/*.parquet (141 blocks). |
| VIIRS_PANEL_BALANCE_WINSOR | Remote Sensing | rows=3666/3666, nan=0.0%, winsor=38 | rows>=expected & nan<=5% | PASS | Balanced 2014-2026 Feb-Mar/Jun-Jul VIIRS panel with top-1% winsorization. |
| PADDY_VALIDATION_R2 | Crop Ground Truth | R2=0.9741, RMSE=17946ha, >15%_err=2 | R2>=0.80 | PASS | Source=GEE_ADM2_GAUL_Benchmark (External_DES_Not_Uploaded) (external_des_uploaded=False). |
| EXTERNAL_DES_PADDY_CSV | External Uploads | not uploaded | optional upload | WARN | Upload DES Punjab district paddy CSV to data/raw/ for external multi-year validation. |
| GEE_METRICS_AND_SHRUG | Core Inputs | blocks=141, paddy_nan=0.0%, shrug_subdists=78 | blocks>=140 & nan<=5% | PASS | Sentinel-1/2 paddy, CHIRPS rainfall & SHRUG v2.2 baseline verified. |
| UPLOADED_DOCX_TABLES | External Uploads | tables_extracted=0 | auto-ingested when present | WARN | 0 .docx files found in project root or data/raw/. |
| EXTERNAL_ASI_IILB_CEA_FILES | External Uploads | files=0 | optional (CEA constants active) | WARN | No external MoSPI ASI/IILB/CEA CSVs uploaded; using OSM industrial hubs, SHRUG pre-period baseline, FY 2026-27 Tariff PDFs & CEA constants (16,058 MW / 77,423 MU). |

### 2.2 Econometric and Physics-Disaggregation Equations
1. **Physics-Weighted AP Subsidy Disaggregation:** Because agricultural feeders are unmetered at block scale, state AP subsidy (`S_tot = ₹7,715 Cr`, `E_tot = 16,353 MU`) is apportioned by pumping work:
   $$W_i = \text{PaddyHa}_i \times \text{TubewellShare}_i \times \overline{\text{GWL}}_i, \qquad S_i = S_{\text{tot}} \cdot \frac{W_i}{\sum_j W_j}$$
2. **Spatial Cross-Sectional Specifications (Queen Contiguity `W`):** Comparing OLS residuals against Anselin Robust LM tests (`RLM_Lag`, `RLM_Error`) and AIC across Full (`Max VIF = 20.10`) and orthogonal Low-VIF (`Max VIF = 2.82`) models (adding WorldPop density and `canal_rehab_dummy` controls):
   $$Y_i = \rho W Y_i + X_i \beta + \varepsilon_i \quad (\text{SLM}), \qquad Y_i = X_i \beta + u_i,\;\; u_i = \lambda W u_i + \varepsilon_i \quad (\text{SEM})$$
3. **Two-Way Block–Year Fixed Effects (`N = 1,833`):** Clustered at district level with an explicit structural-break control for Punjab's FY 2024–25 factory-definition threshold revision:
   $$\Delta \text{VIIRS}_{it} = \gamma_1 \text{DryShock}_{it} + \gamma_2 (\text{DryShock}_{it} \times \widetilde{\text{AP}}_{i}) + \gamma_3 \text{DefBreak}_{it} + \alpha_i + \tau_t + \eta_{it}$$

---

## 3. Empirical Results
### 3.1 Hypothesis Scorecard Summary
Visualized in `output/report/Statistical_Summary_Card.png` and `output/report/summary_scorecard.png`:

| hypothesis | test | n_obs | df | statistic | std_err | ci95_low | ci95_high | p_value | p_formatted | stars | verdict |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| H1: Anthropogenic Depletion | Partial Corr (GWL vs Paddy \| CHIRPS) | 141 | 138.0000 | 0.1799 | — | 0.0144 | 0.3358 | 0.0328 | 0.0328 | ** | Supported |
| H2: Seasonal Grid Crowding-Out | Two-Way Panel FE (Dry x AP Load) | 1833 | 1,677.0000 | -0.0188 | 0.0225 | -0.0629 | 0.0252 | 0.4026 | 0.4026 | ns | Partially Supported |
| H3: Structural De-industrialization | SLM Low-VIF Beta (AP Subsidy -> NTL CAGR) | 141 | 131.0000 | 0.0268 | 0.0063 | 0.0145 | 0.0392 | 0.0000 | <0.0001 | *** | Not Supported |
| H4: Fiscal Repurposing Viability | ICRIER 50:50 Net State Gain (Rs Cr @ 30%/35k) | 36 | — | 494.5641 | — | 288.8574 | 822.8268 | — | Deterministic | — | Supported |

### 3.2 H1: Anthropogenic Groundwater Depletion (`Supported`)
As shown in `output/maps/map_01_paddy_groundwater_stress.png` and `output/charts/chart_03_rainfall_vs_groundwater_trend.png`, CGWB state-mean depth deepened at a monotonic Sen's slope of **`+0.5374 m/yr`** (`tau = 0.9402`, `p = <0.0001***`), mirrored by GRACE terrestrial water loss (`-0.4067 cm/yr`, `tau = -0.6579`, `p = <0.0001***`). CHIRPS monsoon rainfall anomalies show no declining trend (`tau = 0.2051`, `p = 0.3601 ns`). Controlling for CHIRPS rainfall anomaly across all `141` blocks, paddy intensity correlates positively with water-table depth (`r = 0.1799`, `95% CI [0.0144, 0.3358]`, `p = 0.0328**`), while short-window `2021–2026` slope heterogeneity is noisy (`r = 0.0282`, `p = 0.7398 ns`). Central Plains blocks hold significantly deeper water tables (`19.37 m`) than Southwestern (`10.12 m`, `BH-FDR q = <0.0001***`).

### 3.3 H2: Seasonal Grid Crowding-Out (`Partially Supported`)
Consistent with peak paddy pumping stress (`output/charts/chart_02_viirs_seasonal_dips.png`), mean industrial VIIRS radiance in Jun–Jul is significantly below Feb–Mar across all `141` blocks (`paired diff = -0.5902 nW cm^-2 sr^-1`, `SE = 0.0351`, `95% CI [-0.6591, -0.5214]`, paired `t = -16.80`, `p = <0.0001***`). In Two-Way Panel FE (`N = 1,833`), drier monsoon years compress Jun–Jul radiance (`beta = -0.1914`, `SE = 0.0596`, `std_beta = -0.105`, `p = 0.0013***`). However, the `Dry Shock × AP Load` interaction is null (`beta = -0.0188`, `SE = 0.0225`, `p = 0.4026`), the FY 2024–25 factory-definition dummy in Entity-FE is `beta = -0.3754` (`p = <0.0001***`), and under the Anselin-preferred `Y2` SEM (`AIC = -246.92`), AP subsidy intensity shows `beta = 0.0005` (`SE = 0.0030`, `p = 0.8681`).

### 3.4 H3: Structural De-industrialization & Spatial Co-Location (`Not Supported`)
Cross-sectional OLS on `Y1` (`output/charts/chart_04_moran_and_regression_forest.png`) rejects residual independence (`Moran I = 0.3187`, `p = <0.0001`) while Anselin `RLM-Lag` (`35.35`, `p = <0.0001`) dominates `RLM-Error` (`4.10`, `p = 0.0428`), selecting **SLM** (`pseudo-R^2 = 0.7318`, `AIC = 365.05`). Crucially, Full specifications push `Max VIF = 20.10` (SLM `beta = -0.0021`, `p = 0.9139`; SEM `beta = -0.0276`, `p = 0.2976`). Once collinear water depth and tubewell share are omitted (`LowVIF`, `Max VIF = 2.82`), SLM reveals a **positive** correlation between AP subsidy intensity and NTL CAGR (`beta = +0.0268`, `std_beta = 0.275`, `95% CI [0.0145, 0.0392]`, `p = <0.0001***`), while Low-VIF SEM is `beta = 0.0217` (`p = 0.0153**`). `output/maps/map_03_bivariate_subsidy_vs_growth.png` and `output/maps/map_04_bivariate_lisa_clusters.png` show high-subsidy Central Plains clusters and industrial growth corridors co-locate spatially (`Bivariate Moran I = 0.4332`, `p = 0.0010***`, `30` Queen LISA blocks surviving BH-FDR `q < 0.05`). Meanwhile, hub multi-buffer rings confirm substations cluster around industrial cores (`Kruskal H = 11.94`, `p = 0.0026`, `BH-FDR q = 0.0102***`), while paddy shares stay high across rings (`q = 0.9811`).

### 3.5 H4: ICRIER 50:50 Fiscal Repurposing Simulation (`Supported`)
Targeting the top-quartile `36` subsidy-intensive blocks (`output/maps/map_05_policy_repurposing_priority.png` and `output/charts/chart_05_subsidy_asymmetry_and_sensitivity.png`) achieves groundwater recovery across all `9` sensitivity scenarios (`+₹288.86 Cr` to `+₹822.83 Cr` net state fiscal benefit; `6.00–9.60 MCM/₹ Cr`).

| diversion_rate | incentive_rs_per_ha | priority_blocks_n | diverted_paddy_ha | gw_saved_mcm | power_saved_mu | state_power_subsidy_saved_cr | state_share_cost_cr | net_state_fiscal_impact_cr | gw_saved_mcm_per_cr |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.2000 | 25,000.0000 | 36 | 163,408.0320 | 1,960.8964 | 1,001.0950 | 615.6734 | 204.2600 | 411.4134 | 9.6000 |
| 0.2000 | 35,000.0000 | 36 | 163,408.0320 | 1,960.8964 | 1,001.0950 | 615.6734 | 285.9641 | 329.7094 | 6.8571 |
| 0.2000 | 40,000.0000 | 36 | 163,408.0320 | 1,960.8964 | 1,001.0950 | 615.6734 | 326.8161 | 288.8574 | 6.0000 |
| 0.3000 | 25,000.0000 | 36 | 245,112.0480 | 2,941.3446 | 1,501.6426 | 923.5102 | 306.3901 | 617.1201 | 9.6000 |
| 0.3000 | 35,000.0000 | 36 | 245,112.0480 | 2,941.3446 | 1,501.6426 | 923.5102 | 428.9461 | 494.5641 | 6.8571 |
| 0.3000 | 40,000.0000 | 36 | 245,112.0480 | 2,941.3446 | 1,501.6426 | 923.5102 | 490.2241 | 433.2861 | 6.0000 |
| 0.4000 | 25,000.0000 | 36 | 326,816.0640 | 3,921.7928 | 2,002.1901 | 1,231.3469 | 408.5201 | 822.8268 | 9.6000 |
| 0.4000 | 35,000.0000 | 36 | 326,816.0640 | 3,921.7928 | 2,002.1901 | 1,231.3469 | 571.9281 | 659.4188 | 6.8571 |
| 0.4000 | 40,000.0000 | 36 | 326,816.0640 | 3,921.7928 | 2,002.1901 | 1,231.3469 | 653.6321 | 577.7148 | 6.0000 |

---

## 4. Robustness, Identification Limits, and Conclusion
1. **Unmetered AP Disaggregation Collinearity:** Because block AP power is unmeasured at block granularity, our physics identity creates deterministic collinearity with aquifer depth and tubewell share (`Max VIF = 20.10`). Reporting orthogonal Low-VIF specifications (`Max VIF = 2.82`) prevents mistaking collinear suppression for causal de-industrialization.
2. **Temporal Mismatch in Firm Censuses vs. Nightlights & Administrative Break:** SHRUG Economic Census rounds capture `2005–2013` structural change (`Bivariate Moran I` with depth `= 0.0572`, `p = 0.2200`), whereas VIIRS measures `2014–2026` luminous growth (winsorized at top 1% and tested against the FY 2024–25 factory-definition revision).
3. **Endogeneity of Historical Infrastructure & Aquifers & External Uploads:** Central Punjab hosts both deep alluvial aquifers (`NH-44` GT Road corridor) and industrial agglomerations; cross-sectional spatial models cannot isolate causal policy impacts from shared agglomeration trends. Note also from `data_quality_audit.csv` which optional external local files (`.docx`, external DES paddy CSV, MoSPI ASI) remain un-uploaded.

**Conclusion:** Punjab exhibits severe rainfall-decoupled groundwater mining (**H1**) and pervasive Jun–Jul industrial nightlight depression compounded by dry monsoons (**H2**), but aggregate cross-sectional regressions do not support a negative AP subsidy drag on multi-year VIIRS nightlight growth (**H3**). Even without assuming macro de-industrialization, repurposing subsidies via a **50:50 Centre-State ₹35,000/ha diversification incentive** across `36` core blocks generates **`2,941.3 MCM`** in water savings and **`+₹494.56 Cr`** in net state fiscal surplus (**H4**).

---

## Appendix: Master Statistical Tables
- Master Audit CSV: [statistical_audit_full.csv](../tables/statistical_audit_full.csv)
- Automated Data Quality Gate: [data_quality_audit.csv](../tables/data_quality_audit.csv)
- District Paddy Validation: [paddy_validation_des.csv](../tables/paddy_validation_des.csv)
- Publication LaTeX Table: [table_econometrics_pub.tex](../tables/table_econometrics_pub.tex)
- Zonal Pairwise BH-FDR: [zonal_pairwise_fdr.csv](../tables/zonal_pairwise_fdr.csv)
