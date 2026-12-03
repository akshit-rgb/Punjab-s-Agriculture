# Power Subsidies, Aquifer Depletion, and Peri-Urban Industrial Growth in Punjab (2014–2026): A Block-Level Spatial Econometric and Earth Observation Analysis

## Abstract
**Background:** Punjab's FY 2026-27 budget allocates **₹15,550 Cr** to power subsidies (12.3% of state revenue receipts), including **₹7,715 Cr** for unmetered agricultural pumping (`16,353 MU`) compared with **₹500 Cr** for industrial policy incentives—a **15.43x** fiscal asymmetry. Understanding whether this regime decouples groundwater depletion from rainfall, induces summer industrial power crowding-out, depresses multi-year industrial growth, and can be fiscally repurposed is critical for state energy and water policy.

**Methods:** We fuse 30 m Sentinel-1/2 paddy classification (`3,731,687 ha` across `141` blocks), CHIRPS monsoon anomalies (2014–2026 vs. 2000–2020 baseline), NASA GRACE MASCON water storage (`n = 106`), `1,687` CGWB monitoring stations (1996–2026), SHRUG v2.2 census/economic census aggregates, and OpenStreetMap industrial zones (`1,419` polygons) and grid infrastructure (`748` substations; `7,316` NH-44/rail segments) in `EPSG:32643`. Physics-weighted AP subsidy intensity is tested against VIIRS DNB seasonal dips and 2014–2026 nightlight CAGR using Mann-Kendall/Sen trends, Benjamini-Hochberg FDR-corrected zonal/ring comparisons, bivariate LISA (`999` permutations), Anselin-selected Spatial Lag (SLM) and Spatial Error (SEM) models (comparing collinear Full and orthogonal Low-VIF specifications), Two-Way Fixed Effects panels (`N = 1,833` block-years), and an ICRIER 50:50 Centre-State crop-diversification simulation.

**Key Findings:** (1) **H1 (Anthropogenic Depletion) — Supported:** CGWB water tables deepened monotonically (`tau = 0.9402`, Sen's slope `+0.5374 m/yr`, `p < 0.0001***`) and GRACE mass declined (`tau = -0.6579`, `-0.4067 cm/yr`, `p < 0.0001***`), while CHIRPS monsoon rainfall showed no trend (`tau = 0.2051`, `p = 0.3601 ns`); controlling for rainfall, block paddy share correlates positively with mean depth (`r = 0.1799`, `95% CI [0.0144, 0.3358]`, `p = 0.0328**`). (2) **H2 (Seasonal Grid Crowding-Out) — Partially Supported:** Every block exhibits lower Jun–Jul than Feb–Mar VIIRS radiance (paired diff `= -0.5893`, `95% CI [-0.6639, -0.5146]`, `p < 0.0001***`), and dry monsoon shocks compress Jun–Jul radiance in Two-Way Panel FE (`beta = -0.1960`, `SE = 0.0671`, `p = 0.0035***`), yet the `Dry × AP Load` interaction is null (`beta = -0.0028`, `p = 0.9139 ns`) and SEM absorbs cross-sectional AP effects (`p = 0.7633 ns`). (3) **H3 (Structural De-industrialization) — Not Supported:** Full specifications suffer severe collinearity (`Max VIF = 19.80`) because AP disaggregation incorporates depth and tubewell share; under Anselin `RLM-Lag`-preferred Low-VIF SLM (`Max VIF = 1.98`, `RLM-Lag p < 0.0001`), AP subsidy intensity associates positively with NTL growth (`beta = +0.0189`, `SE = 0.0054`, `p = 0.0005***`), reflecting spatial co-location of wealthy agrarian and industrial corridors (`Bivariate Moran I = 0.4962`, `p = 0.0010***`, `31` FDR-significant blocks). (4) **H4 (Fiscal Repurposing Viability) — Supported:** Diverting `30%` of paddy across the `36` highest-subsidy blocks (`245,112 ha`) at `₹35,000/ha` (50:50 Centre-State split = `₹428.95 Cr` state outlay) saves **`2,941.3 MCM`** of groundwater and **`1,501.6 MU`** (`₹923.51 Cr` avoided power subsidy), delivering a **`+₹494.56 Cr`** net state fiscal gain.

**Policy Implications:** Because farm subsidies and industrial clusters co-inhabit Punjab's Central Plains (`₹30,656/ha` mean AP subsidy vs. `₹6,571/ha` in the Southwest; BH-FDR `q < 0.0001***`), geographically targeted 50:50 diversification incentives in top-quartile stressed blocks yield positive net fiscal returns for Punjab without relying on weak cross-sectional de-industrialization claims.

---

## 1. Introduction and Institutional Context
Unmetered agricultural electricity has anchored Punjab's rice-wheat cropping system since the late 1990s. By FY 2026-27, total budgeted power subsidies reached **₹15,550 Cr** (`12.3%` of state revenue receipts), with agricultural pumping absorbing **₹7,715 Cr** for an estimated **`16,353 MU`** load (PRS Budget Analysis 2026–27; PSERC Tariff Order CC-10/2026). Meanwhile, direct industrial policy incentives stand at **₹500 Cr** (`15.43:1` AP-to-industry fiscal ratio), while industrial consumers face energy charges of `₹5.82–₹5.95/kVAh` and an open-access cross-subsidy surcharge of `₹0.86/kWh` against PSPCL's average cost of supply (ACOS) of `₹6.15/kWh`.

## 2. Data and Empirical Methodology
### 2.1 Multi-Source Spatial Data Fusion (`EPSG:32643`)
All vector and raster layers were harmonized to UTM Zone 43N (`EPSG:32643`) across all **141** Punjab Community Development Blocks (`punjab_blocks.gpkg` enriched with Census 2011 district and subdistrict codes, `100.0%` join rate across GEE agri, GEE VIIRS, CGWB groundwater, and SHRUG covariates):
- **Earth Observation:** 30 m Sentinel-1/2 + ESA WorldCover paddy mask (`3,731,686.9 ha`, block mean paddy share `94.64%`), CHIRPS Daily monsoon anomalies (Jun–Sep 2014–2026 vs. 2000–2020 baseline), NASA GRACE RL06 Mascons (`n = 106`), and NOAA VIIRS Monthly DNB masked to OSM industrial footprints (`1,419` polygons + `1 km` buffer) contrasting Feb–Mar baselines against Jun–Jul paddy peaks (`2014–2026`).
- **Hydrogeology & Socioeconomics:** `1,687` CGWB wells (`1996–2026`) interpolated via Ordinary Kriging / IDW (mean block depth `15.49 m bgl`) and SHRUG v2.2 Pakora Census 2011 village/subdistrict irrigation (`tubewell_share`) and Economic Census (`2005–2013`) manufacturing employment.
- **Infrastructure Proximity:** Euclidean distances in `EPSG:32643` to `748` OSM substations, `7,316` major highway (`NH-44`) and rail segments, and `6` industrial hubs (`Ludhiana`, `Mandi Gobindgarh`, `Jalandhar`, `Mohali`, `Amritsar`, `Bathinda`) with concentric `0–2`, `2–5`, and `5–10 km` multi-buffer rings (`18` ring observations).

### 2.2 Econometric and Physics-Disaggregation Equations
1. **Physics-Weighted AP Subsidy Disaggregation:** Because agricultural feeders are unmetered at block scale, state AP subsidy (`S_tot = ₹7,715 Cr`, `E_tot = 16,353 MU`) is apportioned by pumping work:
   $$W_i = \text{PaddyHa}_i \times \text{TubewellShare}_i \times \overline{\text{GWL}}_i, \qquad S_i = S_{\text{tot}} \cdot \frac{W_i}{\sum_j W_j}$$
2. **Spatial Cross-Sectional Specifications (Queen Contiguity `W`):** Comparing OLS residuals against Anselin Robust LM tests (`RLM_Lag`, `RLM_Error`) and AIC across Full (`10` covariates, `Max VIF = 19.80`) and orthogonal Low-VIF (`8` covariates omitting collinear depth & tubewell share, `Max VIF = 1.98`) models:
   $$Y_i = \rho W Y_i + X_i \beta + \varepsilon_i \quad (\text{SLM}), \qquad Y_i = X_i \beta + u_i,\;\; u_i = \lambda W u_i + \varepsilon_i \quad (\text{SEM})$$
3. **Two-Way Block–Year Fixed Effects (`N = 1,833`):** Clustered at district level:
   $$\Delta \text{VIIRS}_{it} = \gamma_1 \text{DryShock}_{it} + \gamma_2 (\text{DryShock}_{it} \times \widetilde{\text{AP}}_{i}) + \alpha_i + \tau_t + \eta_{it}$$
4. **Multiple-Testing Control:** Benjamini-Hochberg false discovery rate (`q < 0.05`) is applied across all `12` pairwise zonal Mann-Whitney U tests, `4` hub ring Kruskal-Wallis tests, and `141` local LISA p-values (`999` permutations).

---

## 3. Empirical Results
### 3.1 Hypothesis Scorecard Summary
Visualized in `output/report/Statistical_Summary_Card.png` and `output/report/summary_scorecard.png`:

| hypothesis | test | n_obs | df | statistic | std_err | ci95_low | ci95_high | p_value | p_formatted | stars | verdict |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| H1: Anthropogenic Depletion | Partial Corr (GWL vs Paddy \| CHIRPS) | 141 | 138.0000 | 0.1799 | — | 0.0144 | 0.3358 | 0.0328 | 0.0328 | ** | Supported |
| H2: Seasonal Grid Crowding-Out | Two-Way Panel FE (Dry x AP Load) | 1833 | 1,678.0000 | -0.0028 | 0.0263 | -0.0544 | 0.0487 | 0.9139 | 0.9139 | ns | Partially Supported |
| H3: Structural De-industrialization | SLM Low-VIF Beta (AP Subsidy -> NTL CAGR) | 141 | 131.0000 | 0.0189 | 0.0054 | 0.0083 | 0.0296 | 0.0005 | 0.0005 | *** | Not Supported |
| H4: Fiscal Repurposing Viability | ICRIER 50:50 Net State Gain (Rs Cr @ 30%/35k) | 36 | — | 494.5641 | — | 288.8574 | 822.8268 | — | Deterministic | — | Supported |

### 3.2 H1: Anthropogenic Groundwater Depletion (`Supported`)
As shown in `output/maps/map_01_paddy_groundwater_stress.png` and `output/charts/chart_03_rainfall_vs_groundwater_trend.png`, CGWB state-mean depth deepened from shallow pre-2000 levels at a monotonic Sen's slope of **`+0.5374 m/yr`** (`tau = 0.9402`, `p < 0.0001***`), mirrored by GRACE terrestrial water loss (`-0.4067 cm/yr`, `tau = -0.6579`, `p < 0.0001***`). CHIRPS monsoon rainfall anomalies show no declining trend (`tau = 0.2051`, `p = 0.3601 ns`). Controlling for CHIRPS rainfall anomaly across all `141` blocks, paddy intensity remains positively correlated with water-table depth (`r = 0.1799`, `df = 138`, `95% CI [0.0144, 0.3358]`, `p = 0.0328**`), although short-window `2021–2026` slope heterogeneity is noisy (`r = 0.0282`, `p = 0.7398 ns`). Central Plains blocks hold significantly deeper water tables (`19.37 m`) than both Southwestern (`10.12 m`, `BH-FDR q < 0.0001***`) and Kandi blocks (`12.21 m`, `BH-FDR q < 0.0001***`).

### 3.3 H2: Seasonal Grid Crowding-Out (`Partially Supported`)
Consistent with peak paddy pumping stress (`output/charts/chart_02_viirs_seasonal_dips.png`), mean industrial VIIRS radiance in Jun–Jul is significantly below Feb–Mar across all `141` blocks (`paired diff = -0.5893 nW cm^-2 sr^-1`, `SE = 0.0381`, `95% CI [-0.6639, -0.5146]`, paired `t = -15.47`, `p < 0.0001***`; Wilcoxon `p < 0.0001***`). In Two-Way Panel FE (`N = 1,833`, `df = 1,678`), drier monsoon years compress Jun–Jul radiance (`beta = -0.1960`, `SE = 0.0671`, `std_beta = -0.084`, `p = 0.0035***`). However, the `Dry Shock × AP Load` interaction is indistinguishable from zero (`beta = -0.0028`, `SE = 0.0263`, `p = 0.9139 ns`), and cross-sectional `Y2` OLS suffers severe heteroskedasticity (`BP p < 0.0001`), non-normality (`JB p < 0.0001`), and spatial error dependence (`RLM-Error = 21.67`, `p < 0.0001` vs. `RLM-Lag p = 0.2408`). Under the Anselin-preferred `Y2` SEM (`AIC = -121.86`), AP subsidy intensity has zero effect (`beta = -0.0014`, `SE = 0.0047`, `p = 0.7633 ns`).

### 3.4 H3: Structural De-industrialization & Spatial Co-Location (`Not Supported`)
Cross-sectional OLS on `Y1` (`output/charts/chart_04_moran_and_regression_forest.png`) rejects residual independence (`Moran I = 0.3979`, `p < 0.0001***`) while Anselin `RLM-Lag` (`40.48`, `p < 0.0001`) outweighs `RLM-Error` (`4.35`, `p = 0.0370`), selecting **SLM** (`pseudo-R^2 = 0.7758`, `rho = 0.7556`, `p < 0.0001`). Crucially, including `mean_gwl_m` (`VIF = 11.15`) and `tubewell_share` (`VIF = 7.75`) alongside physics-weighted `ap_subsidy_k_per_ha` pushes `Max VIF = 19.80`. Under that collinear specification, SLM is null (`beta = -0.0154`, `p = 0.3618 ns`) and SEM is marginally negative (`beta = -0.0408`, `p = 0.0759*`). Once collinear components are removed (`LowVIF`, `Max VIF = 1.98`), SLM reveals a **positive** correlation between AP subsidy intensity and NTL CAGR (`beta = +0.0189`, `std_beta = 0.202`, `95% CI [0.0083, 0.0296]`, `p = 0.0005***`), while Low-VIF SEM is null (`p = 0.2403 ns`). `output/maps/map_03_bivariate_subsidy_vs_growth.png` and `output/maps/map_04_bivariate_lisa_clusters.png` explain why: high-subsidy Central Plains clusters and industrial growth corridors co-locate spatially (`Bivariate Moran I = 0.4962`, `p = 0.0010***`, `31` Queen LISA blocks surviving BH-FDR `q < 0.05`). Meanwhile, `output/charts/chart_01_growth_vs_proximity.png` and `output/maps/map_02_proximity_industrial_corridors.png` show substation density concentrates in the `2–5 km` hub ring (`Kruskal H = 11.94`, `p = 0.0026`, `BH-FDR q = 0.0102**`), whereas paddy intensity (`94–97%`) remains invariant across `0–2`, `2–5`, and `5–10 km` rings (`q = 0.9811 ns`).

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
1. **Unmetered AP Disaggregation Collinearity:** Because block AP power is unmeasured at block granularity, our physics identity creates deterministic collinearity with aquifer depth and tubewell share (`Max VIF = 19.80`). Reporting orthogonal Low-VIF specifications (`Max VIF = 1.98`) prevents mistaking collinear suppression for causal de-industrialization.
2. **Temporal Mismatch in Firm Censuses vs. Nightlights:** SHRUG Economic Census rounds capture `2005–2013` structural change (`Bivariate Moran I` with depth `= 0.0572`, `p = 0.2020 ns`), whereas VIIRS measures `2014–2026` luminous growth, which can also reflect commercial/residential peri-urbanization inside industrial buffers.
3. **Endogeneity of Historical Infrastructure & Aquifers:** Central Punjab hosts both deep alluvial aquifers (`NH-44` GT Road corridor from Ludhiana to Mohali/Jalandhar) and industrial agglomerations; cross-sectional spatial models cannot isolate causal policy impacts from shared agglomeration trends (`Y1` `SLM rho = 0.7712`).

**Conclusion:** Punjab exhibits severe rainfall-decoupled groundwater mining (**H1**) and pervasive Jun–Jul industrial nightlight depression compounded by dry monsoons (**H2**), but aggregate cross-sectional regressions do not support a negative AP subsidy drag on multi-year VIIRS nightlight growth (**H3**). Even without assuming macro de-industrialization, repurposing subsidies via a **50:50 Centre-State ₹35,000/ha diversification incentive** across `36` core blocks generates **`2,941.3 MCM`** in water savings and **`+₹494.6 Cr`** in net state fiscal surplus (**H4**).

---

## Appendix: Master Statistical Tables
- Master Audit CSV: [statistical_audit_full.csv](../tables/statistical_audit_full.csv)
- Publication LaTeX Table: [table_econometrics_pub.tex](../tables/table_econometrics_pub.tex)
- Zonal Pairwise BH-FDR: [zonal_pairwise_fdr.csv](../tables/zonal_pairwise_fdr.csv)
