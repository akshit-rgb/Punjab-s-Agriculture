# Punjab Paddy-Subsidy Footprint, Groundwater Depletion & Industrial Stagnation (2014–2026)

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)
![Google Earth Engine](https://img.shields.io/badge/Google%20Earth%20Engine-ee--akshitvaishnavonline-4285F4?logo=googleearth&logoColor=white)
![GeoPandas](https://img.shields.io/badge/GeoPandas-EPSG%3A32643-139C8A)
![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)

**Live Interactive Dashboard (GitHub Pages):** **[https://akshit-rgb.github.io/Punjab-s-Agriculture/](https://akshit-rgb.github.io/Punjab-s-Agriculture/)**

An open-source GIS, Earth Observation, and spatial econometrics pipeline examining how Punjab's unmetered agricultural power (AP) subsidy regime (**₹7,715 Cr** vs. **₹500 Cr** industrial policy incentives in FY 2026–27; **15.43× fiscal asymmetry**) shapes groundwater depletion, peak summer grid crowding-out, and industrial stagnation across Community Development Blocks (2014–2026).

---

## Verified FY 2026–27 Fiscal & Policy Benchmarks

- **Total Power Subsidy:** ₹15,550 Cr (`12.3%` of revenue receipts) | **AP Power Subsidy:** ₹7,715 Cr | **Industrial Policy Incentives:** ₹500 Cr
- **Unmetered AP Load & Cost:** `16,353 MU` (`66%` Jun–Sep paddy share per ICRIER PB-21) | ACOS = `₹6.15/kWh`
- **ICRIER 50:50 Diversification Benchmark:** `₹35,000/ha` crop-neutral incentive (`12,000 m³/ha` groundwater saved)

<!-- AUTO-SUMMARY-START -->

### Computed Analytical Findings

| Hypothesis | Test | N | Statistic | 95% CI / Range | Exact p-value | Honest Verdict |
| :--- | :--- | ---: | ---: | :--- | ---: | :--- |
| H1: Anthropogenic Depletion | Partial Corr (GWL vs Paddy \| CHIRPS) | 141 | 0.1799 | [0.014, 0.336] | 0.0328 ** | Supported |
| H2: Seasonal Grid Crowding-Out | Two-Way Panel FE (Dry x AP Load) | 1833 | -0.0193 | [-0.064, 0.025] | 0.3925 | Not Significant (Directional) |
| H3: Structural De-industrialization | SLM Low-VIF Beta (AP Subsidy -> NTL CAGR) | 141 | 0.0293 | [0.017, 0.042] | <0.0001 *** | Not Supported |
| H4: Fiscal Repurposing Viability | ICRIER 50:50 Net State Gain (Rs Cr @ 30%/35k) | 36 | 496.7602 | [290.321, 825.755] | Deterministic | Supported |

- **ICRIER 50:50 Baseline (30% shift @ ₹35,000/ha in top 25% blocks):** **245,112 ha** diverted, **2,941.3 MCM** groundwater saved, **1,505.2 MU** power saved, net state fiscal impact **₹496.8 Cr**.
- **Deliverables:** 5 maps (`output/maps/`), 7 analytical charts (`output/charts/`, incl. `chart_06_paddy_validation_and_audit.png` & `chart_07_viirs_vs_asi_msme_validation.png`), Data Quality Gate (`output/tables/data_quality_audit.csv`), VIIRS-Udyam validation (`output/tables/viirs_industry_validation.csv`), and Full Study (`output/report/Punjab_Full_Research_Study.md` / `.tex`).

<!-- AUTO-SUMMARY-END -->

---

## Maps & Charts Previews (300 DPI PNGs)

- Full Research Study: [output/report/Punjab_Full_Research_Study.md](output/report/Punjab_Full_Research_Study.md) ([LaTeX Source](output/report/Punjab_Full_Research_Study.tex))
- Findings Summary & Master Audit: [output/report/Punjab_Findings_Report.md](output/report/Punjab_Findings_Report.md) | [statistical_audit_full.csv](output/tables/statistical_audit_full.csv) | [table_econometrics_pub.tex](output/tables/table_econometrics_pub.tex)

### Maps (`output/maps/`)
![Paddy vs Groundwater Stress](output/maps/map_01_paddy_groundwater_stress.png)
![Industrial Corridors and Proximity](output/maps/map_02_proximity_industrial_corridors.png)
![Bivariate Subsidy vs Growth](output/maps/map_03_bivariate_subsidy_vs_growth.png)
![Bivariate LISA Clusters](output/maps/map_04_bivariate_lisa_clusters.png)
![Policy Repurposing Priority](output/maps/map_05_policy_repurposing_priority.png)

### Analytical Charts & Scorecard (`output/charts/` & `output/report/`)
![Growth vs Proximity](output/charts/chart_01_growth_vs_proximity.png)
![VIIRS Seasonal Dips](output/charts/chart_02_viirs_seasonal_dips.png)
![Rainfall vs Groundwater Trend](output/charts/chart_03_rainfall_vs_groundwater_trend.png)
![Moran Scatter and Regression Forest](output/charts/chart_04_moran_and_regression_forest.png)
![Subsidy Asymmetry and Sensitivity](output/charts/chart_05_subsidy_asymmetry_and_sensitivity.png)
![Summary Scorecard](output/report/summary_scorecard.png)
![Statistical Summary Card](output/report/Statistical_Summary_Card.png)

---

## Pipeline Architecture & Reproducibility

| Stage | Script | Core Function |
| :---: | :--- | :--- |
| **1** | `scripts/01_download_all.py` | Downloads Punjab block boundaries (`EPSG:32643` + `_4326.shp`), CGWB 6-hourly/quarterly groundwater CSVs, OSM industrial/power/NH-44/rail layers, PSPCL works/outages, SHRUG v2.2 (`pc11_state_id == "03"`), and FY 2026–27 fiscal PDFs/JSON. |
| **2** | `scripts/02_gee_extract.py` | Extracts Sentinel-1 SAR + Sentinel-2 (Cloud Score+) + ESA WorldCover paddy/cropping metrics, CHIRPS monsoon anomalies, GRACE mascons, and masked industrial VIIRS NTL (Feb–Mar baseline vs. Jun–Jul peak). |
| **3** | `scripts/03_analysis.py` | Runs CGWB Kriging/IDW, `EPSG:32643` proximity to substations/NH-44/hubs + 2/5/10 km rings, Mann-Kendall decoupling, physics-weighted AP subsidy disaggregation, ICRIER 50:50 3×3 sensitivity, Bivariate LISA, `spreg` OLS/SLM/SEM, and `linearmodels` Panel FE. |
| **4** | `scripts/04_maps_and_charts.py` | Exports 5 maps & 5 charts (300 DPI `.png` + `<5 MB` `.html`) to `output/` and `docs/`, generates `docs/index.html`, `output/report/summary_scorecard.png`, `output/report/Punjab_Findings_Report.md`, and updates this README. |

```powershell
cd C:\Users\gkd\Downloads\punjab_project
pip install -r requirements.txt
earthengine authenticate
python run_all.py --clean
```
