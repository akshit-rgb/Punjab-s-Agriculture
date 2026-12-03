# Punjab Paddy-Subsidy Footprint, Groundwater Depletion & Industrial Stagnation (2014–2026)

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)
![Google Earth Engine](https://img.shields.io/badge/Google%20Earth%20Engine-ee--akshitvaishnavonline-4285F4?logo=googleearth&logoColor=white)
![GeoPandas](https://img.shields.io/badge/GeoPandas-EPSG%3A32643-139C8A)
![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)

A reproducible, open-source GIS, Earth Observation, and spatial econometrics pipeline analyzing how Punjab's unmetered agricultural power (AP) subsidy regime (**₹7,715 Cr** vs. **₹500 Cr** industrial incentives in FY 2026–27) drives aquifer depletion, peak summer grid crowding-out, and industrial stagnation across Community Development Blocks (2014–2026).

---

## Pipeline Structure

```text
punjab_project/
├── config.py
├── requirements.txt
├── run_all.py
├── data/
│   ├── raw/
│   └── processed/
├── scripts/
│   ├── 01_download_all.py
│   ├── 02_gee_extract.py
│   ├── 03_analysis.py
│   └── 04_maps_and_charts.py
└── output/
    ├── maps/
    ├── charts/
    ├── tables/
    └── report/
```

| Stage | Script | Core Function |
| :---: | :--- | :--- |
| **1** | `scripts/01_download_all.py` | Downloads Punjab block boundaries (`EPSG:32643` + `_4326.shp`), CGWB 6-hourly/quarterly groundwater CSVs, OSM industrial/power/NH-44/rail layers, PSPCL works/outages, SHRUG v2.2 (`pc11_state_id == "03"`), and FY 2026–27 fiscal PDFs/JSON. |
| **2** | `scripts/02_gee_extract.py` | Extracts Sentinel-1 SAR + Sentinel-2 (Cloud Score+) + ESA WorldCover paddy/cropping metrics, CHIRPS monsoon anomalies, GRACE mascons, and masked industrial VIIRS NTL (Feb–Mar baseline vs. Jun–Jul peak). |
| **3** | `scripts/03_analysis.py` | Runs CGWB Kriging/IDW, `EPSG:32643` proximity to substations/NH-44/hubs + 2/5/10 km rings, Mann-Kendall decoupling, physics-weighted AP subsidy disaggregation, ICRIER 50:50 3×3 sensitivity, Bivariate LISA, `spreg` OLS/SLM/SEM, and `linearmodels` Panel FE. |
| **4** | `scripts/04_maps_and_charts.py` | Exports 5 maps (300 DPI `.png` + `<5 MB` `.html`), 5 charts (300 DPI `.png` + Plotly CDN `.html`), `output/report/summary_scorecard.png`, and `output/report/Punjab_Findings_Report.md`. |

---

## Reproducibility

```powershell
cd C:\Users\gkd\Downloads\punjab_project
pip install -r requirements.txt
earthengine authenticate
python run_all.py --clean
```
