"""
Centralized configuration for the Punjab Paddy-Subsidy, Groundwater Depletion,
Proximity & Industrial Stagnation GIS Pipeline (2014-2026).
"""

from __future__ import annotations

import logging
import shutil
import sys
from pathlib import Path
from typing import Any, Dict, List, Tuple

# ---------------------------------------------------------------------------
# Project Root, CRS & Google Earth Engine Settings
# ---------------------------------------------------------------------------
BASE_DIR: Path = Path(r"C:\Users\gkd\Downloads\punjab_project")
CRS: str = "EPSG:32643"            # WGS 84 / UTM zone 43N
GEOGRAPHIC_CRS: str = "EPSG:4326"  # WGS 84 (GEE uploads & Folium web maps only)
GEE_PROJECT: str = "ee-akshitvaishnavonline"

STUDY_STATE_NAME: str = "Punjab"
STUDY_STATE_CODE_PC11: str = "03"
PUNJAB_BBOX_4326: Tuple[float, float, float, float] = (73.7, 29.4, 77.0, 32.6)

# ---------------------------------------------------------------------------
# Directory Hierarchy
# ---------------------------------------------------------------------------
DATA_DIR: Path = BASE_DIR / "data"
RAW_DIR: Path = DATA_DIR / "raw"
PROCESSED_DIR: Path = DATA_DIR / "processed"

RAW_SUBDIRS: Dict[str, Path] = {
    "boundaries": RAW_DIR / "boundaries",
    "groundwater": RAW_DIR / "groundwater",
    "ingres": RAW_DIR / "groundwater" / "ingres",
    "shrug": RAW_DIR / "shrug",
    "osm_grid": RAW_DIR / "osm_grid",
    "fiscal": RAW_DIR / "fiscal",
    "open_gov": RAW_DIR / "open_gov_thinktank",
}
OPEN_GOV_RAW_DIR: Path = RAW_SUBDIRS["open_gov"]

SCRIPTS_DIR: Path = BASE_DIR / "scripts"

OUTPUT_DIR: Path = BASE_DIR / "output"
OUTPUT_MAPS: Path = OUTPUT_DIR / "maps"
OUTPUT_CHARTS: Path = OUTPUT_DIR / "charts"
OUTPUT_TABLES: Path = OUTPUT_DIR / "tables"
OUTPUT_REPORT: Path = OUTPUT_DIR / "report"

DOCS_DIR: Path = BASE_DIR / "docs"
DOCS_NOJEKYLL: Path = DOCS_DIR / ".nojekyll"
DOCS_INDEX_HTML: Path = DOCS_DIR / "index.html"
DOCS_MAPS_PNG: Path = DOCS_DIR / "maps" / "png"
DOCS_MAPS_HTML: Path = DOCS_DIR / "maps" / "html"
DOCS_CHARTS_PNG: Path = DOCS_DIR / "charts" / "png"
DOCS_CHARTS_HTML: Path = DOCS_DIR / "charts" / "html"

ALL_PROJECT_DIRS: List[Path] = [
    BASE_DIR,
    *RAW_SUBDIRS.values(),
    PROCESSED_DIR,
    SCRIPTS_DIR,
    OUTPUT_MAPS,
    OUTPUT_CHARTS,
    OUTPUT_TABLES,
    OUTPUT_REPORT,
    DOCS_MAPS_PNG,
    DOCS_MAPS_HTML,
    DOCS_CHARTS_PNG,
    DOCS_CHARTS_HTML,
]

CANONICAL_SCRIPTS: Tuple[str, ...] = (
    "01_download_all.py",
    "02_gee_extract.py",
    "02b_data_quality_audit.py",
    "03_analysis.py",
    "04_maps_and_charts.py",
)

# ---------------------------------------------------------------------------
# GEE Asset & Catalog Identifiers
# ---------------------------------------------------------------------------
GEE_ASSET_NAMESPACE: str = f"projects/{GEE_PROJECT}/assets"
GEE_BLOCKS_ASSET: str = f"{GEE_ASSET_NAMESPACE}/punjab_blocks"
GEE_INDUSTRIAL_ASSET: str = f"{GEE_ASSET_NAMESPACE}/punjab_industrial_footprints"
GEE_FALLBACK_GAUL_COLLECTION: str = "FAO/GAUL/2015/level2"

GEE_CATALOG_IDS: Dict[str, str] = {
    "worldcover": "ESA/WorldCover/v200",
    "s2_sr": "COPERNICUS/S2_SR_HARMONIZED",
    "cloud_score_plus": "GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED",
    "s1_grd": "COPERNICUS/S1_GRD",
    "chirps": "UCSB-CHG/CHIRPS/DAILY",
    "grace_mascon": "NASA/GRACE/MASS_GRIDS_V04/MASCON_CRI",
    "viirs_dnb": "NOAA/VIIRS/DNB/MONTHLY_V1/VCMSLCFG",
}

INDUSTRIAL_HUBS_4326: Dict[str, Tuple[float, float]] = {
    "Ludhiana": (30.9010, 75.8573),
    "Mandi Gobindgarh": (30.6694, 76.3065),
    "Jalandhar": (31.3260, 75.5762),
    "Mohali": (30.7046, 76.7179),
    "Amritsar": (31.6340, 74.8723),
    "Bathinda": (30.2110, 74.9455),
}

# ---------------------------------------------------------------------------
# Canonical Processed Layer & Output Paths
# ---------------------------------------------------------------------------
BLOCKS_GPKG: Path = PROCESSED_DIR / "punjab_blocks.gpkg"
BLOCKS_GEE_SHP: Path = PROCESSED_DIR / "punjab_blocks_4326.shp"

CGWB_STATIONS_GPKG: Path = PROCESSED_DIR / "punjab_cgwb_stations.gpkg"
CGWB_ANNUAL_STATE_CSV: Path = PROCESSED_DIR / "cgwb_annual_state.csv"
INGRES_BLOCKS_CSV: Path = PROCESSED_DIR / "punjab_ingres_blocks.csv"

INDUSTRIAL_GPKG: Path = PROCESSED_DIR / "punjab_industrial_footprints.gpkg"
INDUSTRIAL_GEE_SHP: Path = PROCESSED_DIR / "punjab_industrial_footprints_4326.shp"
SUBSTATIONS_GPKG: Path = PROCESSED_DIR / "punjab_power_substations.gpkg"
POWER_LINES_GPKG: Path = PROCESSED_DIR / "punjab_power_lines.gpkg"
ROADS_RAIL_GPKG: Path = PROCESSED_DIR / "punjab_roads_rail.gpkg"

SHRUG_GPKG: Path = PROCESSED_DIR / "punjab_shrug.gpkg"
FISCAL_BENCHMARKS_JSON: Path = PROCESSED_DIR / "punjab_fiscal_benchmarks_2026_27.json"

GEE_BLOCK_METRICS_CSV: Path = PROCESSED_DIR / "gee_block_metrics.csv"
GEE_CHIRPS_ANNUAL_CSV: Path = PROCESSED_DIR / "gee_chirps_annual_blocks.csv"
GEE_GRACE_MONTHLY_CSV: Path = PROCESSED_DIR / "gee_grace_monthly.csv"
GEE_VIIRS_BLOCKS_PANEL_CSV: Path = PROCESSED_DIR / "gee_viirs_blocks_panel.csv"
GEE_VIIRS_HUBS_PANEL_CSV: Path = PROCESSED_DIR / "gee_viirs_hubs_panel.csv"

ANALYSIS_BLOCKS_GPKG: Path = PROCESSED_DIR / "punjab_analysis_blocks.gpkg"
IND_ZONES_ANALYSIS_GPKG: Path = PROCESSED_DIR / "punjab_industrial_proximity.gpkg"

EXTRACTED_WORD_DIR: Path = PROCESSED_DIR / "extracted_word_tables"
LGD_153_CROSSWALK_CSV: Path = PROCESSED_DIR / "punjab_lgd_153_crosswalk.csv"
INGRES_GWRA_2025_CSV: Path = PROCESSED_DIR / "punjab_ingres_gwra_2025.csv"
INGRES_GWRA_DISTRICTS_CSV: Path = PROCESSED_DIR / "punjab_ingres_gwra_districts_2025.csv"
WORLDPOP_TIF_32643: Path = PROCESSED_DIR / "punjab_worldpop_2020_32643.tif"
WORLDPOP_BLOCKS_CSV: Path = PROCESSED_DIR / "punjab_worldpop_blocks.csv"
FARMER_FIELDS_DIR: Path = RAW_DIR / "farmer of filde"
FARMER_FIELDS_BLOCKS_CSV: Path = PROCESSED_DIR / "punjab_farmer_fields_blocks.csv"
DES_PADDY_VALIDATION_CSV: Path = OUTPUT_TABLES / "paddy_validation_des.csv"
ICRISAT_PADDY_VAL_CSV: Path = OUTPUT_TABLES / "paddy_validation_icrisat_2014_2017.csv"
VIIRS_INDUSTRY_VAL_CSV: Path = OUTPUT_TABLES / "viirs_industry_validation.csv"
DATA_QUALITY_AUDIT_CSV: Path = OUTPUT_TABLES / "data_quality_audit.csv"

UDYAM_MSME_DISTRICTS_CSV: Path = PROCESSED_DIR / "punjab_udyam_msme_districts.csv"
ICRISAT_DLD_RICE_CSV: Path = PROCESSED_DIR / "punjab_icrisat_dld_rice.csv"
CEA_POWER_HISTORY_CSV: Path = PROCESSED_DIR / "punjab_cea_power_supply_history.csv"
PRS_FISCAL_HISTORY_CSV: Path = PROCESSED_DIR / "punjab_prs_fiscal_power_history.csv"
PSERC_TARIFF_SCHEDULE_CSV: Path = PROCESSED_DIR / "punjab_pserc_tariff_schedule.csv"
ESO_TUBEWELLS_DISTRICTS_CSV: Path = PROCESSED_DIR / "punjab_eso_tubewells_districts.csv"
THINKTANK_BENCHMARKS_JSON: Path = PROCESSED_DIR / "thinktank_literature_benchmarks.json"

REPORT_MD: Path = OUTPUT_REPORT / "Punjab_Findings_Report.md"
SCORECARD_PNG: Path = OUTPUT_REPORT / "summary_scorecard.png"

# ---------------------------------------------------------------------------
# Public Dataset URLs & Verified FY 2026-27 Benchmarks
# ---------------------------------------------------------------------------
BOUNDARY_PRIMARY_URL: str = (
    "https://github.com/yashveeeeeeer/india-geodata/raw/main/data/infrastructure/rural-roads/block-boundaries/Punjab.zip"
)
BOUNDARY_SECONDARY_URL: str = (
    "https://github.com/datta07/INDIAN-SHAPEFILES/raw/master/STATES/PUNJAB/PUNJAB_SUBDISTRICTS.geojson"
)
BOUNDARY_FALLBACK_URLS: Dict[str, str] = {
    "India Geodata Portal": "https://yashveeeeeeer.github.io/india-geodata/",
    "DataMeet Maps": "https://github.com/datameet/maps",
    "INDIAN-SHAPEFILES": "https://github.com/datta07/INDIAN-SHAPEFILES",
    "Punjab State GIS Portal (NIC)": "https://stategisportal.nic.in/stategisportal/Home/State/3",
}

CGWB_RESOURCES: Dict[str, str] = {
    "gwl_tel_6_hourly_cgwb_pb_2026_2030.csv": (
        "https://nwdp.nwic.gov.in/dataset/3782ba15-9b12-46a8-ae44-410b1f84020e/"
        "resource/8d6526d8-e33d-4401-bea1-e34d259d7070/download/"
        "gwl_tel_6_hourly_cgwb_pb_2026_2030.csv"
    ),
    "gwl_tel_6_hourly_cgwb_pb_2021_2025.csv": (
        "https://nwdp.nwic.gov.in/dataset/3782ba15-9b12-46a8-ae44-410b1f84020e/"
        "resource/2b3bfc59-e5ca-419b-b3c8-6133da16f2f7/download/"
        "gwl_tel_6_hourly_cgwb_pb_2021_2025.csv"
    ),
    "gwl_manual_quarterly_cgwb_pb_2021_2025.csv": (
        "https://nwdp.nwic.gov.in/dataset/956add67-cba9-41a5-9d5c-96d73db44aef/"
        "resource/862305d4-e384-4af2-9dca-122e6db0a1c2/download/"
        "gwl_manual_quarterly_cgwb_pb_2021_2025.csv"
    ),
    "gwl_manual_quarterly_cgwb_pb_1991_2020.csv": (
        "https://nwdp.nwic.gov.in/dataset/956add67-cba9-41a5-9d5c-96d73db44aef/"
        "resource/41e431b0-082a-41f7-bf32-d7eea6a4ef1f/download/"
        "gwl_manual_quarterly_cgwb_pb_1991_2020.csv"
    ),
    "cgwb_national_dynamic_gw_compilation_2025.pdf": (
        "https://www.jalshakti-dowr.gov.in/static/uploads/2025/11/"
        "711d8d476bbf498cd90f8038e7371227.pdf"
    ),
}

WORLDPOP_RAW_URL: str = (
    "https://data.worldpop.org/GIS/Population/Global_2000_2020_1km_UNadj/2020/IND/"
    "ind_ppp_2020_1km_Aggregated_UNadj.tif"
)
UDYAM_MSME_DIST_CSV_URL: str = "https://saarthios.com/msme-india-map/downloads/msme-registrations-by-district.csv"
ICRISAT_DLD_ZIP_URL: str = "https://github.com/swapnilprasad69/Indian-Agriculture-Data-Analysis/raw/main/ICRISAT-District%20Level%20Data.csv.zip"
ICRIER_PB21_PDF_URL: str = "https://icrier.org/pdf/PB-21.pdf"
CEA_ENERGY_DASHBOARD_URL: str = "https://cea.nic.in/reports/dashboardView?headingId=107&subHeadingId=1003&subSubHeadingId=10010&lang=en"
CEA_PEAK_DASHBOARD_URL: str = "https://cea.nic.in/reports/dashboardView?headingId=107&subHeadingId=1003&subSubHeadingId=10011&lang=en"
CEA_PDF_BASE_URL: str = "https://cea.nic.in/api/dashboardReports/download-pdf/en/{uuid}"
PRS_STATES_INDEX_URL: str = "https://prsindia.org/budgets/states"

OSM_FALLBACK_SOURCES: Dict[str, str] = {
    "Geo2Day": "https://geo2day.com/asia/india/punjab.html",
    "NextGIS": "https://data.nextgis.com/en/region/IN-PB/base/",
    "Geofabrik": "https://www.geofabrik.de/data/",
    "India Industrial Land Bank": "https://indiaindustriallandbank.gov.in/exploreParkReport",
    "Open Infrastructure Map": "https://openinframap.org/",
}

PSPCL_TRANSMISSION_PDF_URL: str = (
    "https://docs.pspcl.in/docs/ceplanning20251029110627009.pdf"
)
PSPCL_FEEDER_OUTAGES_URL: str = (
    "https://distribution.pspcl.in/returns/module.php?"
    "to=Feeders.viewPlannedShutdownsPrintFormat"
)

SHRUG_DATAVERSE_API_URL: str = (
    "https://dataverse.harvard.edu/api/datasets/:persistentId/"
    "?persistentId=doi:10.7910/DVN/DPESAK"
)
SHRUG_DATAFILE_BASE_URL: str = "https://dataverse.harvard.edu/api/access/datafile/{file_id}"
SHRUG_MANUAL_URL: str = "https://www.devdatalab.org/shrug_download/"
SHRUG_DOCS_URL: str = "https://docs.devdatalab.org/"

FISCAL_PDF_URLS: Dict[str, str] = {
    "PRS_Punjab_Budget_Analysis_2026_27.pdf": (
        "https://prsindia.org/files/budget/budget_state/punjab/2026/"
        "Budget_Analysis_2026-27-PB.pdf"
    ),
    "PSPCL_Tariff_Order_FY2026_27_CC10_2026.pdf": (
        "https://docs.pspcl.in/docs/cecommercial2620260717170443329.pdf"
    ),
    "PSPCL_Tariff_Comparison_FY2026_27.pdf": (
        "https://docs.pspcl.in/docs/cecommercial2620260409130617682.pdf"
    ),
    "PFI_ARR_Comments_FY2026_27.pdf": (
        "https://www.powerfoundation.org.in/assets/downloads/56.pdf"
    ),
}

FISCAL_BENCHMARKS_2026_27: Dict[str, Any] = {
    "fiscal_year": "2026-27",
    "state": STUDY_STATE_NAME,
    "state_code_pc11": STUDY_STATE_CODE_PC11,
    "total_power_subsidy_cr": 15550.0,
    "total_power_subsidy_pct_revenue_receipts": 12.3,
    "ap_subsidy_cr": 7715.0,
    "industrial_policy_incentive_cr": 500.0,
    "fiscal_asymmetry_ap_to_industry_ratio": 15.43,
    "unmetered_ap_mu": 16353.0,
    "unmetered_ap_mu_range": [15916.0, 16790.0],
    "acos_rs_per_kwh": 6.15,
    "industrial_tariff_small_rs_kvah": 5.82,
    "industrial_tariff_large_rs_kvah": 5.95,
    "open_access_css_rs_kwh": 0.86,
    "paddy_power_share": 0.66,
    "icrier_incentive_rs_per_ha": 35000.0,
    "icrier_centre_state_split": 0.50,
    "water_saved_m3_per_ha": 12000.0,
    "cea_peak_demand_mw": 16058.0,
    "cea_energy_requirement_mu": 77423.0,
    "factory_def_revision_year": 2024,
    "sources": {
        "budget": "PRS Legislative Research Punjab Budget Analysis 2026-27",
        "tariff_and_acos": "PSERC / PSPCL Tariff Order FY 2026-27 (CC-10/2026)",
        "paddy_share_and_incentive": "ICRIER PB-21 / Dr. Ashok Gulati (2026)",
    },
}


# ---------------------------------------------------------------------------
# Shared Helpers & Legacy Cleanup
# ---------------------------------------------------------------------------
def cleanup_legacy_artifacts(clean_data: bool = False) -> None:
    """
    Remove stray legacy folders/scripts (e.g., outputs/, old draft scripts)
    while preserving GitHub files (.gitignore, README.md, LICENSE) and docs/.
    """
    if not BASE_DIR.exists():
        return

    legacy_outputs = BASE_DIR / "outputs"
    if legacy_outputs.exists():
        shutil.rmtree(legacy_outputs, ignore_errors=False)

    if SCRIPTS_DIR.exists():
        allowed = set(CANONICAL_SCRIPTS)
        for item in SCRIPTS_DIR.iterdir():
            if item.name == "__pycache__":
                shutil.rmtree(item, ignore_errors=False)
            elif item.is_file() and item.name not in allowed:
                item.unlink()

    if clean_data:
        for target in (DATA_DIR, OUTPUT_DIR, DOCS_DIR / "maps", DOCS_DIR / "charts"):
            if target.exists():
                shutil.rmtree(target, ignore_errors=False)


def ensure_directories() -> None:
    """Create the canonical project directory tree."""
    for directory in ALL_PROJECT_DIRS:
        directory.mkdir(parents=True, exist_ok=True)
    DOCS_NOJEKYLL.touch(exist_ok=True)


def setup_logging(stage_name: str) -> logging.Logger:
    """Configure console + UTF-8 file logger (logs kept inside output/tables/logs or stdout)."""
    logger = logging.getLogger(stage_name)
    logger.setLevel(logging.INFO)
    logger.handlers.clear()

    fmt = logging.Formatter(
        "%(asctime)s | %(levelname)-8s | %(name)s | %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )
    sh = logging.StreamHandler(sys.stdout)
    sh.setFormatter(fmt)
    logger.addHandler(sh)
    return logger


def init_gee() -> Any:
    """Initialize Google Earth Engine for project ee-akshitvaishnavonline."""
    import ee

    try:
        ee.Initialize(project=GEE_PROJECT)
    except Exception:
        ee.Authenticate()
        ee.Initialize(project=GEE_PROJECT)
    return ee
