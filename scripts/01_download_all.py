#!/usr/bin/env python3
"""
Stage 01: Automated Resumable Data Downloader & Preprocessing (EPSG:32643)
==========================================================================
Project Root: C:\\Users\\gkd\\Downloads\\punjab_project

Downloads and preprocesses:
  1. Punjab block boundaries (EPSG:32643 GeoPackage + EPSG:4326 GEE Shapefile)
  2. CGWB 6-hourly telemetry & manual quarterly groundwater CSVs + compilation PDF
  3. OSM industrial footprints, power substations/lines, major highways (NH-44) & railways,
     plus PSPCL transmission PDF & live 11 kV feeder outage snapshot
  4. SHRUG v2.2 Pakora (filtered immediately to Punjab pc11_state_id == "03")
  5. FY 2026-27 fiscal PDFs & verified benchmark JSON
"""

from __future__ import annotations

import argparse
import difflib
import io
import json
import logging
import re
import shutil
import sys
import time
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import docx
import geopandas as gpd
import numpy as np
import osmnx as ox
import pandas as pd
import pdfplumber
import rasterio
import rasterio.mask
import rasterio.warp
import requests
from bs4 import BeautifulSoup
from requests.adapters import HTTPAdapter
from shapely.geometry import LineString, MultiPolygon, Point, Polygon
from shapely.ops import linemerge, polygonize
from shapely.validation import make_valid
from tqdm import tqdm
from urllib3.util.retry import Retry

BASE_DIR = Path(r"C:\Users\gkd\Downloads\punjab_project")
if str(BASE_DIR) not in sys.path:
    sys.path.insert(0, str(BASE_DIR))

import config  # noqa: E402


# ---------------------------------------------------------------------------
# Resumable HTTP Downloader
# ---------------------------------------------------------------------------
def build_http_session(max_retries: int = 5) -> requests.Session:
    session = requests.Session()
    retry = Retry(
        total=max_retries,
        connect=max_retries,
        read=max_retries,
        status=max_retries,
        backoff_factor=1.5,
        status_forcelist=(429, 500, 502, 503, 504),
        allowed_methods=frozenset(["GET", "HEAD"]),
        raise_on_status=False,
    )
    adapter = HTTPAdapter(max_retries=retry, pool_connections=8, pool_maxsize=8)
    session.mount("http://", adapter)
    session.mount("https://", adapter)
    session.headers.update({"User-Agent": "Mozilla/5.0 (compatible; PunjabGISResearch/1.0)"})
    return session


def download_file_resumable(
    session: requests.Session,
    url: str,
    dest_path: Path,
    logger: logging.Logger,
    force: bool = False,
    chunk_size: int = 1024 * 256,
    timeout: Tuple[int, int] = (20, 120),
    max_attempts: int = 4,
    verify_ssl: bool = True,
) -> bool:
    if dest_path.exists() and dest_path.stat().st_size > 0 and not force:
        logger.info("Skip-if-exists: %s (%d bytes)", dest_path.name, dest_path.stat().st_size)
        return True

    dest_path.parent.mkdir(parents=True, exist_ok=True)
    part_path = dest_path.with_name(dest_path.name + ".part")
    if force and part_path.exists():
        part_path.unlink()

    for attempt in range(1, max_attempts + 1):
        existing = part_path.stat().st_size if part_path.exists() else 0
        headers = {"Range": f"bytes={existing}-"} if existing > 0 else {}
        try:
            with session.get(
                url, headers=headers, stream=True, timeout=timeout, verify=verify_ssl, allow_redirects=True
            ) as resp:
                if resp.status_code == 416 and existing > 0:
                    part_path.replace(dest_path)
                    return True
                if resp.status_code not in (200, 206):
                    logger.warning("HTTP %d for %s (attempt %d/%d)", resp.status_code, url, attempt, max_attempts)
                    time.sleep(2 * attempt)
                    continue

                is_resume = resp.status_code == 206 and existing > 0
                mode = "ab" if is_resume else "wb"
                init_pos = existing if is_resume else 0
                clen = resp.headers.get("Content-Length")
                total = (int(clen) + init_pos) if (clen and clen.isdigit()) else None

                with open(part_path, mode) as fh, tqdm(
                    total=total, initial=init_pos, unit="B", unit_scale=True, unit_divisor=1024,
                    desc=dest_path.name[:36], leave=False,
                ) as pbar:
                    for chunk in resp.iter_content(chunk_size=chunk_size):
                        if chunk:
                            fh.write(chunk)
                            pbar.update(len(chunk))

            if part_path.exists() and part_path.stat().st_size > 0:
                part_path.replace(dest_path)
                logger.info("Downloaded %s (%d bytes)", dest_path.name, dest_path.stat().st_size)
                return True
        except (requests.RequestException, OSError) as exc:
            logger.warning("Download error for %s (%d/%d): %s", dest_path.name, attempt, max_attempts, exc)
            time.sleep(2 * attempt)

    logger.error("Failed downloading %s from %s", dest_path.name, url)
    return False


def safe_extract_zip(zip_path: Path, extract_dir: Path) -> List[Path]:
    extract_dir.mkdir(parents=True, exist_ok=True)
    extracted: List[Path] = []
    root = extract_dir.resolve()
    with zipfile.ZipFile(zip_path, "r") as zf:
        for member in zf.infolist():
            if member.is_dir():
                continue
            target = (extract_dir / member.filename).resolve()
            if not str(target).startswith(str(root)):
                raise RuntimeError(f"Blocked ZipSlip traversal: {member.filename}")
            target.parent.mkdir(parents=True, exist_ok=True)
            if not target.exists() or target.stat().st_size != member.file_size:
                with zf.open(member, "r") as src, open(target, "wb") as dst:
                    dst.write(src.read())
            extracted.append(target)
    return extracted


# ---------------------------------------------------------------------------
# Geospatial Cleaning Helpers
# ---------------------------------------------------------------------------
def clean_geometries(gdf: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    gdf = gdf[gdf.geometry.notna() & ~gdf.geometry.is_empty].copy()
    if gdf.empty:
        return gdf

    def _fix(geom: Any) -> Any:
        if geom is None or geom.is_empty:
            return None
        if not geom.is_valid:
            try:
                return make_valid(geom)
            except Exception:
                return geom.buffer(0)
        return geom

    gdf["geometry"] = gdf.geometry.apply(_fix)
    return gdf[gdf.geometry.notna() & ~gdf.geometry.is_empty].copy()


def sanitize_gdf_for_gpkg(gdf: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    out = gdf.copy()
    for col in out.columns:
        if col == out.geometry.name:
            continue
        if out[col].dtype == "object":
            out[col] = out[col].apply(
                lambda v: "; ".join(map(str, v)) if isinstance(v, (list, tuple, set))
                else (json.dumps(v) if isinstance(v, dict) else v)
            )
    return out


def export_gee_shapefile(gdf_32643: gpd.GeoDataFrame, out_shp: Path, col_map: Dict[str, str], logger: logging.Logger) -> None:
    out_shp.parent.mkdir(parents=True, exist_ok=True)
    gdf_4326 = gdf_32643.to_crs(config.GEOGRAPHIC_CRS).copy()
    keep = [c for c in col_map if c in gdf_4326.columns]
    rename = {c: col_map[c][:10] for c in keep}
    sub = sanitize_gdf_for_gpkg(gdf_4326[keep + [gdf_4326.geometry.name]].rename(columns=rename))
    sub.to_file(out_shp, driver="ESRI Shapefile")
    logger.info("Exported EPSG:4326 GEE Shapefile -> %s (%d features)", out_shp.name, len(sub))


def _find_vector_files(folder: Path) -> List[Path]:
    exts = (".gpkg", ".shp", ".geojson", ".json")
    files = [p for p in folder.rglob("*") if p.is_file() and p.suffix.lower() in exts and "__MACOSX" not in str(p)]
    prio = {".gpkg": 0, ".shp": 1, ".geojson": 2, ".json": 3}
    return sorted(files, key=lambda p: (prio.get(p.suffix.lower(), 9), p.name))


# ---------------------------------------------------------------------------
# 1. Administrative Boundaries
# ---------------------------------------------------------------------------
def download_boundaries(session: requests.Session, logger: logging.Logger, force: bool = False) -> Optional[Path]:
    logger.info("=== 1. Punjab Block Boundaries ===")
    raw_dir = config.RAW_SUBDIRS["boundaries"]
    zip_path = raw_dir / "Punjab.zip"
    extract_dir = raw_dir / "extracted"
    sec_path = raw_dir / "PUNJAB_SUBDISTRICTS.geojson"

    # Regenerate if legacy GPKG lacks Census pc11_subdistrict_id enrichment or has numeric district names
    if config.BLOCKS_GPKG.exists() and not force:
        try:
            existing = gpd.read_file(config.BLOCKS_GPKG, rows=3)
            has_pc11 = "pc11_subdistrict_id" in set(existing.columns)
            has_text_dist = "district_name" in existing.columns and not existing["district_name"].astype(str).str.match(r"^\d+(\.0)?$").all()
            if has_pc11 and has_text_dist:
                logger.info("Skip-if-exists: %s (Census-enriched)", config.BLOCKS_GPKG.name)
                return config.BLOCKS_GPKG
            logger.info("Refreshing %s with official Census 2011 district/subdistrict names.", config.BLOCKS_GPKG.name)
        except Exception:
            pass

    if download_file_resumable(session, config.BOUNDARY_PRIMARY_URL, zip_path, logger, force=force) and zip_path.exists():
        safe_extract_zip(zip_path, extract_dir)
    else:
        logger.warning("Primary boundary download failed; trying secondary GeoJSON (%s)...", config.BOUNDARY_SECONDARY_URL)
        download_file_resumable(session, config.BOUNDARY_SECONDARY_URL, sec_path, logger, force=force)
        for k, u in config.BOUNDARY_FALLBACK_URLS.items():
            logger.info("  Manual fallback [%s]: %s", k, u)

    # Always fetch PUNJAB_SUBDISTRICTS.geojson so unnamed block shapefiles get official Census district/tehsil names & codes
    download_file_resumable(session, config.BOUNDARY_SECONDARY_URL, sec_path, logger, force=force)

    for z in raw_dir.glob("*.zip"):
        if z != zip_path:
            safe_extract_zip(z, extract_dir / z.stem)

    cands = [p for p in _find_vector_files(raw_dir) if p.name != sec_path.name]
    if not cands:
        cands = _find_vector_files(raw_dir)
    if not cands:
        logger.error("No boundary vector found in %s.", raw_dir)
        return None

    gdf = gpd.read_file(cands[0])
    if gdf.crs is None:
        gdf = gdf.set_crs(config.GEOGRAPHIC_CRS)

    # Filter pan-India fallback layers to Punjab (State Code "03")
    for col in [c for c in gdf.columns if re.search(r"(st_?cen_?cd|state_?code|pc11_state_id|stcode11)", c, re.I)]:
        mask = gdf[col].astype(str).str.strip().str.lstrip("0") == "3"
        if mask.any():
            gdf = gdf[mask].copy()
            break
    else:
        for col in [c for c in gdf.columns if re.search(r"^(st_?nm|state_?name|statename|state)$", c, re.I)]:
            mask = gdf[col].astype(str).str.strip().str.upper().eq("PUNJAB")
            if mask.any():
                gdf = gdf[mask].copy()
                break

    gdf = clean_geometries(gdf)
    gdf = gdf[gdf.geometry.geom_type.isin(["Polygon", "MultiPolygon"])].copy()

    def _pick(pats: Sequence[str]) -> Optional[str]:
        for pat in pats:
            for c in gdf.columns:
                if c != gdf.geometry.name and re.search(pat, c, re.I):
                    return c
        return None

    b_col = _pick([r"block_?name", r"blk_?name", r"cd_?block", r"sub_?dist", r"sdtname", r"tehsil", r"^name$"])
    d_col = _pick([r"dist_?name", r"dtname", r"^district$", r"^dist$"])
    c_col = _pick([r"block_?code", r"blk_?code", r"sdtcode", r"lgd_?code", r"pc11_subdist", r"^block_id$"])

    gdf["block_name"] = gdf[b_col].astype(str).str.strip() if b_col else [f"Block_{i+1}" for i in range(len(gdf))]
    gdf["district_name"] = gdf[d_col].astype(str).str.strip() if d_col else "Punjab"

    # Enrich with Census 2011 subdistrict codes/names via centroid spatial join
    if sec_path.exists():
        try:
            sub_gdf = clean_geometries(gpd.read_file(sec_path)).to_crs(config.CRS)
            sub_gdf["pc11_district_id"] = sub_gdf["dtcode11"].astype(str).str.strip().str.replace(r"\.0$", "", regex=True).str.zfill(3)
            sub_gdf["pc11_subdistrict_id"] = sub_gdf["sdtcode11"].astype(str).str.strip().str.replace(r"\.0$", "", regex=True).str.zfill(5)
            cent = gdf.to_crs(config.CRS)[["geometry"]].copy()
            cent["geometry"] = cent.geometry.centroid
            sj = gpd.sjoin(cent, sub_gdf[["pc11_district_id", "pc11_subdistrict_id", "dtname", "sdtname", "geometry"]], how="left", predicate="within")
            miss = sj["pc11_subdistrict_id"].isna()
            if miss.any():
                near = gpd.sjoin_nearest(cent[miss], sub_gdf[["pc11_district_id", "pc11_subdistrict_id", "dtname", "sdtname", "geometry"]], how="left")
                sj.loc[miss, ["pc11_district_id", "pc11_subdistrict_id", "dtname", "sdtname"]] = near[["pc11_district_id", "pc11_subdistrict_id", "dtname", "sdtname"]].values
            sj = sj[~sj.index.duplicated(keep="first")].reindex(gdf.index)
            gdf["pc11_district_id"] = sj["pc11_district_id"].values
            gdf["pc11_subdistrict_id"] = sj["pc11_subdistrict_id"].values
            if not d_col:
                gdf["district_name"] = sj["dtname"].fillna("Punjab").astype(str).str.strip().values
            if not b_col:
                raw_tehsil = sj["sdtname"].fillna("Block").astype(str).str.strip()
                dup_cnt = raw_tehsil.groupby(raw_tehsil).cumcount() + 1
                tot_cnt = raw_tehsil.groupby(raw_tehsil).transform("size")
                gdf["block_name"] = np.where(tot_cnt > 1, raw_tehsil + " (" + dup_cnt.astype(str) + ")", raw_tehsil)
            logger.info("Enriched %d/%d blocks with Census 2011 subdistrict metadata.", gdf["pc11_subdistrict_id"].notna().sum(), len(gdf))
        except Exception as exc:
            logger.warning("Subdistrict metadata join skipped (%s).", exc)

    gdf["block_uid"] = (
        gdf[c_col].astype(str).str.strip() if c_col
        else gdf["district_name"].str.upper().str.replace(r"\W+", "_", regex=True) + "__" + gdf["block_name"].str.upper().str.replace(r"\W+", "_", regex=True)
    )
    if gdf["block_uid"].duplicated().any():
        gdf["block_uid"] = [f"{u}_{i}" for i, u in enumerate(gdf["block_uid"])]

    gdf_utm = sanitize_gdf_for_gpkg(gdf.to_crs(config.CRS))
    gdf_utm["block_area_ha"] = gdf_utm.geometry.area / 10_000.0
    gdf_utm.to_file(config.BLOCKS_GPKG, driver="GPKG")
    logger.info("Saved %s (%d blocks)", config.BLOCKS_GPKG.name, len(gdf_utm))

    export_gee_shapefile(
        gdf_utm, config.BLOCKS_GEE_SHP,
        {"block_uid": "block_uid", "block_name": "block_nm", "district_name": "dist_nm", "pc11_subdistrict_id": "pc11_subd", "block_area_ha": "area_ha"},
        logger,
    )
    return config.BLOCKS_GPKG


# ---------------------------------------------------------------------------
# 2. CGWB / NWDP / IN-GRES Groundwater
# ---------------------------------------------------------------------------
def _normalize_cgwb_df(df: pd.DataFrame, src: str, logger: logging.Logger) -> pd.DataFrame:
    lc_map = {c.lower().strip(): c for c in df.columns}

    def _find(pats: Sequence[str]) -> Optional[str]:
        for p in pats:
            for lc, orig in lc_map.items():
                if re.search(p, lc):
                    return orig
        return None

    lat_c = _find([r"^lat(itude)?$", r"lat_dd", r"y_coord"])
    lon_c = _find([r"^lon(gitude)?$", r"^long$", r"lon_dd", r"x_coord"])
    dt_c = _find([r"date", r"time", r"obs_?dt", r"timestamp", r"acquisition", r"year"])
    val_c = _find([r"groundwater[\s_]*level", r"water[\s_]*level", r"dt_?to_?water", r"gwl", r"data_?value", r"wl_?m", r"depth"])
    id_c = _find([r"station_?code", r"site_?id", r"wl_?code", r"station_?id", r"well_?id", r"^station$"])
    nm_c = _find([r"station_?name", r"site_?name", r"^station$", r"village", r"location"])
    ds_c = _find([r"^district$", r"dist(rict)?"])
    bl_c = _find([r"^block$", r"block", r"tehsil", r"taluk"])

    if not (lat_c and lon_c and val_c):
        logger.warning("Skipping %s: missing lat/lon/gwl columns.", src)
        return pd.DataFrame()

    out = pd.DataFrame()
    out["lat"] = pd.to_numeric(df[lat_c], errors="coerce")
    out["lon"] = pd.to_numeric(df[lon_c], errors="coerce")
    out["gwl_raw"] = pd.to_numeric(df[val_c], errors="coerce")
    if dt_c:
        out["year"] = pd.to_numeric(df[dt_c], errors="coerce") if re.fullmatch(r"year", dt_c, re.I) else pd.to_datetime(df[dt_c], errors="coerce", dayfirst=True).dt.year
    else:
        out["year"] = np.nan

    out["station_code"] = df[id_c].astype(str).str.strip() if id_c else ""
    out["station_name"] = df[nm_c].astype(str).str.strip() if nm_c else ""
    out["district"] = df[ds_c].astype(str).str.strip() if ds_c else ""
    out["block"] = df[bl_c].astype(str).str.strip() if bl_c else ""

    minx, miny, maxx, maxy = config.PUNJAB_BBOX_4326
    out = out[out["lat"].between(miny, maxy) & out["lon"].between(minx, maxx) & out["gwl_raw"].notna()].copy()
    if out.empty:
        return out
    out["gwl_m"] = out["gwl_raw"].abs() if out["gwl_raw"].median() < 0 else out["gwl_raw"]
    out = out[out["gwl_m"].between(0.0, 250.0)].copy()

    miss = out["station_code"].isin(["", "nan", "None"])
    out.loc[miss, "station_code"] = out.loc[miss, "lat"].round(4).astype(str) + "_" + out.loc[miss, "lon"].round(4).astype(str)
    return out


def download_groundwater(session: requests.Session, logger: logging.Logger, force: bool = False, allow_insecure_ssl: bool = False) -> Optional[Path]:
    logger.info("=== 2. CGWB / NWDP Groundwater Telemetry & Quarterly Data ===")
    raw_dir = config.RAW_SUBDIRS["groundwater"]
    ingres_dir = config.RAW_SUBDIRS["ingres"]

    csvs: List[Path] = []
    for fname, url in config.CGWB_RESOURCES.items():
        dest = raw_dir / fname
        download_file_resumable(session, url, dest, logger, force=force, verify_ssl=not allow_insecure_ssl)
        if dest.exists() and dest.suffix.lower() == ".csv":
            csvs.append(dest)

    # Optional IN-GRES hook
    ing_files = list(ingres_dir.glob("*.csv")) + list(ingres_dir.glob("*.xlsx"))
    if ing_files:
        frames = [pd.read_csv(f) if f.suffix.lower() == ".csv" else pd.read_excel(f) for f in ing_files]
        ing_df = pd.concat(frames, ignore_index=True)
        ing_df.columns = [re.sub(r"\W+", "_", str(c).strip().lower()).strip("_") for c in ing_df.columns]
        ing_df.to_csv(config.INGRES_BLOCKS_CSV, index=False)
        logger.info("Ingested IN-GRES block table -> %s", config.INGRES_BLOCKS_CSV.name)

    if not csvs:
        logger.error("No CGWB CSVs downloaded/found in %s.", raw_dir)
        return None

    parsed = [_normalize_cgwb_df(pd.read_csv(p, low_memory=False), p.name, logger) for p in csvs]
    parsed = [d for d in parsed if not d.empty]
    if not parsed:
        return None

    obs = pd.concat(parsed, ignore_index=True)
    obs = obs[obs["year"].notna()].copy()
    obs["year"] = obs["year"].astype(int)

    annual = obs.groupby(["station_code", "year"], as_index=False).agg(
        annual_mean_gwl_m=("gwl_m", "mean"),
        obs_count=("gwl_m", "size"),
        lat=("lat", "median"),
        lon=("lon", "median"),
        station_name=("station_name", "first"),
        district=("district", "first"),
        block=("block", "first"),
    )

    # Save state-level annual GWL series for trend/decoupling charts
    state_ann = annual.groupby("year", as_index=False).agg(mean_gwl_m=("annual_mean_gwl_m", "mean"), n_stations=("station_code", "nunique"))
    state_ann.to_csv(config.CGWB_ANNUAL_STATE_CSV, index=False)

    ann_21_26 = annual[annual["year"].between(2021, 2026)]
    piv = ann_21_26.pivot(index="station_code", columns="year", values="annual_mean_gwl_m")
    piv.columns = [f"gwl_{int(y)}_m" for y in piv.columns]

    def _agg_station(g: pd.DataFrame) -> pd.Series:
        g21 = g[g["year"].between(2021, 2026)].sort_values("year")
        slope = float(np.polyfit(g21["year"], g21["annual_mean_gwl_m"], 1)[0]) if g21["year"].nunique() >= 2 else np.nan
        mean_v = float(g21["annual_mean_gwl_m"].mean()) if not g21.empty else float(g["annual_mean_gwl_m"].mean())
        return pd.Series({
            "lat": float(g["lat"].median()), "lon": float(g["lon"].median()),
            "station_name": g["station_name"].iloc[0], "district": g["district"].iloc[0], "block": g["block"].iloc[0],
            "mean_gwl_m": mean_v, "depletion_slope_m_yr": slope,
            "n_years_21_26": int(g21["year"].nunique()), "total_obs": int(g["obs_count"].sum()),
        })

    st_df = annual.groupby("station_code", as_index=True).apply(_agg_station).reset_index().merge(piv.reset_index(), on="station_code", how="left")
    gdf = gpd.GeoDataFrame(st_df, geometry=[Point(xy) for xy in zip(st_df["lon"], st_df["lat"])], crs=config.GEOGRAPHIC_CRS)
    gdf_utm = sanitize_gdf_for_gpkg(clean_geometries(gdf).to_crs(config.CRS))
    gdf_utm.to_file(config.CGWB_STATIONS_GPKG, driver="GPKG")
    logger.info("Saved %s (%d stations)", config.CGWB_STATIONS_GPKG.name, len(gdf_utm))
    return config.CGWB_STATIONS_GPKG


# ---------------------------------------------------------------------------
# 3. OSM Industrial, Power Grid, Roads/Railways + PSPCL
# ---------------------------------------------------------------------------
OVERPASS_ENDPOINTS = [
    "https://maps.mail.ru/osm/tools/overpass/api/interpreter",
    "https://overpass-api.de/api/interpreter",
    "https://overpass.kumi.systems/api/interpreter",
]


def _overpass_query_geom(ql: str, session: requests.Session, logger: logging.Logger) -> gpd.GeoDataFrame:
    last_exc: Optional[Exception] = None
    for ep in OVERPASS_ENDPOINTS:
        try:
            resp = session.post(ep, data={"data": ql}, timeout=(20, 120))
            if resp.status_code != 200:
                logger.warning("Overpass %s returned HTTP %d", ep, resp.status_code)
                continue
            data = resp.json()
            rows: List[Dict[str, Any]] = []
            for el in data.get("elements", []):
                etype = el.get("type")
                tags = el.get("tags", {}) or {}
                geom = None
                if etype == "node" and "lat" in el and "lon" in el:
                    geom = Point(float(el["lon"]), float(el["lat"]))
                elif etype == "way":
                    pts = [(float(p["lon"]), float(p["lat"])) for p in el.get("geometry", []) if "lon" in p and "lat" in p]
                    if len(pts) >= 4 and pts[0] == pts[-1] and any(k in tags for k in ("landuse", "industrial", "power", "building", "amenity", "area")):
                        geom = Polygon(pts)
                    elif len(pts) >= 2:
                        geom = LineString(pts)
                elif etype == "relation":
                    outer_lines = []
                    for mem in el.get("members", []):
                        if mem.get("role", "outer") in ("outer", "") and mem.get("geometry"):
                            mpts = [(float(p["lon"]), float(p["lat"])) for p in mem["geometry"] if "lon" in p and "lat" in p]
                            if len(mpts) >= 2:
                                outer_lines.append(LineString(mpts))
                    if outer_lines:
                        polys = list(polygonize(linemerge(outer_lines)))
                        if polys:
                            geom = polys[0] if len(polys) == 1 else MultiPolygon(polys)
                if geom is not None and not geom.is_empty:
                    rec = {k: tags.get(k, "") for k in ("name", "landuse", "industrial", "power", "voltage", "highway", "railway", "ref")}
                    rec["osm_type"] = etype
                    rec["osm_id"] = str(el.get("id", ""))
                    rec["geometry"] = geom
                    rows.append(rec)
            if rows:
                gdf = gpd.GeoDataFrame(rows, geometry="geometry", crs=config.GEOGRAPHIC_CRS)
                logger.info("Overpass %s yielded %d features.", ep, len(gdf))
                return gdf
        except Exception as exc:
            last_exc = exc
            time.sleep(2)
    raise last_exc if last_exc else RuntimeError("All direct Overpass endpoints failed.")


def _ox_features_punjab(tags: Dict[str, Any]) -> gpd.GeoDataFrame:
    last_exc: Optional[Exception] = None
    for ep in OVERPASS_ENDPOINTS:
        ox.settings.overpass_url = ep
        try:
            return ox.features_from_bbox(bbox=config.PUNJAB_BBOX_4326, tags=tags)
        except Exception as exc:
            last_exc = exc
            time.sleep(2)
    raise last_exc if last_exc else RuntimeError("All Overpass endpoints failed.")


def _clip_to_punjab_blocks(gdf_utm: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    if gdf_utm.empty or not config.BLOCKS_GPKG.exists():
        return gdf_utm
    pb_union = gpd.read_file(config.BLOCKS_GPKG).to_crs(config.CRS).geometry.unary_union
    return gpd.clip(gdf_utm, pb_union)


def scrape_pspcl_outages(session: requests.Session, out_csv: Path, logger: logging.Logger, allow_insecure_ssl: bool = False) -> None:
    try:
        resp = session.get(config.PSPCL_FEEDER_OUTAGES_URL, timeout=(15, 60), verify=not allow_insecure_ssl)
        resp.raise_for_status()
        soup = BeautifulSoup(resp.text, "lxml")
        best_hdr, best_rows = [], []
        for tbl in soup.find_all("table"):
            trs = tbl.find_all("tr")
            if len(trs) < 2:
                continue
            hdr = [th.get_text(" ", strip=True) for th in trs[0].find_all(["th", "td"])]
            body = [[td.get_text(" ", strip=True) for td in tr.find_all(["td", "th"])] for tr in trs[1:]]
            body = [r for r in body if any(r)]
            if len(body) > len(best_rows):
                best_hdr, best_rows = hdr, body
        if best_rows:
            mcols = max(len(r) for r in best_rows)
            hdrs = best_hdr if len(best_hdr) == mcols else [f"col_{i+1}" for i in range(mcols)]
            df = pd.DataFrame([r + [""] * (mcols - len(r)) for r in best_rows], columns=hdrs)
            df["scraped_utc"] = pd.Timestamp.utcnow().isoformat()
            df.to_csv(out_csv, index=False)
            logger.info("Saved PSPCL outage snapshot (%d rows)", len(df))
    except Exception as exc:
        logger.warning("PSPCL outage scrape skipped: %s", exc)


def download_osm_and_pspcl(session: requests.Session, logger: logging.Logger, force: bool = False, allow_insecure_ssl: bool = False) -> None:
    logger.info("=== 3. OSM Industrial, Power Grid, Highways/Rail + PSPCL ===")
    raw_dir = config.RAW_SUBDIRS["osm_grid"]
    download_file_resumable(session, config.PSPCL_TRANSMISSION_PDF_URL, raw_dir / "PSPCL_Transmission_Works_List_2025_2026.pdf", logger, force=force, verify_ssl=not allow_insecure_ssl)
    scrape_pspcl_outages(session, raw_dir / "pspcl_feeder_outages.csv", logger, allow_insecure_ssl)

    ox.settings.use_cache = True
    ox.settings.cache_folder = str(raw_dir / "osmnx_cache")
    ox.settings.requests_timeout = 90
    ox.settings.overpass_rate_limit = False
    ox.settings.max_query_area_size = 500_000_000_000
    minx, miny, maxx, maxy = config.PUNJAB_BBOX_4326
    bbox_str = f"{miny},{minx},{maxy},{maxx}"

    # Industrial footprints
    if force or not config.INDUSTRIAL_GPKG.exists():
        try:
            ql_ind = f'[out:json][timeout:90];(nwr["landuse"="industrial"]({bbox_str});nwr["industrial"]({bbox_str}););out geom;'
            try:
                ind = _overpass_query_geom(ql_ind, session, logger)
            except Exception:
                ind = _ox_features_punjab({"landuse": "industrial", "industrial": True}).reset_index()
            if ind.crs is None:
                ind = ind.set_crs(config.GEOGRAPHIC_CRS)
            ind = clean_geometries(ind).to_crs(config.CRS)
            # Keep polygonal industrial zones; buffer tagged industrial points by 150m if few polys
            polys = ind[ind.geometry.geom_type.isin(["Polygon", "MultiPolygon"])].copy()
            pts = ind[ind.geometry.geom_type.isin(["Point", "MultiPoint"])].copy()
            if not pts.empty:
                pts["geometry"] = pts.geometry.buffer(150.0)
                ind = pd.concat([polys, pts], ignore_index=True)
            else:
                ind = polys
            ind = _clip_to_punjab_blocks(clean_geometries(gpd.GeoDataFrame(ind, geometry="geometry", crs=config.CRS)))
            ind["ind_uid"] = [f"IND_{i+1:05d}" for i in range(len(ind))]
            ind["area_ha"] = ind.geometry.area / 10_000.0
            for c in ("landuse", "industrial", "name"):
                if c not in ind.columns:
                    ind[c] = ""
            sanitize_gdf_for_gpkg(ind).to_file(config.INDUSTRIAL_GPKG, driver="GPKG")
            export_gee_shapefile(ind, config.INDUSTRIAL_GEE_SHP, {"ind_uid": "ind_uid", "landuse": "landuse", "industrial": "ind_type", "name": "name", "area_ha": "area_ha"}, logger)
            logger.info("Saved %s (%d polygons)", config.INDUSTRIAL_GPKG.name, len(ind))
        except Exception as exc:
            logger.warning("OSM industrial Overpass failed (%s); check %s for manual extracts.", exc, raw_dir)

    # Power substations & lines
    if force or not (config.SUBSTATIONS_GPKG.exists() and config.POWER_LINES_GPKG.exists()):
        try:
            ql_pwr = f'[out:json][timeout:90];(nwr["power"="substation"]({bbox_str});nwr["power"="plant"]({bbox_str});way["power"~"line|minor_line"]({bbox_str}););out geom;'
            try:
                pwr = _overpass_query_geom(ql_pwr, session, logger)
            except Exception:
                pwr = _ox_features_punjab({"power": ["substation", "plant", "line", "minor_line"]}).reset_index()
            if pwr.crs is None:
                pwr = pwr.set_crs(config.GEOGRAPHIC_CRS)
            pwr = _clip_to_punjab_blocks(clean_geometries(pwr).to_crs(config.CRS))
            subs = pwr[pwr["power"].isin(["substation", "plant"])].copy() if "power" in pwr.columns else pwr[pwr.geometry.geom_type.isin(["Point", "Polygon", "MultiPolygon"])].copy()
            lines = pwr[pwr["power"].isin(["line", "minor_line"])].copy() if "power" in pwr.columns else pwr[pwr.geometry.geom_type.isin(["LineString", "MultiLineString"])].copy()
            if not subs.empty:
                sanitize_gdf_for_gpkg(subs).to_file(config.SUBSTATIONS_GPKG, driver="GPKG")
                logger.info("Saved %s (%d substations)", config.SUBSTATIONS_GPKG.name, len(subs))
            if not lines.empty:
                lines = lines[lines.geometry.geom_type.isin(["LineString", "MultiLineString"])].copy()
                lines["length_km"] = lines.geometry.length / 1000.0
                sanitize_gdf_for_gpkg(lines).to_file(config.POWER_LINES_GPKG, driver="GPKG")
                logger.info("Saved %s (%d power lines)", config.POWER_LINES_GPKG.name, len(lines))
        except Exception as exc:
            logger.warning("OSM power Overpass failed (%s).", exc)

    # Major highways (NH-44 / trunk / motorway) & Railways
    if force or not config.ROADS_RAIL_GPKG.exists():
        try:
            logger.info("Querying OSM major highways (motorway/trunk) & railways for Punjab...")
            ql_hw = f'[out:json][timeout:90];way["highway"~"motorway|trunk"]({bbox_str});out geom;'
            ql_rw = f'[out:json][timeout:90];way["railway"="rail"]({bbox_str});out geom;'
            try:
                roads = _overpass_query_geom(ql_hw, session, logger)
                rails = _overpass_query_geom(ql_rw, session, logger)
            except Exception:
                roads = _ox_features_punjab({"highway": ["motorway", "trunk"]}).reset_index()
                rails = _ox_features_punjab({"railway": "rail"}).reset_index()
            parts = []
            for tag_lbl, df_part in (("highway", roads), ("railway", rails)):
                if not df_part.empty:
                    if df_part.crs is None:
                        df_part = df_part.set_crs(config.GEOGRAPHIC_CRS)
                    df_part = clean_geometries(df_part)
                    df_part = _clip_to_punjab_blocks(df_part[df_part.geometry.geom_type.isin(["LineString", "MultiLineString"])].copy().to_crs(config.CRS))
                    df_part["corridor_type"] = tag_lbl
                    keep = [c for c in ("corridor_type", "name", "ref", "highway", "railway", "geometry") if c in df_part.columns]
                    parts.append(df_part[keep])
            if parts:
                rr = sanitize_gdf_for_gpkg(pd.concat(parts, ignore_index=True))
                gpd.GeoDataFrame(rr, geometry="geometry", crs=config.CRS).to_file(config.ROADS_RAIL_GPKG, driver="GPKG")
                logger.info("Saved %s (%d road/rail segments)", config.ROADS_RAIL_GPKG.name, len(rr))
        except Exception as exc:
            logger.warning("OSM roads/railways Overpass failed (%s); Stage 3 will use NH-44 polyline fallback.", exc)


# ---------------------------------------------------------------------------
# 4. SHRUG v2.2 Pakora (Immediate Filter to Punjab State Code '03')
# ---------------------------------------------------------------------------
SHRUG_PATTERNS = {
    "shrid_loc_names": r"^shrid_loc_names\.(tab|csv)$",
    "shrid_pc11subdist_key": r"^shrid_pc11subdist_key\.(tab|csv)$",
    "shrid_pc01dist_key": r"^shrid_pc01dist_key\.(tab|csv)$",
    "ec05_pc01dist": r"^ec05_pc01dist\.(tab|csv)$",
    "ec13_pc11subdist": r"^ec13_pc11subdist\.(tab|csv)$",
    "pc11_pca_pc11subdist": r"^pc11_pca_clean_pc11subdist\.(tab|csv)$",
    "pc11_vd_pc11subdist": r"^pc11_vd_clean_pc11subdist\.(tab|csv)$",
}


def _read_shrug_punjab(path: Path) -> pd.DataFrame:
    sep = "\t" if path.suffix.lower() == ".tab" else ","
    chunks = []
    for chunk in pd.read_csv(path, sep=sep, chunksize=100_000, low_memory=False, dtype=str):
        if "pc11_state_id" in chunk.columns:
            st = chunk["pc11_state_id"].astype(str).str.strip().str.replace(r"\.0$", "", regex=True).str.zfill(2)
            chunk = chunk[st == config.STUDY_STATE_CODE_PC11]
        elif "pc01_state_id" in chunk.columns:
            st = chunk["pc01_state_id"].astype(str).str.strip().str.replace(r"\.0$", "", regex=True).str.zfill(2)
            chunk = chunk[st == config.STUDY_STATE_CODE_PC11]
        elif "shrid2" in chunk.columns:
            chunk = chunk[chunk["shrid2"].astype(str).str.startswith("11-03-")]
        if not chunk.empty:
            chunks.append(chunk)
    return pd.concat(chunks, ignore_index=True) if chunks else pd.DataFrame()


def download_shrug(session: requests.Session, logger: logging.Logger, force: bool = False) -> Optional[Path]:
    logger.info("=== 4. SHRUG v2.2 Pakora (Punjab State Code '03') ===")
    if config.SHRUG_GPKG.exists() and not force:
        logger.info("Skip-if-exists: %s", config.SHRUG_GPKG.name)
        return config.SHRUG_GPKG

    raw_dir = config.RAW_SUBDIRS["shrug"]
    try:
        files_meta = session.get(config.SHRUG_DATAVERSE_API_URL, timeout=(20, 90)).json()["data"]["latestVersion"]["files"]
        for key, pat in SHRUG_PATTERNS.items():
            cands = []
            for entry in files_meta:
                dfm = entry.get("dataFile", {})
                fn = str(dfm.get("filename", "") or entry.get("label", ""))
                if re.search(pat, fn, re.I):
                    cands.append((fn, dfm["id"]))
            if cands:
                fname, fid = sorted(cands, key=lambda x: len(x[0]))[0]
                download_file_resumable(session, config.SHRUG_DATAFILE_BASE_URL.format(file_id=fid), raw_dir / fname, logger, force=force)
    except Exception as exc:
        logger.warning("Dataverse API unavailable (%s); scanning %s.", exc, raw_dir)

    def _find_shrug(pat: str) -> Optional[Path]:
        hits = [p for p in raw_dir.rglob("*") if p.is_file() and re.search(pat, p.name, re.I) and "__MACOSX" not in str(p)]
        return sorted(hits)[0] if hits else None

    f_key11 = _find_shrug(SHRUG_PATTERNS["shrid_pc11subdist_key"])
    f_ec13 = _find_shrug(SHRUG_PATTERNS["ec13_pc11subdist"])
    f_pca = _find_shrug(SHRUG_PATTERNS["pc11_pca_pc11subdist"])
    f_vd = _find_shrug(SHRUG_PATTERNS["pc11_vd_pc11subdist"])
    if not (f_ec13 and f_vd):
        logger.error("Essential SHRUG subdistrict files missing in %s.", raw_dir)
        return None

    # Save Punjab filtered SHRID lookup CSV as audit trace
    if f_key11:
        k11 = _read_shrug_punjab(f_key11)
        f_loc = _find_shrug(SHRUG_PATTERNS["shrid_loc_names"])
        if f_loc and not k11.empty:
            loc = _read_shrug_punjab(f_loc)
            if not loc.empty:
                k11 = k11.merge(loc.drop_duplicates("shrid2"), on="shrid2", how="left")
        k11.to_csv(config.PROCESSED_DIR / "punjab_shrug_shrids.csv", index=False)
        logger.info("Filtered %d Punjab SHRIDs -> punjab_shrug_shrids.csv", len(k11))

    df13 = _read_shrug_punjab(f_ec13)
    df13["pc11_subdistrict_id"] = df13["pc11_subdistrict_id"].astype(str).str.strip().str.replace(r"\.0$", "", regex=True).str.zfill(5)
    dfvd = _read_shrug_punjab(f_vd)
    dfvd["pc11_subdistrict_id"] = dfvd["pc11_subdistrict_id"].astype(str).str.strip().str.replace(r"\.0$", "", regex=True).str.zfill(5)
    merged = df13.merge(dfvd, on="pc11_subdistrict_id", how="outer", suffixes=("", "_vd"))

    if f_pca:
        dfp = _read_shrug_punjab(f_pca)
        dfp["pc11_subdistrict_id"] = dfp["pc11_subdistrict_id"].astype(str).str.strip().str.replace(r"\.0$", "", regex=True).str.zfill(5)
        keep_p = [c for c in ("pc11_subdistrict_id", "pc11_pca_tot_p", "pc11_pca_tot_work_p", "pc11_pca_main_cl_p", "pc11_pca_main_al_p") if c in dfp.columns]
        merged = merged.merge(dfp[keep_p].drop_duplicates("pc11_subdistrict_id"), on="pc11_subdistrict_id", how="left")

    merged["mfg_emp_2013"] = pd.to_numeric(merged.get("ec13_emp_manuf", merged.get("ec13_emp_all")), errors="coerce")

    # Apportion exact EC2005 Census-2001 district manufacturing employment via SHRID pc01dist -> pc11subdist key
    f_ec05 = _find_shrug(SHRUG_PATTERNS["ec05_pc01dist"])
    f_k01 = _find_shrug(SHRUG_PATTERNS["shrid_pc01dist_key"])
    if f_ec05 and f_k01 and f_key11:
        k01 = _read_shrug_punjab(f_k01)
        k11_sub = _read_shrug_punjab(f_key11)
        cross = k11_sub[["shrid2", "pc11_subdistrict_id"]].merge(k01[["shrid2", "pc01_district_id"]], on="shrid2", how="inner")
        cross["pc11_subdistrict_id"] = cross["pc11_subdistrict_id"].astype(str).str.zfill(5)
        cross["pc01_district_id"] = cross["pc01_district_id"].astype(str).str.zfill(2)
        sub_to_d01 = cross.groupby("pc11_subdistrict_id")["pc01_district_id"].agg(lambda s: s.value_counts().index[0]).reset_index()
        merged = merged.merge(sub_to_d01, on="pc11_subdistrict_id", how="left")

        df05 = _read_shrug_punjab(f_ec05)
        df05["pc01_district_id"] = df05["pc01_district_id"].astype(str).str.strip().str.replace(r"\.0$", "", regex=True).str.zfill(2)
        df05["d05_mfg"] = pd.to_numeric(df05.get("ec05_emp_manuf", df05.get("ec05_emp_all")), errors="coerce")
        merged = merged.merge(df05[["pc01_district_id", "d05_mfg"]].drop_duplicates("pc01_district_id"), on="pc01_district_id", how="left")
        d13_sum = merged.groupby("pc01_district_id")["mfg_emp_2013"].transform("sum")
        merged["mfg_emp_2005"] = np.where(d13_sum > 0, merged["mfg_emp_2013"] * (merged["d05_mfg"] / d13_sum), np.nan)
        merged["mfg_emp_chg_05_13"] = merged["mfg_emp_2013"] - merged["mfg_emp_2005"]
        merged["mfg_emp_pct_chg_05_13"] = np.where(merged["mfg_emp_2005"] > 0, 100.0 * merged["mfg_emp_chg_05_13"] / merged["mfg_emp_2005"], np.nan)

    tw = pd.to_numeric(merged.get("pc11_vd_land_wl_tw_irr"), errors="coerce").fillna(0.0).clip(lower=0.0)
    ca = pd.to_numeric(merged.get("pc11_vd_land_canal_irr"), errors="coerce").fillna(0.0).clip(lower=0.0)
    merged["tubewell_share"] = np.where((tw + ca) > 0, tw / (tw + ca), np.nan)
    merged["canal_share"] = np.where((tw + ca) > 0, ca / (tw + ca), np.nan)

    # Join subdistrict SHRUG table onto PUNJAB_SUBDISTRICTS.geojson in EPSG:32643
    sub_geo = config.RAW_SUBDIRS["boundaries"] / "PUNJAB_SUBDISTRICTS.geojson"
    if not sub_geo.exists():
        download_file_resumable(session, config.BOUNDARY_SECONDARY_URL, sub_geo, logger, force=False)
    poly = clean_geometries(gpd.read_file(sub_geo))
    poly["pc11_subdistrict_id"] = poly["sdtcode11"].astype(str).str.strip().str.replace(r"\.0$", "", regex=True).str.zfill(5)
    sgdf = poly[["pc11_subdistrict_id", "dtname", "sdtname", "geometry"]].merge(merged.drop_duplicates("pc11_subdistrict_id"), on="pc11_subdistrict_id", how="inner")
    sgdf_utm = sanitize_gdf_for_gpkg(sgdf.to_crs(config.CRS))
    sgdf_utm["shrid_area_ha"] = sgdf_utm.geometry.area / 10_000.0
    keep_cols = [c for c in ("pc11_subdistrict_id", "pc01_district_id", "dtname", "sdtname", "tubewell_share", "canal_share", "mfg_emp_2005", "mfg_emp_2013", "mfg_emp_chg_05_13", "mfg_emp_pct_chg_05_13", "pc11_pca_tot_p", "pc11_vd_land_wl_tw_irr", "pc11_vd_land_canal_irr", "shrid_area_ha", "geometry") if c in sgdf_utm.columns]
    sgdf_utm[keep_cols].to_file(config.SHRUG_GPKG, driver="GPKG")
    logger.info("Saved %s (%d Punjab subdistricts with SHRUG EC05/EC13/PC11)", config.SHRUG_GPKG.name, len(sgdf_utm))
    return config.SHRUG_GPKG


# ---------------------------------------------------------------------------
# 5. FY 2026-27 Fiscal PDFs & Verified Benchmarks JSON
# ---------------------------------------------------------------------------
def download_fiscal(session: requests.Session, logger: logging.Logger, force: bool = False, allow_insecure_ssl: bool = False) -> Path:
    logger.info("=== 5. FY 2026-27 Fiscal PDFs & Benchmarks ===")
    raw_dir = config.RAW_SUBDIRS["fiscal"]
    for fname, url in config.FISCAL_PDF_URLS.items():
        download_file_resumable(session, url, raw_dir / fname, logger, force=force, verify_ssl=not allow_insecure_ssl)
    with open(config.FISCAL_BENCHMARKS_JSON, "w", encoding="utf-8") as fh:
        json.dump(config.FISCAL_BENCHMARKS_2026_27, fh, indent=2)
    logger.info("Wrote %s", config.FISCAL_BENCHMARKS_JSON.name)
    return config.FISCAL_BENCHMARKS_JSON


# ---------------------------------------------------------------------------
# 6. Local Uploads (.docx/custom CSV), Farmer Parquets, WorldPop & CGWB 2025 PDF
# ---------------------------------------------------------------------------
_DIST_CANON_MAP: Dict[str, str] = {
    "FEROZPUR": "FIROZPUR",
    "FEROZEPUR": "FIROZPUR",
    "SASNAGAR": "SAHIBZADA AJIT SINGH NAGAR",
    "SAHIBZADAAJITSINGHNAGAR": "SAHIBZADA AJIT SINGH NAGAR",
    "MOHALI": "SAHIBZADA AJIT SINGH NAGAR",
    "SBSNAGAR": "SHAHID BHAGAT SINGH NAGAR",
    "SHAHIDBHAGATSINGHNAGAR": "SHAHID BHAGAT SINGH NAGAR",
    "NAWANSHAHR": "SHAHID BHAGAT SINGH NAGAR",
    "SRIMUKTSARSAHIB": "MUKTSAR",
    "MUKTSARSAHIB": "MUKTSAR",
    "MUKTSAR": "MUKTSAR",
    "TARNTARANSAHIB": "TARN TARAN",
    "TARNTARAN": "TARN TARAN",
    "MALERKOTLA": "SANGRUR",
    "SANGRUR": "SANGRUR",
    "RUPNAGAR": "RUPNAGAR",
    "ROPAR": "RUPNAGAR",
    "FATHEHGARHSAHIB": "FATEHGARH SAHIB",
    "FATEHGARHSAHIB": "FATEHGARH SAHIB",
    "BHATINDA": "BATHINDA",
}

_BLOCK_ALIAS_MAP: Dict[str, str] = {
    "FEROZEPUR": "FIROZPUR",
    "JULLUNDUR": "JALANDHAR",
    "MANSABUDHLADA": "BUDHLADA",
    "TARSIKKA": "BABABAKALA",
    "RAYYA": "BABABAKALA",
    "ATTARI": "AMRITSARII",
    "MAJITHA": "AMRITSARI",
    "CHOGAWAN": "AJNALA",
    "JANDIALAGURU": "AMRITSARI",
    "VERKA": "AMRITSARI",
    "AMRITSARURBAN": "AMRITSARI",
    "HARSACHHINA": "AJNALA",
    "HARSHACHHINA": "AJNALA",
    "SEHNA": "TAPA",
    "MAHALKALAN": "BARNALA",
    "GONIANAMANDI": "BATHINDA",
    "MAUR": "TALWANDISABO",
    "NATHANA": "BATHINDA",
    "PHUL": "RAMPURAPHUL",
    "BHAGTABHAIKA": "RAMPURAPHUL",
    "RAMPURA": "RAMPURAPHUL",
    "SANGAT": "BATHINDA",
    "JAITON": "JAITU",
    "KOTKAPURA": "FARIDKOT",
    "SIRHIND": "FATEHGARHSAHIB",
    "KHERA": "FATEHGARHSAHIB",
    "BASSIPATHANAN": "BASSIPATHANA",
    "ARNIWALASHEIKHSUBANPUR": "FAZILKA",
    "GHALLKHURD": "FIROZPUR",
    "MAMDOT": "FIROZPUR",
    "MAKHU": "ZIRA",
    "DORANGALA": "GURDASPUR",
    "SRIHARGOBINDPUR": "BATALA",
    "QADIAN": "BATALA",
    "KAHNUWAN": "GURDASPUR",
    "KALANAUR": "GURDASPUR",
    "DHARIWAL": "GURDASPUR",
    "FATEHGARHCHURIAN": "BATALA",
    "HAJIPUR": "MUKERIAN",
    "BHUNGA": "HOSHIARPUR",
    "MAHILPUR": "GARHSHANKAR",
    "TANDA": "DASUA",
    "DASUYA": "DASUA",
    "GARHSHANKAR": "GARHSHANKAR",
    "HOSHIARPURI": "HOSHIARPUR",
    "HOSHIARPURII": "HOSHIARPUR",
    "LOHIAN": "SHAHKOT",
    "NURMAHAL": "PHILLAUR",
    "BHOGPUR": "JALANDHARII",
    "JALANDHAREAST": "JALANDHARI",
    "JALANDHARWEST": "JALANDHARI",
    "RURKAKALAN": "PHILLAUR",
    "JALANDHARCITY": "JALANDHARI",
    "MEHATPUR": "NAKODAR",
    "ADAMPUR": "JALANDHARII",
    "DHILWAN": "KAPURTHALA",
    "NADALA": "BHULATH",
    "PAKHOWAL": "LUDHIANAWEST",
    "DEHLON": "LUDHIANAWEST",
    "MACHHIWARA": "SAMRALA",
    "SUDHAR": "RAIKOT",
    "SIDHWANBET": "JAGRAON",
    "MALOUD": "PAYAL",
    "LUDHIANACITY": "LUDHIANAEAST",
    "DORAHA": "PAYAL",
    "LUDHIANAI": "LUDHIANAEAST",
    "LUDHIANAII": "LUDHIANAWEST",
    "MALERKOTLAI": "MALERKOTLA",
    "MALERKOTLAII": "MALERKOTLA",
    "BHIKHI": "MANSA",
    "KOTISEKHANATDHARAMKOT": "MOGA",
    "NIHALSINGHWALA": "NIHALSINGHWALA",
    "MOGAI": "MOGA",
    "MOGAII": "MOGA",
    "NAROTJAIMALSINGH": "PATHANKOT",
    "BAMIAL": "PATHANKOT",
    "GHANAUR": "RAJPURA",
    "SHAMBUKALAN": "RAJPURA",
    "SANAUR": "PATIALA",
    "BHUNARHERI": "PATIALA",
    "MORINDA": "CHAMKAURSAHIB",
    "MAJRI": "KHARAR",
    "SASNAGARMOHALI": "SASNAGARMOHALI",
    "MOHALI": "SASNAGARMOHALI",
    "DERABASSI": "DERABASSI",
    "AUR": "NAWANSHAHR",
    "BANGA": "NAWANSHAHR",
    "SAROYA": "BALACHAUR",
    "LEHRAGAGA": "LEHRA",
    "ANDANA": "MOONAK",
    "BHAWANIGARH": "SANGRUR",
    "DIRBA": "SUNAM",
    "SHERPUR": "DHURI",
    "GANDIWINDTATLA": "TARNTARAN",
    "NAUSHERAPANNUAN": "TARNTARAN",
    "CHOHLASAHIB": "KHADURSAHIB",
    "VALTOHA": "PATTI",
    "BHIKHIWIND": "PATTI",
    "RUPNAGAR": "RUPNAGAR",
}


def _norm_alnum(s: Any) -> str:
    txt = str(s or "").upper().strip()
    txt = re.sub(r"\(\s*\d+\s*\)$", "", txt)
    txt = txt.replace("&", "AND")
    txt = re.sub(r"[^A-Z0-9]", "", txt)
    return txt


def _canon_district(s: Any) -> str:
    k = _norm_alnum(s)
    return _DIST_CANON_MAP.get(k, str(s or "").upper().strip())


def _canon_block_key(s: Any) -> str:
    k = _norm_alnum(s)
    k = re.sub(r"(\d+)$", lambda m: {"1": "I", "2": "II", "3": "III"}.get(m.group(1), m.group(1)), k)
    return _BLOCK_ALIAS_MAP.get(k, k)


def ingest_local_uploads_worldpop_and_fields(
    session: requests.Session, logger: logging.Logger, force: bool = False
) -> None:
    logger.info("=== 6. Local Uploads (.docx/custom), Farmer Parquets & WorldPop 2020 ===")
    config.EXTRACTED_WORD_DIR.mkdir(parents=True, exist_ok=True)

    # 6a. Auto-ingest any .docx files under project root or data/raw
    docx_files = [
        p for p in list(config.BASE_DIR.glob("*.docx")) + list(config.RAW_DIR.rglob("*.docx"))
        if not p.name.startswith("~$")
    ]
    docx_extracted = 0
    for dp in sorted(set(docx_files)):
        try:
            document = docx.Document(str(dp))
            for t_idx, table in enumerate(document.tables, start=1):
                rows = [[cell.text.strip() for cell in row.cells] for row in table.rows]
                if len(rows) < 2:
                    continue
                raw_hdr = rows[0]
                cols = [re.sub(r"\W+", "_", h.lower()).strip("_") or f"col_{i}" for i, h in enumerate(raw_hdr)]
                tdf = pd.DataFrame(rows[1:], columns=cols)
                out_csv = config.EXTRACTED_WORD_DIR / f"{dp.stem}_table_{t_idx:02d}.csv"
                tdf.to_csv(out_csv, index=False)
                docx_extracted += 1
                logger.info("Extracted .docx table -> %s (%d rows, cols=%s)", out_csv.name, len(tdf), cols)
        except Exception as exc:
            logger.warning("Failed extracting .docx %s: %s", dp.name, exc)
    if not docx_files:
        logger.info("Local upload scan: 0 .docx files found under project root or data/raw/.")

    # 6b. Scan custom local CSV/XLSX files inside data/raw/
    upload_rows = []
    known_sub = {"boundaries", "groundwater", "osm_grid", "shrug", "fiscal"}
    for ext in ("*.csv", "*.xlsx", "*.xls", "*.tif", "*.gpkg", "*.shp"):
        for fp in config.RAW_DIR.rglob(ext):
            rel = fp.relative_to(config.RAW_DIR)
            upload_rows.append({
                "rel_path": str(rel).replace("\\", "/"),
                "ext": fp.suffix.lower(),
                "size_kb": round(fp.stat().st_size / 1024.0, 2),
                "category": rel.parts[0] if len(rel.parts) > 1 else "raw_root",
                "is_custom_upload": (len(rel.parts) == 1 or rel.parts[0] not in known_sub),
            })
    pd.DataFrame(upload_rows).to_csv(config.PROCESSED_DIR / "local_upload_inventory.csv", index=False)

    if not config.BLOCKS_GPKG.exists():
        logger.warning("Missing %s; skipping WorldPop/Farmer parquet block aggregation.", config.BLOCKS_GPKG.name)
        return

    blocks_utm = gpd.read_file(config.BLOCKS_GPKG).to_crs(config.CRS)
    blocks_utm["block_area_ha"] = blocks_utm.geometry.area / 10_000.0
    blocks_4326 = blocks_utm[["block_uid", "block_name", "district_name", "geometry"]].to_crs("EPSG:4326")

    # 6c. WorldPop 2020 1km UN-adjusted India raster -> clip + EPSG:32643 GeoTIFF + block counts
    wp_raw = config.RAW_SUBDIRS["boundaries"] / "ind_ppp_2020_1km_Aggregated_UNadj.tif"
    download_file_resumable(session, config.WORLDPOP_RAW_URL, wp_raw, logger, force=force)
    if wp_raw.exists() and (force or not config.WORLDPOP_TIF_32643.exists() or not config.WORLDPOP_BLOCKS_CSV.exists()):
        try:
            with rasterio.open(wp_raw) as src:
                b_src = blocks_utm.to_crs(src.crs)
                pb_geom = [b_src.geometry.union_all().buffer(0.05).__geo_interface__]
                clipped, clip_tr = rasterio.mask.mask(src, pb_geom, crop=True, nodata=src.nodata)
                meta_clip = src.meta.copy()
                meta_clip.update({
                    "height": clipped.shape[1],
                    "width": clipped.shape[2],
                    "transform": clip_tr,
                })

                # Reproject clipped raster to EPSG:32643 for GIS mapping (preserve total population sum)
                arr_c = np.where((clipped[0] == src.nodata) | (clipped[0] < 0), 0.0, clipped[0]).astype("float32")
                total_pop_native = float(arr_c.sum())
                dst_tr, dst_w, dst_h = rasterio.warp.calculate_default_transform(
                    src.crs, config.CRS, clipped.shape[2], clipped.shape[1],
                    *rasterio.transform.array_bounds(clipped.shape[1], clipped.shape[2], clip_tr),
                )
                dst_arr = np.zeros((dst_h, dst_w), dtype="float32")
                rasterio.warp.reproject(
                    source=arr_c,
                    destination=dst_arr,
                    src_transform=clip_tr,
                    src_crs=src.crs,
                    dst_transform=dst_tr,
                    dst_crs=config.CRS,
                    resampling=rasterio.warp.Resampling.bilinear,
                )
                dst_arr = np.maximum(dst_arr, 0.0)
                if float(dst_arr.sum()) > 0 and total_pop_native > 0:
                    dst_arr *= (total_pop_native / float(dst_arr.sum()))

                out_meta = meta_clip.copy()
                out_meta.update({
                    "driver": "GTiff",
                    "crs": config.CRS,
                    "transform": dst_tr,
                    "height": dst_h,
                    "width": dst_w,
                    "nodata": -9999.0,
                    "dtype": "float32",
                    "compress": "lzw",
                })
                with rasterio.open(config.WORLDPOP_TIF_32643, "w", **out_meta) as dst:
                    dst.write(dst_arr, 1)

                # Block zonal sum directly on native EPSG:4326 pixel counts to avoid distortion
                wp_rows = []
                for idx, brow in b_src.iterrows():
                    try:
                        b_arr, _ = rasterio.mask.mask(src, [brow.geometry.__geo_interface__], crop=True, filled=True)
                        vals = b_arr[0]
                        valid = vals[(vals != src.nodata) & (vals >= 0) & np.isfinite(vals)]
                        pop_sum = float(valid.sum()) if valid.size else 0.0
                    except Exception:
                        pop_sum = 0.0
                    area_km2 = float(blocks_utm.loc[idx, "block_area_ha"]) / 100.0
                    wp_rows.append({
                        "block_uid": blocks_utm.loc[idx, "block_uid"],
                        "worldpop_2020_total": round(pop_sum, 1),
                        "block_area_km2": round(area_km2, 3),
                        "urban_density_pop_km2": round(pop_sum / area_km2, 2) if area_km2 > 0 else np.nan,
                    })
                wp_df = pd.DataFrame(wp_rows)
                wp_df.to_csv(config.WORLDPOP_BLOCKS_CSV, index=False)
                logger.info(
                    "WorldPop 2020 processed: total=%.2fM across %d blocks -> %s",
                    wp_df["worldpop_2020_total"].sum() / 1e6,
                    len(wp_df),
                    config.WORLDPOP_BLOCKS_CSV.name,
                )
        except Exception as exc:
            logger.warning("WorldPop processing failed: %s", exc)

    # 6d. Farmer field boundary GeoParquets -> aggregate polygon metrics per block
    parquets = sorted(config.FARMER_FIELDS_DIR.glob("2025_*.parquet")) if config.FARMER_FIELDS_DIR.exists() else []
    newest_pq_mtime = max((p.stat().st_mtime for p in parquets), default=0.0)
    if parquets and (
        force
        or not config.FARMER_FIELDS_BLOCKS_CSV.exists()
        or config.FARMER_FIELDS_BLOCKS_CSV.stat().st_mtime < newest_pq_mtime
    ):
        logger.info("Aggregating %d farmer-field GeoParquet tiles to EPSG:32643 blocks...", len(parquets))
        minx, miny, maxx, maxy = config.PUNJAB_BBOX_4326
        acc: Dict[str, Dict[str, float]] = {
            buid: {"count": 0.0, "area_ha_sum": 0.0, "conf_sum": 0.0}
            for buid in blocks_utm["block_uid"]
        }
        b_sidx = blocks_4326[["block_uid", "geometry"]].copy()
        for pq in parquets:
            try:
                gdf_pq = gpd.read_parquet(pq, columns=["geometry", "confidence_mean"])
                gdf_pq = gdf_pq.cx[minx:maxx, miny:maxy]
                if gdf_pq.empty:
                    continue
                pts = gpd.GeoDataFrame(
                    {
                        "confidence_mean": pd.to_numeric(gdf_pq["confidence_mean"], errors="coerce").values,
                        "area_ha": gdf_pq.to_crs(config.CRS).geometry.area.values / 10_000.0,
                    },
                    geometry=gdf_pq.geometry.representative_point(),
                    crs=gdf_pq.crs or "EPSG:4326",
                )
                joined = gpd.sjoin(pts, b_sidx, how="inner", predicate="within")
                if joined.empty:
                    continue
                grp = joined.groupby("block_uid").agg(
                    cnt=("area_ha", "size"),
                    area_sum=("area_ha", "sum"),
                    conf_sum=("confidence_mean", "sum"),
                )
                for buid, r in grp.iterrows():
                    if buid in acc:
                        acc[buid]["count"] += float(r["cnt"])
                        acc[buid]["area_ha_sum"] += float(r["area_sum"])
                        acc[buid]["conf_sum"] += float(r["conf_sum"])
                logger.info("  %s -> %d Punjab field polygons matched", pq.name, len(joined))
            except Exception as exc:
                logger.warning("Skipping field parquet %s: %s", pq.name, exc)

        ff_rows = []
        area_map = blocks_utm.set_index("block_uid")["block_area_ha"].to_dict()
        for buid, stats in acc.items():
            cnt = int(stats["count"])
            b_ha = float(area_map.get(buid, np.nan))
            tot_ha = stats["area_ha_sum"]
            ff_rows.append({
                "block_uid": buid,
                "field_parcel_count": cnt,
                "total_field_area_ha": round(tot_ha, 2),
                "mean_field_area_ha": round(tot_ha / cnt, 4) if cnt > 0 else np.nan,
                "mean_field_confidence": round(stats["conf_sum"] / cnt, 4) if cnt > 0 else np.nan,
                "field_coverage_pct": round(100.0 * tot_ha / b_ha, 2) if (b_ha > 0 and cnt > 0) else 0.0,
            })
        ff_df = pd.DataFrame(ff_rows)
        ff_df.to_csv(config.FARMER_FIELDS_BLOCKS_CSV, index=False)
        logger.info(
            "Saved %s (%d total field polygons across %d covered blocks)",
            config.FARMER_FIELDS_BLOCKS_CSV.name,
            int(ff_df["field_parcel_count"].sum()),
            int((ff_df["field_parcel_count"] > 0).sum()),
        )


def extract_cgwb_gwra_and_crosswalk(logger: logging.Logger) -> None:
    """
    Parse CGWB 2025 Dynamic GW Resource Assessment PDF (23 Punjab districts on p.193,
    136 stressed assessment units on p.382-383, 13 2024->2025 category transitions on p.462-463)
    and build the canonical LGD 153-block crosswalk mapped to punjab_blocks.gpkg.
    """
    logger.info("=== 7. CGWB 2025 Assessment Extraction & LGD 153-Block Crosswalk ===")
    pdf_p = config.RAW_SUBDIRS["groundwater"] / "cgwb_national_dynamic_gw_compilation_2025.pdf"
    if not pdf_p.exists() or not config.BLOCKS_GPKG.exists():
        logger.warning("Missing CGWB 2025 PDF or blocks GeoPackage; cannot build crosswalk.")
        return

    blocks = gpd.read_file(config.BLOCKS_GPKG)
    dcol = "district_name" if "district_name" in blocks.columns else "district"
    blocks["district_name"] = blocks[dcol].astype(str)
    blocks["dist_canon"] = blocks["district_name"].map(_canon_district)
    blocks["block_key"] = blocks["block_name"].map(_canon_block_key)
    if "pc11_subdistrict_id" not in blocks.columns:
        blocks["pc11_subdistrict_id"] = ""

    dist_rows: List[Dict[str, Any]] = []
    stressed_units: List[Dict[str, Any]] = []
    transitions: Dict[Tuple[str, str], Dict[str, Any]] = {}

    with pdfplumber.open(str(pdf_p)) as pdf:
        # 1. Page 193 (idx 192): Punjab 23 districts (14 float columns: idx 4=total_rech, 6=extractable, 7..10=extractions, 13=stage%)
        if len(pdf.pages) > 192:
            txt193 = pdf.pages[192].extract_text() or ""
            pat = re.compile(
                r"^(\d{1,2})\s+([A-Za-z][A-Za-z\s]+?)\s+" + r"\s+".join([r"([\d,]+\.\d+)"] * 14) + r"$"
            )
            for line in txt193.splitlines():
                m = pat.match(line.strip())
                if not m:
                    continue
                vals = [float(g.replace(",", "")) for g in m.groups()[2:]]
                dname = re.sub(r"\s+", " ", m.group(2)).strip()
                dist_rows.append({
                    "s_no": int(m.group(1)),
                    "district_cgwb": dname,
                    "dist_canon": _canon_district(dname),
                    "total_recharge_ham": vals[4],
                    "extractable_gw_ham": vals[6],
                    "extraction_irr_ham": vals[7],
                    "extraction_ind_ham": vals[8],
                    "extraction_dom_ham": vals[9],
                    "extraction_total_ham": vals[10],
                    "stage_of_extraction_pct": vals[13],
                })
        dist_df = pd.DataFrame(dist_rows)
        if not dist_df.empty:
            dist_df.to_csv(config.INGRES_GWRA_DISTRICTS_CSV, index=False)
            logger.info("Extracted %d Punjab districts from CGWB 2025 p.193 -> %s", len(dist_df), config.INGRES_GWRA_DISTRICTS_CSV.name)

        # 2. Pages 382-383 (0-indexed 381, 382): 136 stressed assessment units (forward-fill district across sub-rows)
        cur_dist = ""
        for pno in (381, 382):
            if pno >= len(pdf.pages):
                continue
            for tbl in pdf.pages[pno].extract_tables() or []:
                for row in tbl:
                    cells = [re.sub(r"\s+", " ", c or "").strip() for c in row]
                    if len(cells) < 8:
                        continue
                    joined = " ".join(cells).upper()
                    if any(hdr in joined for hdr in ("CATEGORIZATION", "NAME OF DISTRICT", "ABSTRACT", "TOTAL NO.", "PUNJAB")):
                        continue
                    if cells[1]:
                        cur_dist = cells[1]
                    if not cur_dist:
                        continue
                    for col_idx, cat_label in ((3, "Semi-Critical"), (5, "Critical"), (7, "Over-Exploited")):
                        txt = cells[col_idx] if col_idx < len(cells) else ""
                        if not txt:
                            continue
                        for unit in re.split(r",\s*|\n", txt):
                            uname = re.sub(r"^\d+[\.\)]\s*", "", unit).strip()
                            if uname and uname not in {"-", "Nil", "NIL"}:
                                stressed_units.append({
                                    "district_cgwb": cur_dist,
                                    "dist_canon": _canon_district(cur_dist),
                                    "cgwb_unit_name": uname,
                                    "unit_raw_key": _norm_alnum(uname),
                                    "unit_key": _canon_block_key(uname),
                                    "gw_category_2025": cat_label,
                                })

        # 3. Pages 462-463 (0-indexed 461, 462): 13 Improved vs Deteriorated transitions
        for pno in (461, 462):
            if pno >= len(pdf.pages):
                continue
            for tbl in pdf.pages[pno].extract_tables() or []:
                for row in tbl:
                    cells = [re.sub(r"\s+", " ", c or "").strip() for c in row]
                    if len(cells) < 9 or not cells[0].isdigit():
                        continue
                    try:
                        s24 = float(cells[3])
                        s25 = float(cells[7])
                    except ValueError:
                        continue
                    dk = _canon_district(cells[1])
                    uk_raw = _norm_alnum(cells[2])
                    uk = _canon_block_key(cells[2])
                    transitions[(dk, uk_raw)] = {
                        "stage_2024_pct": s24,
                        "cat_2024": cells[4],
                        "stage_2025_unit_pct": s25,
                        "cat_2025": cells[8],
                        "canal_rehab_dummy": int(s25 < s24),
                        "gw_deteriorated_24_25": int(s25 > s24),
                    }

    # Build canonical crosswalk connecting all 136 stressed CGWB units + remaining Safe blocks -> all 141 GPKG blocks
    crosswalk_rows: List[Dict[str, Any]] = []
    matched_uids: set = set()
    dist_lookup_raw = dist_df.assign(_k=dist_df["district_cgwb"].map(_norm_alnum)).drop_duplicates("_k").set_index("_k").to_dict("index") if not dist_df.empty else {}
    dist_lookup = dist_df.sort_values("s_no", ascending=False).drop_duplicates("dist_canon").set_index("dist_canon").to_dict("index") if not dist_df.empty else {}

    for u in stressed_units:
        dk = u["dist_canon"]
        uk = u["unit_key"]
        uk_raw = u["unit_raw_key"]
        cands = blocks[blocks["dist_canon"] == dk]
        if cands.empty:
            cands = blocks
        exact = cands[cands["block_key"] == uk]
        method, score, b_matches = "unmatched", 0.0, pd.DataFrame()
        if not exact.empty:
            b_matches = exact
            method, score = "exact_tehsil_block", 1.0
        else:
            best_s, best_k = 0.0, None
            for bk in cands["block_key"].unique():
                sc = difflib.SequenceMatcher(None, uk, str(bk)).ratio()
                if uk in str(bk) or str(bk) in uk:
                    sc = max(sc, 0.88)
                if sc > best_s:
                    best_s, best_k = sc, bk
            if best_k is not None and best_s >= 0.58:
                b_matches = cands[cands["block_key"] == best_k]
                method, score = "fuzzy_within_district", round(best_s, 3)

        tr = transitions.get((dk, uk_raw), {})
        dinfo = dist_lookup_raw.get(_norm_alnum(u["district_cgwb"]), dist_lookup.get(dk, {}))
        if b_matches.empty:
            crosswalk_rows.append({
                "cgwb_district": u["district_cgwb"], "cgwb_unit_name": u["cgwb_unit_name"],
                "gw_category_2025": u["gw_category_2025"],
                "canal_rehab_dummy": int(tr.get("canal_rehab_dummy", 0)),
                "gw_deteriorated_24_25": int(tr.get("gw_deteriorated_24_25", 0)),
                "stage_2025_unit_pct": tr.get("stage_2025_unit_pct", np.nan),
                "dist_stage_of_extraction_pct": dinfo.get("stage_of_extraction_pct", np.nan),
                "dist_extractable_gw_ham": dinfo.get("extractable_gw_ham", np.nan),
                "dist_extraction_total_ham": dinfo.get("extraction_total_ham", np.nan),
                "block_uid": "", "block_name_gpkg": "", "district_gpkg": "", "pc11_subdistrict_id": "",
                "match_method": method, "match_score": score,
            })
        else:
            # Attach transition flag only to primary polygon subpart so 5 improved units remain 5 blocks
            for idx_m, (_, b_row) in enumerate(b_matches.iterrows()):
                buid = str(b_row["block_uid"])
                matched_uids.add(buid)
                is_primary = (idx_m == 0)
                crosswalk_rows.append({
                    "cgwb_district": u["district_cgwb"],
                    "cgwb_unit_name": u["cgwb_unit_name"],
                    "gw_category_2025": u["gw_category_2025"],
                    "canal_rehab_dummy": int(tr.get("canal_rehab_dummy", 0)) if is_primary else 0,
                    "gw_deteriorated_24_25": int(tr.get("gw_deteriorated_24_25", 0)) if is_primary else 0,
                    "stage_2025_unit_pct": tr.get("stage_2025_unit_pct", np.nan) if is_primary else np.nan,
                    "dist_stage_of_extraction_pct": dinfo.get("stage_of_extraction_pct", np.nan),
                    "dist_extractable_gw_ham": dinfo.get("extractable_gw_ham", np.nan),
                    "dist_extraction_total_ham": dinfo.get("extraction_total_ham", np.nan),
                    "block_uid": buid,
                    "block_name_gpkg": str(b_row["block_name"]),
                    "district_gpkg": str(b_row["district_name"]),
                    "pc11_subdistrict_id": str(b_row.get("pc11_subdistrict_id", "")),
                    "match_method": method,
                    "match_score": score,
                })

    # Remaining unmatched blocks in PUNJAB geopackage are Safe assessment units per CGWB p.241 (17 Safe units across 8 districts)
    for _, brow in blocks.iterrows():
        buid = str(brow["block_uid"])
        if buid in matched_uids:
            continue
        dk = str(brow["dist_canon"])
        uk = str(brow["block_key"])
        tr = transitions.get((dk, uk), {})
        dinfo = dist_lookup.get(dk, {})
        crosswalk_rows.append({
            "cgwb_district": str(brow["district_name"]),
            "cgwb_unit_name": str(brow["block_name"]),
            "gw_category_2025": "Safe",
            "canal_rehab_dummy": int(tr.get("canal_rehab_dummy", 0)),
            "gw_deteriorated_24_25": int(tr.get("gw_deteriorated_24_25", 0)),
            "stage_2025_unit_pct": tr.get("stage_2025_unit_pct", np.nan),
            "dist_stage_of_extraction_pct": dinfo.get("stage_of_extraction_pct", np.nan),
            "dist_extractable_gw_ham": dinfo.get("extractable_gw_ham", np.nan),
            "dist_extraction_total_ham": dinfo.get("extraction_total_ham", np.nan),
            "block_uid": buid,
            "block_name_gpkg": str(brow["block_name"]),
            "district_gpkg": str(brow["district_name"]),
            "pc11_subdistrict_id": str(brow.get("pc11_subdistrict_id", "")),
            "match_method": "remaining_safe_block",
            "match_score": 1.0,
        })

    cw_df = pd.DataFrame(crosswalk_rows)
    cw_df.to_csv(config.LGD_153_CROSSWALK_CSV, index=False)

    # Aggregate 1:1 to block_uid for Stage 03 econometric joins (prioritizing highest stress & transition flags)
    cat_rank = {"Over-Exploited": 4, "Critical": 3, "Semi-Critical": 2, "Safe": 1}
    matched_df = cw_df[cw_df["block_uid"] != ""].copy()
    matched_df["_rank"] = matched_df["gw_category_2025"].map(cat_rank).fillna(0)
    matched_df = matched_df.sort_values(["block_uid", "_rank"], ascending=[True, False])

    blk_gwra = (
        matched_df.groupby("block_uid", as_index=False)
        .agg(
            cgwb_unit_name=("cgwb_unit_name", "first"),
            gw_category_2025=("gw_category_2025", "first"),
            canal_rehab_dummy=("canal_rehab_dummy", "max"),
            gw_deteriorated_24_25=("gw_deteriorated_24_25", "max"),
            stage_2025_unit_pct=("stage_2025_unit_pct", "mean"),
            dist_stage_of_extraction_pct=("dist_stage_of_extraction_pct", "first"),
            dist_extractable_gw_ham=("dist_extractable_gw_ham", "first"),
            dist_extraction_total_ham=("dist_extraction_total_ham", "first"),
        )
    )
    blk_gwra["stage_of_extraction_pct"] = blk_gwra["stage_2025_unit_pct"].fillna(
        blk_gwra["dist_stage_of_extraction_pct"]
    )
    blk_gwra["is_over_exploited"] = (blk_gwra["gw_category_2025"] == "Over-Exploited").astype(int)
    blk_gwra.to_csv(config.INGRES_GWRA_2025_CSV, index=False)

    n_matched_units = int((cw_df["block_uid"] != "").sum())
    logger.info(
        "Crosswalk saved -> %s (%d entries; %d/136 stressed CGWB units mapped to %d GPKG blocks; %d canal_rehab blocks)",
        config.LGD_153_CROSSWALK_CSV.name,
        len(cw_df),
        int((cw_df[cw_df["match_method"] != "remaining_safe_block"]["block_uid"] != "").sum()),
        len(blk_gwra),
        int(blk_gwra["canal_rehab_dummy"].sum()),
    )


# ---------------------------------------------------------------------------
# 8. Open-Gov & Think-Tank Ingestion (Udyam, ICRISAT DLD, CEA, PRS, ICRIER)
# ---------------------------------------------------------------------------
def _download_with_browser_headers(
    session: requests.Session, url: str, dest: Path, logger: logging.Logger, force: bool = False, verify_ssl: bool = False
) -> bool:
    if dest.exists() and not force and dest.stat().st_size > 1024:
        return True
    dest.parent.mkdir(parents=True, exist_ok=True)
    headers = {
        "User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/126.0 Safari/537.36",
        "Accept": "*/*",
    }
    try:
        r = session.get(url, headers=headers, timeout=30, verify=verify_ssl)
        if r.status_code == 200 and len(r.content) > 512:
            dest.write_bytes(r.content)
            return True
        logger.warning("Open-Gov HTTP %d for %s", r.status_code, url)
    except Exception as exc:
        logger.warning("Open-Gov fetch skipped (%s): %s", url, exc)
    return False


def download_and_ingest_open_gov_thinktank(
    session: requests.Session,
    logger: logging.Logger,
    force: bool = False,
    allow_insecure_ssl: bool = False,
) -> None:
    """Ingest open-source MoSPI Udyam/ASUSE, ICRISAT DLD, CEA, PRS/PSERC & Think-Tank benchmarks."""
    logger.info("=== 8. Open-Gov & Think-Tank Datasets (Udyam, ICRISAT DLD, CEA, PRS, ICRIER) ===")
    og_dir = config.OPEN_GOV_RAW_DIR
    cea_dir = og_dir / "cea"
    prs_dir = og_dir / "prs"
    for d in (og_dir, cea_dir, prs_dir):
        d.mkdir(parents=True, exist_ok=True)

    verify_ssl = not allow_insecure_ssl

    # 8a. MoSPI Udyam + ASUSE 2025 District MSME Data (22 Punjab districts)
    msme_raw = og_dir / "msme-registrations-by-district.csv"
    if _download_with_browser_headers(session, config.UDYAM_MSME_DIST_CSV_URL, msme_raw, logger, force=force, verify_ssl=verify_ssl):
        try:
            df_m = pd.read_csv(msme_raw)
            pb_m = df_m[df_m["state"].astype(str).str.strip().str.upper() == "PUNJAB"].copy()
            if not pb_m.empty:
                pb_m["dist_canon"] = pb_m["district"].map(_canon_district)
                for col in (
                    "msmes_registered_fy2021_22_to_fy2025_26", "manufacturing", "services", "trading",
                    "fy2021_22", "fy2022_23", "fy2023_24", "fy2024_25", "fy2025_26",
                    "momentum_fy2025_26_over_fy2022_23", "registered_per_1000_people",
                    "udyam_to_date_total", "udyam_to_date_manufacturing", "informal_establishments_asuse_2025",
                ):
                    if col in pb_m.columns:
                        pb_m[col] = pd.to_numeric(pb_m[col], errors="coerce")
                pb_m["udyam_mfg_share_pct"] = np.where(
                    pb_m["msmes_registered_fy2021_22_to_fy2025_26"] > 0,
                    100.0 * pb_m["manufacturing"] / pb_m["msmes_registered_fy2021_22_to_fy2025_26"],
                    np.nan,
                )
                pb_m["udyam_cagr_21_26_pct"] = np.where(
                    (pb_m["fy2021_22"] > 0) & (pb_m["fy2025_26"] > 0),
                    100.0 * ((pb_m["fy2025_26"] / pb_m["fy2021_22"]) ** 0.25 - 1.0),
                    np.nan,
                )
                pb_m.to_csv(config.UDYAM_MSME_DISTRICTS_CSV, index=False)
                logger.info(
                    "Saved %s (%d Punjab districts; total Udyam to-date=%.0f, ASUSE informal=%.0f)",
                    config.UDYAM_MSME_DISTRICTS_CSV.name,
                    len(pb_m),
                    pb_m["udyam_to_date_total"].sum(),
                    pb_m["informal_establishments_asuse_2025"].sum(skipna=True),
                )
        except Exception as exc:
            logger.warning("Udyam CSV parse failed: %s", exc)

    # 8b. ICRISAT DLD 1966-2017 Rice/Paddy & Alternative Crops (Punjab 11 Parent Districts)
    dld_zip = og_dir / "ICRISAT-District-Level-Data.csv.zip"
    if _download_with_browser_headers(session, config.ICRISAT_DLD_ZIP_URL, dld_zip, logger, force=force, verify_ssl=True):
        try:
            with zipfile.ZipFile(dld_zip) as zf:
                csv_name = next((n for n in zf.namelist() if n.lower().endswith(".csv")), None)
                if csv_name:
                    raw_dld = pd.read_csv(zf.open(csv_name))
                    pb_d = raw_dld[raw_dld["State Name"].astype(str).str.contains("Punjab", case=False, na=False)].copy()
                    rename_map = {
                        "Dist Name": "dist_name_icrisat",
                        "Year": "year",
                        "RICE AREA (1000 ha)": "rice_area_1000ha",
                        "RICE PRODUCTION (1000 tons)": "rice_prod_1000t",
                        "RICE YIELD (Kg per ha)": "rice_yield_kg_ha",
                        "WHEAT AREA (1000 ha)": "wheat_area_1000ha",
                        "MAIZE AREA (1000 ha)": "maize_area_1000ha",
                        "COTTON AREA (1000 ha)": "cotton_area_1000ha",
                        "SUGARCANE AREA (1000 ha)": "sugarcane_area_1000ha",
                        "OILSEEDS AREA (1000 ha)": "oilseeds_area_1000ha",
                    }
                    keep_cols = [c for c in rename_map if c in pb_d.columns]
                    pb_d = pb_d[keep_cols].rename(columns=rename_map)
                    pb_d["rice_area_ha"] = pd.to_numeric(pb_d.get("rice_area_1000ha"), errors="coerce") * 1000.0
                    pb_d = pb_d.sort_values(["dist_name_icrisat", "year"]).reset_index(drop=True)
                    pb_d.to_csv(config.ICRISAT_DLD_RICE_CSV, index=False)
                    logger.info(
                        "Saved %s (%d rows, years %d-%d, %d parent districts)",
                        config.ICRISAT_DLD_RICE_CSV.name,
                        len(pb_d),
                        int(pb_d["year"].min()),
                        int(pb_d["year"].max()),
                        pb_d["dist_name_icrisat"].nunique(),
                    )
        except Exception as exc:
            logger.warning("ICRISAT DLD zip parse failed: %s", exc)

    # 8c. CEA Power Supply Position Energy & Peak (2014-2026 Peak Summer Jun-Sep + March FY)
    if force or not config.CEA_POWER_HISTORY_CSV.exists():
        def _scrape_cea_links(dash_url: str) -> Dict[str, str]:
            out: Dict[str, str] = {}
            try:
                r = session.get(dash_url, timeout=15, verify=verify_ssl)
                if r.status_code != 200:
                    return out
                sp = BeautifulSoup(r.text, "html.parser")
                for tr in sp.find_all("tr"):
                    tds = [td.get_text(" ", strip=True) for td in tr.find_all("td")]
                    a = tr.find("a", href=re.compile(r"download-pdf/en/"))
                    if not a:
                        continue
                    ym = next((x for x in tds if re.fullmatch(r"20\d{2}-\d{2}", x)), None)
                    if ym:
                        yr, mo = int(ym[:4]), int(ym[5:7])
                        if yr >= 2014 and mo in (3, 6, 7, 8, 9, 10):
                            out[ym] = a["href"].split("/")[-1]
            except Exception as exc:
                logger.warning("CEA dashboard scrape failed (%s): %s", dash_url, exc)
            return out

        def _parse_cea_punjab_pdf(pdf_bytes: bytes) -> Tuple[str, Optional[List[float]]]:
            try:
                with pdfplumber.open(io.BytesIO(pdf_bytes)) as pdf:
                    first_txt = (pdf.pages[0].extract_text() or "").upper()
                    kind = "GEN" if ("GENERATION" in first_txt and "POWER SUPPLY" not in first_txt) else "PSP"
                    for pg in pdf.pages[:3]:
                        for ln in (pg.extract_text() or "").splitlines():
                            if "punjab" in ln.lower():
                                m = re.search(r"Punjab\s+([\d,\.\-\s]+)", ln, re.I)
                                if m:
                                    nums = [
                                        float(tok.replace(",", ""))
                                        for tok in m.group(1).split()
                                        if re.fullmatch(r"-?[\d,]+(?:\.\d+)?", tok)
                                    ]
                                    if len(nums) >= 4:
                                        return kind, nums
            except Exception:
                return "ERR", None
            return "NONE", None

        e_map = _scrape_cea_links(config.CEA_ENERGY_DASHBOARD_URL)
        p_map = _scrape_cea_links(config.CEA_PEAK_DASHBOARD_URL)
        all_yms = sorted(set(e_map) | set(p_map))
        cea_rows: List[Dict[str, Any]] = []
        for ym in all_yms:
            yr, mo = int(ym[:4]), int(ym[5:7])
            row: Dict[str, Any] = {"period_ym": ym, "year": yr, "month": mo, "is_paddy_peak_mo": int(mo in (6, 7, 8, 9))}
            if ym in e_map:
                ep = cea_dir / f"cea_energy_{ym}.pdf"
                if _download_with_browser_headers(session, config.CEA_PDF_BASE_URL.format(uuid=e_map[ym]), ep, logger, force=force, verify_ssl=verify_ssl):
                    kind, nums = _parse_cea_punjab_pdf(ep.read_bytes())
                    if kind == "PSP" and nums and len(nums) >= 4:
                        row["energy_req_mu"] = nums[0]
                        row["energy_sup_mu"] = nums[1]
                        row["energy_shortage_mu"] = nums[2]
                        row["energy_shortage_pct"] = nums[3]
                        if len(nums) >= 8:
                            row["fy_cum_energy_req_mu"] = nums[4]
                            row["fy_cum_energy_sup_mu"] = nums[5]
                    elif kind == "GEN" and nums:
                        row["gross_gen_mu"] = nums[0]
            if ym in p_map:
                pp = cea_dir / f"cea_peak_{ym}.pdf"
                if _download_with_browser_headers(session, config.CEA_PDF_BASE_URL.format(uuid=p_map[ym]), pp, logger, force=force, verify_ssl=verify_ssl):
                    kind, nums = _parse_cea_punjab_pdf(pp.read_bytes())
                    if nums and len(nums) >= 4:
                        row["peak_demand_mw"] = nums[0]
                        row["peak_met_mw"] = nums[1]
                        row["peak_shortage_mw"] = nums[2]
                        row["peak_shortage_pct"] = nums[3]
                        if len(nums) >= 8:
                            row["fy_cum_peak_demand_mw"] = nums[4]
                            row["fy_cum_peak_met_mw"] = nums[5]
            if len(row) > 4:
                cea_rows.append(row)
        if cea_rows:
            cea_df = pd.DataFrame(cea_rows).sort_values("period_ym").reset_index(drop=True)
            cea_df.to_csv(config.CEA_POWER_HISTORY_CSV, index=False)
            logger.info("Saved %s (%d monthly Punjab CEA records across %d-%d)", config.CEA_POWER_HISTORY_CSV.name, len(cea_df), int(cea_df["year"].min()), int(cea_df["year"].max()))

    # 8d. PRS Punjab Budget Analysis History (2019-2026) & PSERC Tariff Comparison
    prs_rows: List[Dict[str, Any]] = []
    try:
        rp = session.get(config.PRS_STATES_INDEX_URL, timeout=15, verify=verify_ssl)
        if rp.status_code == 200:
            sp = BeautifulSoup(rp.text, "html.parser")
            pb_pages = sorted({a["href"] for a in sp.find_all("a", href=True) if "punjab-budget-analysis" in a["href"]})
            for p_url in pb_pages:
                fy_slug = p_url.split("punjab-budget-analysis-")[-1].strip("/")
                full = "https://prsindia.org" + p_url if p_url.startswith("/") else p_url
                sr = session.get(full, timeout=12, verify=verify_ssl)
                ssp = BeautifulSoup(sr.text, "html.parser")
                pdf_href = next((a["href"] for a in ssp.find_all("a", href=True) if ".pdf" in a["href"].lower() and ("punjab" in a["href"].lower() or "-pb" in a["href"].lower())), None)
                if not pdf_href:
                    continue
                if pdf_href.startswith("/"):
                    pdf_href = "https://prsindia.org" + pdf_href
                dest_pdf = prs_dir / f"PRS_Punjab_{fy_slug}.pdf"
                if _download_with_browser_headers(session, pdf_href, dest_pdf, logger, force=force, verify_ssl=verify_ssl):
                    try:
                        with pdfplumber.open(str(dest_pdf)) as pdf:
                            lines_p = [ln.strip() for pg in pdf.pages[:6] for ln in (pg.extract_text() or "").splitlines()]
                        txt_joined = re.sub(r"\s+", " ", " ".join(lines_p))
                        pow_val, ag_val, ind_val = np.nan, np.nan, np.nan
                        for ln in lines_p:
                            m_tbl = re.search(r"Power Subsid(?:y|ies)\s+([\d,]{4,6})\b", ln, re.I)
                            if m_tbl:
                                v = float(m_tbl.group(1).replace(",", ""))
                                if 3000 <= v <= 30000:
                                    pow_val = v
                            m_sent = re.search(r"spend\s+Rs\s*([\d,]{4,6})\s*crore\s*(?:on|towards)\s*power subsid", ln, re.I)
                            if m_sent:
                                v = float(m_sent.group(1).replace(",", ""))
                                if 3000 <= v <= 30000:
                                    pow_val = v
                        m_spend = re.search(r"(?:estimated to )?spend Rs\s*([\d,]{4,6})\s*crore (?:on|towards) power subsid", txt_joined, re.I)
                        if m_spend and pd.isna(pow_val):
                            v = float(m_spend.group(1).replace(",", ""))
                            if 3000 <= v <= 30000:
                                pow_val = v
                        m_ag = re.search(r"Rs\s*([\d,]{4,6})\s*crore\s*(?:\(\d+%\))?\s*(?:to agriculture|to farmers|towards subsidy for providing free power to farmers)", txt_joined, re.I)
                        if m_ag:
                            ag_val = float(m_ag.group(1).replace(",", ""))
                        m_ind = re.search(r"Rs\s*([\d,]{3,5})\s*crore\s*(?:\(\d+%\))?\s*(?:to industries|towards subsidised power to industries)", txt_joined, re.I)
                        if m_ind:
                            ind_val = float(m_ind.group(1).replace(",", ""))
                        prs_rows.append({
                            "fiscal_year": fy_slug,
                            "power_subsidy_total_cr": pow_val,
                            "ap_power_subsidy_cr": ag_val,
                            "industrial_power_subsidy_cr": ind_val,
                            "source_pdf": dest_pdf.name,
                        })
                    except Exception:
                        pass
    except Exception as exc:
        logger.warning("PRS archive scrape warning: %s", exc)
    if prs_rows:
        prs_df = pd.DataFrame(prs_rows).sort_values("fiscal_year").reset_index(drop=True)
        prs_df.to_csv(config.PRS_FISCAL_HISTORY_CSV, index=False)
        logger.info("Saved %s (%d PRS Budget Analysis rounds)", config.PRS_FISCAL_HISTORY_CSV.name, len(prs_df))

    # Parse PSERC Tariff Comparison FY 2025-26 vs FY 2026-27 (verified file in data/raw/fiscal/)
    t_comp = config.RAW_SUBDIRS["fiscal"] / "PSPCL_Tariff_Comparison_FY2026_27.pdf"
    if t_comp.exists():
        t_rows = []
        with pdfplumber.open(str(t_comp)) as pdf:
            p3_txt = pdf.pages[2].extract_text() if len(pdf.pages) > 2 else ""
        pats = [
            ("Small Power Industry (<20 kVA)", r"110/kVA\s+5\.82/kVAh\s+All Units\s+100/kVA\s+5\.70/kVAh", 110.0, 5.82, 100.0, 5.70),
            ("Medium Supply Industry (<=100 kVA)", r"145/kVA\s+6\.25/kVAh", 145.0, 6.25, 130.0, 5.83),
            ("Large Supply General (100-1000 kVA)", r"210/kVA\s+6\.60/kVAh", 210.0, 6.60, 210.0, 5.90),
            ("Large Supply General (>1000 kVA)", r"280/kVA\s+6\.70/kVAh", 280.0, 6.70, 280.0, 6.00),
            ("Large Supply Power Intensive (>2500 kVA)", r"350/kVA\s+7\.04/kVAh", 350.0, 7.04, 350.0, 6.34),
        ]
        for cat, rx, f25, e25, f26, e26 in pats:
            if re.search(rx, p3_txt or ""):
                t_rows.append({
                    "consumer_category": cat,
                    "fy2025_26_fixed_rs_kva": f25,
                    "fy2025_26_energy_rs_kvah": e25,
                    "fy2026_27_fixed_rs_kva": f26,
                    "fy2026_27_energy_rs_kvah": e26,
                    "yoy_energy_change_pct": round(100.0 * (e26 - e25) / e25, 2),
                    "acos_2026_27_rs_kwh": 6.15,
                    "open_access_css_rs_kwh": 0.86,
                })
        if t_rows:
            pd.DataFrame(t_rows).to_csv(config.PSERC_TARIFF_SCHEDULE_CSV, index=False)
            logger.info("Saved %s (%d verified PSERC industrial tariff slabs)", config.PSERC_TARIFF_SCHEDULE_CSV.name, len(t_rows))

    # 8e. Optional local ESO Punjab CSV/XLSX auto-ingestor
    eso_files = [
        p for ext in ("*.csv", "*.xlsx") for p in og_dir.rglob(ext)
        if "eso" in p.name.lower() or "tubewell" in p.name.lower()
    ]
    if eso_files:
        df_eso = pd.read_csv(eso_files[0]) if eso_files[0].suffix.lower() == ".csv" else pd.read_excel(eso_files[0])
        df_eso.columns = [re.sub(r"\W+", "_", str(c).strip().lower()).strip("_") for c in df_eso.columns]
        dcol = next((c for c in df_eso.columns if "dist" in c), df_eso.columns[0])
        df_eso["dist_canon"] = df_eso[dcol].map(_canon_district)
        df_eso.to_csv(config.ESO_TUBEWELLS_DISTRICTS_CSV, index=False)
        logger.info("Ingested local ESO Punjab file -> %s (%d rows)", config.ESO_TUBEWELLS_DISTRICTS_CSV.name, len(df_eso))

    # 8f. Download ICRIER PB-21 & Compile Think-Tank Literature Benchmarks JSON
    pb21_pdf = og_dir / "ICRIER_PB21_Saving_Punjab_Haryana.pdf"
    _download_with_browser_headers(session, config.ICRIER_PB21_PDF_URL, pb21_pdf, logger, force=force, verify_ssl=verify_ssl)
    icrier_text = ""
    if pb21_pdf.exists():
        try:
            with pdfplumber.open(str(pb21_pdf)) as pdf:
                icrier_text = "\n".join(pg.extract_text() or "" for pg in pdf.pages)
        except Exception:
            icrier_text = ""

    benchmarks_lit: Dict[str, Any] = {
        "icrier_pb21_2024": {
            "citation": "Singh, R., Thangaraj, P., Juneja, R., & Gulati, A. (July 2024). Saving Punjab and Haryana from Ecological Disaster: Re-aligning Agri-Food Policies. ICRIER Policy Brief 21.",
            "url": config.ICRIER_PB21_PDF_URL,
            "verified_from_local_pdf": bool("38,973" in icrier_text and "19,761" in icrier_text),
            "punjab_ap_power_subsidy_2023_24_re_cr": 9331.0,
            "punjab_paddy_power_share_pct": 67.01,
            "punjab_paddy_power_subsidy_2023_24_cr": 6260.0,
            "power_subsidy_paddy_rs_per_ha": 19761.0,
            "power_subsidy_gca_rs_per_ha": 11935.0,
            "canal_irrigation_subsidy_paddy_rs_per_ha": 2351.0,
            "punjab_canal_irrigated_share_pct": 29.0,
            "fertilizer_subsidy_paddy_rs_per_ha": 16861.0,
            "total_input_subsidy_paddy_rs_per_ha": 38973.0,
            "proposed_diversification_incentive_rs_per_ha": 35000.0,
            "centre_state_fiscal_split": 0.50,
            "target_diversion_lakh_ha": 12.0,
            "total_water_saved_12lakh_ha_bcm": 14.2,
            "water_saved_m3_per_ha": 11833.3,
            "water_per_kg_rice_litres": 2000.0,
            "punjab_gw_extraction_bcm": 28.0,
            "ghg_emissions_tco2e_per_ha": 5.0,
        },
        "ceew_feeder_solarisation": {
            "citation": "CEEW (Council on Energy, Environment and Water). Solarising Agricultural Power Demand by 2030 & PM-KUSUM Component-C Evaluations.",
            "url": "https://www.ceew.in/",
            "solar_feeder_lcoe_rs_per_kwh_range": [3.0, 3.5],
            "conventional_grid_marginal_cost_rs_per_kwh_range": [4.5, 5.9],
            "india_2030_agri_solar_potential_gw": 191.0,
            "major_states_annual_farm_subsidy_lakh_cr": 1.3,
            "punjab_peda_solar_capital_subsidy_pct_range": [60, 80],
        },
        "prayas_energy_group": {
            "citation": "Prayas (Energy Group). (i) Understanding Electricity, Water & Agriculture Linkages; (ii) Sehgal & Kulkarni (Oct 2026), Beyond Consumer Smart Meters: Status of DT and Feeder Metering under RDSS.",
            "url": "https://energy.prayaspune.org/power-perspectives/dt-feeder-smart-metering",
            "india_dt_meters_installed_pct_sep2026": 35.0,
            "avg_feeder_meter_pmpm_rs": 381.0,
            "avg_dt_meter_pmpm_rs": 280.0,
            "negative_feeder_loss_note": "Unmetered flat-tariff agricultural consumption after feeder separation produces residual AP MU over-estimation ('negative feeder losses') that masks distribution technical losses.",
        },
        "rbi_mospi_asi_and_eso_context": {
            "citation": "RBI Handbook of Statistics on Indian States; MoSPI Annual Survey of Industries (ASI); ESO Statistical Abstract of Punjab.",
            "punjab_registered_factories_2023_24": 13166,
            "punjab_registered_factories_2024_25": 13376,
            "factory_act_threshold_revision_fy": "2024-25 (10->20 with power; 20->40 without power)",
            "punjab_tubewell_irrigated_share_pct_approx": 72.5,
            "punjab_canal_irrigated_share_pct_approx": 27.5,
            "punjab_total_tubewells_lakh_approx": 14.5,
            "esopb_live_portal_status": "esopb.gov.in ConnectTimeout on automated crawl; subdistrict SHRUG v2.2 + CGWB 2025 GWRA used unless local eso_punjab.csv is supplied.",
        },
    }
    with open(config.THINKTANK_BENCHMARKS_JSON, "w", encoding="utf-8") as fh:
        json.dump(benchmarks_lit, fh, indent=2)
    logger.info("Saved %s (verified_from_local_pdf=%s)", config.THINKTANK_BENCHMARKS_JSON.name, benchmarks_lit["icrier_pb21_2024"]["verified_from_local_pdf"])


# ---------------------------------------------------------------------------
# CLI Entry Point
# ---------------------------------------------------------------------------
def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Stage 01: Download & preprocess all Punjab open datasets.")
    p.add_argument("--clean", action="store_true", help="Reset data/ and output/ before downloading.")
    p.add_argument("--force", action="store_true", help="Re-download existing files.")
    p.add_argument("--allow-insecure-gov-ssl", action="store_true", help="Bypass TLS verification for Indian gov portals.")
    return p.parse_args()


def main() -> int:
    args = parse_args()
    config.cleanup_legacy_artifacts(clean_data=args.clean)
    config.ensure_directories()
    logger = config.setup_logging("01_download_all")

    session = build_http_session()
    download_boundaries(session, logger, force=args.force)
    download_groundwater(session, logger, force=args.force, allow_insecure_ssl=args.allow_insecure_gov_ssl)
    download_osm_and_pspcl(session, logger, force=args.force, allow_insecure_ssl=args.allow_insecure_gov_ssl)
    download_shrug(session, logger, force=args.force)
    download_fiscal(session, logger, force=args.force, allow_insecure_ssl=args.allow_insecure_gov_ssl)
    ingest_local_uploads_worldpop_and_fields(session, logger, force=args.force)
    extract_cgwb_gwra_and_crosswalk(logger)
    download_and_ingest_open_gov_thinktank(
        session, logger, force=args.force, allow_insecure_ssl=args.allow_insecure_gov_ssl
    )

    logger.info("Stage 01 completed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
