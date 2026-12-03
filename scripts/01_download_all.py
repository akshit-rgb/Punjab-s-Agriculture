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
import json
import logging
import re
import sys
import time
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import geopandas as gpd
import numpy as np
import osmnx as ox
import pandas as pd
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

    logger.info("Stage 01 completed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
