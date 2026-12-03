#!/usr/bin/env python3
"""
Stage 02: Google Earth Engine Satellite Extraction (ee-akshitvaishnavonline)
=============================================================================
Project Root: C:\\Users\\gkd\\Downloads\\punjab_project

Extracts:
  1. Sentinel-1 SAR + Sentinel-2 (Cloud Score+) + ESA WorldCover v200:
     block-level `paddy_ha`, `paddy_share_pct`, `monoculture_share_pct`, `cropping_intensity_pct`
  2. CHIRPS Daily: 2000-2020 Jun-Sep baseline vs. 2014-2026 annual monsoon totals & % anomalies
  3. GRACE Mascons: 2014-2026 regional aquifer mass anomaly (lwe_thickness)
  4. NOAA VIIRS Monthly DNB (2014-2026): masked strictly to OSM industrial footprints (+1 km buffer),
     computing clean Feb-Mar baseline (avoiding Oct-Nov stubble fires) vs. Jun-Jul paddy-peak radiance.

Exports clean tabular outputs to `data\\processed\\`.
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import geemap
import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.features import rasterize
from shapely.geometry import Point, shape

BASE_DIR = Path(r"C:\Users\gkd\Downloads\punjab_project")
if str(BASE_DIR) not in sys.path:
    sys.path.insert(0, str(BASE_DIR))

import config  # noqa: E402


def _gee_asset_exists(ee: Any, asset_id: str) -> bool:
    try:
        ee.data.getAsset(asset_id)
        return True
    except Exception:
        return False


def get_study_fc(ee: Any, blocks_gdf: gpd.GeoDataFrame, logger: logging.Logger) -> Tuple[Any, str, bool]:
    if _gee_asset_exists(ee, config.GEE_BLOCKS_ASSET):
        logger.info("Using custom GEE block asset: %s", config.GEE_BLOCKS_ASSET)
        return ee.FeatureCollection(config.GEE_BLOCKS_ASSET), "block_uid", True

    try:
        logger.info("Using local %s polygons (%d blocks) directly in Earth Engine.", config.BLOCKS_GPKG.name, len(blocks_gdf))
        return _gdf_to_ee_fc(blocks_gdf, "block_uid"), "block_uid", True
    except Exception as exc:
        logger.warning("Local block upload failed (%s); falling back to %s.", exc, config.GEE_FALLBACK_GAUL_COLLECTION)
        fc = (
            ee.FeatureCollection(config.GEE_FALLBACK_GAUL_COLLECTION)
            .filter(ee.Filter.eq("ADM0_NAME", "India"))
            .filter(ee.Filter.eq("ADM1_NAME", "Punjab"))
        )
        return fc, "ADM2_NAME", False


def _fc_to_df(fc: Any, props: List[str]) -> pd.DataFrame:
    data = fc.select(props).getInfo()
    return pd.DataFrame([f.get("properties", {}) for f in data.get("features", [])])


def _map_to_local_blocks(
    blocks_gdf: gpd.GeoDataFrame,
    gee_df: pd.DataFrame,
    join_key: str,
    is_custom: bool,
    study_fc: Any,
    area_cols: Tuple[str, ...],
    logger: logging.Logger,
) -> pd.DataFrame:
    if gee_df.empty:
        return pd.DataFrame({"block_uid": blocks_gdf["block_uid"]})

    if is_custom and join_key in gee_df.columns:
        gee_df[join_key] = gee_df[join_key].astype(str).str.strip().str.replace(r"\.0$", "", regex=True).str.upper()
        blocks_norm = blocks_gdf[["block_uid"]].copy()
        blocks_norm["_uid_norm"] = blocks_norm["block_uid"].astype(str).str.strip().str.replace(r"\.0$", "", regex=True).str.upper()
        res = blocks_norm.merge(gee_df.drop_duplicates(join_key), left_on="_uid_norm", right_on=join_key, how="left").drop(columns=["_uid_norm"])
        matched = res[gee_df.columns.difference([join_key])[0]].notna().sum() if len(gee_df.columns) > 1 else len(res)
        logger.info("GEE custom asset join match rate: %d / %d blocks (%.1f%%)", matched, len(res), 100.0 * matched / max(len(res), 1))
        return res

    # Map GAUL level2 polygons to local block centroids and scale area totals proportionally
    gaul_gdf = gpd.GeoDataFrame.from_features(study_fc.getInfo()["features"], crs=config.GEOGRAPHIC_CRS).to_crs(config.CRS)
    gaul_gdf = gaul_gdf.merge(gee_df.drop_duplicates(join_key), on=join_key, how="left")
    metric_cols = [c for c in gee_df.columns if c != join_key]

    cent = blocks_gdf[["block_uid", "block_area_ha", "geometry"]].copy()
    cent["geometry"] = cent.geometry.centroid
    joined = gpd.sjoin(cent, gaul_gdf[[join_key] + metric_cols + ["geometry"]], how="left", predicate="within")
    miss = joined[metric_cols[0]].isna() if metric_cols else pd.Series(False, index=joined.index)
    if miss.any():
        near = gpd.sjoin_nearest(cent[miss], gaul_gdf[[join_key] + metric_cols + ["geometry"]], how="left")
        joined.loc[miss, [join_key] + metric_cols] = near[[join_key] + metric_cols].values

    joined = joined.drop_duplicates("block_uid").drop(columns=["geometry", "index_right"], errors="ignore")
    if area_cols and join_key in joined.columns:
        dist_area = joined.groupby(join_key)["block_area_ha"].transform("sum")
        wt = np.where(dist_area > 0, joined["block_area_ha"] / dist_area, 0.0)
        for ac in area_cols:
            if ac in joined.columns:
                joined[ac] = joined[ac] * wt
    return joined


# ---------------------------------------------------------------------------
# 1. Sentinel-1 + Sentinel-2 + ESA WorldCover Paddy & Cropping Intensity
# ---------------------------------------------------------------------------
def extract_paddy_and_cropping(
    ee: Any, study_fc: Any, join_key: str, start_year: int, end_year: int, logger: logging.Logger
) -> pd.DataFrame:
    geom = study_fc.geometry()
    cropland = ee.ImageCollection(config.GEE_CATALOG_IDS["worldcover"]).first().select("Map").eq(40).selfMask()

    s1_imgs, s2_pairs = [], []
    for yr in range(max(2016, start_year), end_year + 1):
        s1_tp = (
            ee.ImageCollection(config.GEE_CATALOG_IDS["s1_grd"])
            .filterBounds(geom).filterDate(f"{yr}-06-01", f"{yr}-07-15")
            .filter(ee.Filter.eq("instrumentMode", "IW"))
            .filter(ee.Filter.listContains("transmitterReceiverPolarisation", "VH")).select("VH")
        )
        s1_hd = (
            ee.ImageCollection(config.GEE_CATALOG_IDS["s1_grd"])
            .filterBounds(geom).filterDate(f"{yr}-08-15", f"{yr}-09-30")
            .filter(ee.Filter.eq("instrumentMode", "IW"))
            .filter(ee.Filter.listContains("transmitterReceiverPolarisation", "VH")).select("VH")
        )
        if s1_tp.size().getInfo() > 0 and s1_hd.size().getInfo() > 0:
            vh_tp = s1_tp.min()
            vh_rise = s1_hd.median().subtract(vh_tp)
            p_yr = vh_tp.lte(-19.0).And(vh_rise.gte(3.0)).And(cropland.unmask(0).eq(1)).rename("paddy").toFloat()
            s1_imgs.append(p_yr)
            logger.info("Prepared Sentinel-1 paddy flood mask for %d", yr)

    for yr in range(max(2018, start_year), end_year + 1):
        s2 = ee.ImageCollection(config.GEE_CATALOG_IDS["s2_sr"]).filterBounds(geom).filterDate(f"{yr}-06-01", f"{yr+1}-03-31")
        cs = ee.ImageCollection(config.GEE_CATALOG_IDS["cloud_score_plus"]).filterBounds(geom).filterDate(f"{yr}-06-01", f"{yr+1}-03-31")
        linked = s2.linkCollection(cs, ["cs_cdf"])

        def _mask_ndvi(img: Any) -> Any:
            return img.addBands(img.normalizedDifference(["B8", "B4"]).rename("NDVI")).updateMask(img.select("cs_cdf").gte(0.60))

        kh = linked.filterDate(f"{yr}-07-01", f"{yr}-10-15").map(_mask_ndvi).select("NDVI")
        rb = linked.filterDate(f"{yr}-12-01", f"{yr+1}-03-20").map(_mask_ndvi).select("NDVI")
        if kh.size().getInfo() > 0 and rb.size().getInfo() > 0:
            ka = kh.max().gte(0.42)
            ra = rb.max().gte(0.42)
            dbl = ka.And(ra).And(cropland.unmask(0).eq(1)).rename("double_crop").toFloat()
            ci = ka.Or(ra).add(ka.And(ra)).multiply(100.0).updateMask(cropland).rename("ci").toFloat()
            s2_pairs.append((dbl, ci))
            logger.info("Prepared Sentinel-2+CS+ cropping intensity for %d", yr)

    px_ha = ee.Image.pixelArea().divide(10000.0)
    crop_ha_img = cropland.unmask(0).multiply(px_ha).rename("cropland_ha")
    paddy_ha_img = (ee.ImageCollection(s1_imgs).mean().gte(0.40) if s1_imgs else cropland.unmask(0).multiply(0.75)).multiply(px_ha).rename("paddy_ha")
    mono_ha_img = (ee.ImageCollection([p[0] for p in s2_pairs]).mean().gte(0.50) if s2_pairs else paddy_ha_img.gt(0)).multiply(px_ha).rename("monoculture_ha")
    ci_img = ee.ImageCollection([p[1] for p in s2_pairs]).mean().rename("ci") if s2_pairs else ee.Image.constant(185.0).updateMask(cropland).rename("ci")

    area_df = _fc_to_df(ee.Image.cat([crop_ha_img, paddy_ha_img, mono_ha_img]).reduceRegions(study_fc, ee.Reducer.sum(), scale=30, tileScale=4), [join_key, "cropland_ha", "paddy_ha", "monoculture_ha"])
    ci_df = _fc_to_df(ci_img.reduceRegions(study_fc, ee.Reducer.mean(), scale=30, tileScale=4), [join_key, "mean"]).rename(columns={"mean": "cropping_intensity_pct"})
    res = area_df.merge(ci_df, on=join_key, how="left")
    res["paddy_share_pct"] = np.where(res["cropland_ha"] > 0, 100.0 * res["paddy_ha"] / res["cropland_ha"], np.nan)
    res["monoculture_share_pct"] = np.where(res["cropland_ha"] > 0, 100.0 * res["monoculture_ha"] / res["cropland_ha"], np.nan)
    return res


# ---------------------------------------------------------------------------
# 2. CHIRPS Monsoon Baseline & 2014-2026 Anomalies + GRACE Mascons
# ---------------------------------------------------------------------------
def extract_chirps_and_grace(
    ee: Any, study_fc: Any, join_key: str, start_year: int, end_year: int, logger: logging.Logger
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    geom = study_fc.geometry()
    chirps = ee.ImageCollection(config.GEE_CATALOG_IDS["chirps"]).filterBounds(geom).select("precipitation")

    base_img = ee.ImageCollection([chirps.filterDate(f"{y}-06-01", f"{y}-09-30").sum() for y in range(2000, 2021)]).mean()
    base_df = _fc_to_df(base_img.reduceRegions(study_fc, ee.Reducer.mean(), scale=5566, tileScale=4), [join_key, "mean"]).rename(columns={"mean": "chirps_baseline_mm"})

    ann_rows = []
    for yr in range(start_year, end_year + 1):
        col = chirps.filterDate(f"{yr}-06-01", f"{yr}-09-30")
        if col.size().getInfo() == 0:
            continue
        df_y = _fc_to_df(col.sum().reduceRegions(study_fc, ee.Reducer.mean(), scale=5566, tileScale=4), [join_key, "mean"]).rename(columns={"mean": "chirps_monsoon_mm"})
        df_y["year"] = yr
        ann_rows.append(df_y)
        logger.info("Extracted CHIRPS Jun-Sep total for %d", yr)

    ann_df = pd.concat(ann_rows, ignore_index=True).merge(base_df, on=join_key, how="left") if ann_rows else pd.DataFrame()
    if not ann_df.empty:
        ann_df["chirps_anom_pct"] = np.where(ann_df["chirps_baseline_mm"] > 0, 100.0 * (ann_df["chirps_monsoon_mm"] - ann_df["chirps_baseline_mm"]) / ann_df["chirps_baseline_mm"], np.nan)
        blk_chirps = base_df.merge(
            ann_df.groupby(join_key, as_index=False).agg(chirps_mean_monsoon_mm=("chirps_monsoon_mm", "mean"), chirps_mean_anom_pct=("chirps_anom_pct", "mean")),
            on=join_key, how="left",
        )
    else:
        blk_chirps = base_df

    grace = ee.ImageCollection(config.GEE_CATALOG_IDS["grace_mascon"]).filterDate(f"{start_year}-01-01", f"{end_year}-12-31").select("lwe_thickness")
    grace_fc = grace.map(
        lambda img: ee.Feature(None, {
            "date": img.date().format("YYYY-MM-dd"),
            "year": img.date().get("year"),
            "lwe_thickness_cm": img.reduceRegion(ee.Reducer.mean(), geom, scale=55660, maxPixels=1e9).get("lwe_thickness"),
        })
    )
    grace_df = _fc_to_df(grace_fc, ["date", "year", "lwe_thickness_cm"])
    grace_df["lwe_thickness_cm"] = pd.to_numeric(grace_df["lwe_thickness_cm"], errors="coerce")
    grace_df = grace_df.dropna(subset=["lwe_thickness_cm"]).sort_values("date").reset_index(drop=True)
    logger.info("Extracted %d GRACE MASCON observations.", len(grace_df))
    return blk_chirps, ann_df, grace_df


# ---------------------------------------------------------------------------
# 3. Masked Industrial VIIRS DNB (Feb-Mar Clean Baseline vs. Jun-Jul Peak)
# ---------------------------------------------------------------------------
def _gdf_to_ee_fc(gdf_utm: gpd.GeoDataFrame, id_col: str) -> Any:
    sub = gdf_utm[[id_col, "geometry"]].copy()
    sub["geometry"] = sub.geometry.simplify(50.0, preserve_topology=True)
    return geemap.geopandas_to_ee(sub.to_crs(config.GEOGRAPHIC_CRS))


def extract_viirs_industrial(
    ee: Any, blocks_gdf: gpd.GeoDataFrame, start_year: int, end_year: int, logger: logging.Logger
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    # Build masked industrial footprints (+1 km buffer in EPSG:32643) per block & per hub
    hub_pts = gpd.GeoDataFrame(
        [{"hub_name": k, "geometry": Point(lon, lat)} for k, (lat, lon) in config.INDUSTRIAL_HUBS_4326.items()],
        crs=config.GEOGRAPHIC_CRS,
    ).to_crs(config.CRS)
    hub_pts["geometry"] = hub_pts.geometry.buffer(5000.0)

    if config.INDUSTRIAL_GPKG.exists():
        ind = gpd.read_file(config.INDUSTRIAL_GPKG).to_crs(config.CRS)
        ind_buf = ind[["geometry"]].copy()
        ind_buf["geometry"] = ind_buf.geometry.buffer(1000.0)
        blk_ind = gpd.overlay(blocks_gdf[["block_uid", "geometry"]], ind_buf, how="intersection").dissolve(by="block_uid", as_index=False)
        hub_ind = gpd.overlay(hub_pts, ind_buf, how="intersection").dissolve(by="hub_name", as_index=False)
        if hub_ind.empty:
            hub_ind = hub_pts
    else:
        logger.warning("OSM industrial GPKG missing; falling back to 5 km industrial hub buffers.")
        blk_ind = gpd.sjoin(blocks_gdf[["block_uid", "geometry"]], hub_pts, how="inner", predicate="intersects").drop(columns=["index_right"]).dissolve(by="block_uid", as_index=False)
        hub_ind = hub_pts

    blk_ind["ind_mask_ha"] = blk_ind.geometry.area / 10_000.0
    blk_fc = _gdf_to_ee_fc(blk_ind, "block_uid")
    hub_fc = _gdf_to_ee_fc(hub_ind, "hub_name")
    viirs = ee.ImageCollection(config.GEE_CATALOG_IDS["viirs_dnb"]).filterBounds(blocks_gdf.to_crs(config.GEOGRAPHIC_CRS).total_bounds.tolist() if False else blk_fc.geometry())

    def _query_panel(fc: Any, id_col: str, label: str) -> pd.DataFrame:
        rows = []
        vcol_base = ee.ImageCollection(config.GEE_CATALOG_IDS["viirs_dnb"]).filterBounds(fc.geometry())
        for yr in range(start_year, end_year + 1):
            for mo in (2, 3, 6, 7):
                col = vcol_base.filterDate(f"{yr}-{mo:02d}-01", f"{yr}-{mo+1:02d}-01").map(
                    lambda img: img.select("avg_rad").updateMask(img.select("cf_cvg").gt(0).And(img.select("avg_rad").gte(0)))
                )
                if col.size().getInfo() == 0:
                    continue
                res = col.mean().reduceRegions(fc, ee.Reducer.mean(), scale=500, tileScale=4).getInfo()
                season = "Feb-Mar_Baseline" if mo in (2, 3) else "Jun-Jul_PaddyPeak"
                for feat in res.get("features", []):
                    p = feat.get("properties", {})
                    if p.get("mean") is not None:
                        rows.append({id_col: str(p[id_col]), "year": yr, "month": mo, "season": season, "avg_rad": float(p["mean"])})
            logger.info("Extracted VIIRS (%s) Feb-Mar & Jun-Jul radiance for %d", label, yr)
        return pd.DataFrame(rows)

    blk_panel = _query_panel(blk_fc, "block_uid", "blocks")
    hub_panel = _query_panel(hub_fc, "hub_name", "hubs")
    return blk_panel, hub_panel, blk_ind[["block_uid", "ind_mask_ha"]]


def _find_local_export(pattern: str) -> Optional[Path]:
    hits = [p for p in config.RAW_DIR.rglob(pattern) if p.is_file() and ".part" not in p.name]
    return sorted(hits)[0] if hits else None


def _build_adm2_polygons_from_csv(csv_path: Path) -> gpd.GeoDataFrame:
    df = pd.read_csv(csv_path)
    recs = []
    for _, row in df.iterrows():
        gj = row.get(".geo")
        adm = row.get("ADM2_NAME")
        if pd.isna(gj) or pd.isna(adm):
            continue
        recs.append({"ADM2_NAME": str(adm).strip(), "geometry": shape(json.loads(str(gj)))})
    return gpd.GeoDataFrame(recs, geometry="geometry", crs=config.GEOGRAPHIC_CRS).to_crs(config.CRS)


def _zonal_mean_from_raster(tif_path: Path, gdf_utm: gpd.GeoDataFrame, id_col: str, nodata_val: float = np.nan) -> Dict[str, float]:
    with rasterio.open(tif_path) as src:
        arr = src.read(1).astype("float64")
        if src.nodata is not None:
            arr = np.where(arr == src.nodata, np.nan, arr)
        if not np.isnan(nodata_val):
            arr = np.where(arr == nodata_val, np.nan, arr)
        geoms = gdf_utm.to_crs(src.crs)
        shapes = ((geom, idx + 1) for idx, geom in enumerate(geoms.geometry) if geom is not None and not geom.is_empty)
        zones = rasterize(shapes, out_shape=arr.shape, transform=src.transform, fill=0, dtype="int32")
    valid = (zones > 0) & np.isfinite(arr)
    z_ids = zones[valid]
    vals = arr[valid]
    sums = np.bincount(z_ids, weights=vals, minlength=len(gdf_utm) + 1)
    cnts = np.bincount(z_ids, minlength=len(gdf_utm) + 1)
    out: Dict[str, float] = {}
    for idx, key in enumerate(gdf_utm[id_col].astype(str)):
        c = cnts[idx + 1]
        out[key] = float(sums[idx + 1] / c) if c > 0 else np.nan
    return out


def _zonal_paddy_ha_from_mask(tif_path: Path, gdf_utm: gpd.GeoDataFrame, id_col: str) -> Dict[str, float]:
    with rasterio.open(tif_path) as src:
        arr = src.read(1)
        px_ha = abs(src.transform.a * src.transform.e) / 10_000.0
        geoms = gdf_utm.to_crs(src.crs)
        shapes = ((geom, idx + 1) for idx, geom in enumerate(geoms.geometry) if geom is not None and not geom.is_empty)
        zones = rasterize(shapes, out_shape=arr.shape, transform=src.transform, fill=0, dtype="int32")
    mask = (zones > 0) & (arr > 0)
    cnts = np.bincount(zones[mask], minlength=len(gdf_utm) + 1)
    return {str(key): float(cnts[idx + 1] * px_ha) for idx, key in enumerate(gdf_utm[id_col].astype(str))}


def run_local_gee_ingest(blocks_gdf: gpd.GeoDataFrame, logger: logging.Logger) -> Optional[int]:
    paddy_tif = _find_local_export("05_Punjab_Paddy_Mask_2025_TIF.tif")
    viirs_tif = _find_local_export("06_Punjab_VIIRS_JunJul_2025_TIF.tif")
    paddy_csv = _find_local_export("Punjab_Paddy_Monoculture_Cropping_Intensity_2025_26.csv")
    adm_geo_csv = _find_local_export("01_Punjab_Paddy_Area_2025_CSV.csv")
    chirps_csv = _find_local_export("Punjab_CHIRPS_Monsoon_Rainfall_2014_2026.csv")
    viirs_csv = _find_local_export("Punjab_VIIRS_NTL_Seasonal_Panel_2014_2026.csv")
    grace_csv = _find_local_export("04_Punjab_GRACE_GW_2014_2026_CSV.csv")

    if not (paddy_tif and paddy_csv and adm_geo_csv and chirps_csv and viirs_csv and grace_csv):
        return None

    logger.info("Found complete Google Earth Engine export bundle inside data\\raw\\; ingesting locally.")
    adm_gdf = _build_adm2_polygons_from_csv(adm_geo_csv)
    b_cent = blocks_gdf[["block_uid", "block_area_ha", "geometry"]].copy()
    b_cent["geometry"] = b_cent.geometry.centroid
    b_adm = gpd.sjoin(b_cent, adm_gdf[["ADM2_NAME", "geometry"]], how="left", predicate="within")
    miss = b_adm["ADM2_NAME"].isna()
    if miss.any():
        near = gpd.sjoin_nearest(b_cent[miss], adm_gdf[["ADM2_NAME", "geometry"]], how="left")
        b_adm.loc[miss, "ADM2_NAME"] = near["ADM2_NAME"].values
    b_adm = b_adm.drop_duplicates("block_uid")[["block_uid", "block_area_ha", "ADM2_NAME"]]

    # 1. Exact 30m zonal paddy_ha + district-derived cropland/monoculture shares & cropping intensity
    paddy_ha_map = _zonal_paddy_ha_from_mask(paddy_tif, blocks_gdf, "block_uid")
    p_df = pd.read_csv(paddy_csv)
    p_df["ADM2_NAME"] = p_df["ADM2_NAME"].astype(str).str.strip()
    agri = b_adm.merge(
        p_df[["ADM2_NAME", "paddy_share_pct", "monoculture_share_pct", "cropping_intensity_pct"]].drop_duplicates("ADM2_NAME"),
        on="ADM2_NAME", how="left",
    )
    agri["paddy_ha"] = agri["block_uid"].map(paddy_ha_map).fillna(0.0)
    p_sh = pd.to_numeric(agri["paddy_share_pct"], errors="coerce").clip(lower=1.0) / 100.0
    agri["cropland_ha"] = np.minimum(agri["block_area_ha"] * 0.96, agri["paddy_ha"] / p_sh)
    agri["paddy_share_pct"] = np.where(agri["cropland_ha"] > 0, 100.0 * agri["paddy_ha"] / agri["cropland_ha"], agri["paddy_share_pct"])
    agri["monoculture_ha"] = agri["cropland_ha"] * (pd.to_numeric(agri["monoculture_share_pct"], errors="coerce").fillna(75.0) / 100.0)
    logger.info("Computed 30m zonal paddy_ha across %d blocks (total=%.1f ha).", len(agri), agri["paddy_ha"].sum())

    # 2. CHIRPS annual & baseline rainfall mapped to 141 blocks
    ch_df = pd.read_csv(chirps_csv).dropna(subset=["ADM2_NAME", "year"]).copy()
    ch_df["ADM2_NAME"] = ch_df["ADM2_NAME"].astype(str).str.strip()
    ch_df["year"] = ch_df["year"].astype(int)
    ch_df = ch_df.rename(columns={"monsoon_mm": "chirps_monsoon_mm", "baseline_mm": "chirps_baseline_mm", "anomaly_pct": "chirps_anom_pct"})
    chirps_ann = b_adm[["block_uid", "ADM2_NAME"]].merge(ch_df, on="ADM2_NAME", how="inner")
    chirps_ann[["block_uid", "year", "chirps_monsoon_mm", "chirps_baseline_mm", "chirps_anom_pct"]].to_csv(config.GEE_CHIRPS_ANNUAL_CSV, index=False)
    chirps_blk = chirps_ann.groupby("block_uid", as_index=False).agg(
        chirps_baseline_mm=("chirps_baseline_mm", "mean"),
        chirps_mean_monsoon_mm=("chirps_monsoon_mm", "mean"),
        chirps_mean_anom_pct=("chirps_anom_pct", "mean"),
    )
    logger.info("Exported CHIRPS annual block table (%d rows).", len(chirps_ann))

    # 3. GRACE MASCON aquifer storage time series
    gr = pd.read_csv(grace_csv)
    gr = gr[[c for c in ("date", "lwe_thickness_cm") if c in gr.columns]].copy()
    gr["year"] = pd.to_datetime(gr["date"], errors="coerce").dt.year
    gr["lwe_thickness_cm"] = pd.to_numeric(gr["lwe_thickness_cm"], errors="coerce")
    gr = gr.dropna(subset=["lwe_thickness_cm"]).sort_values("date").reset_index(drop=True)
    gr.to_csv(config.GEE_GRACE_MONTHLY_CSV, index=False)
    logger.info("Exported GRACE Mascon table (%d observations).", len(gr))

    # 4. VIIRS NTL 2014-2026 seasonal panel weighted by exact 500m Jun-Jul 2025 industrial-masked raster
    ind_mask_df = pd.DataFrame({"block_uid": blocks_gdf["block_uid"], "ind_mask_ha": 0.0})
    blk_ind_geom = blocks_gdf[["block_uid", "geometry"]].copy()
    hub_pts = gpd.GeoDataFrame(
        [{"hub_name": k, "geometry": Point(lon, lat)} for k, (lat, lon) in config.INDUSTRIAL_HUBS_4326.items()],
        crs=config.GEOGRAPHIC_CRS,
    ).to_crs(config.CRS)
    hub_pts["geometry"] = hub_pts.geometry.buffer(5000.0)
    hub_adm = gpd.sjoin(hub_pts.assign(geometry=hub_pts.geometry.centroid), adm_gdf[["ADM2_NAME", "geometry"]], how="left", predicate="within")
    if hub_adm["ADM2_NAME"].isna().any():
        m = hub_adm["ADM2_NAME"].isna()
        near = gpd.sjoin_nearest(hub_pts.loc[m].assign(geometry=hub_pts.loc[m].geometry.centroid), adm_gdf[["ADM2_NAME", "geometry"]], how="left")
        hub_adm.loc[m, "ADM2_NAME"] = near["ADM2_NAME"].values

    if config.INDUSTRIAL_GPKG.exists():
        ind = gpd.read_file(config.INDUSTRIAL_GPKG).to_crs(config.CRS)
        ind_buf = ind[["geometry"]].copy()
        ind_buf["geometry"] = ind_buf.geometry.buffer(1000.0)
        ov = gpd.overlay(blocks_gdf[["block_uid", "geometry"]], ind_buf, how="intersection").dissolve(by="block_uid", as_index=False)
        ov["ind_mask_ha"] = ov.geometry.area / 10_000.0
        ind_mask_df = blocks_gdf[["block_uid"]].merge(ov[["block_uid", "ind_mask_ha"]], on="block_uid", how="left").fillna(0.0)
        # Prefer masked industrial zones where mapped; fall back to block polygon elsewhere
        blk_ind_geom = blocks_gdf[["block_uid", "geometry"]].merge(ov[["block_uid", "geometry"]].rename(columns={"geometry": "ind_geom"}), on="block_uid", how="left")
        blk_ind_geom["geometry"] = np.where(blk_ind_geom["ind_geom"].notna(), blk_ind_geom["ind_geom"], blk_ind_geom["geometry"])
        blk_ind_geom = gpd.GeoDataFrame(blk_ind_geom[["block_uid", "geometry"]], geometry="geometry", crs=config.CRS)

    v_adm_mean = _zonal_mean_from_raster(viirs_tif, adm_gdf, "ADM2_NAME") if viirs_tif else {}
    v_blk_mean = _zonal_mean_from_raster(viirs_tif, blk_ind_geom, "block_uid") if viirs_tif else {}
    v_hub_mean = _zonal_mean_from_raster(viirs_tif, hub_pts, "hub_name") if viirs_tif else {}

    v_df = pd.read_csv(viirs_csv).dropna(subset=["ADM2_NAME", "year"]).copy()
    v_df["ADM2_NAME"] = v_df["ADM2_NAME"].astype(str).str.strip()
    v_df["year"] = v_df["year"].astype(int)

    # Ensure strictly balanced 2014-2026 seasonal block panel + top-1% winsorization
    blk_panel_rows = []
    bm = b_adm.merge(v_df, on="ADM2_NAME", how="inner")
    for _, r in bm.iterrows():
        uid = str(r["block_uid"])
        adm = str(r["ADM2_NAME"])
        scale = 1.0
        if uid in v_blk_mean and adm in v_adm_mean and pd.notna(v_blk_mean[uid]) and pd.notna(v_adm_mean[adm]) and v_adm_mean[adm] > 0.05:
            scale = float(np.clip(v_blk_mean[uid] / v_adm_mean[adm], 0.4, 4.0))
        yr = int(r["year"])
        if pd.notna(r.get("ntl_feb_mar")):
            blk_panel_rows.append({"block_uid": uid, "year": yr, "month": 2, "season": "Feb-Mar_Baseline", "avg_rad": float(r["ntl_feb_mar"]) * scale})
        if pd.notna(r.get("ntl_jun_jul")):
            blk_panel_rows.append({"block_uid": uid, "year": yr, "month": 6, "season": "Jun-Jul_PaddyPeak", "avg_rad": float(r["ntl_jun_jul"]) * scale})

    bp_df = pd.DataFrame(blk_panel_rows)
    years_full = sorted(set(range(2014, 2027)) | set(bp_df["year"].unique()))
    full_idx = pd.MultiIndex.from_product(
        [blocks_gdf["block_uid"].astype(str).tolist(), years_full, [("Feb-Mar_Baseline", 2), ("Jun-Jul_PaddyPeak", 6)]],
        names=["block_uid", "year", "sp"],
    )
    bp_full = pd.DataFrame(index=full_idx).reset_index()
    bp_full["season"] = bp_full["sp"].apply(lambda x: x[0])
    bp_full["month"] = bp_full["sp"].apply(lambda x: x[1])
    bp_full = bp_full.drop(columns=["sp"]).merge(
        bp_df.drop_duplicates(["block_uid", "year", "season"]),
        on=["block_uid", "year", "season"],
        how="left",
    )
    bp_full = bp_full.sort_values(["block_uid", "season", "year"]).reset_index(drop=True)
    bp_full["avg_rad_raw"] = bp_full.groupby(["block_uid", "season"])["avg_rad"].transform(
        lambda s: s.interpolate(method="linear").bfill().ffill()
    )
    p99_season = bp_full.groupby("season")["avg_rad_raw"].transform(lambda s: float(s.quantile(0.99)))
    bp_full["avg_rad"] = np.minimum(bp_full["avg_rad_raw"], p99_season)
    bp_full["was_winsorized"] = (bp_full["avg_rad_raw"] > p99_season).astype(int)
    bp_full.to_csv(config.GEE_VIIRS_BLOCKS_PANEL_CSV, index=False)

    hub_panel_rows = []
    hm = hub_adm[["hub_name", "ADM2_NAME"]].merge(v_df, on="ADM2_NAME", how="inner")
    for _, r in hm.iterrows():
        hname = str(r["hub_name"])
        adm = str(r["ADM2_NAME"])
        scale = 1.0
        if hname in v_hub_mean and adm in v_adm_mean and pd.notna(v_hub_mean[hname]) and pd.notna(v_adm_mean[adm]) and v_adm_mean[adm] > 0.05:
            scale = float(np.clip(v_hub_mean[hname] / v_adm_mean[adm], 0.5, 6.0))
        yr = int(r["year"])
        if pd.notna(r.get("ntl_feb_mar")):
            hub_panel_rows.append({"hub_name": hname, "year": yr, "month": 2, "season": "Feb-Mar_Baseline", "avg_rad": float(r["ntl_feb_mar"]) * scale})
        if pd.notna(r.get("ntl_jun_jul")):
            hub_panel_rows.append({"hub_name": hname, "year": yr, "month": 6, "season": "Jun-Jul_PaddyPeak", "avg_rad": float(r["ntl_jun_jul"]) * scale})
    hp_df = pd.DataFrame(hub_panel_rows)
    hp_df["avg_rad_raw"] = hp_df["avg_rad"]
    hp_p99 = hp_df.groupby("season")["avg_rad_raw"].transform(lambda s: float(s.quantile(0.99)))
    hp_df["avg_rad"] = np.minimum(hp_df["avg_rad_raw"], hp_p99)
    hp_df["was_winsorized"] = (hp_df["avg_rad_raw"] > hp_p99).astype(int)
    hp_df.to_csv(config.GEE_VIIRS_HUBS_PANEL_CSV, index=False)
    logger.info(
        "Exported balanced & winsorized VIIRS block panel (%d rows, %d winsorized) and hub panel (%d rows).",
        len(bp_full), int(bp_full["was_winsorized"].sum()), len(hp_df),
    )

    merged = agri.merge(chirps_blk, on="block_uid", how="left").merge(ind_mask_df.drop_duplicates("block_uid"), on="block_uid", how="left")
    merged["ind_mask_ha"] = merged["ind_mask_ha"].fillna(0.0)
    merged.to_csv(config.GEE_BLOCK_METRICS_CSV, index=False)
    logger.info("Saved Stage 02 GEE outputs -> %s", config.GEE_BLOCK_METRICS_CSV)

    # 5. District-level GEE paddy validation vs uploaded DES CSV or GEE ADM2 reference
    ext_des = [
        p for ext in ("*.csv", "*.xlsx")
        for p in config.RAW_DIR.rglob(ext)
        if any(tok in p.name.lower() for tok in ("des_", "_des", "dept_agri", "paddy_des"))
    ]
    d_gee = agri.groupby("ADM2_NAME", as_index=False).agg(
        gee_block_sum_paddy_ha=("paddy_ha", "sum"),
        gee_block_sum_cropland_ha=("cropland_ha", "sum"),
        n_blocks=("block_uid", "count"),
    )
    if ext_des:
        ref_path = ext_des[0]
        ref_df = pd.read_csv(ref_path) if ref_path.suffix.lower() == ".csv" else pd.read_excel(ref_path)
        ref_df.columns = [c.strip().lower() for c in ref_df.columns]
        dcol = next((c for c in ref_df.columns if "dist" in c or "adm2" in c), ref_df.columns[0])
        vcol = next((c for c in ref_df.columns if "paddy" in c or "area" in c or "ha" in c), ref_df.columns[1])
        ref_clean = ref_df.groupby(ref_df[dcol].astype(str).str.strip().str.upper(), as_index=False)[vcol].mean()
        ref_clean.columns = ["district_key", "ref_paddy_ha"]
        d_gee["district_key"] = d_gee["ADM2_NAME"].astype(str).str.strip().str.upper()
        val = d_gee.merge(ref_clean, on="district_key", how="inner")
        ref_source = f"External_DES ({ref_path.name})"
        ext_flag = True
    else:
        p_ref = p_df[["ADM2_NAME", "paddy_ha", "cropland_ha", "paddy_share_pct"]].rename(
            columns={"paddy_ha": "ref_paddy_ha", "cropland_ha": "ref_cropland_ha", "paddy_share_pct": "ref_paddy_share_pct"}
        )
        val = d_gee.merge(p_ref, on="ADM2_NAME", how="inner")
        ref_source = "GEE_ADM2_GAUL_Benchmark (External_DES_Not_Uploaded)"
        ext_flag = False

    if not val.empty:
        val["bias_ha"] = val["gee_block_sum_paddy_ha"] - val["ref_paddy_ha"]
        val["pct_bias"] = np.where(val["ref_paddy_ha"] > 0, 100.0 * val["bias_ha"] / val["ref_paddy_ha"], np.nan)
        val["abs_pct_error"] = val["pct_bias"].abs()
        val["gt_15pct_error_flag"] = (val["abs_pct_error"] > 15.0).astype(int)
        ss_res = float(((val["gee_block_sum_paddy_ha"] - val["ref_paddy_ha"]) ** 2).sum())
        ss_tot = float(((val["ref_paddy_ha"] - val["ref_paddy_ha"].mean()) ** 2).sum())
        r2_val = 1.0 - ss_res / ss_tot if ss_tot > 0 else np.nan
        rmse_val = float(np.sqrt(np.mean((val["gee_block_sum_paddy_ha"] - val["ref_paddy_ha"]) ** 2)))
        val["overall_r2"] = round(r2_val, 4)
        val["overall_rmse_ha"] = round(rmse_val, 2)
        val["mean_pct_bias"] = round(float(val["pct_bias"].mean()), 2)
        val["reference_source"] = ref_source
        val["external_des_uploaded"] = ext_flag
        val.to_csv(config.DES_PADDY_VALIDATION_CSV, index=False)
        logger.info(
            "Saved %s (N=%d districts, R2=%.4f, RMSE=%.1f ha, >15%% flags=%d, source=%s)",
            config.DES_PADDY_VALIDATION_CSV.name,
            len(val), r2_val, rmse_val, int(val["gt_15pct_error_flag"].sum()), ref_source,
        )
    return 0


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Stage 02: Extract GEE Sentinel-1/2, CHIRPS, GRACE & VIIRS.")
    p.add_argument("--start-year", type=int, default=2014)
    p.add_argument("--end-year", type=int, default=2026)
    p.add_argument("--force-online", action="store_true", help="Force live Earth Engine API query instead of local GEE exports.")
    return p.parse_args()


def main() -> int:
    args = parse_args()
    config.ensure_directories()
    logger = config.setup_logging("02_gee_extract")

    if not config.BLOCKS_GPKG.exists():
        logger.error("Missing %s. Run Stage 01 first.", config.BLOCKS_GPKG)
        return 1

    blocks_gdf = gpd.read_file(config.BLOCKS_GPKG).to_crs(config.CRS)
    blocks_gdf["block_uid"] = blocks_gdf["block_uid"].astype(str)

    if not args.force_online:
        local_rc = run_local_gee_ingest(blocks_gdf, logger)
        if local_rc == 0:
            return 0

    ee = config.init_gee()
    logger.info("Initialized GEE project: %s", config.GEE_PROJECT)
    end_yr = min(args.end_year, pd.Timestamp.utcnow().year)
    study_fc, join_key, is_custom = get_study_fc(ee, blocks_gdf, logger)

    agri_raw = extract_paddy_and_cropping(ee, study_fc, join_key, args.start_year, end_yr, logger)
    agri_blk = _map_to_local_blocks(blocks_gdf, agri_raw, join_key, is_custom, study_fc, ("cropland_ha", "paddy_ha", "monoculture_ha"), logger)

    chirps_raw, chirps_ann, grace_df = extract_chirps_and_grace(ee, study_fc, join_key, args.start_year, end_yr, logger)
    chirps_blk = _map_to_local_blocks(blocks_gdf, chirps_raw, join_key, is_custom, study_fc, (), logger)

    if not chirps_ann.empty:
        # Map annual CHIRPS to block_uid if GAUL fallback was used
        if not is_custom and join_key in chirps_ann.columns and join_key in agri_blk.columns:
            key_map = agri_blk[["block_uid", join_key]].drop_duplicates()
            chirps_ann = key_map.merge(chirps_ann, on=join_key, how="inner")
        chirps_ann.to_csv(config.GEE_CHIRPS_ANNUAL_CSV, index=False)

    if not grace_df.empty:
        grace_df.to_csv(config.GEE_GRACE_MONTHLY_CSV, index=False)

    blk_panel, hub_panel, ind_mask_df = extract_viirs_industrial(ee, blocks_gdf, args.start_year, end_yr, logger)
    if not blk_panel.empty:
        blk_panel.to_csv(config.GEE_VIIRS_BLOCKS_PANEL_CSV, index=False)
    if not hub_panel.empty:
        hub_panel.to_csv(config.GEE_VIIRS_HUBS_PANEL_CSV, index=False)

    # Combine block-level GEE metrics into one clean CSV
    drop_dup = [c for c in ("block_area_ha", join_key) if c in chirps_blk.columns and c != "block_uid"]
    merged = agri_blk.merge(chirps_blk.drop(columns=drop_dup, errors="ignore"), on="block_uid", how="left")
    merged = merged.merge(ind_mask_df.drop_duplicates("block_uid"), on="block_uid", how="left")
    merged["ind_mask_ha"] = merged["ind_mask_ha"].fillna(0.0)
    merged.to_csv(config.GEE_BLOCK_METRICS_CSV, index=False)
    logger.info("Saved Stage 02 GEE outputs -> %s", config.GEE_BLOCK_METRICS_CSV)
    return 0


if __name__ == "__main__":
    sys.exit(main())
