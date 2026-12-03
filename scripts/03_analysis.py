#!/usr/bin/env python3
"""
Stage 03: Proximity, Growth, Subsidy Disaggregation & Spatial Econometrics
==========================================================================
Project Root: C:\\Users\\gkd\\Downloads\\punjab_project

Modules:
  1. CGWB Ordinary Kriging / IDW groundwater interpolation + GWSI
  2. Euclidean Proximity Analysis (EPSG:32643) to substations (66-400 kV), NH-44/rail,
     and 6 industrial hubs + Multi-Buffer Hub Rings (0-2, 2-5, 5-10 km)
  3. Growth, Agro-Climatic Zonal & Mann-Kendall Rainfall-Decoupling Trends (H1, H2)
  4. Physics-Weighted AP Subsidy Disaggregation (₹7,715 cr) + ICRIER 50:50 Policy
     Simulation & 3x3 Sensitivity Matrix (H4)
  5. Spatial Weights (Queen + KNN6), Global Moran's I, Bivariate LISA, OLS/SLM/SEM
     (spreg) & Two-Way Panel Fixed Effects (linearmodels) (H2, H3)
"""

from __future__ import annotations

import json
import logging
import re
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import geopandas as gpd
import numpy as np
import pandas as pd
import pymannkendall as mk
from esda.moran import Moran, Moran_BV, Moran_Local_BV
from libpysal.weights import KNN, Queen, attach_islands
from linearmodels.panel import PanelOLS
from scipy import stats
from scipy.linalg import LinAlgError, solve
from scipy.spatial.distance import cdist
from shapely.geometry import LineString, Point
from spreg import ML_Error, ML_Lag, OLS
from statsmodels.stats.outliers_influence import variance_inflation_factor

BASE_DIR = Path(r"C:\Users\gkd\Downloads\punjab_project")
if str(BASE_DIR) not in sys.path:
    sys.path.insert(0, str(BASE_DIR))

import config  # noqa: E402

KANDI_DISTRICTS = {
    "PATHANKOT", "GURDASPUR", "HOSHIARPUR", "RUPNAGAR", "ROPAR",
    "SAS NAGAR", "SAHIBZADA AJIT SINGH NAGAR", "MOHALI", "SBS NAGAR",
    "SHAHID BHAGAT SINGH NAGAR", "NAWANSHAHR",
}
SOUTHWEST_DISTRICTS = {
    "FAZILKA", "FIROZPUR", "FEROZEPUR", "FARIDKOT", "MUKTSAR",
    "SRI MUKTSAR SAHIB", "BATHINDA", "MANSA",
}
LISA_LABELS = {1: "High-High", 2: "Low-High", 3: "Low-Low", 4: "High-Low"}


# ---------------------------------------------------------------------------
# 1. CGWB Interpolation (Ordinary Kriging with IDW Fallback)
# ---------------------------------------------------------------------------
def _ordinary_kriging(obs_xy: np.ndarray, obs_vals: np.ndarray, pred_xy: np.ndarray) -> np.ndarray:
    n = len(obs_xy)
    d_obs = cdist(obs_xy, obs_xy)
    rng = max(float(np.percentile(d_obs[d_obs > 0], 75)) if n > 2 else 50000.0, 10_000.0)
    sill = max(float(np.var(obs_vals)), 1e-3)
    nugget = 0.25 * sill

    def _gamma(h: np.ndarray) -> np.ndarray:
        hr = np.minimum(h / rng, 1.0)
        g = nugget + (sill - nugget) * (1.5 * hr - 0.5 * (hr ** 3))
        g[h == 0] = 0.0
        return g

    K = np.ones((n + 1, n + 1), dtype=float)
    K[:n, :n] = _gamma(d_obs)
    K[n, n] = 0.0
    np.fill_diagonal(K[:n, :n], 1e-6)
    rhs = np.ones((n + 1, len(pred_xy)), dtype=float)
    rhs[:n, :] = _gamma(cdist(obs_xy, pred_xy))
    weights = solve(K, rhs)
    return np.dot(obs_vals, weights[:n, :])


def _idw(obs_xy: np.ndarray, obs_vals: np.ndarray, pred_xy: np.ndarray, k: int = 8) -> np.ndarray:
    dists = cdist(pred_xy, obs_xy)
    preds = np.zeros(len(pred_xy), dtype=float)
    ke = min(k, len(obs_vals))
    for i in range(len(pred_xy)):
        idx = np.argsort(dists[i])[:ke]
        d = dists[i, idx]
        preds[i] = float(obs_vals[idx[np.argmin(d)]]) if np.any(d < 1e-6) else float(np.sum((1.0 / (d ** 2)) * obs_vals[idx]) / np.sum(1.0 / (d ** 2)))
    return preds


def assign_groundwater_and_gwsi(blocks: gpd.GeoDataFrame, logger: logging.Logger) -> gpd.GeoDataFrame:
    out = blocks.copy()
    if not config.CGWB_STATIONS_GPKG.exists():
        logger.warning("CGWB stations missing; defaulting mean_gwl_m=18.0 m.")
        out["mean_gwl_m"] = 18.0
        out["depletion_slope_m_yr"] = np.nan
        out["gwsi_score"] = 50.0
        return out

    st = gpd.read_file(config.CGWB_STATIONS_GPKG).to_crs(config.CRS)
    cent = out.geometry.centroid
    pred_xy = np.column_stack([cent.x.values, cent.y.values])

    for col in ("mean_gwl_m", "depletion_slope_m_yr"):
        valid = st[st[col].notna()].copy()
        if valid.empty:
            out[col] = np.nan
            continue
        obs_xy = np.column_stack([valid.geometry.x.values, valid.geometry.y.values])
        vals = valid[col].astype(float).values
        try:
            out[col] = _ordinary_kriging(obs_xy, vals, pred_xy) if len(valid) >= 12 else _idw(obs_xy, vals, pred_xy)
        except LinAlgError:
            out[col] = _idw(obs_xy, vals, pred_xy)

    out["mean_gwl_m"] = out["mean_gwl_m"].fillna(out["mean_gwl_m"].median()).clip(lower=3.0)

    def _mm(s: pd.Series) -> pd.Series:
        s_n = pd.to_numeric(s, errors="coerce")
        lo, hi = s_n.min(), s_n.max()
        return pd.Series(0.5, index=s.index) if (pd.isna(lo) or pd.isna(hi) or hi == lo) else (s_n - lo) / (hi - lo)

    out["gwsi_score"] = 100.0 * (0.60 * _mm(out["mean_gwl_m"]) + 0.40 * _mm(out["depletion_slope_m_yr"].fillna(0.0)))
    logger.info("Assigned CGWB interpolated GWL & GWSI across %d blocks.", len(out))
    return out


# ---------------------------------------------------------------------------
# 2. Proximity Analysis (EPSG:32643) & Multi-Buffer Hub Rings
# ---------------------------------------------------------------------------
def _get_high_voltage_substations() -> gpd.GeoDataFrame:
    if not config.SUBSTATIONS_GPKG.exists():
        return gpd.GeoDataFrame(geometry=[], crs=config.CRS)
    subs = gpd.read_file(config.SUBSTATIONS_GPKG).to_crs(config.CRS)
    if "voltage" in subs.columns:
        hv = subs[subs["voltage"].astype(str).str.contains(r"66000|132000|220000|400000|66|132|220|400", na=False)]
        if len(hv) >= 10:
            subs = hv.copy()
    subs["geometry"] = subs.geometry.centroid
    return subs


def _get_corridor_union() -> Any:
    if config.ROADS_RAIL_GPKG.exists():
        rr = gpd.read_file(config.ROADS_RAIL_GPKG).to_crs(config.CRS)
        if not rr.empty:
            return rr.geometry.unary_union
    nh44 = LineString([(76.78, 30.38), (76.59, 30.48), (76.31, 30.67), (75.86, 30.90), (75.58, 31.33), (74.87, 31.63)])
    nh1a = LineString([(75.58, 31.33), (75.65, 31.82), (75.65, 32.27)])
    return gpd.GeoSeries([nh44, nh1a], crs=config.GEOGRAPHIC_CRS).to_crs(config.CRS).unary_union


def compute_proximity_features(blocks: gpd.GeoDataFrame, logger: logging.Logger) -> gpd.GeoDataFrame:
    out = blocks.copy()
    cents = out.geometry.centroid
    subs = _get_high_voltage_substations()
    corridor_geom = _get_corridor_union()

    hub_names = list(config.INDUSTRIAL_HUBS_4326.keys())
    hub_pts = gpd.GeoSeries(
        [Point(lon, lat) for lat, lon in config.INDUSTRIAL_HUBS_4326.values()],
        crs=config.GEOGRAPHIC_CRS,
    ).to_crs(config.CRS)

    # Nearest substation distance (km)
    if not subs.empty:
        sub_xy = np.column_stack([subs.geometry.x.values, subs.geometry.y.values])
        blk_xy = np.column_stack([cents.x.values, cents.y.values])
        out["dist_substation_km"] = cdist(blk_xy, sub_xy).min(axis=1) / 1000.0
    else:
        out["dist_substation_km"] = np.nan

    # Nearest NH-44 / major highway / rail distance (km)
    out["dist_nh44_rail_km"] = cents.distance(corridor_geom) / 1000.0
    out["log_dist_nh44_rail_km"] = np.log1p(out["dist_nh44_rail_km"])
    out["log_dist_substation_km"] = np.log1p(out["dist_substation_km"].fillna(out["dist_substation_km"].median()))

    # Nearest major industrial hub
    hub_xy = np.column_stack([hub_pts.x.values, hub_pts.y.values])
    blk_xy = np.column_stack([cents.x.values, cents.y.values])
    hub_dists = cdist(blk_xy, hub_xy) / 1000.0
    out["dist_hub_km"] = hub_dists.min(axis=1)
    out["log_dist_hub_km"] = np.log1p(out["dist_hub_km"])
    out["nearest_hub_name"] = [hub_names[int(i)] for i in hub_dists.argmin(axis=1)]

    # Industrial zone centroid proximity export
    if config.INDUSTRIAL_GPKG.exists():
        ind = gpd.read_file(config.INDUSTRIAL_GPKG).to_crs(config.CRS)
        ic = ind.geometry.centroid
        ind_xy = np.column_stack([ic.x.values, ic.y.values])
        ind["dist_nh44_rail_km"] = ic.distance(corridor_geom) / 1000.0
        ind["dist_hub_km"] = cdist(ind_xy, hub_xy).min(axis=1)
        if not subs.empty:
            sub_xy = np.column_stack([subs.geometry.x.values, subs.geometry.y.values])
            ind["dist_substation_km"] = cdist(ind_xy, sub_xy).min(axis=1) / 1000.0
        ind.to_file(config.IND_ZONES_ANALYSIS_GPKG, driver="GPKG")

    logger.info("Computed proximity metrics (substations, NH-44/rail, 6 industrial hubs).")
    return out


def compute_hub_ring_buffers(blocks: gpd.GeoDataFrame, hub_viirs: pd.DataFrame, logger: logging.Logger) -> pd.DataFrame:
    subs = _get_high_voltage_substations()
    rings = [(0, 2000, "0-2 km"), (2000, 5000, "2-5 km"), (5000, 10000, "5-10 km")]
    rows = []

    for hub_name, (lat, lon) in config.INDUSTRIAL_HUBS_4326.items():
        pt = gpd.GeoSeries([Point(lon, lat)], crs=config.GEOGRAPHIC_CRS).to_crs(config.CRS).iloc[0]
        h_anom = np.nan
        h_cagr = np.nan
        if not hub_viirs.empty and "hub_name" in hub_viirs.columns:
            m = hub_viirs[hub_viirs["hub_name"] == hub_name]
            if not m.empty:
                h_anom = float(m["viirs_junjul_anom"].iloc[0])
                h_cagr = float(m["viirs_ntl_cagr_pct"].iloc[0])

        for r_in, r_out, lbl in rings:
            ring_geom = pt.buffer(r_out) if r_in == 0 else pt.buffer(r_out).difference(pt.buffer(r_in))
            ring_km2 = ring_geom.area / 1e6
            ring_gdf = gpd.GeoDataFrame({"ring": [lbl], "geometry": [ring_geom]}, crs=config.CRS)
            inter = gpd.overlay(
                blocks[["block_uid", "paddy_share_pct", "mean_gwl_m", "ap_subsidy_rs_per_paddy_ha", "viirs_junjul_anom", "geometry"]],
                ring_gdf, how="intersection",
            )
            if inter.empty:
                continue
            inter["wt"] = inter.geometry.area

            def _wm(c: str) -> float:
                if c not in inter.columns or inter[c].isna().all():
                    return float("nan")
                v = inter[inter[c].notna()]
                return float(np.average(v[c], weights=v["wt"])) if not v.empty else float("nan")

            n_sub = int(subs.within(ring_geom).sum()) if not subs.empty else 0
            rows.append({
                "hub_name": hub_name, "ring": lbl, "ring_area_km2": float(ring_km2),
                "paddy_share_pct": _wm("paddy_share_pct"), "mean_gwl_m": _wm("mean_gwl_m"),
                "ap_subsidy_rs_per_paddy_ha": _wm("ap_subsidy_rs_per_paddy_ha"),
                "substation_count": n_sub,
                "substation_density_per_100km2": 100.0 * n_sub / ring_km2 if ring_km2 > 0 else 0.0,
                "viirs_junjul_anom": h_anom if pd.notna(h_anom) else _wm("viirs_junjul_anom"),
                "viirs_ntl_cagr_pct": h_cagr,
            })

    df = pd.DataFrame(rows)
    df.to_csv(config.OUTPUT_TABLES / "industrial_hub_buffers.csv", index=False)
    logger.info("Saved multi-buffer hub rings (%d rows).", len(df))
    return df


# ---------------------------------------------------------------------------
# 3. Growth, Agro-Climatic Zones & Mann-Kendall Trends
# ---------------------------------------------------------------------------
def compute_viirs_summary(panel_df: pd.DataFrame, id_col: str) -> pd.DataFrame:
    if panel_df.empty:
        return pd.DataFrame(columns=[id_col])
    seas = (
        panel_df.groupby([id_col, "year", "season"], as_index=False)["avg_rad"].mean()
        .pivot(index=[id_col, "year"], columns="season", values="avg_rad").reset_index()
    )
    for col in ("Feb-Mar_Baseline", "Jun-Jul_PaddyPeak"):
        if col not in seas.columns:
            seas[col] = np.nan
    seas["anom_yr"] = seas["Jun-Jul_PaddyPeak"] - seas["Feb-Mar_Baseline"]

    recs = []
    for eid, grp in seas.groupby(id_col):
        gc = grp.dropna(subset=["Feb-Mar_Baseline"]).sort_values("year")
        cagr, r0, r1 = np.nan, np.nan, np.nan
        if len(gc) >= 2:
            y0, y1 = int(gc["year"].iloc[0]), int(gc["year"].iloc[-1])
            r0, r1 = float(gc["Feb-Mar_Baseline"].iloc[0]), float(gc["Feb-Mar_Baseline"].iloc[-1])
            if r0 > 0.05 and r1 > 0.0 and y1 > y0:
                cagr = 100.0 * ((r1 / r0) ** (1.0 / (y1 - y0)) - 1.0)
        mf = float(grp["Feb-Mar_Baseline"].mean())
        mj = float(grp["Jun-Jul_PaddyPeak"].mean())
        anom = float(grp["anom_yr"].mean())
        recs.append({
            id_col: str(eid), "viirs_rad_2014": r0, "viirs_rad_latest": r1,
            "viirs_febmar_mean": mf, "viirs_junjul_mean": mj,
            "viirs_ntl_cagr_pct": cagr, "viirs_junjul_anom": anom,
            "viirs_junjul_anom_pct": (100.0 * anom / mf) if (pd.notna(mf) and mf > 0.05) else np.nan,
        })
    return pd.DataFrame(recs)


def assign_agro_zone(gdf: gpd.GeoDataFrame) -> pd.Series:
    cents = gdf.to_crs(config.GEOGRAPHIC_CRS).geometry.centroid
    zones = []
    for (_, r), pt in zip(gdf.iterrows(), cents):
        d = str(r.get("district_name", "")).upper().strip()
        if any(k in d for k in KANDI_DISTRICTS) or (pt.y >= 31.7 and pt.x >= 75.4):
            zones.append("Kandi Belt")
        elif any(s in d for s in SOUTHWEST_DISTRICTS) or (pt.y <= 30.6 and pt.x <= 75.3):
            zones.append("Southwestern Belt")
        else:
            zones.append("Central Plains")
    return pd.Series(zones, index=gdf.index)


def run_trends_and_zonal(blocks: gpd.GeoDataFrame, logger: logging.Logger) -> pd.DataFrame:
    # Agro-climatic zonal tests
    zrows = []
    for m in [c for c in ("paddy_share_pct", "mean_gwl_m", "ap_subsidy_rs_per_paddy_ha", "viirs_ntl_cagr_pct") if c in blocks.columns]:
        grps = [blocks.loc[blocks["agro_zone"] == z, m].dropna().values for z in ("Central Plains", "Southwestern Belt", "Kandi Belt")]
        vg = [g for g in grps if len(g) >= 2]
        if len(vg) < 2:
            continue
        kw_h, kw_p = stats.kruskal(*vg)
        f_s, f_p = stats.f_oneway(*vg)
        for z in ("Central Plains", "Southwestern Belt", "Kandi Belt"):
            v = blocks.loc[blocks["agro_zone"] == z, m].dropna()
            zrows.append({"metric": m, "agro_zone": z, "n_blocks": int(len(v)), "mean": float(v.mean()) if not v.empty else np.nan, "median": float(v.median()) if not v.empty else np.nan, "kruskal_H": float(kw_h), "kruskal_p": float(kw_p), "anova_F": float(f_s), "anova_p": float(f_p)})
    pd.DataFrame(zrows).to_csv(config.OUTPUT_TABLES / "agro_climatic_zonal_stats.csv", index=False)

    # CHIRPS vs CGWB annual decoupling table
    cgwb_ann = pd.read_csv(config.CGWB_ANNUAL_STATE_CSV) if config.CGWB_ANNUAL_STATE_CSV.exists() else pd.DataFrame()
    chirps_ann = pd.read_csv(config.GEE_CHIRPS_ANNUAL_CSV) if config.GEE_CHIRPS_ANNUAL_CSV.exists() else pd.DataFrame()
    dec = pd.DataFrame()
    if not chirps_ann.empty:
        ca = chirps_ann.groupby("year", as_index=False).agg(chirps_monsoon_mm=("chirps_monsoon_mm", "mean"), chirps_anom_pct=("chirps_anom_pct", "mean"))
        dec = ca.merge(cgwb_ann, on="year", how="outer").sort_values("year") if not cgwb_ann.empty else ca
    elif not cgwb_ann.empty:
        dec = cgwb_ann.sort_values("year")
    if not dec.empty:
        dec.to_csv(config.OUTPUT_TABLES / "chirps_gwl_annual.csv", index=False)

    # Mann-Kendall & Partial Correlation (H1)
    def _mk(s: pd.Series, name: str) -> Dict[str, Any]:
        sc = pd.to_numeric(s, errors="coerce").dropna()
        if len(sc) < 4:
            return {"series": name, "n": len(sc), "trend": "insufficient_n", "tau": np.nan, "p_value": np.nan, "sens_slope": np.nan}
        r = mk.original_test(sc.values)
        return {"series": name, "n": int(len(sc)), "trend": r.trend, "tau": float(r.Tau), "p_value": float(r.p), "sens_slope": float(r.slope)}

    trows = []
    if not dec.empty:
        if "mean_gwl_m" in dec.columns:
            trows.append(_mk(dec["mean_gwl_m"], "CGWB_Mean_GWL_m"))
        if "chirps_anom_pct" in dec.columns:
            trows.append(_mk(dec["chirps_anom_pct"], "CHIRPS_Monsoon_Anomaly_pct"))
    if config.GEE_GRACE_MONTHLY_CSV.exists():
        gr = pd.read_csv(config.GEE_GRACE_MONTHLY_CSV).sort_values("date")
        trows.append(_mk(gr["lwe_thickness_cm"], "GRACE_LWE_Thickness_cm"))
    if config.GEE_VIIRS_HUBS_PANEL_CSV.exists():
        vh = pd.read_csv(config.GEE_VIIRS_HUBS_PANEL_CSV)
        trows.append(_mk(vh[vh["season"] == "Feb-Mar_Baseline"].groupby("year")["avg_rad"].mean().sort_index(), "VIIRS_FebMar_Baseline"))
        trows.append(_mk(vh[vh["season"] == "Jun-Jul_PaddyPeak"].groupby("year")["avg_rad"].mean().sort_index(), "VIIRS_JunJul_Peak"))

    for gv in ("mean_gwl_m", "depletion_slope_m_yr"):
        req = [c for c in (gv, "paddy_share_pct", "chirps_mean_anom_pct") if c in blocks.columns]
        if len(req) == 3:
            sub = blocks[req].dropna()
            if len(sub) >= 10:
                Z = np.column_stack([np.ones(len(sub)), sub["chirps_mean_anom_pct"].values])
                rx = sub["paddy_share_pct"].values - Z @ np.linalg.lstsq(Z, sub["paddy_share_pct"].values, rcond=None)[0]
                ry = sub[gv].values - Z @ np.linalg.lstsq(Z, sub[gv].values, rcond=None)[0]
                rp, pp = stats.pearsonr(rx, ry)
                trows.append({"series": f"PartialCorr_{gv}_vs_paddy_share_ctrl_CHIRPS", "n": int(len(sub)), "trend": "positive" if rp > 0 else "negative", "tau": float(rp), "p_value": float(pp), "sens_slope": np.nan})

    tdf = pd.DataFrame(trows)
    tdf.to_csv(config.OUTPUT_TABLES / "mann_kendall_trends.csv", index=False)
    logger.info("Saved Mann-Kendall & H1 decoupling diagnostics.")
    return tdf


# ---------------------------------------------------------------------------
# 4. Subsidy Disaggregation & ICRIER 50:50 Simulation
# ---------------------------------------------------------------------------
def simulate_icrier(df: pd.DataFrame, bm: Dict[str, Any], div_rate: float = 0.30, inc_rs_ha: float = 35000.0) -> Tuple[pd.DataFrame, Dict[str, float]]:
    out = df.copy()
    pmask = out["paddy_ha"].fillna(0.0) > 0
    thresh = float(out.loc[pmask, "ap_subsidy_rs_per_paddy_ha"].quantile(0.75)) if pmask.any() else 0.0
    elig = pmask & (out["ap_subsidy_rs_per_paddy_ha"] >= thresh)

    out["is_priority_block"] = elig.astype(int)
    out["diverted_paddy_ha"] = np.where(elig, div_rate * out["paddy_ha"], 0.0)
    out["gw_saved_mcm"] = (out["diverted_paddy_ha"] * float(bm["water_saved_m3_per_ha"])) / 1e6
    div_frac = np.where(out["paddy_ha"] > 0, out["diverted_paddy_ha"] / out["paddy_ha"], 0.0)
    out["power_saved_mu"] = out["ap_power_mu"].fillna(0.0) * div_frac * float(bm["paddy_power_share"])
    out["state_power_subsidy_saved_cr"] = out["power_saved_mu"] * float(bm["acos_rs_per_kwh"]) / 10.0
    out["total_incentive_cost_cr"] = (out["diverted_paddy_ha"] * inc_rs_ha) / 1e7
    out["state_share_cost_cr"] = out["total_incentive_cost_cr"] * float(bm["icrier_centre_state_split"])
    out["net_state_fiscal_impact_cr"] = out["state_power_subsidy_saved_cr"] - out["state_share_cost_cr"]
    out["gw_saved_mcm_per_cr"] = np.where(out["state_share_cost_cr"] > 0, out["gw_saved_mcm"] / out["state_share_cost_cr"], 0.0)

    summ = {
        "diversion_rate": div_rate, "incentive_rs_per_ha": inc_rs_ha,
        "priority_blocks_n": int(out["is_priority_block"].sum()),
        "diverted_paddy_ha": float(out["diverted_paddy_ha"].sum()),
        "gw_saved_mcm": float(out["gw_saved_mcm"].sum()),
        "power_saved_mu": float(out["power_saved_mu"].sum()),
        "state_power_subsidy_saved_cr": float(out["state_power_subsidy_saved_cr"].sum()),
        "state_share_cost_cr": float(out["state_share_cost_cr"].sum()),
        "net_state_fiscal_impact_cr": float(out["net_state_fiscal_impact_cr"].sum()),
    }
    summ["gw_saved_mcm_per_cr"] = summ["gw_saved_mcm"] / summ["state_share_cost_cr"] if summ["state_share_cost_cr"] > 0 else 0.0
    return out, summ


# ---------------------------------------------------------------------------
# 5. Spatial Autocorrelation & Econometrics
# ---------------------------------------------------------------------------
def build_weights(gdf: gpd.GeoDataFrame) -> Tuple[Any, Any]:
    wq = Queen.from_dataframe(gdf, use_index=False)
    if wq.islands:
        wq = attach_islands(wq, KNN.from_dataframe(gdf, k=1, use_index=False))
    wq.transform = "r"
    wk = KNN.from_dataframe(gdf, k=min(6, len(gdf) - 1), use_index=False)
    wk.transform = "r"
    return wq, wk


def run_spatial_and_econometrics(blocks: gpd.GeoDataFrame, logger: logging.Logger) -> Tuple[gpd.GeoDataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    out = blocks.copy().reset_index(drop=True)
    wq, _ = build_weights(out)

    # Spatial diagnostics (Global Moran + Bivariate LISA)
    sdiag = []
    for code, xc, yc in (
        ("a", "ap_subsidy_rs_per_paddy_ha", "viirs_ntl_cagr_pct"),
        ("b", "ap_power_mu", "viirs_junjul_anom"),
        ("c", "mean_gwl_m", "mfg_emp_chg_05_13"),
    ):
        if xc not in out.columns or yc not in out.columns:
            continue
        vidx = out[[xc, yc]].dropna().index
        if len(vidx) < 12:
            continue
        sub = out.loc[vidx].reset_index(drop=True)
        w_q, w_k = build_weights(sub)
        for wn, wo in (("Queen", w_q), ("KNN6", w_k)):
            bv = Moran_BV(sub[xc].values, sub[yc].values, wo, permutations=999)
            ls = Moran_Local_BV(sub[xc].values, sub[yc].values, wo, permutations=999)
            sig = ls.p_sim < 0.05
            cl = np.where(sig, [LISA_LABELS.get(int(q), "Not Significant") for q in ls.q], "Not Significant")
            sdiag.append({"pair": code, "x_var": xc, "y_var": yc, "weights": wn, "n_obs": len(sub), "moran_I": float(bv.I), "p_sim": float(bv.p_sim), "n_HH": int(np.sum(cl == "High-High")), "n_HL": int(np.sum(cl == "High-Low")), "n_LH": int(np.sum(cl == "Low-High")), "n_LL": int(np.sum(cl == "Low-Low"))})
            if wn == "Queen":
                out[f"lisa_cluster_{code}"] = "Not Significant"
                out[f"lisa_I_{code}"] = np.nan
                out[f"lisa_p_{code}"] = np.nan
                out.loc[vidx, f"lisa_cluster_{code}"] = cl
                out.loc[vidx, f"lisa_I_{code}"] = ls.Is
                out.loc[vidx, f"lisa_p_{code}"] = ls.p_sim
    pd.DataFrame(sdiag).to_csv(config.OUTPUT_TABLES / "spatial_diagnostics.csv", index=False)

    # Proximity-Ring Growth Summary (for chart_01_growth_vs_proximity)
    out["hub_dist_band"] = pd.cut(out["dist_hub_km"], bins=[0, 15, 30, 50, 999], labels=["0-15 km", "15-30 km", "30-50 km", ">50 km"])
    prox_cols = [c for c in ("viirs_ntl_cagr_pct", "viirs_junjul_anom", "mfg_emp_pct_chg_05_13", "ap_subsidy_rs_per_paddy_ha") if c in out.columns]
    if prox_cols:
        prox_df = out.groupby("hub_dist_band", observed=False, as_index=False)[prox_cols].mean()
        prox_df.to_csv(config.OUTPUT_TABLES / "proximity_growth_summary.csv", index=False)

    # Cross-Sectional OLS, SLM, SEM (controlling for NH-44/rail, substation proximity & zone)
    df_m = out.copy()
    df_m["ap_subsidy_k_per_ha"] = df_m["ap_subsidy_rs_per_paddy_ha"] / 1000.0
    df_m["zone_southwest"] = (df_m["agro_zone"] == "Southwestern Belt").astype(float)
    df_m["zone_kandi"] = (df_m["agro_zone"] == "Kandi Belt").astype(float)
    cand_x = ["ap_subsidy_k_per_ha", "paddy_share_pct", "mean_gwl_m", "tubewell_share", "log_dist_nh44_rail_km", "log_dist_substation_km", "log_dist_hub_km", "zone_southwest", "zone_kandi", "viirs_rad_2014"]

    reg_rows, coef_rows = [], []
    for y_col, y_lbl in (("viirs_ntl_cagr_pct", "Y1_Industrial_NTL_CAGR"), ("viirs_junjul_anom", "Y2_JunJul_Radiance_Dip")):
        if y_col not in df_m.columns:
            continue
        xc = [c for c in cand_x if c in df_m.columns and df_m[c].notna().sum() >= 15 and df_m[c].std(skipna=True) > 1e-8]
        sub = df_m.dropna(subset=[y_col] + xc).reset_index(drop=True)
        if len(sub) < len(xc) + 5:
            continue
        y = sub[y_col].astype(float).values.reshape(-1, 1)
        x = sub[xc].astype(float).values
        w_sub, _ = build_weights(sub)

        ols = OLS(y, x, w=w_sub, spat_diag=True, moran=True, name_y=y_col, name_x=xc)
        slm = ML_Lag(y, x, w=w_sub, name_y=y_col, name_x=xc)
        sem = ML_Error(y, x, w=w_sub, name_y=y_col, name_x=xc)

        for mdl_name, mdl, extra in (("OLS", ols, []), ("SLM", slm, ["W_y_rho"]), ("SEM", sem, ["lambda"])):
            reg_rows.append({
                "outcome": y_lbl, "model": mdl_name, "n_obs": int(mdl.n),
                "r2_or_pr2": float(mdl.r2 if mdl_name == "OLS" else mdl.pr2),
                "aic": float(mdl.aic), "log_lik": float(mdl.logll),
                "lm_lag_p": float(mdl.lm_lag[1]) if mdl_name == "OLS" else np.nan,
                "lm_error_p": float(mdl.lm_error[1]) if mdl_name == "OLS" else np.nan,
            })
            names = ["const"] + xc + extra
            betas = np.asarray(mdl.betas).flatten()
            ses = np.asarray(mdl.std_err).flatten()
            stats_arr = mdl.z_stat if hasattr(mdl, "z_stat") else mdl.t_stat
            for idx, nm in enumerate(names[:len(betas)]):
                coef_rows.append({"outcome": y_lbl, "model": mdl_name, "variable": nm, "beta": float(betas[idx]), "std_err": float(ses[idx]), "p_value": float(stats_arr[idx][1])})

    reg_df = pd.DataFrame(reg_rows)
    coef_df = pd.DataFrame(coef_rows)
    if not reg_df.empty:
        reg_df.to_csv(config.OUTPUT_TABLES / "regression_summary.csv", index=False)
        with open(config.OUTPUT_TABLES / "regression_summary.tex", "w", encoding="utf-8") as fh:
            fh.write(reg_df.to_latex(index=False, float_format="%.4f"))
    if not coef_df.empty:
        coef_df.to_csv(config.OUTPUT_TABLES / "regression_coefficients.csv", index=False)

    # Panel FE (H2)
    panel_df = pd.DataFrame()
    if config.GEE_VIIRS_BLOCKS_PANEL_CSV.exists():
        vp = pd.read_csv(config.GEE_VIIRS_BLOCKS_PANEL_CSV)
        seas = vp.groupby(["block_uid", "year", "season"], as_index=False)["avg_rad"].mean().pivot(index=["block_uid", "year"], columns="season", values="avg_rad").reset_index()
        if "Feb-Mar_Baseline" in seas.columns and "Jun-Jul_PaddyPeak" in seas.columns:
            seas["anom_yr"] = seas["Jun-Jul_PaddyPeak"] - seas["Feb-Mar_Baseline"]
            seas["block_uid"] = seas["block_uid"].astype(str)
            p = seas.merge(out[["block_uid", "district_name", "ap_power_mu"]], on="block_uid", how="inner")
            if config.GEE_CHIRPS_ANNUAL_CSV.exists():
                ca = pd.read_csv(config.GEE_CHIRPS_ANNUAL_CSV)
                if "block_uid" in ca.columns:
                    ca["block_uid"] = ca["block_uid"].astype(str)
                    p = p.merge(ca[["block_uid", "year", "chirps_anom_pct"]], on=["block_uid", "year"], how="left")
                else:
                    p = p.merge(ca.groupby("year", as_index=False)["chirps_anom_pct"].mean(), on="year", how="left")
            p["dry_shock"] = -p["chirps_anom_pct"].fillna(0.0) / 100.0
            p["ap_std"] = (p["ap_power_mu"] - p["ap_power_mu"].mean()) / max(p["ap_power_mu"].std(), 1e-6)
            p["dry_x_ap"] = p["dry_shock"] * p["ap_std"]
            p["district_cluster"] = p["district_name"].fillna("Punjab").astype(str)
            p = p.dropna(subset=["anom_yr", "dry_shock", "dry_x_ap"])
            if len(p) >= 30 and p["block_uid"].nunique() >= 5 and p["year"].nunique() >= 2:
                p = p.set_index(["block_uid", "year"])
                clust = pd.Series(pd.Categorical(p["district_cluster"]).codes, index=p.index)
                res = PanelOLS(p["anom_yr"], p[["dry_shock", "dry_x_ap"]], entity_effects=True, time_effects=True, drop_absorbed=True).fit(cov_type="clustered", clusters=clust)
                panel_df = pd.DataFrame([{"variable": k, "beta": float(res.params[k]), "std_err": float(res.std_errors[k]), "p_value": float(res.pvalues[k]), "n_obs": int(res.nobs)} for k in res.params.index])
                panel_df.to_csv(config.OUTPUT_TABLES / "panel_fe_summary.csv", index=False)

    return out, reg_df, coef_df, panel_df


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> int:
    config.ensure_directories()
    logger = config.setup_logging("03_analysis")

    if not config.BLOCKS_GPKG.exists():
        logger.error("Missing %s. Run Stage 01 first.", config.BLOCKS_GPKG)
        return 1
    with open(config.FISCAL_BENCHMARKS_JSON, "r", encoding="utf-8") as fh:
        benchmarks = json.load(fh)

    blocks = gpd.read_file(config.BLOCKS_GPKG).to_crs(config.CRS)
    blocks["block_uid"] = blocks["block_uid"].astype(str)

    # Merge GEE block metrics (Stage 02)
    blocks["_uid_norm"] = blocks["block_uid"].astype(str).str.strip().str.replace(r"\.0$", "", regex=True).str.upper()
    if config.GEE_BLOCK_METRICS_CSV.exists():
        gee_df = pd.read_csv(config.GEE_BLOCK_METRICS_CSV)
        gee_df["_uid_norm"] = gee_df["block_uid"].astype(str).str.strip().str.replace(r"\.0$", "", regex=True).str.upper()
        drop_dup = [c for c in gee_df.columns if c in blocks.columns and c != "_uid_norm"]
        blocks = blocks.merge(gee_df.drop(columns=drop_dup, errors="ignore").drop_duplicates("_uid_norm"), on="_uid_norm", how="left")
        m_gee = blocks["paddy_ha"].notna().sum() if "paddy_ha" in blocks.columns else 0
        logger.info("Join match rate [GEE agri]: %d / %d blocks (%.1f%%)", m_gee, len(blocks), 100.0 * m_gee / max(len(blocks), 1))
    else:
        logger.warning("GEE block metrics CSV missing; verify Stage 02 ran.")

    # Merge VIIRS block metrics & compute hub summary
    if config.GEE_VIIRS_BLOCKS_PANEL_CSV.exists():
        v_blk = compute_viirs_summary(pd.read_csv(config.GEE_VIIRS_BLOCKS_PANEL_CSV), "block_uid")
        v_blk["_uid_norm"] = v_blk["block_uid"].astype(str).str.strip().str.replace(r"\.0$", "", regex=True).str.upper()
        blocks = blocks.merge(v_blk.drop(columns=["block_uid"]).drop_duplicates("_uid_norm"), on="_uid_norm", how="left")
        m_viirs = blocks["viirs_ntl_cagr_pct"].notna().sum() if "viirs_ntl_cagr_pct" in blocks.columns else 0
        logger.info("Join match rate [GEE VIIRS]: %d / %d blocks (%.1f%%)", m_viirs, len(blocks), 100.0 * m_viirs / max(len(blocks), 1))
    hub_summary = compute_viirs_summary(pd.read_csv(config.GEE_VIIRS_HUBS_PANEL_CSV), "hub_name") if config.GEE_VIIRS_HUBS_PANEL_CSV.exists() else pd.DataFrame()
    if not hub_summary.empty:
        hub_summary.to_csv(config.OUTPUT_TABLES / "viirs_hubs_summary.csv", index=False)

    # Merge SHRUG tubewell share & manufacturing employment growth
    if config.SHRUG_GPKG.exists():
        shrug = gpd.read_file(config.SHRUG_GPKG).to_crs(config.CRS)
        keep = [c for c in ("tubewell_share", "canal_share", "mfg_emp_2005", "mfg_emp_2013", "mfg_emp_chg_05_13", "mfg_emp_pct_chg_05_13") if c in shrug.columns]
        if "pc11_subdistrict_id" in blocks.columns and "pc11_subdistrict_id" in shrug.columns:
            blocks["pc11_subdistrict_id"] = blocks["pc11_subdistrict_id"].astype(str).str.strip().str.replace(r"\.0$", "", regex=True).str.zfill(5)
            shrug["pc11_subdistrict_id"] = shrug["pc11_subdistrict_id"].astype(str).str.strip().str.replace(r"\.0$", "", regex=True).str.zfill(5)
            blocks = blocks.merge(shrug[["pc11_subdistrict_id"] + keep].drop_duplicates("pc11_subdistrict_id"), on="pc11_subdistrict_id", how="left")
            miss_sh = blocks["tubewell_share"].isna() if "tubewell_share" in blocks.columns else pd.Series(False, index=blocks.index)
            if miss_sh.any():
                b_cent = blocks.loc[miss_sh, ["block_uid", "geometry"]].copy()
                b_cent["geometry"] = b_cent.geometry.centroid
                near = gpd.sjoin_nearest(b_cent, shrug[shrug["tubewell_share"].notna()][keep + ["geometry"]], how="left").drop_duplicates("block_uid")
                for kc in keep:
                    if kc in near.columns:
                        blocks.loc[miss_sh, kc] = blocks.loc[miss_sh, "block_uid"].map(near.set_index("block_uid")[kc]).values
            m_sh = blocks["tubewell_share"].notna().sum() if "tubewell_share" in blocks.columns else 0
            logger.info("Join match rate [SHRUG by pc11_subdistrict_id + nearest]: %d / %d blocks (%.1f%%)", m_sh, len(blocks), 100.0 * m_sh / max(len(blocks), 1))
        else:
            b_cent = blocks[["block_uid", "geometry"]].copy()
            b_cent["geometry"] = b_cent.geometry.centroid
            sj = gpd.sjoin(b_cent, shrug[keep + ["geometry"]], how="left", predicate="within")
            miss = sj[keep[0]].isna() if keep else pd.Series(False, index=sj.index)
            if miss.any():
                near = gpd.sjoin_nearest(b_cent[miss], shrug[keep + ["geometry"]], how="left")
                sj.loc[miss, keep] = near[keep].values
            sj = sj.drop_duplicates("block_uid")[["block_uid"] + keep]
            blocks = blocks.merge(sj, on="block_uid", how="left")
            m_sh = blocks[keep[0]].notna().sum() if keep else 0
            logger.info("Join match rate [SHRUG spatial]: %d / %d blocks (%.1f%%)", m_sh, len(blocks), 100.0 * m_sh / max(len(blocks), 1))
    blocks = blocks.drop(columns=["_uid_norm"], errors="ignore")

    blocks["tubewell_share"] = blocks["tubewell_share"].fillna(0.72).clip(0.0, 1.0) if "tubewell_share" in blocks.columns else 0.72
    blocks["paddy_ha"] = blocks["paddy_ha"].fillna(0.0).clip(lower=0.0) if "paddy_ha" in blocks.columns else 0.0

    # Groundwater interpolation, Proximity & Agro-climatic Zone
    blocks = assign_groundwater_and_gwsi(blocks, logger)
    blocks = compute_proximity_features(blocks, logger)
    blocks["agro_zone"] = assign_agro_zone(blocks)

    # Physics-weighted AP subsidy disaggregation (Rs 7,715 cr / 16,353 MU)
    blocks["pumping_energy_weight"] = blocks["paddy_ha"] * blocks["tubewell_share"] * blocks["mean_gwl_m"]
    w_tot = float(blocks["pumping_energy_weight"].sum())
    blocks["ap_subsidy_crore"] = float(benchmarks["ap_subsidy_cr"]) * (blocks["pumping_energy_weight"] / w_tot) if w_tot > 0 else 0.0
    blocks["ap_power_mu"] = float(benchmarks["unmetered_ap_mu"]) * (blocks["pumping_energy_weight"] / w_tot) if w_tot > 0 else 0.0
    blocks["ap_subsidy_rs_per_paddy_ha"] = np.where(blocks["paddy_ha"] > 0, (blocks["ap_subsidy_crore"] * 1e7) / blocks["paddy_ha"], 0.0)

    # Baseline ICRIER Simulation + 3x3 Sensitivity Matrix
    blocks, base_sim = simulate_icrier(blocks, benchmarks, div_rate=0.30, inc_rs_ha=35000.0)
    sens_rows = [simulate_icrier(blocks, benchmarks, d, inc)[1] for d in (0.20, 0.30, 0.40) for inc in (25000.0, 35000.0, 40000.0)]
    sens_df = pd.DataFrame(sens_rows)
    sens_df.to_csv(config.OUTPUT_TABLES / "policy_sensitivity_matrix.csv", index=False)

    top10 = blocks[blocks["is_priority_block"] == 1].sort_values(["gw_saved_mcm_per_cr", "ap_subsidy_rs_per_paddy_ha"], ascending=False).head(10)[
        ["block_uid", "block_name", "district_name", "paddy_ha", "mean_gwl_m", "ap_subsidy_crore", "ap_subsidy_rs_per_paddy_ha", "gw_saved_mcm", "state_share_cost_cr", "net_state_fiscal_impact_cr", "gw_saved_mcm_per_cr"]
    ]
    top10.to_csv(config.OUTPUT_TABLES / "block_repurposing_top10.csv", index=False)

    # Hub Buffers, Trends & Econometrics
    compute_hub_ring_buffers(blocks, hub_summary, logger)
    tdf = run_trends_and_zonal(blocks, logger)
    blocks, reg_df, coef_df, panel_df = run_spatial_and_econometrics(blocks, logger)

    # Hypothesis Scorecard (H1-H4)
    sc = []
    pc = tdf[tdf["series"].str.contains("PartialCorr_mean_gwl_m", na=False)] if not tdf.empty else pd.DataFrame()
    sc.append({"hypothesis": "H1: Anthropogenic Depletion", "test": "Partial Corr (GWL vs Paddy | CHIRPS)", "statistic": float(pc["tau"].iloc[0]) if not pc.empty else np.nan, "p_value": float(pc["p_value"].iloc[0]) if not pc.empty else np.nan, "verdict": "Supported" if (not pc.empty and pc["tau"].iloc[0] > 0 and pc["p_value"].iloc[0] < 0.05) else "Mixed"})
    pf_r = panel_df[panel_df["variable"] == "dry_x_ap"] if not panel_df.empty else pd.DataFrame()
    sc.append({"hypothesis": "H2: Grid Crowding-Out", "test": "Two-Way Panel FE (Dry x AP Load)", "statistic": float(pf_r["beta"].iloc[0]) if not pf_r.empty else np.nan, "p_value": float(pf_r["p_value"].iloc[0]) if not pf_r.empty else np.nan, "verdict": "Supported" if (not pf_r.empty and pf_r["beta"].iloc[0] < 0 and pf_r["p_value"].iloc[0] < 0.05) else "Mixed"})
    h3_r = coef_df[(coef_df["outcome"] == "Y1_Industrial_NTL_CAGR") & (coef_df["variable"] == "ap_subsidy_k_per_ha") & (coef_df["model"].isin(["SLM", "SEM"]))].head(1) if not coef_df.empty else pd.DataFrame()
    sc.append({"hypothesis": "H3: De-industrialization", "test": "Spatial Model Beta (Subsidy -> NTL CAGR)", "statistic": float(h3_r["beta"].iloc[0]) if not h3_r.empty else np.nan, "p_value": float(h3_r["p_value"].iloc[0]) if not h3_r.empty else np.nan, "verdict": "Supported" if (not h3_r.empty and h3_r["beta"].iloc[0] < 0 and h3_r["p_value"].iloc[0] < 0.05) else "Mixed"})
    sc.append({"hypothesis": "H4: ICRIER 50:50 Policy", "test": "Net State Fiscal Impact (Rs Cr) @ 30%/35k", "statistic": base_sim["net_state_fiscal_impact_cr"], "p_value": np.nan, "verdict": f"GW Saved: {base_sim['gw_saved_mcm']:,.0f} MCM"})
    pd.DataFrame(sc).to_csv(config.OUTPUT_TABLES / "hypothesis_scorecard.csv", index=False)

    blocks.to_file(config.ANALYSIS_BLOCKS_GPKG, driver="GPKG")
    logger.info("Saved Stage 03 integrated analysis GeoPackage -> %s", config.ANALYSIS_BLOCKS_GPKG.name)
    return 0


if __name__ == "__main__":
    sys.exit(main())
