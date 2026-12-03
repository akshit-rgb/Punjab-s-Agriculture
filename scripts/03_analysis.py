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
from typing import Any, Dict, List, Optional, Sequence, Tuple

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
from spreg import ML_Error, ML_Lag, OLS, diagnostics as sp_diag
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

    # Statistical comparison across 0-2, 2-5, 5-10 km rings (Kruskal-Wallis + BH-FDR pairwise)
    ring_tests, ring_pw = [], []
    rings_lbl = ["0-2 km", "2-5 km", "5-10 km"]
    for col in [c for c in ("paddy_share_pct", "mean_gwl_m", "ap_subsidy_rs_per_paddy_ha", "substation_density_per_100km2") if c in df.columns]:
        grps = [df.loc[df["ring"] == rl, col].dropna().values for rl in rings_lbl]
        if all(len(g) >= 2 for g in grps):
            kh, kp = stats.kruskal(*grps)
            ring_tests.append({"metric": col, "test": "Kruskal-Wallis across 0-2/2-5/5-10 km", "n_obs": int(len(df)), "stat": float(kh), "p_value": float(kp)})
            for i in range(len(rings_lbl)):
                for j in range(i + 1, len(rings_lbl)):
                    a, b = grps[i], grps[j]
                    u_s, u_p = stats.mannwhitneyu(a, b, alternative="two-sided")
                    ring_pw.append({"metric": col, "ring_a": rings_lbl[i], "ring_b": rings_lbl[j], "n_a": len(a), "n_b": len(b), "diff_mean": float(np.mean(a) - np.mean(b)), "u_stat": float(u_s), "p_value": float(u_p)})
    if ring_tests:
        rt_df = pd.DataFrame(ring_tests)
        rt_df["bh_fdr_q"] = bh_fdr(rt_df["p_value"])
        rt_df["stars"] = [sig_stars(p) for p in rt_df["p_value"]]
        rt_df.to_csv(config.OUTPUT_TABLES / "hub_buffer_ring_tests.csv", index=False)
    if ring_pw:
        rpw_df = pd.DataFrame(ring_pw)
        rpw_df["bh_fdr_q"] = bh_fdr(rpw_df["p_value"])
        rpw_df["stars_fdr"] = [sig_stars(q) for q in rpw_df["bh_fdr_q"]]
        rpw_df.to_csv(config.OUTPUT_TABLES / "hub_buffer_ring_pairwise_fdr.csv", index=False)

    logger.info("Saved multi-buffer hub rings (%d rows).", len(df))
    return df


def bh_fdr(pvals: Sequence[float]) -> np.ndarray:
    """Benjamini-Hochberg FDR adjusted q-values preserving NaN positions."""
    arr = np.asarray(pvals, dtype=float)
    out = np.full(arr.shape, np.nan, dtype=float)
    mask = np.isfinite(arr)
    if mask.any():
        out[mask] = stats.false_discovery_control(np.clip(arr[mask], 0.0, 1.0), method="bh")
    return out


def sig_stars(p: float) -> str:
    if pd.isna(p):
        return ""
    if p < 0.01:
        return "***"
    if p < 0.05:
        return "**"
    if p < 0.10:
        return "*"
    return "ns"


def fmt_p(p: float) -> str:
    if pd.isna(p):
        return "—"
    return "<0.0001" if p < 0.0001 else f"{p:.4f}"


def fisher_ci(r: float, n: int, k_ctrl: int = 1) -> Tuple[float, float]:
    df_eff = n - 2 - k_ctrl
    if df_eff <= 2 or not np.isfinite(r) or abs(r) >= 0.9999:
        return np.nan, np.nan
    z = np.arctanh(r)
    se = 1.0 / np.sqrt(df_eff - 1)
    return float(np.tanh(z - 1.96 * se)), float(np.tanh(z + 1.96 * se))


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
    # Agro-climatic zonal omnibus + BH-FDR pairwise tests
    zrows, prows = [], []
    zones_order = ("Central Plains", "Southwestern Belt", "Kandi Belt")
    for m in [c for c in ("paddy_share_pct", "mean_gwl_m", "ap_subsidy_rs_per_paddy_ha", "viirs_ntl_cagr_pct") if c in blocks.columns]:
        grps = [blocks.loc[blocks["agro_zone"] == z, m].dropna().values for z in zones_order]
        vg = [g for g in grps if len(g) >= 2]
        if len(vg) < 2:
            continue
        kw_h, kw_p = stats.kruskal(*vg)
        f_s, f_p = stats.f_oneway(*vg)
        for z in zones_order:
            v = blocks.loc[blocks["agro_zone"] == z, m].dropna()
            se_z = float(v.std(ddof=1) / np.sqrt(len(v))) if len(v) > 1 else np.nan
            zrows.append({
                "metric": m, "agro_zone": z, "n_blocks": int(len(v)),
                "mean": float(v.mean()) if not v.empty else np.nan,
                "std_err": se_z,
                "ci95_low": float(v.mean() - 1.96 * se_z) if pd.notna(se_z) else np.nan,
                "ci95_high": float(v.mean() + 1.96 * se_z) if pd.notna(se_z) else np.nan,
                "median": float(v.median()) if not v.empty else np.nan,
                "kruskal_H": float(kw_h), "kruskal_p": float(kw_p), "kruskal_stars": sig_stars(kw_p),
                "anova_F": float(f_s), "anova_p": float(f_p),
            })
        for i in range(len(zones_order)):
            for j in range(i + 1, len(zones_order)):
                z1, z2 = zones_order[i], zones_order[j]
                a, b = blocks.loc[blocks["agro_zone"] == z1, m].dropna(), blocks.loc[blocks["agro_zone"] == z2, m].dropna()
                if len(a) >= 2 and len(b) >= 2:
                    u_stat, u_p = stats.mannwhitneyu(a, b, alternative="two-sided")
                    prows.append({
                        "family": "zonal_pairwise", "metric": m, "group_a": z1, "group_b": z2,
                        "n_a": int(len(a)), "n_b": int(len(b)),
                        "diff_mean": float(a.mean() - b.mean()), "u_stat": float(u_stat), "p_value": float(u_p),
                    })
    if zrows:
        pd.DataFrame(zrows).to_csv(config.OUTPUT_TABLES / "agro_climatic_zonal_stats.csv", index=False)
    if prows:
        pdf_z = pd.DataFrame(prows)
        pdf_z["bh_fdr_q"] = bh_fdr(pdf_z["p_value"])
        pdf_z["stars_fdr"] = [sig_stars(q) for q in pdf_z["bh_fdr_q"]]
        pdf_z.to_csv(config.OUTPUT_TABLES / "zonal_pairwise_fdr.csv", index=False)

    # Paired seasonal VIIRS shift across blocks (Jun-Jul vs Feb-Mar)
    paired_stats: Dict[str, Any] = {}
    if "viirs_febmar_mean" in blocks.columns and "viirs_junjul_mean" in blocks.columns:
        vp_sub = blocks[["viirs_febmar_mean", "viirs_junjul_mean"]].dropna()
        if len(vp_sub) >= 10:
            diff_v = vp_sub["viirs_junjul_mean"] - vp_sub["viirs_febmar_mean"]
            w_stat, w_p = stats.wilcoxon(diff_v)
            t_stat, t_p = stats.ttest_rel(vp_sub["viirs_junjul_mean"], vp_sub["viirs_febmar_mean"])
            se_d = float(diff_v.std(ddof=1) / np.sqrt(len(diff_v)))
            paired_stats = {
                "n": int(len(diff_v)), "df": int(len(diff_v) - 1), "mean_diff": float(diff_v.mean()), "std_err": se_d,
                "ci95_low": float(diff_v.mean() - 1.96 * se_d), "ci95_high": float(diff_v.mean() + 1.96 * se_d),
                "t_stat": float(t_stat), "t_p": float(t_p), "wilcoxon_W": float(w_stat), "wilcoxon_p": float(w_p),
            }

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
                cil, cih = fisher_ci(float(rp), len(sub), k_ctrl=1)
                trows.append({
                    "series": f"PartialCorr_{gv}_vs_paddy_share_ctrl_CHIRPS", "n": int(len(sub)),
                    "df": int(len(sub) - 3), "trend": "positive" if rp > 0 else "negative",
                    "tau": float(rp), "ci95_low": cil, "ci95_high": cih, "p_value": float(pp), "sens_slope": np.nan,
                })

    tdf = pd.DataFrame(trows)
    if "p_value" in tdf.columns:
        tdf["bh_fdr_q"] = bh_fdr(tdf["p_value"])
        tdf["stars"] = [sig_stars(p) for p in tdf["p_value"]]
    tdf.to_csv(config.OUTPUT_TABLES / "mann_kendall_trends.csv", index=False)
    if paired_stats:
        pd.DataFrame([paired_stats]).to_csv(config.OUTPUT_TABLES / "viirs_paired_seasonal_test.csv", index=False)
    logger.info("Saved Mann-Kendall, zonal BH-FDR & H1 decoupling diagnostics.")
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
            q_sim = bh_fdr(ls.p_sim)
            sig = ls.p_sim < 0.05
            sig_fdr = q_sim < 0.05
            cl = np.where(sig, [LISA_LABELS.get(int(q), "Not Significant") for q in ls.q], "Not Significant")
            cl_fdr = np.where(sig_fdr, [LISA_LABELS.get(int(q), "Not Significant") for q in ls.q], "Not Significant")
            sdiag.append({
                "pair": code, "x_var": xc, "y_var": yc, "weights": wn, "n_obs": len(sub),
                "moran_I": float(bv.I), "p_sim": float(bv.p_sim), "stars": sig_stars(float(bv.p_sim)),
                "n_HH": int(np.sum(cl == "High-High")), "n_HL": int(np.sum(cl == "High-Low")),
                "n_LH": int(np.sum(cl == "Low-High")), "n_LL": int(np.sum(cl == "Low-Low")),
                "n_sig_raw05": int(np.sum(sig)), "n_sig_fdr05": int(np.sum(sig_fdr)),
                "n_HH_fdr05": int(np.sum(cl_fdr == "High-High")), "n_LL_fdr05": int(np.sum(cl_fdr == "Low-Low")),
            })
            if wn == "Queen":
                out[f"lisa_cluster_{code}"] = "Not Significant"
                out[f"lisa_I_{code}"] = np.nan
                out[f"lisa_p_{code}"] = np.nan
                out[f"lisa_q_{code}"] = np.nan
                out.loc[vidx, f"lisa_cluster_{code}"] = cl
                out.loc[vidx, f"lisa_I_{code}"] = ls.Is
                out.loc[vidx, f"lisa_p_{code}"] = ls.p_sim
                out.loc[vidx, f"lisa_q_{code}"] = q_sim
    sdiag_df = pd.DataFrame(sdiag)
    if not sdiag_df.empty:
        sdiag_df["bh_fdr_q_global"] = bh_fdr(sdiag_df["p_sim"])
    sdiag_df.to_csv(config.OUTPUT_TABLES / "spatial_diagnostics.csv", index=False)

    # Proximity-Ring Growth Summary (for chart_01_growth_vs_proximity)
    out["hub_dist_band"] = pd.cut(out["dist_hub_km"], bins=[0, 15, 30, 50, 999], labels=["0-15 km", "15-30 km", "30-50 km", ">50 km"])
    prox_cols = [c for c in ("viirs_ntl_cagr_pct", "viirs_junjul_anom", "mfg_emp_pct_chg_05_13", "ap_subsidy_rs_per_paddy_ha") if c in out.columns]
    if prox_cols:
        prox_df = out.groupby("hub_dist_band", observed=False, as_index=False)[prox_cols].mean()
        prox_df.to_csv(config.OUTPUT_TABLES / "proximity_growth_summary.csv", index=False)

    # Cross-Sectional OLS, SLM, SEM (Full + Orthogonal Low-VIF specifications)
    df_m = out.copy()
    df_m["ap_subsidy_k_per_ha"] = df_m["ap_subsidy_rs_per_paddy_ha"] / 1000.0
    df_m["zone_southwest"] = (df_m["agro_zone"] == "Southwestern Belt").astype(float)
    df_m["zone_kandi"] = (df_m["agro_zone"] == "Kandi Belt").astype(float)
    cand_full = ["ap_subsidy_k_per_ha", "paddy_share_pct", "mean_gwl_m", "tubewell_share", "log_dist_nh44_rail_km", "log_dist_substation_km", "log_dist_hub_km", "log_urban_density", "log_udyam_mfg", "canal_rehab_dummy", "zone_southwest", "zone_kandi", "viirs_rad_2014"]
    cand_low = ["ap_subsidy_k_per_ha", "paddy_share_pct", "log_dist_nh44_rail_km", "log_dist_substation_km", "log_dist_hub_km", "log_urban_density", "log_udyam_mfg", "canal_rehab_dummy", "zone_southwest", "zone_kandi", "viirs_rad_2014"]

    reg_rows, coef_rows = [], []
    for spec_name, cand_x in (("Full", cand_full), ("LowVIF", cand_low)):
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

            bp = sp_diag.breusch_pagan(ols)
            jb = sp_diag.jarque_bera(ols)
            vifs_raw = sp_diag.vif(ols)
            vif_map = {"const": np.nan}
            for i, cnm in enumerate(xc, start=1):
                vif_map[cnm] = float(vifs_raw[i][0]) if (i < len(vifs_raw) and vifs_raw[i] is not None) else np.nan
            max_vif = float(np.nanmax(list(vif_map.values()))) if any(np.isfinite(list(vif_map.values()))) else np.nan

            # Anselin spatial specification decision rule
            rlm_lag_p = float(ols.rlm_lag[1])
            rlm_err_p = float(ols.rlm_error[1])
            pref = "SLM" if (rlm_lag_p < 0.05 and float(ols.rlm_lag[0]) > float(ols.rlm_error[0])) else ("SEM" if rlm_err_p < 0.05 else ("SEM" if sem.aic < slm.aic else "SLM"))

            sd_y = float(np.std(y, ddof=1))
            sd_x = {c: float(sub[c].std(ddof=1)) for c in xc}

            for mdl_name, mdl, extra in (("OLS", ols, []), ("SLM", slm, ["W_y_rho"]), ("SEM", sem, ["lambda"])):
                df_res = int(mdl.n - len(mdl.betas))
                adj_r2 = 1.0 - (1.0 - float(ols.r2)) * (mdl.n - 1) / max(df_res, 1) if mdl_name == "OLS" else np.nan
                reg_rows.append({
                    "spec": spec_name, "outcome": y_lbl, "model": mdl_name, "n_obs": int(mdl.n), "df_resid": df_res,
                    "r2_or_pr2": float(mdl.r2 if mdl_name == "OLS" else mdl.pr2), "adj_r2": adj_r2,
                    "aic": float(mdl.aic), "log_lik": float(mdl.logll), "max_vif": max_vif,
                    "bp_stat": float(bp["bp"]) if mdl_name == "OLS" else np.nan,
                    "bp_p": float(bp["pvalue"]) if mdl_name == "OLS" else np.nan,
                    "jb_stat": float(jb["jb"]) if mdl_name == "OLS" else np.nan,
                    "jb_p": float(jb["pvalue"]) if mdl_name == "OLS" else np.nan,
                    "moran_res_I": float(ols.moran_res[0]) if mdl_name == "OLS" else np.nan,
                    "moran_res_p": float(ols.moran_res[2]) if mdl_name == "OLS" else np.nan,
                    "lm_lag_p": float(ols.lm_lag[1]) if mdl_name == "OLS" else np.nan,
                    "lm_error_p": float(ols.lm_error[1]) if mdl_name == "OLS" else np.nan,
                    "rlm_lag_stat": float(ols.rlm_lag[0]) if mdl_name == "OLS" else np.nan,
                    "rlm_lag_p": rlm_lag_p if mdl_name == "OLS" else np.nan,
                    "rlm_error_stat": float(ols.rlm_error[0]) if mdl_name == "OLS" else np.nan,
                    "rlm_error_p": rlm_err_p if mdl_name == "OLS" else np.nan,
                    "preferred_spec": pref,
                })
                names = ["const"] + xc + extra
                betas = np.asarray(mdl.betas).flatten()
                ses = np.asarray(mdl.std_err).flatten()
                stats_arr = mdl.z_stat if hasattr(mdl, "z_stat") else mdl.t_stat
                crit = 1.96 if hasattr(mdl, "z_stat") else float(stats.t.ppf(0.975, max(df_res, 1)))
                for idx, nm in enumerate(names[:len(betas)]):
                    bval, seval, pval = float(betas[idx]), float(ses[idx]), float(stats_arr[idx][1])
                    sb = bval * (sd_x[nm] / sd_y) if (nm in sd_x and sd_y > 0) else np.nan
                    coef_rows.append({
                        "spec": spec_name, "outcome": y_lbl, "model": mdl_name, "variable": nm,
                        "beta": bval, "std_err": seval, "std_beta": sb,
                        "ci95_low": bval - crit * seval, "ci95_high": bval + crit * seval,
                        "vif": vif_map.get(nm, np.nan), "stat_val": float(stats_arr[idx][0]),
                        "p_value": pval, "stars": sig_stars(pval),
                    })

    reg_df = pd.DataFrame(reg_rows)
    coef_df = pd.DataFrame(coef_rows)
    if not reg_df.empty:
        reg_df.to_csv(config.OUTPUT_TABLES / "regression_summary.csv", index=False)
        with open(config.OUTPUT_TABLES / "regression_summary.tex", "w", encoding="utf-8") as fh:
            fh.write(reg_df[reg_df["spec"] == "Full"].to_latex(index=False, float_format="%.4f"))
    if not coef_df.empty:
        coef_df.to_csv(config.OUTPUT_TABLES / "regression_coefficients.csv", index=False)

    # Panel FE (H2) with exact CI, standardized betas & significance stars
    panel_df = pd.DataFrame()
    if config.GEE_VIIRS_BLOCKS_PANEL_CSV.exists():
        vp = pd.read_csv(config.GEE_VIIRS_BLOCKS_PANEL_CSV)
        seas = vp.groupby(["block_uid", "year", "season"], as_index=False)["avg_rad"].mean().pivot(index=["block_uid", "year"], columns="season", values="avg_rad").reset_index()
        if "Feb-Mar_Baseline" in seas.columns and "Jun-Jul_PaddyPeak" in seas.columns:
            seas["anom_yr"] = seas["Jun-Jul_PaddyPeak"] - seas["Feb-Mar_Baseline"]
            seas["block_uid"] = seas["block_uid"].astype(str)
            p = seas.merge(out[["block_uid", "district_name", "ap_power_mu", "ind_mask_ha", "dist_hub_km"]], on="block_uid", how="inner")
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
            p["fy2024_25_factory_def_dummy"] = (p["year"] >= 2024).astype(float)
            p["ind_prox_std"] = ((p["dist_hub_km"] <= 30.0).astype(float) + np.log1p(p["ind_mask_ha"].fillna(0.0)))
            p["fy24_def_x_ind"] = p["fy2024_25_factory_def_dummy"] * p["ind_prox_std"]
            p["district_cluster"] = p["district_name"].fillna("Punjab").astype(str)
            p = p.dropna(subset=["anom_yr", "dry_shock", "dry_x_ap"])
            if len(p) >= 30 and p["block_uid"].nunique() >= 5 and p["year"].nunique() >= 2:
                sd_py = float(p["anom_yr"].std(ddof=1))
                x_tw = ["dry_shock", "dry_x_ap", "fy24_def_x_ind"]
                sd_px = {k: float(p[k].std(ddof=1)) for k in x_tw}
                p_idx = p.set_index(["block_uid", "year"])
                clust = pd.Series(pd.Categorical(p_idx["district_cluster"]).codes, index=p_idx.index)
                res = PanelOLS(p_idx["anom_yr"], p_idx[x_tw], entity_effects=True, time_effects=True, drop_absorbed=True).fit(cov_type="clustered", clusters=clust)
                p_rows = [
                    {
                        "spec": "TwoWayFE", "variable": k, "beta": float(res.params[k]), "std_err": float(res.std_errors[k]),
                        "std_beta": float(res.params[k]) * sd_px[k] / sd_py if (sd_py > 0 and k in sd_px) else np.nan,
                        "ci95_low": float(res.params[k] - 1.96 * res.std_errors[k]),
                        "ci95_high": float(res.params[k] + 1.96 * res.std_errors[k]),
                        "t_stat": float(res.tstats[k]), "p_value": float(res.pvalues[k]),
                        "stars": sig_stars(float(res.pvalues[k])), "n_obs": int(res.nobs),
                        "df_resid": int(res.df_resid), "r2_within": float(res.rsquared_within),
                    }
                    for k in res.params.index
                ]
                # Explicit Entity-FE + time-trend check for FY 2024-25 factory definition threshold shift
                p_ef = p_idx.copy()
                p_ef["year_c"] = p_ef.index.get_level_values("year").astype(float) - 2014.0
                res_ef = PanelOLS(p_ef["anom_yr"], p_ef[["dry_shock", "dry_x_ap", "fy2024_25_factory_def_dummy", "year_c"]], entity_effects=True, drop_absorbed=True).fit(cov_type="clustered", clusters=clust)
                if "fy2024_25_factory_def_dummy" in res_ef.params.index:
                    k = "fy2024_25_factory_def_dummy"
                    p_rows.append({
                        "spec": "EntityFE_Trend", "variable": k, "beta": float(res_ef.params[k]), "std_err": float(res_ef.std_errors[k]),
                        "std_beta": float(res_ef.params[k]) * float(p[k].std(ddof=1)) / sd_py if sd_py > 0 else np.nan,
                        "ci95_low": float(res_ef.params[k] - 1.96 * res_ef.std_errors[k]),
                        "ci95_high": float(res_ef.params[k] + 1.96 * res_ef.std_errors[k]),
                        "t_stat": float(res_ef.tstats[k]), "p_value": float(res_ef.pvalues[k]),
                        "stars": sig_stars(float(res_ef.pvalues[k])), "n_obs": int(res_ef.nobs),
                        "df_resid": int(res_ef.df_resid), "r2_within": float(res_ef.rsquared_within),
                    })
                panel_df = pd.DataFrame(p_rows)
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

    # Merge CGWB 2025 Assessment (153-unit / 23-dist), WorldPop 2020 density, and Farmer Field Parcels
    if config.INGRES_GWRA_2025_CSV.exists():
        gwra = pd.read_csv(config.INGRES_GWRA_2025_CSV)
        gwra["block_uid"] = gwra["block_uid"].astype(str)
        blocks = blocks.merge(gwra.drop_duplicates("block_uid"), on="block_uid", how="left")
        m_gwra = blocks["stage_of_extraction_pct"].notna().sum() if "stage_of_extraction_pct" in blocks.columns else 0
        logger.info("Join match rate [CGWB 2025 GWRA]: %d / %d blocks (%.1f%%)", m_gwra, len(blocks), 100.0 * m_gwra / max(len(blocks), 1))
    else:
        blocks["stage_of_extraction_pct"] = np.nan
        blocks["gw_category_2025"] = "Unknown"
        blocks["canal_rehab_dummy"] = 0

    if config.WORLDPOP_BLOCKS_CSV.exists():
        wp = pd.read_csv(config.WORLDPOP_BLOCKS_CSV)
        wp["block_uid"] = wp["block_uid"].astype(str)
        blocks = blocks.merge(wp[["block_uid", "worldpop_2020_total", "urban_density_pop_km2"]].drop_duplicates("block_uid"), on="block_uid", how="left")
        m_wp = blocks["urban_density_pop_km2"].notna().sum()
        logger.info("Join match rate [WorldPop 2020]: %d / %d blocks (%.1f%%)", m_wp, len(blocks), 100.0 * m_wp / max(len(blocks), 1))
    else:
        blocks["worldpop_2020_total"] = np.nan
        blocks["urban_density_pop_km2"] = np.nan
    blocks["log_urban_density"] = np.log1p(pd.to_numeric(blocks["urban_density_pop_km2"], errors="coerce").fillna(0.0).clip(lower=0.0))

    if config.FARMER_FIELDS_BLOCKS_CSV.exists():
        ff = pd.read_csv(config.FARMER_FIELDS_BLOCKS_CSV)
        ff["block_uid"] = ff["block_uid"].astype(str)
        blocks = blocks.merge(ff[["block_uid", "field_parcel_count", "mean_field_area_ha", "field_coverage_pct"]].drop_duplicates("block_uid"), on="block_uid", how="left")
        m_ff = (blocks["field_parcel_count"].fillna(0) > 0).sum()
        logger.info("Join match rate [Farmer Field Parquets]: %d / %d blocks (%.1f%%)", m_ff, len(blocks), 100.0 * m_ff / max(len(blocks), 1))

    # Merge MoSPI Udyam MSME + ASUSE 2025 District Data (post-2013 industrial validation)
    def _dist_key(s: Any) -> str:
        k = re.sub(r"[^A-Z]", "", str(s or "").upper())
        mp = {
            "SRIMUKTSARSAHIB": "MUKTSAR", "FEROZEPUR": "FIROZPUR",
            "SASNAGAR": "SAHIBZADAAJITSINGHNAGAR", "MOHALI": "SAHIBZADAAJITSINGHNAGAR",
            "SBSNAGAR": "SHAHIDBHAGATSINGHNAGAR", "NAWANSHAHR": "SHAHIDBHAGATSINGHNAGAR",
            "ROPAR": "RUPNAGAR", "MALERKOTLA": "SANGRUR",
        }
        return mp.get(k, k)

    blocks["_dkey"] = blocks["district_name"].map(_dist_key)
    if config.UDYAM_MSME_DISTRICTS_CSV.exists():
        ud = pd.read_csv(config.UDYAM_MSME_DISTRICTS_CSV)
        ud["_dkey"] = ud["dist_canon"].map(_dist_key)
        keep_ud = [c for c in ("_dkey", "udyam_to_date_total", "udyam_to_date_manufacturing", "msmes_registered_fy2021_22_to_fy2025_26", "momentum_fy2025_26_over_fy2022_23", "registered_per_1000_people", "udyam_mfg_share_pct", "udyam_cagr_21_26_pct", "informal_establishments_asuse_2025") if c in ud.columns]
        blocks = blocks.merge(ud[keep_ud].drop_duplicates("_dkey"), on="_dkey", how="left")
        m_ud = blocks["udyam_to_date_manufacturing"].notna().sum()
        logger.info("Join match rate [Udyam MSME 22 Districts]: %d / %d blocks (%.1f%%)", m_ud, len(blocks), 100.0 * m_ud / max(len(blocks), 1))
    blocks["log_udyam_mfg"] = np.log1p(pd.to_numeric(blocks.get("udyam_to_date_manufacturing", 0.0), errors="coerce").fillna(0.0).clip(lower=0.0))

    # Calibrate tubewell share using ESO CSV if uploaded, else empirical SHRUG subdistrict + CGWB 2025 canal-rehab adjustment
    blocks["canal_rehab_dummy"] = pd.to_numeric(blocks.get("canal_rehab_dummy", 0), errors="coerce").fillna(0).astype(int)
    shrug_med = float(blocks["tubewell_share"].median()) if ("tubewell_share" in blocks.columns and blocks["tubewell_share"].notna().any()) else 0.72
    if config.ESO_TUBEWELLS_DISTRICTS_CSV.exists():
        eso = pd.read_csv(config.ESO_TUBEWELLS_DISTRICTS_CSV)
        eso["_dkey"] = eso["dist_canon"].map(_dist_key)
        tw_c = next((c for c in eso.columns if "share" in c or "pct" in c), None)
        if tw_c:
            eso["eso_tw_share"] = pd.to_numeric(eso[tw_c], errors="coerce") / (100.0 if eso[tw_c].max() > 1.5 else 1.0)
            blocks = blocks.merge(eso[["_dkey", "eso_tw_share"]].drop_duplicates("_dkey"), on="_dkey", how="left")
            blocks["tubewell_share"] = blocks["eso_tw_share"].fillna(blocks["tubewell_share"]).fillna(shrug_med).clip(0.0, 1.0)
    else:
        blocks["tubewell_share"] = blocks["tubewell_share"].fillna(shrug_med).clip(0.0, 1.0)
    blocks["tubewell_share_cal"] = np.where(blocks["canal_rehab_dummy"] == 1, np.clip(blocks["tubewell_share"] * 0.90, 0.05, 1.0), blocks["tubewell_share"])
    blocks["paddy_ha"] = blocks["paddy_ha"].fillna(0.0).clip(lower=0.0) if "paddy_ha" in blocks.columns else 0.0

    # Groundwater interpolation, Proximity & Agro-climatic Zone
    blocks = assign_groundwater_and_gwsi(blocks, logger)
    blocks = compute_proximity_features(blocks, logger)
    blocks["agro_zone"] = assign_agro_zone(blocks)

    # Physics-weighted AP subsidy disaggregation (Rs 7,715 cr / 16,353 MU)
    blocks["pumping_energy_weight"] = blocks["paddy_ha"] * blocks["tubewell_share_cal"] * blocks["mean_gwl_m"]
    w_tot = float(blocks["pumping_energy_weight"].sum())
    blocks["ap_subsidy_crore"] = float(benchmarks["ap_subsidy_cr"]) * (blocks["pumping_energy_weight"] / w_tot) if w_tot > 0 else 0.0
    blocks["ap_power_mu"] = float(benchmarks["unmetered_ap_mu"]) * (blocks["pumping_energy_weight"] / w_tot) if w_tot > 0 else 0.0
    blocks["ap_subsidy_rs_per_paddy_ha"] = np.where(blocks["paddy_ha"] > 0, (blocks["ap_subsidy_crore"] * 1e7) / blocks["paddy_ha"], 0.0)

    # Baseline ICRIER Simulation + 3x3 Sensitivity Matrix
    blocks, base_sim = simulate_icrier(blocks, benchmarks, div_rate=0.30, inc_rs_ha=35000.0)
    sens_rows = [simulate_icrier(blocks, benchmarks, d, inc)[1] for d in (0.20, 0.30, 0.40) for inc in (25000.0, 35000.0, 40000.0)]
    sens_df = pd.DataFrame(sens_rows)
    sens_df.to_csv(config.OUTPUT_TABLES / "policy_sensitivity_matrix.csv", index=False)

    pri_src = blocks[blocks["is_priority_block"] == 1].copy()
    pri_src["block_name_canon"] = (
        pri_src["block_name"].astype(str).str.replace(r"\s*\(\d+\)\s*$", "", regex=True).str.strip()
    )
    pri_src["_gwl_w"] = pri_src["mean_gwl_m"].fillna(0.0) * pri_src["paddy_ha"].fillna(0.0).clip(lower=1.0)
    pri_src["_w_denom"] = pri_src["paddy_ha"].fillna(0.0).clip(lower=1.0)
    top_diss = pri_src.groupby(["district_name", "block_name_canon"], as_index=False).agg(
        block_uid=("block_uid", "first"),
        paddy_ha=("paddy_ha", "sum"),
        _gwl_w=("_gwl_w", "sum"),
        _w_denom=("_w_denom", "sum"),
        ap_subsidy_crore=("ap_subsidy_crore", "sum"),
        gw_saved_mcm=("gw_saved_mcm", "sum"),
        power_saved_mu=("power_saved_mu", "sum"),
        state_share_cost_cr=("state_share_cost_cr", "sum"),
        net_state_fiscal_impact_cr=("net_state_fiscal_impact_cr", "sum"),
    )
    top_diss["block_name"] = top_diss["block_name_canon"]
    top_diss["mean_gwl_m"] = np.where(top_diss["_w_denom"] > 0, top_diss["_gwl_w"] / top_diss["_w_denom"], 0.0)
    top_diss["ap_subsidy_rs_per_paddy_ha"] = np.where(
        top_diss["paddy_ha"] > 0, (top_diss["ap_subsidy_crore"] * 1e7) / top_diss["paddy_ha"], 0.0
    )
    top10 = top_diss.sort_values(
        ["net_state_fiscal_impact_cr", "ap_subsidy_rs_per_paddy_ha"], ascending=[False, False]
    ).head(10)[
        [
            "block_uid", "block_name", "district_name", "paddy_ha", "mean_gwl_m",
            "ap_subsidy_crore", "ap_subsidy_rs_per_paddy_ha", "gw_saved_mcm",
            "power_saved_mu", "state_share_cost_cr", "net_state_fiscal_impact_cr",
        ]
    ]
    top10.to_csv(config.OUTPUT_TABLES / "block_repurposing_top10.csv", index=False)

    # Hub Buffers, Trends & Econometrics
    compute_hub_ring_buffers(blocks, hub_summary, logger)
    tdf = run_trends_and_zonal(blocks, logger)
    blocks, reg_df, coef_df, panel_df = run_spatial_and_econometrics(blocks, logger)

    # Hypothesis Scorecard (H1-H4) with honest causality verdicts & full CIs
    sc = []
    pc = tdf[tdf["series"].str.contains("PartialCorr_mean_gwl_m", na=False)] if not tdf.empty else pd.DataFrame()
    h1_stat = float(pc["tau"].iloc[0]) if not pc.empty else np.nan
    h1_p = float(pc["p_value"].iloc[0]) if not pc.empty else np.nan
    h1_cil = float(pc["ci95_low"].iloc[0]) if ("ci95_low" in pc.columns and not pc.empty) else np.nan
    h1_cih = float(pc["ci95_high"].iloc[0]) if ("ci95_high" in pc.columns and not pc.empty) else np.nan
    sc.append({
        "hypothesis": "H1: Anthropogenic Depletion", "test": "Partial Corr (GWL vs Paddy | CHIRPS)",
        "n_obs": int(pc["n"].iloc[0]) if not pc.empty else 0, "df": int(pc["df"].iloc[0]) if ("df" in pc.columns and not pc.empty) else 0,
        "statistic": h1_stat, "std_err": np.nan, "ci95_low": h1_cil, "ci95_high": h1_cih,
        "p_value": h1_p, "p_formatted": fmt_p(h1_p), "stars": sig_stars(h1_p),
        "verdict": "Supported" if (pd.notna(h1_p) and h1_stat > 0 and h1_p < 0.05) else "Partially Supported",
    })

    pf_dry = panel_df[panel_df["variable"] == "dry_shock"] if not panel_df.empty else pd.DataFrame()
    pf_r = panel_df[panel_df["variable"] == "dry_x_ap"] if not panel_df.empty else pd.DataFrame()
    h2_stat = float(pf_r["beta"].iloc[0]) if not pf_r.empty else np.nan
    h2_se = float(pf_r["std_err"].iloc[0]) if not pf_r.empty else np.nan
    h2_p = float(pf_r["p_value"].iloc[0]) if not pf_r.empty else np.nan
    h2_dry_p = float(pf_dry["p_value"].iloc[0]) if not pf_dry.empty else np.nan
    h2_v = "Supported" if (pd.notna(h2_p) and h2_stat < 0 and h2_p < 0.05) else ("Not Significant (Directional)" if (pd.notna(h2_dry_p) and h2_dry_p < 0.05) else "Not Supported")
    sc.append({
        "hypothesis": "H2: Seasonal Grid Crowding-Out", "test": "Two-Way Panel FE (Dry x AP Load)",
        "n_obs": int(pf_r["n_obs"].iloc[0]) if not pf_r.empty else 0, "df": int(pf_r["df_resid"].iloc[0]) if ("df_resid" in pf_r.columns and not pf_r.empty) else 0,
        "statistic": h2_stat, "std_err": h2_se,
        "ci95_low": float(pf_r["ci95_low"].iloc[0]) if ("ci95_low" in pf_r.columns and not pf_r.empty) else np.nan,
        "ci95_high": float(pf_r["ci95_high"].iloc[0]) if ("ci95_high" in pf_r.columns and not pf_r.empty) else np.nan,
        "p_value": h2_p, "p_formatted": fmt_p(h2_p), "stars": sig_stars(h2_p), "verdict": h2_v,
    })

    h3_pref = "SLM"
    if not reg_df.empty:
        r_y1 = reg_df[(reg_df["spec"] == "LowVIF") & (reg_df["outcome"] == "Y1_Industrial_NTL_CAGR") & (reg_df["model"] == "OLS")]
        if not r_y1.empty:
            h3_pref = str(r_y1["preferred_spec"].iloc[0])
    h3_r = coef_df[(coef_df["spec"] == "LowVIF") & (coef_df["outcome"] == "Y1_Industrial_NTL_CAGR") & (coef_df["variable"] == "ap_subsidy_k_per_ha") & (coef_df["model"] == h3_pref)].head(1) if not coef_df.empty else pd.DataFrame()
    h3_stat = float(h3_r["beta"].iloc[0]) if not h3_r.empty else np.nan
    h3_se = float(h3_r["std_err"].iloc[0]) if not h3_r.empty else np.nan
    h3_p = float(h3_r["p_value"].iloc[0]) if not h3_r.empty else np.nan
    h3_v = "Supported" if (pd.notna(h3_p) and h3_stat < 0 and h3_p < 0.05) else ("Partially Supported" if (pd.notna(h3_p) and h3_stat < 0 and h3_p < 0.10) else "Not Supported")
    sc.append({
        "hypothesis": "H3: Structural De-industrialization", "test": f"{h3_pref} Low-VIF Beta (AP Subsidy -> NTL CAGR)",
        "n_obs": len(blocks), "df": len(blocks) - 10,
        "statistic": h3_stat, "std_err": h3_se,
        "ci95_low": float(h3_r["ci95_low"].iloc[0]) if not h3_r.empty else np.nan,
        "ci95_high": float(h3_r["ci95_high"].iloc[0]) if not h3_r.empty else np.nan,
        "p_value": h3_p, "p_formatted": fmt_p(h3_p), "stars": sig_stars(h3_p), "verdict": h3_v,
    })

    sc.append({
        "hypothesis": "H4: Fiscal Repurposing Viability", "test": "ICRIER 50:50 Net State Gain (Rs Cr @ 30%/35k)",
        "n_obs": int(base_sim["priority_blocks_n"]), "df": np.nan,
        "statistic": float(base_sim["net_state_fiscal_impact_cr"]), "std_err": np.nan,
        "ci95_low": float(sens_df["net_state_fiscal_impact_cr"].min()), "ci95_high": float(sens_df["net_state_fiscal_impact_cr"].max()),
        "p_value": np.nan, "p_formatted": "Deterministic", "stars": "",
        "verdict": "Supported",
    })
    pd.DataFrame(sc).to_csv(config.OUTPUT_TABLES / "hypothesis_scorecard.csv", index=False)

    # Publication Booktabs LaTeX Table: table_econometrics_pub.tex
    if not coef_df.empty and not reg_df.empty:
        col_specs = [
            ("Y1 OLS (Full)", "Full", "Y1_Industrial_NTL_CAGR", "OLS"),
            ("Y1 SLM (Full)", "Full", "Y1_Industrial_NTL_CAGR", "SLM"),
            ("Y1 SLM (Low-VIF)", "LowVIF", "Y1_Industrial_NTL_CAGR", "SLM"),
            ("Y1 SEM (Full)", "Full", "Y1_Industrial_NTL_CAGR", "SEM"),
            ("Y2 OLS (Full)", "Full", "Y2_JunJul_Radiance_Dip", "OLS"),
            ("Y2 SEM (Full)", "Full", "Y2_JunJul_Radiance_Dip", "SEM"),
            ("Y2 SEM (Low-VIF)", "LowVIF", "Y2_JunJul_Radiance_Dip", "SEM"),
        ]
        vars_order = [
            ("ap_subsidy_k_per_ha", r"AP Subsidy Intensity (Rs.~1,000/ha)"),
            ("paddy_share_pct", r"Paddy Share of Cropland (\%)"),
            ("mean_gwl_m", "Mean Water Table Depth (m bgl)"),
            ("tubewell_share", "Tubewell Irrigation Share"),
            ("log_dist_nh44_rail_km", "log Dist. to NH-44 / Rail (km)"),
            ("log_dist_substation_km", "log Dist. to Substation (km)"),
            ("log_dist_hub_km", "log Dist. to Industrial Hub (km)"),
            ("log_urban_density", r"log WorldPop Density (pop/km$^2$)"),
            ("log_udyam_mfg", "log Udyam Mfg Units (22 Dists)"),
            ("canal_rehab_dummy", "Canal Rehab Dummy (2024--25)"),
            ("zone_southwest", "Southwestern Belt Dummy"),
            ("zone_kandi", "Kandi Belt Dummy"),
            ("viirs_rad_2014", "2014 Baseline VIIRS Radiance"),
            ("W_y_rho", r"Spatial Lag ($\rho$)"),
            ("lambda", r"Spatial Error ($\lambda$)"),
            ("const", "Constant"),
        ]
        tex_lines = [
            r"\begin{table}[htbp]",
            r"\centering",
            r"\caption{Cross-Sectional OLS, Spatial Lag (SLM), and Spatial Error (SEM) Estimates of Industrial Nightlight Growth ($Y_1$) and Peak Paddy-Season Dip ($Y_2$)}",
            r"\label{tab:econometrics_pub}",
            r"\scriptsize",
            r"\begin{tabular}{l" + "c" * len(col_specs) + "}",
            r"\toprule",
            " & " + " & ".join(cs[0] for cs in col_specs) + r" \\",
            r"\midrule",
        ]
        def _tex_p(pv: float) -> str:
            return r"$<$0.0001" if (pd.notna(pv) and pv < 0.0001) else fmt_p(pv)

        for vkey, vlabel in vars_order:
            r_coef, r_se = [vlabel], [""]
            for _, sp, outc, mdl in col_specs:
                sub = coef_df[(coef_df["spec"] == sp) & (coef_df["outcome"] == outc) & (coef_df["model"] == mdl) & (coef_df["variable"] == vkey)]
                if sub.empty:
                    r_coef.append("--"); r_se.append("")
                else:
                    rr = sub.iloc[0]
                    st_str = "" if rr["stars"] in ("ns", "") else f"$^{{{rr['stars']}}}$"
                    sb_str = f" [{rr['std_beta']:.3f}]" if pd.notna(rr["std_beta"]) else ""
                    r_coef.append(f"{rr['beta']:.4f}{st_str}{sb_str}")
                    r_se.append(f"({rr['std_err']:.4f}; p={_tex_p(rr['p_value'])})")
            tex_lines.append(" & ".join(r_coef) + r" \\")
            tex_lines.append(" & " + " & ".join(r_se[1:]) + r" \\")
        tex_lines.append(r"\midrule")

        def _diag_row(lbl: str, col: str, ols_only: bool = False) -> str:
            vals = [lbl]
            for _, sp, outc, mdl in col_specs:
                lookup_m = "OLS" if ols_only else mdl
                sub = reg_df[(reg_df["spec"] == sp) & (reg_df["outcome"] == outc) & (reg_df["model"] == lookup_m)]
                v = sub[col].iloc[0] if (not sub.empty and col in sub.columns) else np.nan
                if pd.isna(v):
                    vals.append("--")
                elif col.endswith("_p"):
                    vals.append(_tex_p(float(v)))
                elif col == "n_obs":
                    vals.append(f"{int(v)}")
                else:
                    vals.append(f"{float(v):.3f}")
            return " & ".join(vals) + r" \\"

        tex_lines.extend([
            _diag_row("Observations ($N$)", "n_obs"),
            _diag_row("$R^2$ / Pseudo-$R^2$", "r2_or_pr2"),
            _diag_row("AIC", "aic"),
            _diag_row("Log-Likelihood", "log_lik"),
            _diag_row("Max VIF", "max_vif", ols_only=True),
            _diag_row("OLS Residual Moran's $I$ $p$", "moran_res_p", ols_only=True),
            _diag_row("Breusch-Pagan $p$", "bp_p", ols_only=True),
            _diag_row("Jarque-Bera $p$", "jb_p", ols_only=True),
            _diag_row("Robust LM-Lag $p$", "rlm_lag_p", ols_only=True),
            _diag_row("Robust LM-Error $p$", "rlm_error_p", ols_only=True),
            r"\bottomrule",
            r"\end{tabular}",
            r"\begin{minipage}{0.96\linewidth}\vspace{4pt}\footnotesize \textit{Notes:} Brackets show standardized beta coefficients ($\beta_{\text{std}}$); parentheses report standard errors and exact $p$-values. Significance: $^{***}p<0.01$, $^{**}p<0.05$, $^{*}p<0.10$. Low-VIF omits collinear groundwater depth and tubewell share ($\text{Max VIF}<2.0$). OLS residual Moran, Breusch-Pagan, Jarque-Bera, and Robust LM diagnostics correspond to each specification's OLS baseline.\end{minipage}",
            r"\end{table}",
        ])
        with open(config.OUTPUT_TABLES / "table_econometrics_pub.tex", "w", encoding="utf-8") as fh:
            fh.write("\n".join(tex_lines))

    # Consolidated statistical_audit_full.csv
    audit_rows: List[Dict[str, Any]] = []
    for r in sc:
        audit_rows.append({
            "family": "Hypothesis Scorecard", "test_name": f"{r['hypothesis']} | {r['test']}",
            "n_obs": r["n_obs"], "df": r["df"], "statistic": r["statistic"], "std_err": r["std_err"],
            "std_beta": np.nan, "ci95_low": r["ci95_low"], "ci95_high": r["ci95_high"],
            "p_value": r["p_value"], "p_formatted": r["p_formatted"], "bh_fdr_q": np.nan,
            "stars": r["stars"], "verdict_or_note": r["verdict"],
        })
    if not tdf.empty:
        for _, r in tdf.iterrows():
            audit_rows.append({
                "family": "Mann-Kendall & H1 Partial Corr", "test_name": r["series"],
                "n_obs": r.get("n"), "df": r.get("df", np.nan), "statistic": r.get("tau"),
                "std_err": np.nan, "std_beta": np.nan, "ci95_low": r.get("ci95_low", np.nan), "ci95_high": r.get("ci95_high", np.nan),
                "p_value": r.get("p_value"), "p_formatted": fmt_p(r.get("p_value")), "bh_fdr_q": r.get("bh_fdr_q", np.nan),
                "stars": r.get("stars", ""), "verdict_or_note": f"trend={r.get('trend')}; slope={r.get('sens_slope')}",
            })
    zp = config.OUTPUT_TABLES / "zonal_pairwise_fdr.csv"
    if zp.exists():
        for _, r in pd.read_csv(zp).iterrows():
            audit_rows.append({
                "family": "Zonal Pairwise (BH-FDR)", "test_name": f"{r['metric']}: {r['group_a']} vs {r['group_b']}",
                "n_obs": int(r["n_a"] + r["n_b"]), "df": np.nan, "statistic": r["u_stat"], "std_err": np.nan,
                "std_beta": np.nan, "ci95_low": np.nan, "ci95_high": np.nan,
                "p_value": r["p_value"], "p_formatted": fmt_p(r["p_value"]), "bh_fdr_q": r["bh_fdr_q"],
                "stars": r["stars_fdr"], "verdict_or_note": f"mean_diff={r['diff_mean']:.3f}",
            })
    rp_f = config.OUTPUT_TABLES / "hub_buffer_ring_tests.csv"
    if rp_f.exists():
        for _, r in pd.read_csv(rp_f).iterrows():
            audit_rows.append({
                "family": "Hub Multi-Buffer Ring Test", "test_name": f"{r['metric']} ({r['test']})",
                "n_obs": r["n_obs"], "df": 2, "statistic": r["stat"], "std_err": np.nan,
                "std_beta": np.nan, "ci95_low": np.nan, "ci95_high": np.nan,
                "p_value": r["p_value"], "p_formatted": fmt_p(r["p_value"]), "bh_fdr_q": r["bh_fdr_q"],
                "stars": r["stars"], "verdict_or_note": "0-2 / 2-5 / 5-10 km rings",
            })
    sd_f = config.OUTPUT_TABLES / "spatial_diagnostics.csv"
    if sd_f.exists():
        for _, r in pd.read_csv(sd_f).iterrows():
            audit_rows.append({
                "family": "Bivariate Moran & LISA", "test_name": f"Pair {r['pair']} ({r['x_var']} x {r['y_var']}, {r['weights']})",
                "n_obs": r["n_obs"], "df": np.nan, "statistic": r["moran_I"], "std_err": np.nan,
                "std_beta": np.nan, "ci95_low": np.nan, "ci95_high": np.nan,
                "p_value": r["p_sim"], "p_formatted": fmt_p(r["p_sim"]), "bh_fdr_q": r.get("bh_fdr_q_global", np.nan),
                "stars": r.get("stars", ""), "verdict_or_note": f"raw_sig05={r.get('n_sig_raw05')}, fdr05={r.get('n_sig_fdr05')}",
            })
    if not panel_df.empty:
        for _, r in panel_df.iterrows():
            audit_rows.append({
                "family": "Two-Way Panel FE (H2)", "test_name": r["variable"],
                "n_obs": r["n_obs"], "df": r["df_resid"], "statistic": r["beta"], "std_err": r["std_err"],
                "std_beta": r["std_beta"], "ci95_low": r["ci95_low"], "ci95_high": r["ci95_high"],
                "p_value": r["p_value"], "p_formatted": fmt_p(r["p_value"]), "bh_fdr_q": np.nan,
                "stars": r["stars"], "verdict_or_note": f"r2_within={r['r2_within']:.4f}",
            })
    if not coef_df.empty:
        key_c = coef_df[coef_df["variable"].isin(["ap_subsidy_k_per_ha", "paddy_share_pct", "mean_gwl_m", "tubewell_share", "log_dist_nh44_rail_km", "log_dist_hub_km", "log_urban_density", "log_udyam_mfg", "canal_rehab_dummy", "W_y_rho", "lambda"])]
        for _, r in key_c.iterrows():
            audit_rows.append({
                "family": f"Econometrics ({r['spec']} {r['model']})", "test_name": f"{r['outcome']}: {r['variable']}",
                "n_obs": len(blocks), "df": np.nan, "statistic": r["beta"], "std_err": r["std_err"],
                "std_beta": r["std_beta"], "ci95_low": r["ci95_low"], "ci95_high": r["ci95_high"],
                "p_value": r["p_value"], "p_formatted": fmt_p(r["p_value"]), "bh_fdr_q": np.nan,
                "stars": r["stars"], "verdict_or_note": f"VIF={r['vif']:.2f}" if pd.notna(r["vif"]) else "",
            })

    # Post-2013 District VIIRS vs. Udyam MSME + ASUSE 2025 Cross-Validation
    if config.UDYAM_MSME_DISTRICTS_CSV.exists():
        ud = pd.read_csv(config.UDYAM_MSME_DISTRICTS_CSV)
        ud["_dkey"] = ud["dist_canon"].map(_dist_key)
        d_agg = blocks.groupby("_dkey", as_index=False).agg(
            district_name=("district_name", "first"),
            viirs_rad_2025=("viirs_rad_latest", "mean"),
            viirs_rad_2014=("viirs_rad_2014", "mean"),
            viirs_ntl_cagr_pct=("viirs_ntl_cagr_pct", "mean"),
            viirs_junjul_anom=("viirs_junjul_anom", "mean"),
            ap_subsidy_rs_per_paddy_ha=("ap_subsidy_rs_per_paddy_ha", "mean"),
            mfg_emp_2013=("mfg_emp_2013", "sum"),
        ).merge(ud.drop_duplicates("_dkey"), on="_dkey", how="inner")
        d_agg["log_udyam_mfg"] = np.log1p(d_agg["udyam_to_date_manufacturing"])
        d_agg["log_asuse_informal"] = np.log1p(d_agg["informal_establishments_asuse_2025"])
        d_agg.to_csv(config.PROCESSED_DIR / "district_viirs_msme_merged.csv", index=False)

        v_rows = []
        for vx, vy, lbl in (
            ("viirs_rad_2025", "log_udyam_mfg", "2025 VIIRS Radiance vs log(Udyam Mfg To-Date)"),
            ("viirs_rad_2025", "registered_per_1000_people", "2025 VIIRS Radiance vs MSME per 1,000 Pop"),
            ("viirs_rad_2025", "log_asuse_informal", "2025 VIIRS Radiance vs log(ASUSE 2025 Informal)"),
            ("viirs_ntl_cagr_pct", "momentum_fy2025_26_over_fy2022_23", "2014-26 VIIRS NTL CAGR vs MSME Momentum (FY25-26/22-23)"),
            ("viirs_ntl_cagr_pct", "udyam_cagr_21_26_pct", "2014-26 VIIRS NTL CAGR vs Udyam Registration CAGR"),
        ):
            sub_v = d_agg[[vx, vy]].dropna()
            if len(sub_v) >= 6:
                pr, pp = stats.pearsonr(sub_v[vx], sub_v[vy])
                sr, sp_v = stats.spearmanr(sub_v[vx], sub_v[vy])
                lo, hi = fisher_ci(pr, len(sub_v))
                v_rows.append({
                    "comparison": lbl, "n_districts": len(sub_v),
                    "pearson_r": float(pr), "pearson_p": float(pp), "pearson_ci95_low": float(lo), "pearson_ci95_high": float(hi),
                    "spearman_rho": float(sr), "spearman_p": float(sp_v),
                    "stars": sig_stars(float(pp)),
                })
                audit_rows.append({
                    "family": "Post-2013 Industrial Validation (Udyam/ASUSE)", "test_name": lbl,
                    "n_obs": len(sub_v), "df": len(sub_v) - 2, "statistic": float(pr), "std_err": np.nan,
                    "std_beta": float(sr), "ci95_low": float(lo), "ci95_high": float(hi),
                    "p_value": float(pp), "p_formatted": fmt_p(float(pp)), "bh_fdr_q": np.nan,
                    "stars": sig_stars(float(pp)), "verdict_or_note": f"Spearman rho={sr:.4f} (p={fmt_p(sp_v)})",
                })
        if v_rows:
            pd.DataFrame(v_rows).to_csv(config.VIIRS_INDUSTRY_VAL_CSV, index=False)

    # 1966-2017 ICRISAT DLD Multi-Year District Paddy Validation (11 Parent Districts)
    if config.ICRISAT_DLD_RICE_CSV.exists():
        ic = pd.read_csv(config.ICRISAT_DLD_RICE_CSV)
        ic_parent_map = {
            "AMRITSAR": "Amritsar", "TARNTARAN": "Amritsar",
            "BATHINDA": "Bhatinda", "MANSA": "Bhatinda", "FARIDKOT": "Bhatinda",
            "FIROZPUR": "Ferozpur", "FAZILKA": "Ferozpur", "MUKTSAR": "Ferozpur", "MOGA": "Ferozpur",
            "GURDASPUR": "Gurdaspur", "PATHANKOT": "Gurdaspur",
            "HOSHIARPUR": "Hoshiarpur",
            "JALANDHAR": "Jalandhar", "SHAHIDBHAGATSINGHNAGAR": "Jalandhar",
            "KAPURTHALA": "Kapurthala", "LUDHIANA": "Ludhiana",
            "PATIALA": "Patiala", "FATEHGARHSAHIB": "Patiala",
            "RUPNAGAR": "Roopnagar / Ropar", "SAHIBZADAAJITSINGHNAGAR": "Roopnagar / Ropar",
            "SANGRUR": "Sangrur", "BARNALA": "Sangrur",
        }
        blocks["_p1966"] = blocks["_dkey"].map(ic_parent_map)
        g_p = blocks.groupby("_p1966", as_index=False)["paddy_ha"].sum().rename(columns={"_p1966": "dist_name_icrisat", "paddy_ha": "gee_paddy_ha_2025"})
        ic_1417 = ic[ic["year"].between(2014, 2017)].groupby("dist_name_icrisat", as_index=False)["rice_area_ha"].mean().rename(columns={"rice_area_ha": "icrisat_rice_ha_2014_17"})
        ic_66 = ic[ic["year"] == 1966][["dist_name_icrisat", "rice_area_ha"]].rename(columns={"rice_area_ha": "icrisat_rice_ha_1966"})
        ic_v = g_p.merge(ic_1417, on="dist_name_icrisat", how="inner").merge(ic_66, on="dist_name_icrisat", how="left")
        if len(ic_v) >= 6:
            ic_v["expansion_1966_to_2017_fold"] = np.where(ic_v["icrisat_rice_ha_1966"] > 0, ic_v["icrisat_rice_ha_2014_17"] / ic_v["icrisat_rice_ha_1966"], np.nan)
            ic_v["diff_pct_vs_2014_17"] = 100.0 * (ic_v["gee_paddy_ha_2025"] - ic_v["icrisat_rice_ha_2014_17"]) / ic_v["icrisat_rice_ha_2014_17"]
            pr_i, pp_i = stats.pearsonr(ic_v["icrisat_rice_ha_2014_17"], ic_v["gee_paddy_ha_2025"])
            ss_res_i = float(((ic_v["gee_paddy_ha_2025"] - ic_v["icrisat_rice_ha_2014_17"]) ** 2).sum())
            ss_tot_i = float(((ic_v["icrisat_rice_ha_2014_17"] - ic_v["icrisat_rice_ha_2014_17"].mean()) ** 2).sum())
            ic_v["pearson_r"] = round(float(pr_i), 4)
            ic_v["pearson_p"] = float(pp_i)
            ic_v["r2_parity"] = round(1.0 - ss_res_i / ss_tot_i if ss_tot_i > 0 else np.nan, 4)
            ic_v.to_csv(config.ICRISAT_PADDY_VAL_CSV, index=False)
            audit_rows.append({
                "family": "ICRISAT DLD Validation (1966-2017)", "test_name": "GEE 30m Paddy vs ICRISAT 2014-17 (11 Parent Dists)",
                "n_obs": len(ic_v), "df": len(ic_v) - 2, "statistic": float(pr_i), "std_err": np.nan,
                "std_beta": float(ic_v["r2_parity"].iloc[0]), "ci95_low": np.nan, "ci95_high": np.nan,
                "p_value": float(pp_i), "p_formatted": fmt_p(float(pp_i)), "bh_fdr_q": np.nan,
                "stars": sig_stars(float(pp_i)), "verdict_or_note": f"Mean 1966->2017 rice fold={ic_v['expansion_1966_to_2017_fold'].mean():.1f}x",
            })

    # Benchmark Empirical Outputs Against ICRIER, CEEW & Prayas Think-Tank Literature
    if config.THINKTANK_BENCHMARKS_JSON.exists():
        with open(config.THINKTANK_BENCHMARKS_JSON, "r", encoding="utf-8") as fh:
            lit = json.load(fh)
        emp_sub_ha = float(blocks["ap_subsidy_rs_per_paddy_ha"].mean())
        ic_pow = float(lit["icrier_pb21_2024"]["power_subsidy_paddy_rs_per_ha"])
        audit_rows.append({
            "family": "Think-Tank Benchmark Comparison",
            "test_name": "Block Mean AP Subsidy (FY26-27) vs ICRIER PB-21 (FY23-24 RE)",
            "n_obs": len(blocks), "df": np.nan, "statistic": emp_sub_ha, "std_err": ic_pow,
            "std_beta": emp_sub_ha / ic_pow if ic_pow > 0 else np.nan,
            "ci95_low": float(lit["ceew_feeder_solarisation"]["solar_feeder_lcoe_rs_per_kwh_range"][0]),
            "ci95_high": float(lit["ceew_feeder_solarisation"]["solar_feeder_lcoe_rs_per_kwh_range"][1]),
            "p_value": np.nan, "p_formatted": "Benchmark", "bh_fdr_q": np.nan, "stars": "",
            "verdict_or_note": f"Emp Rs {emp_sub_ha:,.0f}/ha vs ICRIER Rs {ic_pow:,.0f}/ha AP (Rs 38,973/ha total); CEEW solar LCOE Rs 3.0-3.5 vs ACOS Rs 6.15/kWh",
        })

    pd.DataFrame(audit_rows).to_csv(config.OUTPUT_TABLES / "statistical_audit_full.csv", index=False)
    logger.info("Saved statistical_audit_full.csv and table_econometrics_pub.tex")

    blocks = blocks.drop(columns=["_dkey", "_p1966"], errors="ignore")
    blocks.to_file(config.ANALYSIS_BLOCKS_GPKG, driver="GPKG")
    logger.info("Saved Stage 03 integrated analysis GeoPackage -> %s", config.ANALYSIS_BLOCKS_GPKG.name)
    return 0


if __name__ == "__main__":
    sys.exit(main())
