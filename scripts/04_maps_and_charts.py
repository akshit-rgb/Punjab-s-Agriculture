#!/usr/bin/env python3
"""
Stage 04: Publication-Grade 300 DPI Maps, Charts & Analytical Report
=====================================================================
Project Root: C:\\Users\\gkd\\Downloads\\punjab_project

Exports strictly from real processed data:
  - 5 Maps (300 DPI PNG + <5 MB Folium HTML) in output\\maps\\
  - 5 Charts (300 DPI PNG + Plotly CDN HTML) in output\\charts\\
  - Findings Report (Punjab_Findings_Report.md) + Scorecard PNG in output\\report\\
"""

from __future__ import annotations

import json
import logging
import re
import shutil
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import folium
import geopandas as gpd
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from libpysal.weights import KNN, Queen, attach_islands, lag_spatial
from matplotlib.patches import FancyArrowPatch, Patch, Rectangle
from plotly.subplots import make_subplots
from shapely.geometry import Point

BASE_DIR = Path(r"C:\Users\gkd\Downloads\punjab_project")
if str(BASE_DIR) not in sys.path:
    sys.path.insert(0, str(BASE_DIR))

import config  # noqa: E402

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial"],
    "axes.titlesize": 13,
    "axes.titleweight": "bold",
    "axes.labelsize": 10,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.dpi": 300,
})

FOOTNOTE = "Sources: Sentinel-1/2 & WorldCover, NOAA VIIRS DNB, CHIRPS, GRACE (GEE); CGWB/NWDP; OSM; SHRUG v2.2; PRS/PSERC/ICRIER FY 2026-27."
BIV_COLORS = {
    (0, 0): "#e8e8e8", (0, 1): "#ace4e4", (0, 2): "#5ac8c8",
    (1, 0): "#dfb0d6", (1, 1): "#a5add3", (1, 2): "#5698b9",
    (2, 0): "#be64ac", (2, 1): "#8c62aa", (2, 2): "#3b4994",
}
LISA_COLORS = {
    "High-High": "#d7191c", "High-Low": "#fdae61",
    "Low-High": "#abd9e9", "Low-Low": "#2c7bb6", "Not Significant": "#e5e7eb",
}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def save_png(fig: plt.Figure, path: Path, logger: logging.Logger) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=300, bbox_inches="tight", pad_inches=0.18, facecolor="white")
    plt.close(fig)
    logger.info("Saved 300 DPI PNG -> %s", path.name)


def save_plotly_dual(fig: go.Figure, html_path: Path, png_path: Path, fallback_fn: Any, logger: logging.Logger) -> None:
    html_path.parent.mkdir(parents=True, exist_ok=True)
    fig.write_html(str(html_path), include_plotlyjs="cdn", full_html=True)
    logger.info("Saved HTML -> %s (%.1f KB)", html_path.name, html_path.stat().st_size / 1024.0)
    try:
        fig.write_image(str(png_path), width=1400, height=780, scale=3)
        logger.info("Saved Kaleido PNG -> %s", png_path.name)
    except Exception:
        fallback_fn(png_path)


def simplify_4326(gdf: gpd.GeoDataFrame, cols: List[str], tol: float = 50.0) -> gpd.GeoDataFrame:
    keep = [c for c in cols if c in gdf.columns]
    sub = gdf[keep + ["geometry"]].copy()
    sub["geometry"] = sub.geometry.simplify(tol, preserve_topology=True)
    return sub.to_crs(config.GEOGRAPHIC_CRS)


def decorate_map(ax: plt.Axes, gdf: gpd.GeoDataFrame, title: str, subtitle: str, bar_km: int = 50) -> None:
    xmin, ymin, xmax, ymax = gdf.total_bounds
    dx, dy = xmax - xmin, ymax - ymin
    nx, ny0, ny1 = xmax - 0.06 * dx, ymax - 0.14 * dy, ymax - 0.05 * dy
    ax.add_patch(FancyArrowPatch((nx, ny0), (nx, ny1), arrowstyle="-|>,head_length=8,head_width=5", lw=1.5, color="#0f172a", zorder=10))
    ax.text(nx, ny1 + 0.012 * dy, "N", ha="center", va="bottom", fontsize=10, fontweight="bold", color="#0f172a")

    sb_len = bar_km * 1000.0
    x0, y0, h = xmin + 0.04 * dx, ymin + 0.04 * dy, 0.012 * dy
    ax.add_patch(Rectangle((x0, y0), sb_len / 2.0, h, facecolor="#0f172a", edgecolor="#0f172a", zorder=10))
    ax.add_patch(Rectangle((x0 + sb_len / 2.0, y0), sb_len / 2.0, h, facecolor="white", edgecolor="#0f172a", zorder=10))
    ax.text(x0, y0 - 0.012 * dy, "0", ha="center", va="top", fontsize=8)
    ax.text(x0 + sb_len / 2.0, y0 - 0.012 * dy, f"{bar_km // 2}", ha="center", va="top", fontsize=8)
    ax.text(x0 + sb_len, y0 - 0.012 * dy, f"{bar_km} km", ha="center", va="top", fontsize=8)

    ax.set_axis_off()
    ax.set_title(title, loc="left", fontsize=13.5, fontweight="bold", pad=22, color="#0f172a")
    ax.text(0.0, 1.015, subtitle, transform=ax.transAxes, fontsize=9.2, color="#475569", va="bottom")


def add_footnote(fig: plt.Figure) -> None:
    fig.text(0.015, 0.01, FOOTNOTE, fontsize=7.5, color="#64748b", ha="left")


# ---------------------------------------------------------------------------
# 5 MAPS
# ---------------------------------------------------------------------------
def build_map1_paddy_gw(gdf: gpd.GeoDataFrame, dist: gpd.GeoDataFrame, logger: logging.Logger) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 8.5))
    if "paddy_share_pct" in gdf.columns and gdf["paddy_share_pct"].notna().any():
        gdf.plot(ax=ax1, column="paddy_share_pct", cmap="YlGn", edgecolor="#94a3b8", lw=0.35, legend=True, legend_kwds={"label": "Paddy Cropland Share (%)", "shrink": 0.6})
    else:
        gdf.plot(ax=ax1, color="#e2e8f0", edgecolor="#94a3b8", lw=0.35)
    dist.boundary.plot(ax=ax1, color="#1e293b", lw=0.75)
    decorate_map(ax1, gdf, "A. Paddy Monoculture Intensity", "SAR + Optical paddy share of cropland (%)")

    if "mean_gwl_m" in gdf.columns and gdf["mean_gwl_m"].notna().any():
        gdf.plot(ax=ax2, column="mean_gwl_m", cmap="cividis_r", edgecolor="#94a3b8", lw=0.35, legend=True, legend_kwds={"label": "Mean Water Table Depth (m bgl)", "shrink": 0.6})
    else:
        gdf.plot(ax=ax2, color="#e2e8f0", edgecolor="#94a3b8", lw=0.35)
    dist.boundary.plot(ax=ax2, color="#1e293b", lw=0.75)
    decorate_map(ax2, gdf, "B. Groundwater Depletion Hotspots", "Kriged/IDW CGWB mean depth (m bgl)")
    add_footnote(fig)
    save_png(fig, config.OUTPUT_MAPS / "map_01_paddy_groundwater_stress.png", logger)

    s4326 = simplify_4326(gdf, ["block_name", "district_name", "paddy_share_pct", "mean_gwl_m", "gwsi_score"])
    m = folium.Map(location=[31.05, 75.4], zoom_start=8, tiles="CartoDB positron")
    vmax = max(float(s4326["gwsi_score"].max()), 1.0)
    cmap = mpl.colormaps["cividis_r"]
    folium.GeoJson(
        s4326, name="Groundwater Stress Index (GWSI)",
        style_function=lambda f: {"fillColor": mpl.colors.to_hex(cmap(min(float(f["properties"].get("gwsi_score") or 0) / vmax, 1.0))), "color": "#475569", "weight": 0.6, "fillOpacity": 0.78},
        tooltip=folium.GeoJsonTooltip(fields=["block_name", "district_name", "paddy_share_pct", "mean_gwl_m", "gwsi_score"], aliases=["Block:", "District:", "Paddy Share (%):", "GW Depth (m):", "GWSI (0-100):"], localize=True),
    ).add_to(m)
    folium.LayerControl().add_to(m)
    m.save(str(config.OUTPUT_MAPS / "map_01_paddy_groundwater_stress.html"))


def build_map2_proximity_corridors(gdf: gpd.GeoDataFrame, dist: gpd.GeoDataFrame, logger: logging.Logger) -> None:
    subs = gpd.read_file(config.SUBSTATIONS_GPKG).to_crs(config.CRS) if config.SUBSTATIONS_GPKG.exists() else gpd.GeoDataFrame(geometry=[], crs=config.CRS)
    rr = gpd.read_file(config.ROADS_RAIL_GPKG).to_crs(config.CRS) if config.ROADS_RAIL_GPKG.exists() else gpd.GeoDataFrame(geometry=[], crs=config.CRS)

    fig, ax = plt.subplots(figsize=(10.5, 10.5))
    gdf.plot(ax=ax, column="dist_nh44_rail_km", cmap="viridis", edgecolor="#94a3b8", lw=0.35, legend=True, legend_kwds={"label": "Distance to NH-44 / Rail Corridor (km)", "shrink": 0.55})
    dist.boundary.plot(ax=ax, color="#1e293b", lw=0.75)
    if not rr.empty:
        rr.plot(ax=ax, color="#f97316", lw=0.9, alpha=0.8, label="NH-44 / Highways & Rail")
    if not subs.empty:
        subs.centroid.plot(ax=ax, color="#dc2626", marker="^", markersize=18, zorder=7, label="Substations")

    hub_pts = gpd.GeoSeries([Point(lon, lat) for lat, lon in config.INDUSTRIAL_HUBS_4326.values()], crs=config.GEOGRAPHIC_CRS).to_crs(config.CRS)
    for (hub_name, _), pt in zip(config.INDUSTRIAL_HUBS_4326.items(), hub_pts):
        for r_m, ls in ((2000, "-"), (5000, "--"), (10000, ":")):
            gpd.GeoSeries([pt.buffer(r_m)], crs=config.CRS).boundary.plot(ax=ax, color="#0f172a", ls=ls, lw=0.9)
        ax.annotate(hub_name, (pt.x, pt.y), xytext=(6, 6), textcoords="offset points", fontsize=8.5, fontweight="bold", bbox=dict(boxstyle="round,pad=0.2", fc="white", alpha=0.85))

    decorate_map(ax, gdf, "Industrial Corridors, Substations & Proximity Gradient", "2/5/10 km hub rings, OSM substations, NH-44/rail corridors, and block distance (km)")
    add_footnote(fig)
    save_png(fig, config.OUTPUT_MAPS / "map_02_proximity_industrial_corridors.png", logger)

    s4326 = simplify_4326(gdf, ["block_name", "district_name", "dist_nh44_rail_km", "dist_substation_km", "dist_hub_km", "nearest_hub_name"])
    m = folium.Map(location=[31.05, 75.4], zoom_start=8, tiles="CartoDB positron")
    folium.GeoJson(
        s4326, name="Proximity to NH-44 / Rail",
        style_function=lambda f: {"fillColor": "#bae6fd", "color": "#475569", "weight": 0.6, "fillOpacity": 0.45},
        tooltip=folium.GeoJsonTooltip(fields=["block_name", "district_name", "dist_nh44_rail_km", "dist_substation_km", "dist_hub_km", "nearest_hub_name"], localize=True),
    ).add_to(m)
    for hub, (lat, lon) in config.INDUSTRIAL_HUBS_4326.items():
        folium.Marker([lat, lon], tooltip=hub).add_to(m)
        for rad in (2000, 5000, 10000):
            folium.Circle([lat, lon], radius=rad, color="#0f172a", weight=1, fill=False).add_to(m)
    folium.LayerControl().add_to(m)
    m.save(str(config.OUTPUT_MAPS / "map_02_proximity_industrial_corridors.html"))


def build_map3_bivariate_subsidy_growth(gdf: gpd.GeoDataFrame, dist: gpd.GeoDataFrame, logger: logging.Logger) -> None:
    req = ["ap_subsidy_rs_per_paddy_ha", "viirs_ntl_cagr_pct"]
    if not all(c in gdf.columns for c in req) or gdf[req].dropna().shape[0] < 6:
        logger.warning("Map 3 skipped: insufficient %s.", req)
        return
    df = gdf.copy()
    valid = df[req].dropna().index
    s_b = pd.qcut(df.loc[valid, "ap_subsidy_rs_per_paddy_ha"].rank(method="first"), 3, labels=[0, 1, 2]).astype(int)
    n_b = pd.qcut(df.loc[valid, "viirs_ntl_cagr_pct"].rank(method="first"), 3, labels=[0, 1, 2]).astype(int)
    df["biv_color"] = "#e5e7eb"
    df["biv_label"] = "No Industrial Mask"
    for i in valid:
        r, c = int(s_b.loc[i]), int(n_b.loc[i])
        df.loc[i, "biv_color"] = BIV_COLORS[(r, c)]
        df.loc[i, "biv_label"] = f"{('Low','Mid','High')[r]} Subsidy / {('Low','Mid','High')[c]} NTL"

    fig, ax = plt.subplots(figsize=(10.5, 10.5))
    df.plot(ax=ax, color=df["biv_color"], edgecolor="#94a3b8", lw=0.35)
    dist.boundary.plot(ax=ax, color="#1e293b", lw=0.8)
    decorate_map(ax, df, "AP Power Subsidy Intensity vs. Industrial NTL Growth (2014–2026)", "Block tertiles of AP subsidy (₹/paddy ha) vs. masked industrial VIIRS CAGR (%)")

    lax = fig.add_axes([0.14, 0.14, 0.15, 0.15])
    for r in range(3):
        for c in range(3):
            lax.add_patch(Rectangle((c, r), 1, 1, facecolor=BIV_COLORS[(r, c)], edgecolor="white", lw=1.2))
    lax.set_xlim(0, 3); lax.set_ylim(0, 3)
    lax.set_xticks([0.5, 1.5, 2.5]); lax.set_xticklabels(["Low", "Mid", "High"], fontsize=7.5)
    lax.set_yticks([0.5, 1.5, 2.5]); lax.set_yticklabels(["Low", "Mid", "High"], fontsize=7.5)
    lax.set_xlabel("Industrial NTL CAGR →", fontsize=8, fontweight="bold")
    lax.set_ylabel("AP Subsidy / ha →", fontsize=8, fontweight="bold")
    for s in lax.spines.values():
        s.set_visible(False)
    add_footnote(fig)
    save_png(fig, config.OUTPUT_MAPS / "map_03_bivariate_subsidy_vs_growth.png", logger)

    s4326 = simplify_4326(df, ["block_name", "district_name", "ap_subsidy_rs_per_paddy_ha", "viirs_ntl_cagr_pct", "biv_color", "biv_label"])
    m = folium.Map(location=[31.05, 75.4], zoom_start=8, tiles="CartoDB positron")
    folium.GeoJson(
        s4326, name="Bivariate Subsidy vs Growth",
        style_function=lambda f: {"fillColor": f["properties"]["biv_color"], "color": "#475569", "weight": 0.6, "fillOpacity": 0.8},
        tooltip=folium.GeoJsonTooltip(fields=["block_name", "district_name", "ap_subsidy_rs_per_paddy_ha", "viirs_ntl_cagr_pct", "biv_label"], localize=True),
    ).add_to(m)
    m.save(str(config.OUTPUT_MAPS / "map_03_bivariate_subsidy_vs_growth.html"))


def build_map4_lisa(gdf: gpd.GeoDataFrame, dist: gpd.GeoDataFrame, logger: logging.Logger) -> None:
    if "lisa_cluster_a" not in gdf.columns:
        logger.warning("Map 4 skipped: missing lisa_cluster_a.")
        return
    df = gdf.copy()
    df["lisa_color"] = df["lisa_cluster_a"].map(LISA_COLORS).fillna("#e5e7eb")
    fig, ax = plt.subplots(figsize=(10.5, 10.5))
    df.plot(ax=ax, color=df["lisa_color"], edgecolor="#94a3b8", lw=0.35)
    dist.boundary.plot(ax=ax, color="#1e293b", lw=0.8)
    decorate_map(ax, df, "Bivariate LISA Spatial Clusters (p < 0.05)", "AP subsidy intensity vs. industrial NTL growth (Queen contiguity, 999 permutations)")
    ax.legend(handles=[Patch(facecolor=v, edgecolor="#64748b", label=k) for k, v in LISA_COLORS.items()], title="LISA Cluster", loc="lower right", frameon=True)
    add_footnote(fig)
    save_png(fig, config.OUTPUT_MAPS / "map_04_bivariate_lisa_clusters.png", logger)

    s4326 = simplify_4326(df, ["block_name", "district_name", "lisa_cluster_a", "lisa_I_a", "lisa_p_a", "lisa_color"])
    m = folium.Map(location=[31.05, 75.4], zoom_start=8, tiles="CartoDB positron")
    folium.GeoJson(
        s4326, name="Bivariate LISA",
        style_function=lambda f: {"fillColor": f["properties"]["lisa_color"], "color": "#475569", "weight": 0.6, "fillOpacity": 0.8},
        tooltip=folium.GeoJsonTooltip(fields=["block_name", "district_name", "lisa_cluster_a", "lisa_I_a", "lisa_p_a"], localize=True),
    ).add_to(m)
    m.save(str(config.OUTPUT_MAPS / "map_04_bivariate_lisa_clusters.html"))


def build_map5_priority(gdf: gpd.GeoDataFrame, dist: gpd.GeoDataFrame, logger: logging.Logger) -> None:
    fig, ax = plt.subplots(figsize=(10.5, 10.5))
    gdf[gdf["is_priority_block"] == 0].plot(ax=ax, color="#f1f5f9", edgecolor="#cbd5e1", lw=0.35)
    pri = gdf[gdf["is_priority_block"] == 1]
    if not pri.empty:
        pri.plot(ax=ax, column="gw_saved_mcm_per_cr", cmap="viridis", edgecolor="#334155", lw=0.5, legend=True, legend_kwds={"label": "Groundwater Saved (MCM per ₹ Crore State Outlay)", "shrink": 0.55})
    dist.boundary.plot(ax=ax, color="#0f172a", lw=0.8)
    decorate_map(ax, gdf, "ICRIER 50:50 Policy Repurposing Priority Blocks", "Top 25% subsidy-intensive blocks ranked by MCM groundwater saved per ₹ Cr (30% shift @ ₹35k/ha)")
    add_footnote(fig)
    save_png(fig, config.OUTPUT_MAPS / "map_05_policy_repurposing_priority.png", logger)

    s4326 = simplify_4326(gdf, ["block_name", "district_name", "is_priority_block", "gw_saved_mcm", "net_state_fiscal_impact_cr", "gw_saved_mcm_per_cr"])
    vmax = max(float(s4326["gw_saved_mcm_per_cr"].max()), 1e-6)
    cmap = mpl.colormaps["viridis"]
    m = folium.Map(location=[31.05, 75.4], zoom_start=8, tiles="CartoDB positron")
    folium.GeoJson(
        s4326, name="Priority Repurposing Blocks",
        style_function=lambda f: {"fillColor": mpl.colors.to_hex(cmap(min(float(f["properties"].get("gw_saved_mcm_per_cr") or 0) / vmax, 1.0))) if f["properties"].get("is_priority_block") else "#f1f5f9", "color": "#475569", "weight": 0.6, "fillOpacity": 0.8 if f["properties"].get("is_priority_block") else 0.4},
        tooltip=folium.GeoJsonTooltip(fields=["block_name", "district_name", "gw_saved_mcm", "net_state_fiscal_impact_cr", "gw_saved_mcm_per_cr"], localize=True),
    ).add_to(m)
    m.save(str(config.OUTPUT_MAPS / "map_05_policy_repurposing_priority.html"))


# ---------------------------------------------------------------------------
# 5 CHARTS
# ---------------------------------------------------------------------------
def build_chart1_growth_vs_proximity(logger: logging.Logger) -> None:
    p = config.OUTPUT_TABLES / "proximity_growth_summary.csv"
    if not p.exists():
        logger.warning("Chart 1 skipped: missing proximity_growth_summary.csv.")
        return
    df = pd.read_csv(p)
    fig = make_subplots(specs=[[{"secondary_y": True}]])
    if "viirs_ntl_cagr_pct" in df.columns:
        fig.add_trace(go.Bar(x=df["hub_dist_band"], y=df["viirs_ntl_cagr_pct"], name="VIIRS Industrial NTL CAGR (%)", marker_color="#0072B2"), secondary_y=False)
    if "mfg_emp_pct_chg_05_13" in df.columns:
        fig.add_trace(go.Scatter(x=df["hub_dist_band"], y=df["mfg_emp_pct_chg_05_13"], name="SHRUG Mfg Emp Growth 2005–13 (%)", mode="lines+markers", line=dict(color="#D55E00", width=3)), secondary_y=True)
    fig.update_layout(title="Industrial Growth Gradient by Distance from Major Hubs", template="plotly_white")

    def _fb(out_png: Path) -> None:
        mfig, ax1 = plt.subplots(figsize=(10.5, 5.8))
        if "viirs_ntl_cagr_pct" in df.columns:
            ax1.bar(df["hub_dist_band"].astype(str), df["viirs_ntl_cagr_pct"], color="#0072B2", alpha=0.85, label="VIIRS NTL CAGR (%)")
        ax1.set_xlabel("Distance Band from Nearest Industrial Hub (EPSG:32643)")
        ax1.set_ylabel("VIIRS Industrial NTL CAGR (%)", color="#0072B2")
        ax2 = ax1.twinx()
        if "mfg_emp_pct_chg_05_13" in df.columns and df["mfg_emp_pct_chg_05_13"].notna().any():
            ax2.plot(df["hub_dist_band"].astype(str), df["mfg_emp_pct_chg_05_13"], color="#D55E00", marker="o", lw=2.4, label="SHRUG Mfg Emp Growth (%)")
            ax2.set_ylabel("SHRUG Mfg Employment Change 2005–13 (%)", color="#D55E00")
        ax1.set_title("Industrial NTL & Manufacturing Growth by Hub Proximity", loc="left", pad=12)
        add_footnote(mfig)
        save_png(mfig, out_png, logger)

    save_plotly_dual(fig, config.OUTPUT_CHARTS / "chart_01_growth_vs_proximity.html", config.OUTPUT_CHARTS / "chart_01_growth_vs_proximity.png", _fb, logger)


def build_chart2_viirs_dips(logger: logging.Logger) -> None:
    if not config.GEE_VIIRS_HUBS_PANEL_CSV.exists():
        logger.warning("Chart 2 skipped: missing gee_viirs_hubs_panel.csv.")
        return
    df = pd.read_csv(config.GEE_VIIRS_HUBS_PANEL_CSV).groupby(["hub_name", "year", "season"], as_index=False)["avg_rad"].mean()
    hubs = sorted(df["hub_name"].unique())
    pal = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9"]
    fig = go.Figure()
    for i, h in enumerate(hubs):
        sub = df[df["hub_name"] == h]
        for s, dash in (("Feb-Mar_Baseline", "solid"), ("Jun-Jul_PaddyPeak", "dash")):
            ss = sub[sub["season"] == s].sort_values("year")
            fig.add_trace(go.Scatter(x=ss["year"], y=ss["avg_rad"], mode="lines+markers", name=f"{h} ({s})", line=dict(color=pal[i % len(pal)], dash=dash)))
    fig.update_layout(title="2014–2026 Industrial VIIRS Radiance: Clean Feb–Mar Baseline vs. Jun–Jul Paddy Peak", template="plotly_white")

    def _fb(out_png: Path) -> None:
        mfig, ax = plt.subplots(figsize=(12, 6.2))
        for i, h in enumerate(hubs):
            sub = df[df["hub_name"] == h]
            c = pal[i % len(pal)]
            s1 = sub[sub["season"] == "Feb-Mar_Baseline"].sort_values("year")
            s2 = sub[sub["season"] == "Jun-Jul_PaddyPeak"].sort_values("year")
            ax.plot(s1["year"], s1["avg_rad"], color=c, lw=2, marker="o", ms=4, label=f"{h} (Feb–Mar)")
            ax.plot(s2["year"], s2["avg_rad"], color=c, lw=1.6, ls="--", marker="x", ms=4, label=f"{h} (Jun–Jul)")
        ax.set_title("2014–2026 Industrial VIIRS Radiance: Clean Feb–Mar vs. Peak Paddy Jun–Jul", loc="left", pad=12)
        ax.set_xlabel("Year"); ax.set_ylabel("Mean Radiance (nW cm⁻² sr⁻¹)"); ax.grid(alpha=0.25)
        ax.legend(ncol=3, fontsize=7.5)
        add_footnote(mfig)
        save_png(mfig, out_png, logger)

    save_plotly_dual(fig, config.OUTPUT_CHARTS / "chart_02_viirs_seasonal_dips.html", config.OUTPUT_CHARTS / "chart_02_viirs_seasonal_dips.png", _fb, logger)


def build_chart3_rain_gwl(logger: logging.Logger) -> None:
    p = config.OUTPUT_TABLES / "chirps_gwl_annual.csv"
    if not p.exists():
        logger.warning("Chart 3 skipped: missing chirps_gwl_annual.csv.")
        return
    df = pd.read_csv(p).sort_values("year")
    fig = make_subplots(specs=[[{"secondary_y": True}]])
    if "chirps_anom_pct" in df.columns:
        fig.add_trace(go.Bar(x=df["year"], y=df["chirps_anom_pct"], name="CHIRPS Monsoon Anomaly (%)", marker_color="#56B4E9"), secondary_y=False)
    if "mean_gwl_m" in df.columns:
        fig.add_trace(go.Scatter(x=df["year"], y=df["mean_gwl_m"], name="CGWB Depth (m bgl)", mode="lines+markers", line=dict(color="#D55E00", width=3)), secondary_y=True)
    fig.update_layout(title="CHIRPS Monsoon Rainfall Anomaly vs. CGWB Groundwater Depth", template="plotly_white")
    fig.update_yaxes(autorange="reversed", secondary_y=True)

    def _fb(out_png: Path) -> None:
        mfig, ax1 = plt.subplots(figsize=(11, 6))
        if "chirps_anom_pct" in df.columns:
            ax1.bar(df["year"], df["chirps_anom_pct"].fillna(0), color="#56B4E9", alpha=0.75)
            ax1.axhline(0, color="#64748b", lw=0.8)
        ax1.set_xlabel("Year"); ax1.set_ylabel("CHIRPS Monsoon Anomaly (%)", color="#0284c7")
        ax2 = ax1.twinx()
        if "mean_gwl_m" in df.columns:
            vg = df.dropna(subset=["mean_gwl_m"])
            ax2.plot(vg["year"], vg["mean_gwl_m"], color="#D55E00", lw=2.5, marker="o")
            ax2.invert_yaxis()
        ax2.set_ylabel("Mean Groundwater Depth (m bgl, inverted)", color="#D55E00")
        ax1.set_title("CHIRPS Monsoon Anomaly vs. CGWB Groundwater Depth Trend", loc="left", pad=12)
        add_footnote(mfig)
        save_png(mfig, out_png, logger)

    save_plotly_dual(fig, config.OUTPUT_CHARTS / "chart_03_rainfall_vs_groundwater_trend.html", config.OUTPUT_CHARTS / "chart_03_rainfall_vs_groundwater_trend.png", _fb, logger)


def build_chart4_moran_forest(gdf: gpd.GeoDataFrame, logger: logging.Logger) -> None:
    cp = config.OUTPUT_TABLES / "regression_coefficients.csv"
    if not cp.exists() or gdf[["ap_subsidy_rs_per_paddy_ha", "viirs_ntl_cagr_pct"]].dropna().shape[0] < 10:
        logger.warning("Chart 4 skipped: missing regression coefficients or block metrics.")
        return
    sub = gdf.dropna(subset=["ap_subsidy_rs_per_paddy_ha", "viirs_ntl_cagr_pct"]).reset_index(drop=True)
    wq = Queen.from_dataframe(sub, use_index=False)
    if wq.islands:
        wq = attach_islands(wq, KNN.from_dataframe(sub, k=1, use_index=False))
    wq.transform = "r"
    xs = (sub["ap_subsidy_rs_per_paddy_ha"] - sub["ap_subsidy_rs_per_paddy_ha"].mean()) / sub["ap_subsidy_rs_per_paddy_ha"].std()
    ys = (sub["viirs_ntl_cagr_pct"] - sub["viirs_ntl_cagr_pct"].mean()) / sub["viirs_ntl_cagr_pct"].std()
    wys = lag_spatial(wq, ys.values)
    sl, ic = np.polyfit(xs, wys, 1)
    cdf = pd.read_csv(cp)
    y1c = cdf[(cdf["outcome"] == "Y1_Industrial_NTL_CAGR") & (~cdf["variable"].isin(["const", "W_y_rho", "lambda"]))]

    fig = make_subplots(rows=1, cols=2, subplot_titles=("Bivariate Moran Scatterplot", "OLS vs. SLM/SEM Coefficients (Y1)"))
    fig.add_trace(go.Scatter(x=xs, y=wys, mode="markers", text=sub["block_name"], name="Blocks"), row=1, col=1)
    lx = np.linspace(xs.min(), xs.max(), 40)
    fig.add_trace(go.Scatter(x=lx, y=sl * lx + ic, mode="lines", name=f"Slope={sl:.3f}"), row=1, col=1)
    for mdl in ("OLS", "SLM", "SEM"):
        mc = y1c[y1c["model"] == mdl]
        fig.add_trace(go.Scatter(x=mc["beta"], y=mc["variable"], mode="markers", error_x=dict(type="data", array=1.96 * mc["std_err"], visible=True), name=mdl), row=1, col=2)
    fig.update_layout(title="Spatial Autocorrelation & Regression Forest Plot", template="plotly_white")

    def _fb(out_png: Path) -> None:
        mfig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 6))
        ax1.scatter(xs, wys, color="#0072B2", alpha=0.72)
        ax1.plot(lx, sl * lx + ic, color="#D55E00", lw=2.2, label=f"Moran slope={sl:.3f}")
        ax1.axhline(0, color="#94a3b8", ls="--", lw=0.8); ax1.axvline(0, color="#94a3b8", ls="--", lw=0.8)
        ax1.set_xlabel("Std. AP Subsidy (₹/ha)"); ax1.set_ylabel("Spatial Lag of NTL CAGR"); ax1.legend()
        ax1.set_title("Bivariate Moran Scatterplot", loc="left")

        vlist = list(y1c["variable"].unique())
        yp = np.arange(len(vlist))
        for off, (mdl, col) in zip((-0.2, 0, 0.2), (("OLS", "#64748b"), ("SLM", "#0072B2"), ("SEM", "#009E73"))):
            mc = y1c[y1c["model"] == mdl].set_index("variable").reindex(vlist)
            ax2.errorbar(mc["beta"], yp + off, xerr=1.96 * mc["std_err"], fmt="o", color=col, capsize=3, label=mdl)
        ax2.axvline(0, color="#0f172a", ls="--", lw=0.8); ax2.set_yticks(yp); ax2.set_yticklabels(vlist); ax2.legend()
        ax2.set_title("OLS vs. Spatial Model Coefficients (95% CI)", loc="left")
        add_footnote(mfig)
        save_png(mfig, out_png, logger)

    save_plotly_dual(fig, config.OUTPUT_CHARTS / "chart_04_moran_and_regression_forest.html", config.OUTPUT_CHARTS / "chart_04_moran_and_regression_forest.png", _fb, logger)


def build_chart5_subsidy_sensitivity(logger: logging.Logger) -> None:
    sp = config.OUTPUT_TABLES / "policy_sensitivity_matrix.csv"
    if not config.FISCAL_BENCHMARKS_JSON.exists() or not sp.exists():
        logger.warning("Chart 5 skipped: missing fiscal JSON or policy sensitivity CSV.")
        return
    with open(config.FISCAL_BENCHMARKS_JSON, "r", encoding="utf-8") as fh:
        bm = json.load(fh)
    sens = pd.read_csv(sp)
    pn = sens.pivot(index="diversion_rate", columns="incentive_rs_per_ha", values="net_state_fiscal_impact_cr")
    pg = sens.pivot(index="diversion_rate", columns="incentive_rs_per_ha", values="gw_saved_mcm")

    cats = ["AP Subsidy (₹7,715 Cr)", "Non-AP Power Subsidy", "Industrial Incentives (₹500 Cr)"]
    vals = [float(bm["ap_subsidy_cr"]), float(bm["total_power_subsidy_cr"]) - float(bm["ap_subsidy_cr"]), float(bm["industrial_policy_incentive_cr"])]

    fig = make_subplots(rows=1, cols=2, subplot_titles=("FY 2026–27 Power vs. Industry Budget", "3x3 Policy Sensitivity (Net State ₹ Cr)"))
    fig.add_trace(go.Bar(x=cats, y=vals, marker_color=["#D55E00", "#94a3b8", "#009E73"]), row=1, col=1)
    fig.add_trace(go.Heatmap(z=pn.values, x=[f"₹{int(c):,}/ha" for c in pn.columns], y=[f"{int(r*100)}%" for r in pn.index], colorscale="RdBu", zmid=0), row=1, col=2)
    fig.update_layout(title="Subsidy Asymmetry & 50:50 Diversification Sensitivity", template="plotly_white", showlegend=False)

    def _fb(out_png: Path) -> None:
        mfig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.8))
        bars = ax1.bar(cats, vals, color=["#D55E00", "#94a3b8", "#009E73"])
        for b in bars:
            ax1.text(b.get_x() + b.get_width() / 2, b.get_height() + 140, f"₹{b.get_height():,.0f} Cr", ha="center", fontsize=8.5, fontweight="bold")
        ax1.set_ylim(0, max(vals) * 1.18); ax1.set_ylabel("₹ Crore"); ax1.set_title("FY 2026–27 Subsidy Asymmetry (15.4x)", loc="left")

        vmax = max(float(np.max(np.abs(pn.values))), 1.0)
        im = ax2.imshow(pn.values, cmap="RdBu", vmin=-vmax, vmax=vmax)
        ax2.set_xticks(range(pn.shape[1])); ax2.set_xticklabels([f"₹{int(c):,}/ha" for c in pn.columns])
        ax2.set_yticks(range(pn.shape[0])); ax2.set_yticklabels([f"{int(r*100)}% shift" for r in pn.index])
        for i in range(pn.shape[0]):
            for j in range(pn.shape[1]):
                ax2.text(j, i, f"₹{pn.iloc[i,j]:,.0f} Cr\n({pg.iloc[i,j]:,.0f} MCM)", ha="center", va="center", fontsize=8.5, fontweight="bold")
        ax2.set_title("3x3 ICRIER 50:50 Sensitivity Matrix", loc="left")
        mfig.colorbar(im, ax=ax2, shrink=0.8, label="Net State Fiscal Impact (₹ Cr)")
        add_footnote(mfig)
        save_png(mfig, out_png, logger)

    save_plotly_dual(fig, config.OUTPUT_CHARTS / "chart_05_subsidy_asymmetry_and_sensitivity.html", config.OUTPUT_CHARTS / "chart_05_subsidy_asymmetry_and_sensitivity.png", _fb, logger)


# ---------------------------------------------------------------------------
# Report & Scorecard Table PNG
# ---------------------------------------------------------------------------
def build_report_and_scorecard(logger: logging.Logger) -> None:
    def _csv(name: str) -> Optional[pd.DataFrame]:
        p = config.OUTPUT_TABLES / name
        return pd.read_csv(p) if p.exists() and p.stat().st_size > 0 else None

    sc = _csv("hypothesis_scorecard.csv")
    t10 = _csv("block_repurposing_top10.csv")
    if sc is not None and t10 is not None:
        fig = plt.figure(figsize=(14, 9.5))
        gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.6], hspace=0.25)
        ax1 = fig.add_subplot(gs[0]); ax1.axis("off"); ax1.set_title("Hypotheses Scorecard (H1–H4)", loc="left")
        scd = sc.copy()
        scd["statistic"] = scd["statistic"].map(lambda v: f"{v:,.3f}" if pd.notna(v) else "—")
        scd["p_value"] = scd["p_value"].map(lambda v: f"{v:.4g}" if pd.notna(v) else "—")
        t1 = ax1.table(cellText=scd.values, colLabels=["Hypothesis", "Test", "Statistic", "p-value", "Verdict"], loc="center", cellLoc="left")
        t1.auto_set_font_size(False); t1.set_fontsize(8.5); t1.scale(1.0, 1.55)

        ax2 = fig.add_subplot(gs[1]); ax2.axis("off"); ax2.set_title("Top 10 Priority Blocks (MCM Saved / ₹ Cr)", loc="left")
        t10s = t10[["block_name", "district_name", "paddy_ha", "mean_gwl_m", "ap_subsidy_rs_per_paddy_ha", "gw_saved_mcm", "net_state_fiscal_impact_cr", "gw_saved_mcm_per_cr"]].copy()
        for c in ("paddy_ha", "ap_subsidy_rs_per_paddy_ha"):
            t10s[c] = t10s[c].map(lambda v: f"{v:,.0f}")
        for c in ("mean_gwl_m", "gw_saved_mcm", "net_state_fiscal_impact_cr", "gw_saved_mcm_per_cr"):
            t10s[c] = t10s[c].map(lambda v: f"{v:,.2f}")
        t2 = ax2.table(cellText=t10s.values, colLabels=["Block", "District", "Paddy ha", "GWL m", "Subsidy ₹/ha", "GW MCM", "Net ₹ Cr", "MCM/Cr"], loc="center", cellLoc="center")
        t2.auto_set_font_size(False); t2.set_fontsize(8.2); t2.scale(1.0, 1.45)
        add_footnote(fig)
        save_png(fig, config.SCORECARD_PNG, logger)

    def _md(df: Optional[pd.DataFrame], n: int = 15) -> str:
        if df is None or df.empty:
            return "_Not available._"
        sub = df.head(n).copy()
        for c in sub.select_dtypes(include=["float", "float64"]).columns:
            sub[c] = sub[c].map(lambda v: f"{v:,.4g}" if pd.notna(v) else "—")
        hdr = [str(c) for c in sub.columns]
        lines = ["| " + " | ".join(hdr) + " |", "| " + " | ".join(["---"] * len(hdr)) + " |"]
        for _, r in sub.iterrows():
            lines.append("| " + " | ".join(str(v) for v in r.values) + " |")
        return "\n".join(lines)

    lines = [
        "# Punjab Paddy-Subsidy, Groundwater Depletion & Industrial Stagnation Report (2014–2026)",
        "",
        "## 1. Hypotheses Scorecard",
        _md(sc),
        "",
        "## 2. Agro-Climatic Zonal & Mann-Kendall Trends",
        _md(_csv("mann_kendall_trends.csv")),
        "",
        "## 3. Industrial Hub Multi-Buffer Diagnostics (0–2, 2–5, 5–10 km)",
        _md(_csv("industrial_hub_buffers.csv"), 24),
        "",
        "## 4. Spatial Autocorrelation & Econometric Models",
        _md(_csv("spatial_diagnostics.csv")),
        "",
        _md(_csv("regression_summary.csv")),
        "",
        "## 5. Top 10 Policy Repurposing Blocks & 3x3 Sensitivity",
        _md(t10, 10),
        "",
        _md(_csv("policy_sensitivity_matrix.csv"), 12),
        "",
        "## 6. Visual Outputs",
        "![Scorecard](summary_scorecard.png)",
    ]
    with open(config.REPORT_MD, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines))
    logger.info("Saved findings report -> %s", config.REPORT_MD.name)


def mirror_outputs_to_docs(logger: logging.Logger) -> None:
    """Mirror generated PNG & HTML visuals from output/ into docs/ for GitHub Pages."""
    config.DOCS_NOJEKYLL.touch(exist_ok=True)
    for src_dir, dst_dir in (
        (config.OUTPUT_MAPS, config.DOCS_MAPS),
        (config.OUTPUT_CHARTS, config.DOCS_CHARTS),
    ):
        dst_dir.mkdir(parents=True, exist_ok=True)
        if src_dir.exists():
            for f in src_dir.iterdir():
                if f.is_file() and f.suffix.lower() in (".png", ".html"):
                    shutil.copy2(f, dst_dir / f.name)
    if config.SCORECARD_PNG.exists():
        shutil.copy2(config.SCORECARD_PNG, config.DOCS_DIR / config.SCORECARD_PNG.name)
    logger.info("Mirrored maps, charts, and scorecard PNG into %s", config.DOCS_DIR)


def build_docs_dashboard(logger: logging.Logger) -> None:
    """Generate deployment-ready docs/index.html for GitHub Pages."""
    config.DOCS_NOJEKYLL.touch(exist_ok=True)
    html = """<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8" />
  <meta name="viewport" content="width=device-width, initial-scale=1.0" />
  <title>Punjab Paddy-Subsidy, Groundwater &amp; Industrial Stagnation (2014–2026)</title>
  <style>
    :root { --bg:#f8fafc; --card:#ffffff; --ink:#0f172a; --muted:#475569; --accent:#0369a1; --border:#e2e8f0; }
    * { box-sizing: border-box; }
    body { margin:0; font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; background:var(--bg); color:var(--ink); line-height:1.55; }
    header { background:#0f172a; color:#f8fafc; padding:1.75rem 2rem; }
    header h1 { margin:0 0 0.35rem 0; font-size:1.5rem; }
    header p { margin:0; color:#cbd5e1; font-size:0.93rem; }
    nav { display:flex; gap:0.5rem; padding:0.85rem 2rem; background:#ffffff; border-bottom:1px solid var(--border); flex-wrap:wrap; }
    .tab-btn { padding:0.5rem 1rem; border:1px solid var(--border); background:#f1f5f9; border-radius:6px; cursor:pointer; font-weight:600; color:var(--ink); }
    .tab-btn.active { background:var(--accent); color:#fff; border-color:var(--accent); }
    main { max-width:1320px; margin:1.5rem auto; padding:0 1.25rem; }
    .section { display:none; }
    .section.active { display:block; }
    .grid { display:grid; grid-template-columns:repeat(auto-fit, minmax(560px, 1fr)); gap:1.25rem; }
    .card { background:var(--card); border:1px solid var(--border); border-radius:10px; padding:1rem; box-shadow:0 1px 3px rgba(15,23,42,0.06); }
    .card h2 { margin:0 0 0.35rem 0; font-size:1.08rem; }
    .card p { margin:0 0 0.75rem 0; font-size:0.88rem; color:var(--muted); }
    iframe { width:100%; height:480px; border:1px solid var(--border); border-radius:6px; background:#fff; }
    .dl-btn { display:inline-block; margin-top:0.65rem; padding:0.4rem 0.85rem; background:#0f172a; color:#fff; text-decoration:none; border-radius:5px; font-size:0.82rem; font-weight:600; }
    .dl-btn:hover { background:var(--accent); }
    img.preview { width:100%; border:1px solid var(--border); border-radius:6px; }
    @media (max-width:640px) { .grid { grid-template-columns:1fr; } iframe { height:380px; } }
  </style>
</head>
<body>
  <header>
    <h1>Punjab Paddy-Subsidy Footprint, Groundwater Depletion &amp; Industrial Stagnation (2014–2026)</h1>
    <p>Open-Source GIS &amp; Spatial Econometrics Pipeline (EPSG:32643 | GEE: ee-akshitvaishnavonline | CGWB, OSM, SHRUG v2.2, PSERC/PRS FY 2026–27)</p>
  </header>
  <nav>
    <button class="tab-btn active" onclick="showTab('maps', this)">Interactive Maps (5)</button>
    <button class="tab-btn" onclick="showTab('charts', this)">Analytical Charts (5)</button>
    <button class="tab-btn" onclick="showTab('scorecard', this)">Hypotheses Scorecard</button>
  </nav>
  <main>
    <section id="maps" class="section active">
      <div class="grid">
        <div class="card">
          <h2>1. Paddy Monoculture &amp; Groundwater Stress</h2>
          <p>SAR + Optical paddy cropland share paired with kriged/IDW CGWB groundwater depth (m bgl) and GWSI.</p>
          <iframe src="maps/map_01_paddy_groundwater_stress.html" loading="lazy"></iframe>
          <a class="dl-btn" href="maps/map_01_paddy_groundwater_stress.png" download>Download 300 DPI PNG</a>
        </div>
        <div class="card">
          <h2>2. Industrial Corridors, Substations &amp; Proximity</h2>
          <p>2/5/10 km rings around 6 hubs, OSM substations, NH-44/rail corridors, and block distance gradient.</p>
          <iframe src="maps/map_02_proximity_industrial_corridors.html" loading="lazy"></iframe>
          <a class="dl-btn" href="maps/map_02_proximity_industrial_corridors.png" download>Download 300 DPI PNG</a>
        </div>
        <div class="card">
          <h2>3. AP Power Subsidy Intensity vs. Industrial NTL Growth</h2>
          <p>3x3 bivariate choropleth of AP subsidy (₹/paddy ha) against 2014–2026 masked industrial VIIRS CAGR.</p>
          <iframe src="maps/map_03_bivariate_subsidy_vs_growth.html" loading="lazy"></iframe>
          <a class="dl-btn" href="maps/map_03_bivariate_subsidy_vs_growth.png" download>Download 300 DPI PNG</a>
        </div>
        <div class="card">
          <h2>4. Bivariate LISA Spatial Clusters (p &lt; 0.05)</h2>
          <p>Queen contiguity local Moran clusters isolating High-Low and High-High subsidy-industry regimes.</p>
          <iframe src="maps/map_04_bivariate_lisa_clusters.html" loading="lazy"></iframe>
          <a class="dl-btn" href="maps/map_04_bivariate_lisa_clusters.png" download>Download 300 DPI PNG</a>
        </div>
        <div class="card">
          <h2>5. ICRIER 50:50 Policy Repurposing Priority Blocks</h2>
          <p>Top 25% stressed blocks ranked by MCM groundwater saved per ₹1 Cr state fiscal outlay (30% shift @ ₹35k/ha).</p>
          <iframe src="maps/map_05_policy_repurposing_priority.html" loading="lazy"></iframe>
          <a class="dl-btn" href="maps/map_05_policy_repurposing_priority.png" download>Download 300 DPI PNG</a>
        </div>
      </div>
    </section>
    <section id="charts" class="section">
      <div class="grid">
        <div class="card">
          <h2>1. Industrial Growth vs. Hub Proximity</h2>
          <p>VIIRS NTL CAGR (2014–2026) and SHRUG manufacturing employment change across distance bands.</p>
          <iframe src="charts/chart_01_growth_vs_proximity.html" loading="lazy"></iframe>
          <a class="dl-btn" href="charts/chart_01_growth_vs_proximity.png" download>Download 300 DPI PNG</a>
        </div>
        <div class="card">
          <h2>2. VIIRS Industrial Radiance: Feb–Mar vs. Jun–Jul</h2>
          <p>Seasonal power-curtailment proxy contrasting clean Feb–Mar baselines with peak paddy Jun–Jul.</p>
          <iframe src="charts/chart_02_viirs_seasonal_dips.html" loading="lazy"></iframe>
          <a class="dl-btn" href="charts/chart_02_viirs_seasonal_dips.png" download>Download 300 DPI PNG</a>
        </div>
        <div class="card">
          <h2>3. CHIRPS Monsoon Anomaly vs. Groundwater Trend</h2>
          <p>Rainfall-aquifer decoupling trajectory testing anthropogenic tubewell depletion.</p>
          <iframe src="charts/chart_03_rainfall_vs_groundwater_trend.html" loading="lazy"></iframe>
          <a class="dl-btn" href="charts/chart_03_rainfall_vs_groundwater_trend.png" download>Download 300 DPI PNG</a>
        </div>
        <div class="card">
          <h2>4. Bivariate Moran &amp; Spatial Regression Forest Plot</h2>
          <p>OLS, Spatial Lag (SLM), and Spatial Error (SEM) coefficient estimates with 95% confidence intervals.</p>
          <iframe src="charts/chart_04_moran_and_regression_forest.html" loading="lazy"></iframe>
          <a class="dl-btn" href="charts/chart_04_moran_and_regression_forest.png" download>Download 300 DPI PNG</a>
        </div>
        <div class="card">
          <h2>5. Fiscal Asymmetry &amp; 3x3 Policy Sensitivity</h2>
          <p>₹7,715 Cr AP subsidy vs. ₹500 Cr industry incentives alongside ICRIER 50:50 sensitivity matrix.</p>
          <iframe src="charts/chart_05_subsidy_asymmetry_and_sensitivity.html" loading="lazy"></iframe>
          <a class="dl-btn" href="charts/chart_05_subsidy_asymmetry_and_sensitivity.png" download>Download 300 DPI PNG</a>
        </div>
      </div>
    </section>
    <section id="scorecard" class="section">
      <div class="card">
        <h2>Hypotheses Scorecard (H1–H4) &amp; Top 10 Priority Blocks</h2>
        <p>Publication scorecard generated directly from Stage 03 statistical models.</p>
        <img class="preview" src="summary_scorecard.png" alt="Summary Scorecard" />
        <a class="dl-btn" href="summary_scorecard.png" download>Download 300 DPI PNG</a>
      </div>
    </section>
  </main>
  <script>
    function showTab(id, btn) {
      document.querySelectorAll('.section').forEach(s => s.classList.remove('active'));
      document.querySelectorAll('.tab-btn').forEach(b => b.classList.remove('active'));
      document.getElementById(id).classList.add('active');
      btn.classList.add('active');
    }
  </script>
</body>
</html>
"""
    with open(config.DOCS_INDEX_HTML, "w", encoding="utf-8") as fh:
        fh.write(html)
    logger.info("Generated GitHub Pages dashboard -> %s", config.DOCS_INDEX_HTML)


def update_readme_findings(logger: logging.Logger) -> None:
    """Populate README.md numerical findings section directly from output/tables/."""
    readme_path = config.BASE_DIR / "README.md"
    if not readme_path.exists():
        return
    sc_p = config.OUTPUT_TABLES / "hypothesis_scorecard.csv"
    ps_p = config.OUTPUT_TABLES / "policy_sensitivity_matrix.csv"
    if not sc_p.exists():
        return

    sc = pd.read_csv(sc_p)
    lines = ["<!-- AUTO-SUMMARY-START -->", "", "### Computed Analytical Findings", ""]
    lines.append("| Hypothesis | Test | Statistic | p-value | Verdict |")
    lines.append("| :--- | :--- | ---: | ---: | :--- |")
    for _, r in sc.iterrows():
        st = f"{r['statistic']:,.3f}" if pd.notna(r["statistic"]) else "—"
        pv = f"{r['p_value']:.4g}" if pd.notna(r["p_value"]) else "—"
        lines.append(f"| {r['hypothesis']} | {r['test']} | {st} | {pv} | {r['verdict']} |")

    if ps_p.exists():
        ps = pd.read_csv(ps_p)
        base = ps[(np.isclose(ps["diversion_rate"], 0.30)) & (np.isclose(ps["incentive_rs_per_ha"], 35000.0))]
        if not base.empty:
            b = base.iloc[0]
            lines.extend([
                "",
                f"- **ICRIER 50:50 Baseline (30% shift @ ₹35,000/ha in top 25% blocks):** "
                f"**{b['diverted_paddy_ha']:,.0f} ha** diverted, **{b['gw_saved_mcm']:,.1f} MCM** groundwater saved, "
                f"**{b['power_saved_mu']:,.1f} MU** power saved, net state fiscal impact **₹{b['net_state_fiscal_impact_cr']:,.1f} Cr**.",
            ])
    lines.extend(["", "<!-- AUTO-SUMMARY-END -->"])
    block = "\n".join(lines)

    content = readme_path.read_text(encoding="utf-8")
    pattern = re.compile(r"<!-- AUTO-SUMMARY-START -->.*?<!-- AUTO-SUMMARY-END -->", re.S)
    if pattern.search(content):
        content = pattern.sub(block, content)
    else:
        content = content.rstrip() + "\n\n" + block + "\n"
    readme_path.write_text(content, encoding="utf-8")
    logger.info("Updated README.md with computed findings from output/tables/.")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> int:
    config.ensure_directories()
    logger = config.setup_logging("04_maps_and_charts")

    if not config.ANALYSIS_BLOCKS_GPKG.exists():
        logger.error("Missing %s. Run Stage 03 first.", config.ANALYSIS_BLOCKS_GPKG)
        return 1

    gdf = gpd.read_file(config.ANALYSIS_BLOCKS_GPKG).to_crs(config.CRS)
    dist = gdf[["district_name", "geometry"]].dissolve(by="district_name", as_index=False)

    build_map1_paddy_gw(gdf, dist, logger)
    build_map2_proximity_corridors(gdf, dist, logger)
    build_map3_bivariate_subsidy_growth(gdf, dist, logger)
    build_map4_lisa(gdf, dist, logger)
    build_map5_priority(gdf, dist, logger)

    build_chart1_growth_vs_proximity(logger)
    build_chart2_viirs_dips(logger)
    build_chart3_rain_gwl(logger)
    build_chart4_moran_forest(gdf, logger)
    build_chart5_subsidy_sensitivity(logger)

    build_report_and_scorecard(logger)
    mirror_outputs_to_docs(logger)
    build_docs_dashboard(logger)
    update_readme_findings(logger)
    logger.info("Stage 04 completed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
