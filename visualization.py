"""
Visualization functions for the meteorology-pollution decomposition analysis.

Reproduces figures from Song et al. (2021):
  - Fig 1: Provincial PM2.5 change map
  - Fig 2: Provincial wind / temperature / humidity effect maps
  - Fig 3: Provincial meteorological vs non-meteorological effect maps
  - Fig 4: Bar chart for key provinces
"""
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import numpy as np
import pandas as pd

try:
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature
    HAS_CARTOPY = True
except ImportError:
    HAS_CARTOPY = False

import config
from decomposition import DecompositionResult


# ═══════════════════════════════════════════════════════════════════════════════
# Styling
# ═══════════════════════════════════════════════════════════════════════════════

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 12,
    "figure.dpi": 150,
    "savefig.dpi": 200,
})

DIVERGING_CMAP = "RdBu_r"


# ═══════════════════════════════════════════════════════════════════════════════
# Helper: China basemap
# ═══════════════════════════════════════════════════════════════════════════════

def _china_axes(fig, pos=111, title=""):
    """Create a map axes centred on China."""
    if HAS_CARTOPY:
        ax = fig.add_subplot(pos, projection=ccrs.PlateCarree())
        ax.set_extent([73, 136, 17, 55], crs=ccrs.PlateCarree())
        ax.add_feature(cfeature.BORDERS, linewidth=0.5, edgecolor="gray")
        ax.add_feature(cfeature.COASTLINE, linewidth=0.5)
        ax.add_feature(cfeature.LAND, facecolor="#f5f5f5")
        ax.add_feature(cfeature.OCEAN, facecolor="#e6f2ff")
        gl = ax.gridlines(draw_labels=True, linewidth=0.3, alpha=0.5)
        gl.top_labels = False
        gl.right_labels = False
    else:
        ax = fig.add_subplot(pos)
        ax.set_xlim(73, 136)
        ax.set_ylim(17, 55)
        ax.set_aspect("equal")
    ax.set_title(title)
    return ax


# ═══════════════════════════════════════════════════════════════════════════════
# Station scatter map
# ═══════════════════════════════════════════════════════════════════════════════

def plot_station_map(
    station_results: pd.DataFrame,
    value_col: str,
    title: str = "",
    cbar_label: str = "μg/m³",
    vmin: float | None = None,
    vmax: float | None = None,
    save_path: Path | None = None,
):
    """Scatter map of a decomposition value at each station."""
    fig = plt.figure(figsize=(10, 7))
    ax = _china_axes(fig, title=title)

    vals = station_results[value_col].values
    if vmin is None:
        vmax_abs = max(abs(np.nanmin(vals)), abs(np.nanmax(vals)))
        vmin, vmax = -vmax_abs, vmax_abs

    transform = ccrs.PlateCarree() if HAS_CARTOPY else None
    scatter_kw = dict(
        c=vals,
        cmap=DIVERGING_CMAP,
        vmin=vmin, vmax=vmax,
        s=20, edgecolors="k", linewidths=0.3, alpha=0.85,
    )
    if transform:
        scatter_kw["transform"] = transform

    sc = ax.scatter(
        station_results["lon"], station_results["lat"],
        **scatter_kw,
    )
    plt.colorbar(sc, ax=ax, label=cbar_label, shrink=0.7)

    if save_path:
        fig.savefig(save_path)
        print(f"Saved: {save_path}")
    plt.close(fig)
    return fig


# ═══════════════════════════════════════════════════════════════════════════════
# Provincial bar chart (Fig 1, Fig 2, Fig 3 style)
# ═══════════════════════════════════════════════════════════════════════════════

def plot_provincial_bars(
    prov_df: pd.DataFrame,
    value_cols: list[str],
    labels: list[str],
    colors: list[str],
    title: str = "",
    ylabel: str = "ΔPM2.5 (μg/m³)",
    save_path: Path | None = None,
):
    """Horizontal bar chart of provincial averages."""
    provinces = prov_df["province"]
    n = len(provinces)
    n_cols = len(value_cols)
    bar_h = 0.8 / n_cols
    y = np.arange(n)

    fig, ax = plt.subplots(figsize=(8, max(6, n * 0.35)))
    for i, (col, lbl, clr) in enumerate(zip(value_cols, labels, colors)):
        offset = (i - n_cols / 2 + 0.5) * bar_h
        ax.barh(y + offset, prov_df[col], height=bar_h, label=lbl, color=clr, edgecolor="k", linewidth=0.3)

    ax.set_yticks(y)
    ax.set_yticklabels(provinces, fontsize=8)
    ax.set_xlabel(ylabel)
    ax.set_title(title)
    ax.axvline(0, color="k", linewidth=0.5)
    ax.legend(loc="best", fontsize=8)
    ax.invert_yaxis()
    fig.tight_layout()

    if save_path:
        fig.savefig(save_path)
        print(f"Saved: {save_path}")
    plt.close(fig)
    return fig


# ═══════════════════════════════════════════════════════════════════════════════
# Key-province decomposition bar chart (Fig 4 style)
# ═══════════════════════════════════════════════════════════════════════════════

def plot_key_provinces_decomposition(
    results: dict[str, dict[str, DecompositionResult]],
    province_names: list[str] | None = None,
    save_path: Path | None = None,
):
    """Grouped bar chart showing all decomposition components for key provinces.

    Args:
        results: {province_name: {decomp_type: DecompositionResult}}
        province_names: ordered list of province names to plot.
    """
    if province_names is None:
        province_names = list(results.keys())

    components = [
        ("wind",         "met_effect", "Wind",         "#4393c3"),
        ("temperature",  "met_effect", "Temperature",  "#2ca02c"),
        ("humidity",     "met_effect", "Humidity",     "#f0c929"),
        ("combined_4d",  "met_effect", "Combined Met", "#8B4513"),
        ("combined_4d",  "non_met_effect", "Non-Met",  "#9467bd"),
    ]

    x = np.arange(len(province_names))
    width = 0.14
    fig, ax = plt.subplots(figsize=(10, 5))

    for i, (dkey, attr, label, color) in enumerate(components):
        vals = []
        for prov in province_names:
            if prov in results and dkey in results[prov]:
                vals.append(getattr(results[prov][dkey], attr))
            else:
                vals.append(0)
        offset = (i - len(components) / 2 + 0.5) * width
        ax.bar(x + offset, vals, width, label=label, color=color, edgecolor="k", linewidth=0.3)

    # Observed change as red dots
    obs_vals = []
    for prov in province_names:
        if prov in results and "combined_4d" in results[prov]:
            obs_vals.append(results[prov]["combined_4d"].delta_c)
        else:
            obs_vals.append(0)
    ax.scatter(x, obs_vals, color="red", zorder=5, s=40, label="Observed Δc")

    # Residue as grey dots
    res_vals = []
    for prov in province_names:
        if prov in results and "combined_4d" in results[prov]:
            res_vals.append(results[prov]["combined_4d"].residue)
        else:
            res_vals.append(0)
    ax.scatter(x + 0.05, res_vals, color="grey", marker="D", zorder=5, s=25, label="Residue")

    ax.set_xticks(x)
    ax.set_xticklabels(province_names, rotation=30, ha="right")
    ax.set_ylabel("ΔPM2.5 (μg/m³)")
    ax.set_title("Meteorological and Non-Meteorological Effects on PM2.5")
    ax.axhline(0, color="k", linewidth=0.5)
    ax.legend(fontsize=7, ncol=2, loc="upper right")
    fig.tight_layout()

    if save_path:
        fig.savefig(save_path)
        print(f"Saved: {save_path}")
    plt.close(fig)
    return fig


# ═══════════════════════════════════════════════════════════════════════════════
# Linear index map
# ═══════════════════════════════════════════════════════════════════════════════

def plot_linear_index_map(
    station_results: pd.DataFrame,
    li_col: str = "linear_index_4d",
    title: str = "Linear Index (4D Decomposition)",
    save_path: Path | None = None,
):
    """Map of linear index values at each station."""
    fig = plt.figure(figsize=(10, 7))
    ax = _china_axes(fig, title=title)

    transform = ccrs.PlateCarree() if HAS_CARTOPY else None
    scatter_kw = dict(
        c=station_results[li_col].values,
        cmap="YlGn",
        vmin=0.5, vmax=1.0,
        s=20, edgecolors="k", linewidths=0.3, alpha=0.85,
    )
    if transform:
        scatter_kw["transform"] = transform

    sc = ax.scatter(
        station_results["lon"], station_results["lat"],
        **scatter_kw,
    )
    plt.colorbar(sc, ax=ax, label="Linear Index", shrink=0.7)

    if save_path:
        fig.savefig(save_path)
        print(f"Saved: {save_path}")
    plt.close(fig)
    return fig


# ═══════════════════════════════════════════════════════════════════════════════
# Wind / pollution rose (Figure S6 style)
# ═══════════════════════════════════════════════════════════════════════════════

def plot_wind_pollution_rose(
    df1: pd.DataFrame,
    df2: pd.DataFrame,
    station_name: str = "",
    save_path: Path | None = None,
):
    """Plot wind rose and pollution rose for a single station, both periods."""
    ws_bins = config.WS_BINS
    wd_bins = config.WD_BINS
    ws_labels = config.WS_LABELS
    wd_labels = config.WD_LABELS

    fig, axes = plt.subplots(2, 2, figsize=(10, 8))
    fig.suptitle(f"Wind & Pollution Roses — {station_name}", fontsize=13)

    for col_idx, (df, year) in enumerate(
        [(df1, config.YEAR_BASELINE), (df2, config.YEAR_LOCKDOWN)]
    ):
        ws_idx = np.digitize(df["wind_speed"].values, ws_bins) - 1
        ws_idx = np.clip(ws_idx, 0, len(ws_bins) - 2)
        wd_idx = np.digitize(df["wind_direction"].values, wd_bins) - 1
        wd_idx = np.clip(wd_idx, 0, len(wd_bins) - 2)

        freq = np.zeros((len(ws_bins) - 1, len(wd_bins) - 1))
        pm_sum = np.zeros_like(freq)
        pm_cnt = np.zeros_like(freq)

        for r in range(len(df)):
            i, j = ws_idx[r], wd_idx[r]
            freq[i, j] += 1
            if not np.isnan(df["pm25"].iloc[r]):
                pm_sum[i, j] += df["pm25"].iloc[r]
                pm_cnt[i, j] += 1

        total = freq.sum()
        freq_norm = freq / total if total > 0 else freq
        with np.errstate(divide="ignore", invalid="ignore"):
            pm_avg = np.where(pm_cnt > 0, pm_sum / pm_cnt, 0)

        # Wind rose
        ax = axes[0, col_idx]
        im = ax.imshow(freq_norm, cmap="Blues", aspect="auto", origin="lower")
        ax.set_xticks(range(len(wd_labels)))
        ax.set_xticklabels(wd_labels)
        ax.set_yticks(range(len(ws_labels)))
        ax.set_yticklabels(ws_labels)
        ax.set_title(f"Wind Rose {year}")
        ax.set_ylabel("Wind Speed (m/s)")
        plt.colorbar(im, ax=ax, shrink=0.7)

        # Pollution rose
        ax = axes[1, col_idx]
        im = ax.imshow(pm_avg, cmap="YlOrRd", aspect="auto", origin="lower")
        ax.set_xticks(range(len(wd_labels)))
        ax.set_xticklabels(wd_labels)
        ax.set_yticks(range(len(ws_labels)))
        ax.set_yticklabels(ws_labels)
        ax.set_title(f"Pollution Rose {year}")
        ax.set_ylabel("Wind Speed (m/s)")
        plt.colorbar(im, ax=ax, shrink=0.7, label="PM2.5 (μg/m³)")

    fig.tight_layout()
    if save_path:
        fig.savefig(save_path)
        print(f"Saved: {save_path}")
    plt.close(fig)
    return fig


# ═══════════════════════════════════════════════════════════════════════════════
# Summary statistics table
# ═══════════════════════════════════════════════════════════════════════════════

def print_summary_table(station_results: pd.DataFrame):
    """Print national summary statistics matching the paper's reported values."""
    print("\n" + "=" * 80)
    print("NATIONAL SUMMARY STATISTICS")
    print("=" * 80)

    for dtype, li_col in [
        ("wind", "linear_index_wind"),
        ("temperature", "linear_index_temp"),
        ("humidity", "linear_index_hum"),
        ("combined_4d", "linear_index_4d"),
    ]:
        met_col = f"met_effect_{dtype}"
        nmet_col = f"non_met_effect_{dtype}"

        if met_col not in station_results.columns:
            continue

        met = station_results[met_col]
        nmet = station_results[nmet_col]
        li = station_results[li_col]

        n_90 = (li > 0.87).sum()

        print(f"\n  {dtype.upper()} Decomposition:")
        print(f"    Met effect:      {met.mean():+.2f} ± {met.std():.2f} μg/m³")
        print(f"    Non-met effect:  {nmet.mean():+.2f} ± {nmet.std():.2f} μg/m³")
        print(f"    Linear index:    {li.mean():.2f} ± {li.std():.2f}")
        print(f"    Stations ≥ 90% confidence: {n_90} / {len(li)}")

    print("=" * 80)
