#!/usr/bin/env python3
"""
Reimplementation of Song et al. (2021):
  "An improved decomposition method to differentiate meteorological and
   anthropogenic effects on air pollution: A national study in China during
   the COVID-19 lockdown period"
   Atmospheric Environment, 250, 118270.

Usage:
    python main.py                 # full pipeline: download data → analyze → plot
    python main.py --demo          # use synthetic PM2.5 data for demonstration
    python main.py --skip-download # skip downloading; use cached data
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from tqdm import tqdm

import config
import download_data as dl
from decomposition import (
    full_station_analysis,
    monte_carlo_uncertainty,
    DecompositionResult,
)
import visualization as viz


# ═══════════════════════════════════════════════════════════════════════════════
# Data preparation
# ═══════════════════════════════════════════════════════════════════════════════

def _get_effective_period_end(pm25_data: pd.DataFrame | None) -> tuple[int, int]:
    """Return (month, day) for period end. Use Mar 10 if 2020 has March data."""
    if pm25_data is None:
        return config.PERIOD_END_MD
    y2020 = pm25_data[pm25_data["datetime"].dt.year == config.YEAR_LOCKDOWN]
    if y2020.empty:
        return config.PERIOD_END_MD
    max_date = y2020["datetime"].max()
    if max_date.month >= 3:
        return config.PERIOD_END_MD  # Has March
    return config.PERIOD_END_MD_FALLBACK  # Use Feb 29 for both years


def _filter_study_period(
    df: pd.DataFrame, year: int,
    period_end: tuple[int, int] | None = None,
) -> pd.DataFrame:
    """Keep only rows within the study window (Jan 23 – period_end)."""
    period_end = period_end or config.PERIOD_END_MD
    start = pd.Timestamp(
        year=year,
        month=config.PERIOD_START_MD[0],
        day=config.PERIOD_START_MD[1],
    )
    end_month, end_day = period_end[0], period_end[1]
    if end_month == 2 and end_day == 29:
        import calendar
        end_day = 28 if not calendar.isleap(year) else 29
    end = pd.Timestamp(
        year=year,
        month=end_month,
        day=end_day,
        hour=23, minute=59, second=59,
    )
    mask = (df["datetime"] >= start) & (df["datetime"] <= end)
    return df.loc[mask].copy()


def _haversine_km(lat1, lon1, lat2, lon2):
    """Haversine distance in km between two points."""
    R = 6371.0
    dlat = np.radians(lat2 - lat1)
    dlon = np.radians(lon2 - lon1)
    a = (
        np.sin(dlat / 2) ** 2
        + np.cos(np.radians(lat1)) * np.cos(np.radians(lat2)) * np.sin(dlon / 2) ** 2
    )
    return R * 2 * np.arctan2(np.sqrt(a), np.sqrt(1 - a))


def prepare_station_data(
    met_data: dict[str, dict[int, pd.DataFrame]],
    pm25_data: pd.DataFrame,
    stations: pd.DataFrame,
    period_end: tuple[int, int] | None = None,
) -> dict[str, dict[int, pd.DataFrame]]:
    """Merge meteorological and PM2.5 data for each station and period.

    Per paper: average PM2.5 from all AQ stations within 50 km of each
    met station, merge on 3-hour timestamps.

    Returns: {station_id: {year: merged_df}}
    """
    period_end = period_end or config.PERIOD_END_MD
    merged: dict[str, dict[int, pd.DataFrame]] = {}

    for _, srow in tqdm(
        stations.iterrows(), total=len(stations), desc="Merging met + PM2.5"
    ):
        sid = srow["STATION_ID"]
        if sid not in met_data:
            continue

        slat, slon = float(srow["LAT"]), float(srow["LON"])
        merged[sid] = {}

        for year in [config.YEAR_BASELINE, config.YEAR_LOCKDOWN]:
            if year not in met_data[sid]:
                continue

            met_df = _filter_study_period(met_data[sid][year], year, period_end)
            if met_df.empty:
                continue

            # Round met timestamps to 3-hour intervals
            met_df = met_df.copy()
            met_df["datetime_3h"] = met_df["datetime"].dt.floor("3h")
            met_df = met_df.drop(columns=["datetime"]).groupby("datetime_3h").first().reset_index()
            met_df = met_df.rename(columns={"datetime_3h": "datetime"})

            # Get PM2.5 within the study period
            pm_period = pm25_data[
                (pm25_data["datetime"].dt.year == year)
            ].copy()
            pm_period = _filter_study_period(pm_period, year, period_end)

            if "station_id" in pm_period.columns:
                # If PM2.5 data has station_id matching met station
                pm_near = pm_period[pm_period["station_id"] == sid]
            elif "lat" in pm_period.columns and "lon" in pm_period.columns:
                # Spatial matching: find AQ stations within radius
                dist = _haversine_km(
                    slat, slon,
                    pm_period["lat"].values,
                    pm_period["lon"].values,
                )
                pm_near = pm_period[dist <= config.AQ_MET_RADIUS_KM]
            else:
                pm_near = pm_period

            if pm_near.empty:
                continue

            # Average PM2.5 at 3-hour intervals
            pm_near = pm_near.copy()
            pm_near["datetime_3h"] = pm_near["datetime"].dt.floor("3h")
            pm_agg = pm_near.groupby("datetime_3h", as_index=False)["pm25"].mean()
            pm_agg = pm_agg.rename(columns={"datetime_3h": "datetime"})

            # Merge on datetime (ensure no duplicate columns)
            met_df = met_df.loc[:, ~met_df.columns.duplicated()]
            pm_agg = pm_agg.loc[:, ~pm_agg.columns.duplicated()]
            combined = pd.merge(met_df, pm_agg, on="datetime", how="inner")
            required = ["wind_speed", "wind_direction", "air_temp",
                        "relative_humidity", "pm25"]
            combined = combined.dropna(subset=required)

            if len(combined) >= 50:  # minimum data threshold
                merged[sid][year] = combined

    # Keep only stations with both years
    valid = {
        sid: yrs
        for sid, yrs in merged.items()
        if config.YEAR_BASELINE in yrs and config.YEAR_LOCKDOWN in yrs
    }
    print(f"Stations with merged data for both years: {len(valid)}")
    return valid


# ═══════════════════════════════════════════════════════════════════════════════
# Province assignment
# ═══════════════════════════════════════════════════════════════════════════════

# Beijing municipality bounds (lat/lon) — stations outside excluded from "Beijing"
# Paper uses Beijing city; "nearest centroid" wrongly assigned Hebei/Inner Mongolia stations
BEIJING_BOUNDS = {"lat": (39.44, 41.05), "lon": (115.43, 117.51)}

PROVINCE_COORDS = {
    "Beijing":      (39.9, 116.4),
    "Tianjin":      (39.1, 117.2),
    "Hebei":        (38.0, 114.5),
    "Shanxi":       (37.9, 112.5),
    "Inner Mongolia":(40.8, 111.7),
    "Liaoning":     (41.8, 123.4),
    "Jilin":        (43.9, 125.3),
    "Heilongjiang": (45.8, 126.5),
    "Shanghai":     (31.2, 121.5),
    "Jiangsu":      (32.1, 118.8),
    "Zhejiang":     (30.3, 120.2),
    "Anhui":        (31.9, 117.3),
    "Fujian":       (26.1, 119.3),
    "Jiangxi":      (28.7, 115.9),
    "Shandong":     (36.7, 117.0),
    "Henan":        (34.8, 113.7),
    "Hubei":        (30.6, 114.3),
    "Hunan":        (28.2, 112.9),
    "Guangdong":    (23.1, 113.3),
    "Guangxi":      (22.8, 108.3),
    "Hainan":       (20.0, 110.3),
    "Chongqing":    (29.6, 106.5),
    "Sichuan":      (30.7, 104.1),
    "Guizhou":      (26.6, 106.7),
    "Yunnan":       (25.0, 102.7),
    "Tibet":        (29.6, 91.1),
    "Shaanxi":      (34.3, 108.9),
    "Gansu":        (36.1, 103.8),
    "Qinghai":      (36.6, 101.8),
    "Ningxia":      (38.5, 106.3),
    "Xinjiang":     (43.8, 87.6),
}


def assign_province(lat: float, lon: float) -> str:
    """Assign a station to province. Beijing uses strict bounds; others use nearest center."""
    blat, blon = BEIJING_BOUNDS["lat"], BEIJING_BOUNDS["lon"]
    if blat[0] <= lat <= blat[1] and blon[0] <= lon <= blon[1]:
        return "Beijing"
    # Stations outside BEIJING_BOUNDS cannot be "Beijing" (avoid mis-assignment
    # of distant Inner Mongolia / Hebei stations via nearest-centroid fallback)
    best_prov, best_dist = "Unknown", 1e9
    for prov, (plat, plon) in PROVINCE_COORDS.items():
        if prov == "Beijing":
            continue
        d = _haversine_km(lat, lon, plat, plon)
        if d < best_dist:
            best_dist = d
            best_prov = prov
    return best_prov


# ═══════════════════════════════════════════════════════════════════════════════
# Analysis pipeline
# ═══════════════════════════════════════════════════════════════════════════════

def run_analysis(
    station_data: dict[str, dict[int, pd.DataFrame]],
    stations: pd.DataFrame,
) -> pd.DataFrame:
    """Run decomposition for all stations and collect results."""
    records = []

    for sid, year_data in tqdm(
        station_data.items(), desc="Decomposing", total=len(station_data)
    ):
        df1 = year_data[config.YEAR_BASELINE]
        df2 = year_data[config.YEAR_LOCKDOWN]

        srow = stations[stations["STATION_ID"] == sid]
        if srow.empty:
            continue
        slat = float(srow["LAT"].iloc[0])
        slon = float(srow["LON"].iloc[0])
        province = assign_province(slat, slon)

        results = full_station_analysis(df1, df2)

        record = {
            "station_id": sid,
            "lat": slat,
            "lon": slon,
            "province": province,
            "n_obs_t1": len(df1),
            "n_obs_t2": len(df2),
        }

        for dtype, res in results.items():
            suffix_map = {
                "wind": "wind",
                "temperature": "temp",
                "humidity": "hum",
                "combined_4d": "4d",
            }
            sfx = suffix_map[dtype]
            record[f"delta_c_{sfx}"] = res.delta_c
            record[f"met_effect_{sfx}"] = res.met_effect
            record[f"non_met_effect_{sfx}"] = res.non_met_effect
            record[f"residue_{sfx}"] = res.residue
            record[f"linear_index_{sfx}"] = res.linear_index
            record[f"c1_{sfx}"] = res.c1
            record[f"c2_{sfx}"] = res.c2

        records.append(record)

    return pd.DataFrame(records)


def compute_provincial_averages(station_results: pd.DataFrame) -> pd.DataFrame:
    """Compute provincial averages of decomposition results."""
    num_cols = station_results.select_dtypes(include=[np.number]).columns.tolist()
    exclude = ["lat", "lon"]
    num_cols = [c for c in num_cols if c not in exclude]

    prov_df = station_results.groupby("province")[num_cols].mean().reset_index()
    prov_df["n_stations"] = station_results.groupby("province").size().values
    return prov_df.sort_values("met_effect_4d", ascending=False)


# ═══════════════════════════════════════════════════════════════════════════════
# Visualization pipeline
# ═══════════════════════════════════════════════════════════════════════════════

def generate_all_figures(
    station_results: pd.DataFrame,
    prov_df: pd.DataFrame,
    station_data: dict[str, dict[int, pd.DataFrame]] | None = None,
):
    """Generate all figures reproducing the paper."""
    fdir = config.FIGURES_DIR

    # Fig 1: PM2.5 change map
    viz.plot_station_map(
        station_results, "delta_c_4d",
        title="ΔPM2.5 (2020 − 2019), Jan 23 – Mar 10",
        save_path=fdir / "fig1_pm25_change_map.png",
    )

    # Fig 2a–c: Individual meteorological effects
    for sfx, label in [("wind", "Wind"), ("temp", "Temperature"), ("hum", "Humidity")]:
        viz.plot_station_map(
            station_results, f"met_effect_{sfx}",
            title=f"{label} Effect on PM2.5",
            save_path=fdir / f"fig2_{sfx}_effect_map.png",
        )

    # Fig 3: Combined meteorological / non-meteorological effects
    viz.plot_station_map(
        station_results, "met_effect_4d",
        title="Combined Meteorological Effect",
        save_path=fdir / "fig3a_met_effect_map.png",
    )
    viz.plot_station_map(
        station_results, "non_met_effect_4d",
        title="Non-Meteorological (Anthropogenic) Effect",
        save_path=fdir / "fig3b_nonmet_effect_map.png",
    )

    # Linear index maps
    for sfx, label in [
        ("wind", "Wind"), ("temp", "Temperature"),
        ("hum", "Humidity"), ("4d", "Combined 4D"),
    ]:
        viz.plot_linear_index_map(
            station_results, f"linear_index_{sfx}",
            title=f"Linear Index — {label} Decomposition",
            save_path=fdir / f"linear_index_{sfx}_map.png",
        )

    # Provincial bar charts
    viz.plot_provincial_bars(
        prov_df,
        value_cols=["met_effect_wind", "met_effect_temp", "met_effect_hum"],
        labels=["Wind Effect", "Temperature Effect", "Humidity Effect"],
        colors=["#4393c3", "#2ca02c", "#f0c929"],
        title="Provincial Meteorological Effects on PM2.5",
        save_path=fdir / "fig2_provincial_met_effects.png",
    )

    viz.plot_provincial_bars(
        prov_df,
        value_cols=["met_effect_4d", "non_met_effect_4d"],
        labels=["Meteorological Effect", "Non-Meteorological Effect"],
        colors=["#8B4513", "#9467bd"],
        title="Combined Meteorological vs Non-Meteorological Effects",
        save_path=fdir / "fig3_provincial_met_nonmet.png",
    )

    # Fig 4: Key provinces decomposition
    key_provinces = ["Beijing", "Shanghai", "Guangdong", "Hubei", "Sichuan"]
    key_results: dict[str, dict[str, DecompositionResult]] = {}

    for prov in key_provinces:
        prow = prov_df[prov_df["province"] == prov]
        if prow.empty:
            continue
        key_results[prov] = {}
        for dtype, sfx in [
            ("wind", "wind"), ("temperature", "temp"),
            ("humidity", "hum"), ("combined_4d", "4d"),
        ]:
            key_results[prov][dtype] = DecompositionResult(
                delta_c=float(prow[f"delta_c_{sfx}"].iloc[0]),
                met_effect=float(prow[f"met_effect_{sfx}"].iloc[0]),
                non_met_effect=float(prow[f"non_met_effect_{sfx}"].iloc[0]),
                residue=float(prow[f"residue_{sfx}"].iloc[0]),
                linear_index=float(prow[f"linear_index_{sfx}"].iloc[0]),
                c1=float(prow[f"c1_{sfx}"].iloc[0]),
                c2=float(prow[f"c2_{sfx}"].iloc[0]),
            )

    if key_results:
        viz.plot_key_provinces_decomposition(
            key_results,
            province_names=key_provinces,
            save_path=fdir / "fig4_key_provinces.png",
        )

    # Wind/pollution rose for Beijing if station data available
    if station_data:
        bj_stations = station_results[station_results["province"] == "Beijing"]
        if not bj_stations.empty:
            bj_sid = bj_stations.iloc[0]["station_id"]
            if bj_sid in station_data:
                viz.plot_wind_pollution_rose(
                    station_data[bj_sid][config.YEAR_BASELINE],
                    station_data[bj_sid][config.YEAR_LOCKDOWN],
                    station_name="Beijing",
                    save_path=fdir / "figS6_beijing_wind_pollution_rose.png",
                )

    print(f"\nAll figures saved to: {fdir}/")


# ═══════════════════════════════════════════════════════════════════════════════
# Main
# ═══════════════════════════════════════════════════════════════════════════════

def main():
    parser = argparse.ArgumentParser(description="Meteorology-Pollution Decomposition")
    parser.add_argument("--demo", action="store_true",
                        help="Use synthetic PM2.5 data for demonstration")
    parser.add_argument("--skip-download", action="store_true",
                        help="Skip downloading; use cached data")
    parser.add_argument("--monte-carlo", action="store_true",
                        help="Run Monte Carlo uncertainty analysis for Beijing")
    args = parser.parse_args()

    print("=" * 70)
    print("  Meteorology-Pollution Decomposition Analysis")
    print("  Song et al. (2021) — Atmospheric Environment, 250, 118270")
    print("=" * 70)

    # ── Step 1: Get station list ────────────────────────────────────────────
    print("\n[1/5] Loading station list …")
    stations = dl.download_isd_history()
    print(f"  Found {len(stations)} Chinese WMO stations")

    # ── Step 2: Download meteorological data ────────────────────────────────
    cached_met = config.PROCESSED_DIR / "met_data_cache.pkl"
    if args.skip_download and cached_met.exists():
        print("\n[2/5] Loading cached meteorological data …")
        import pickle
        with open(cached_met, "rb") as f:
            met_data = pickle.load(f)
    else:
        print("\n[2/5] Downloading meteorological data from NOAA ISD-Lite …")
        met_data = dl.download_all_met_data(stations)
        import pickle
        with open(cached_met, "wb") as f:
            pickle.dump(met_data, f)
        print(f"  Cached to {cached_met}")

    # ── Step 3: Load / generate PM2.5 data ──────────────────────────────────
    print("\n[3/5] Preparing PM2.5 data …")
    aq_dir = config.RAW_AQ_DIR
    has_4tu = (
        (aq_dir / "China_20190101-20191231").exists()
        or (aq_dir / "China_20190101-20191231.zip").exists()
    ) and (
        (aq_dir / "stations-2018.11.08.xlsx").exists()
        or (aq_dir / "stations-2020.01.01.xlsx").exists()
    )
    pm25_csv = list(aq_dir.glob("*.csv"))

    if args.demo:
        print("  Generating synthetic PM2.5 data …")
        pm25_data = dl.generate_synthetic_pm25(stations)
        print(f"  Generated {len(pm25_data)} records")
    elif has_4tu:
        print("  Loading PM2.5 from 4TU CNEMC dataset …")
        pm25_data = dl.load_pm25_4tu_cnemc(aq_dir)
        print(f"  Loaded {len(pm25_data):,} records")
    elif pm25_csv:
        print(f"  Loading PM2.5 from: {pm25_csv[0].name}")
        pm25_data = dl.load_pm25_cnemc(pm25_csv[0])
    else:
        print("  ⚠ No PM2.5 data found in data/air_quality/.")
        print("    Download from: https://data.4tu.nl/datasets/"
              "5ff58ac3-d1c7-4848-92cd-4a724d4072c0")
        print("    Extract China_*.zip and place stations-*.xlsx in data/air_quality/")
        print("    Falling back to synthetic PM2.5 data for demonstration.\n")
        print("  Generating synthetic PM2.5 data …")
        pm25_data = dl.generate_synthetic_pm25(stations)
        print(f"  Generated {len(pm25_data)} records")

    # ── Step 4: Merge and analyze ───────────────────────────────────────────
    print("\n[4/5] Merging data and running decomposition …")
    period_end = _get_effective_period_end(pm25_data)
    if period_end == config.PERIOD_END_MD_FALLBACK:
        print(f"  Using period Jan 23 – Feb 29 (March 2020 PM2.5 not available)")
    else:
        print(f"  Using period Jan 23 – Mar 10")
    station_data = prepare_station_data(met_data, pm25_data, stations, period_end)

    if len(station_data) == 0:
        print("ERROR: No stations with sufficient data. Check data files.")
        sys.exit(1)

    station_results = run_analysis(station_data, stations)
    station_results.to_csv(config.PROCESSED_DIR / "station_results.csv", index=False)

    prov_df = compute_provincial_averages(station_results)
    prov_df.to_csv(config.PROCESSED_DIR / "provincial_results.csv", index=False)

    # Print summary
    viz.print_summary_table(station_results)

    # Print key province results (matching paper Table-like output)
    print("\nKEY PROVINCE RESULTS (Combined 4D Decomposition):")
    print("-" * 70)
    print(f"{'Province':<16} {'ΔPM2.5':>8} {'Met Eff':>10} {'Non-Met':>10} "
          f"{'Residue':>10} {'L-index':>8}")
    print("-" * 70)
    for prov in ["Beijing", "Tianjin", "Hebei", "Shanghai",
                 "Guangdong", "Hubei", "Sichuan", "Heilongjiang", "Shandong"]:
        prow = prov_df[prov_df["province"] == prov]
        if prow.empty:
            continue
        print(
            f"{prov:<16} "
            f"{prow['delta_c_4d'].iloc[0]:>+8.2f} "
            f"{prow['met_effect_4d'].iloc[0]:>+10.2f} "
            f"{prow['non_met_effect_4d'].iloc[0]:>+10.2f} "
            f"{prow['residue_4d'].iloc[0]:>+10.2f} "
            f"{prow['linear_index_4d'].iloc[0]:>8.2f}"
        )

    # ── Step 5: Visualize ──────────────────────────────────────────────────
    print("\n[5/5] Generating figures …")
    generate_all_figures(station_results, prov_df, station_data)

    # ── Optional: Monte Carlo for Beijing ───────────────────────────────────
    if args.monte_carlo:
        print("\n[Bonus] Monte Carlo uncertainty analysis for Beijing …")
        bj_stations = station_results[station_results["province"] == "Beijing"]
        if not bj_stations.empty:
            bj_sid = bj_stations.iloc[0]["station_id"]
            if bj_sid in station_data:
                mc = monte_carlo_uncertainty(
                    station_data[bj_sid][config.YEAR_BASELINE],
                    station_data[bj_sid][config.YEAR_LOCKDOWN],
                )
                print(f"  Met effect:     {mc['met_effect'][0]:+.2f} ± "
                      f"{mc['met_effect'][1]:.2f} μg/m³")
                print(f"  Non-met effect: {mc['non_met_effect'][0]:+.2f} ± "
                      f"{mc['non_met_effect'][1]:.2f} μg/m³")

    print("\n✓ Analysis complete.")


if __name__ == "__main__":
    main()
