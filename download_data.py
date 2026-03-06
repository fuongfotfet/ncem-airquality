"""
Download meteorological data from NOAA ISD-Lite and provide PM2.5 data loading.

Data sources:
  - Meteorological: NOAA Integrated Surface Database (ISD-Lite)
    https://www.ncei.noaa.gov/pub/data/noaa/isd-lite/
  - Air quality (PM2.5): CNEMC data via 4TU.ResearchData
    https://data.4tu.nl/datasets/5ff58ac3-d1c7-4848-92cd-4a724d4072c0
"""
import gzip
import io
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from tqdm import tqdm

import config


# ═══════════════════════════════════════════════════════════════════════════════
# ISD Station History
# ═══════════════════════════════════════════════════════════════════════════════

def download_isd_history() -> pd.DataFrame:
    """Download and parse the NOAA ISD station history, filtering to China."""
    cache = config.RAW_MET_DIR / "isd-history.csv"
    if cache.exists():
        df = pd.read_csv(cache, dtype=str)
    else:
        print("Downloading ISD station history …")
        r = requests.get(config.ISD_HISTORY_URL, timeout=120)
        r.raise_for_status()
        cache.write_bytes(r.content)
        df = pd.read_csv(io.StringIO(r.text), dtype=str)

    df.columns = df.columns.str.strip()

    # Filter to China (CTRY == 'CH') within the spatial domain
    df = df[df["CTRY"] == "CH"].copy()
    df["LAT"] = pd.to_numeric(df["LAT"], errors="coerce")
    df["LON"] = pd.to_numeric(df["LON"], errors="coerce")
    df = df.dropna(subset=["LAT", "LON"])
    df = df[
        (df["LON"] >= config.LON_RANGE[0])
        & (df["LON"] <= config.LON_RANGE[1])
        & (df["LAT"] >= config.LAT_RANGE[0])
        & (df["LAT"] <= config.LAT_RANGE[1])
    ]

    df["END"] = pd.to_numeric(df["END"], errors="coerce")
    df = df[df["END"] >= 20200310].copy()
    df["BEGIN"] = pd.to_numeric(df["BEGIN"], errors="coerce")
    df = df[df["BEGIN"] <= 20190123].copy()

    df["STATION_ID"] = df["USAF"].str.strip() + "-" + df["WBAN"].str.strip()
    return df.reset_index(drop=True)


# ═══════════════════════════════════════════════════════════════════════════════
# ISD-Lite Data Download
# ═══════════════════════════════════════════════════════════════════════════════

ISD_LITE_COLS = [
    "year", "month", "day", "hour",
    "air_temp", "dew_point", "sea_level_pressure",
    "wind_direction", "wind_speed",
    "cloud_cover", "precip_1h", "precip_6h",
]
ISD_LITE_WIDTHS = [4, 3, 3, 3, 6, 6, 6, 6, 6, 6, 6, 6]


def _parse_isd_lite(content: bytes) -> pd.DataFrame:
    """Parse fixed-width ISD-Lite format into a DataFrame."""
    df = pd.read_fwf(
        io.BytesIO(content),
        widths=ISD_LITE_WIDTHS,
        names=ISD_LITE_COLS,
        na_values=["-9999"],
    )
    df["datetime"] = pd.to_datetime(
        df[["year", "month", "day", "hour"]], errors="coerce"
    )
    df = df.dropna(subset=["datetime"])

    # Rescale: temperature and dew point are in tenths of °C, wind speed in tenths of m/s
    df["air_temp"] = df["air_temp"] / 10.0
    df["dew_point"] = df["dew_point"] / 10.0
    df["wind_speed"] = df["wind_speed"] / 10.0

    # Compute relative humidity from temperature and dew point (Magnus formula)
    a, b = 17.625, 243.04
    rh = 100.0 * np.exp(a * df["dew_point"] / (b + df["dew_point"])) / \
         np.exp(a * df["air_temp"] / (b + df["air_temp"]))
    df["relative_humidity"] = rh.clip(0, 100)

    return df[["datetime", "air_temp", "dew_point", "wind_direction",
               "wind_speed", "relative_humidity"]]


def download_station_met(station_id: str, year: int) -> pd.DataFrame | None:
    """Download ISD-Lite data for one station and year. Returns None on failure."""
    url = f"{config.ISD_LITE_BASE}/{year}/{station_id}-{year}.gz"
    cache_path = config.RAW_MET_DIR / f"{station_id}-{year}.gz"

    if cache_path.exists():
        raw = cache_path.read_bytes()
    else:
        try:
            r = requests.get(url, timeout=30)
            if r.status_code != 200:
                return None
            cache_path.write_bytes(r.content)
            raw = r.content
        except requests.RequestException:
            return None

    try:
        content = gzip.decompress(raw)
        return _parse_isd_lite(content)
    except Exception:
        return None


def download_all_met_data(stations: pd.DataFrame) -> dict[str, dict[int, pd.DataFrame]]:
    """Download ISD-Lite data for all stations for both study years.

    Returns: {station_id: {year: DataFrame}}
    """
    result: dict[str, dict[int, pd.DataFrame]] = {}
    years = [config.YEAR_BASELINE, config.YEAR_LOCKDOWN]
    total = len(stations) * len(years)

    with tqdm(total=total, desc="Downloading met data") as pbar:
        for _, row in stations.iterrows():
            sid = row["STATION_ID"]
            result[sid] = {}
            for yr in years:
                df = download_station_met(sid, yr)
                if df is not None and len(df) > 0:
                    result[sid][yr] = df
                pbar.update(1)

    # Keep only stations that have data for both years
    valid = {
        sid: yrs
        for sid, yrs in result.items()
        if config.YEAR_BASELINE in yrs and config.YEAR_LOCKDOWN in yrs
    }
    print(f"Stations with data for both years: {len(valid)} / {len(stations)}")
    return valid


# ═══════════════════════════════════════════════════════════════════════════════
# PM2.5 Data Loading
# ═══════════════════════════════════════════════════════════════════════════════

def load_pm25_4tu_cnemc(air_quality_dir: Path) -> pd.DataFrame:
    """Load PM2.5 from 4TU CNEMC dataset (China_* folders with wide-format CSVs).

    Structure: China_YYYYMMDD-YYYYMMDD/china_sites_YYYYMMDD.csv
    - Rows: date, hour, type (PM2.5, PM10, ...)
    - Columns: station codes (1001A, 1002A, ...)
    - stations-*.xlsx: 监测点编码, 经度, 纬度

    Returns DataFrame with columns: [datetime, pm25, lat, lon]
    """
    aq_dir = Path(air_quality_dir)
    for fname in ["stations-2018.11.08.xlsx", "stations-2020.01.01.xlsx"]:
        stations_path = aq_dir / fname
        if stations_path.exists():
            break
    else:
        raise FileNotFoundError(
            f"Stations file not found in {aq_dir}. "
            "Need stations-2018.11.08.xlsx or stations-2020.01.01.xlsx"
        )

    stations_df = pd.read_excel(stations_path, engine="openpyxl")
    # China stations: 监测点编码, 监测点名称, 城市, 经度, 纬度
    stations_df = stations_df.rename(columns={
        "监测点编码": "station_id", "经度": "lon", "纬度": "lat",
    })
    stations_df["station_id"] = stations_df["station_id"].astype(str).str.strip()
    stations_df = stations_df[["station_id", "lon", "lat"]].dropna()

    all_records = []
    study_years = [config.YEAR_BASELINE, config.YEAR_LOCKDOWN]

    for pattern in ["China_20190101-20191231", "China_20200101-20200229"]:
        folder = aq_dir / pattern
        if not folder.exists():
            zip_path = aq_dir / f"{pattern}.zip"
            if zip_path.exists():
                import zipfile
                with zipfile.ZipFile(zip_path, "r") as z:
                    z.extractall(aq_dir)
            else:
                continue

        all_csv = sorted(folder.glob("china_sites_*.csv"))
        # Only load study period: Jan 23 - Mar 10 (MMDD)
        study_mmdd = {f"{m:02d}{d:02d}" for m, r in [(1, range(23, 32)), (2, range(1, 30)), (3, range(1, 11))] for d in r}
        csv_files = [f for f in all_csv if len(f.stem) >= 18 and f.stem[-4:] in study_mmdd]
        for csv_path in tqdm(csv_files, desc=f"Loading {pattern}", leave=False):
            try:
                df = pd.read_csv(csv_path, encoding="utf-8-sig", low_memory=False)
            except (pd.errors.EmptyDataError, pd.errors.ParserError):
                continue
            if df.empty or "type" not in df.columns:
                continue
            pm25_rows = df[df["type"] == "PM2.5"]
            if pm25_rows.empty:
                continue

            date_str = str(pm25_rows["date"].iloc[0])
            if len(date_str) != 8:
                continue

            station_cols = [c for c in df.columns if c not in ("date", "hour", "type")]

            for _, row in pm25_rows.iterrows():
                hour = int(row["hour"])
                try:
                    dt = pd.Timestamp(
                        year=int(date_str[:4]),
                        month=int(date_str[4:6]),
                        day=int(date_str[6:8]),
                        hour=hour,
                    )
                except ValueError:
                    continue

                for sid in station_cols:
                    if sid not in stations_df["station_id"].values:
                        continue
                    try:
                        val = float(row[sid])
                    except (TypeError, ValueError):
                        continue
                    if pd.isna(val) or val < 0:
                        continue

                    srow = stations_df[stations_df["station_id"] == sid].iloc[0]
                    all_records.append({
                        "datetime": dt,
                        "pm25": val,
                        "lon": float(srow["lon"]),
                        "lat": float(srow["lat"]),
                    })

    if not all_records:
        raise ValueError(f"No PM2.5 data found in {aq_dir}")

    return pd.DataFrame(all_records)


def load_pm25_cnemc(csv_path: Path) -> pd.DataFrame:
    """Load PM2.5 data from a CNEMC-format CSV.

    Expected columns (flexible matching):
      - date/datetime column
      - PM2.5 concentration
      - station id or longitude/latitude

    Returns DataFrame with columns: [datetime, lon, lat, pm25]
    """
    df = pd.read_csv(csv_path, encoding="utf-8-sig", low_memory=False)
    cols = df.columns.str.lower().str.strip()
    df.columns = cols

    dt_col = None
    for c in ["date", "datetime", "time", "monitoring_time", "timepoint"]:
        if c in cols:
            dt_col = c
            break
    if dt_col is None:
        for c in cols:
            if "date" in c or "time" in c:
                dt_col = c
                break

    pm_col = None
    for c in cols:
        if "pm2.5" in c or "pm25" in c:
            pm_col = c
            break

    lon_col = lat_col = None
    for c in cols:
        if "lon" in c:
            lon_col = c
        if "lat" in c:
            lat_col = c

    if dt_col is None or pm_col is None:
        raise ValueError(
            f"Cannot find required columns. Found: {list(cols)}. "
            "Need a datetime column and a PM2.5 column."
        )

    out = pd.DataFrame()
    out["datetime"] = pd.to_datetime(df[dt_col], errors="coerce")
    out["pm25"] = pd.to_numeric(df[pm_col], errors="coerce")
    if lon_col and lat_col:
        out["lon"] = pd.to_numeric(df[lon_col], errors="coerce")
        out["lat"] = pd.to_numeric(df[lat_col], errors="coerce")
    return out.dropna(subset=["datetime", "pm25"])


def generate_synthetic_pm25(stations: pd.DataFrame, seed: int = 42) -> pd.DataFrame:
    """Generate synthetic PM2.5 data that mimics real patterns for demonstration.

    Generates realistic-looking PM2.5 values correlated with latitude (higher in
    the north) and with seasonal/diurnal patterns.
    """
    rng = np.random.RandomState(seed)
    records = []

    for year in [config.YEAR_BASELINE, config.YEAR_LOCKDOWN]:
        start = pd.Timestamp(year=year, month=config.PERIOD_START_MD[0],
                             day=config.PERIOD_START_MD[1])
        end = pd.Timestamp(year=year, month=config.PERIOD_END_MD[0],
                           day=config.PERIOD_END_MD[1], hour=23)
        times = pd.date_range(start, end, freq="3h")

        for _, row in stations.iterrows():
            lat = float(row["LAT"])
            lon = float(row["LON"])
            sid = row["STATION_ID"]

            base = 20 + 1.0 * (lat - 25)
            if year == config.YEAR_LOCKDOWN:
                base *= 0.75  # emission reduction

            # Latitude-dependent humidity effect for 2020
            humidity_boost = 0
            if year == config.YEAR_LOCKDOWN and lat > 35:
                humidity_boost = rng.uniform(10, 30)

            vals = (
                base
                + humidity_boost
                + 10 * np.sin(2 * np.pi * np.arange(len(times)) / (8 * 7))
                + rng.normal(0, 8, len(times))
            ).clip(2, 300)

            for t, v in zip(times, vals):
                records.append({
                    "station_id": sid,
                    "datetime": t,
                    "lat": lat,
                    "lon": lon,
                    "pm25": v,
                })

    return pd.DataFrame(records)
