"""
Configuration for the meteorology-pollution decomposition analysis.

Based on: Song et al. (2021) "An improved decomposition method to differentiate
meteorological and anthropogenic effects on air pollution" - Atmospheric Environment.
"""
from pathlib import Path
import numpy as np

# ── Paths ───────────────────────────────────────────────────────────────────
ROOT_DIR = Path(__file__).parent
DATA_DIR = ROOT_DIR / "data"
RAW_MET_DIR = DATA_DIR / "meteorological"
RAW_AQ_DIR = DATA_DIR / "air_quality"
PROCESSED_DIR = DATA_DIR / "processed"
FIGURES_DIR = ROOT_DIR / "figures"
CHINA_SHP_DIR = DATA_DIR / "china_provinces"

for d in [DATA_DIR, RAW_MET_DIR, RAW_AQ_DIR, PROCESSED_DIR, FIGURES_DIR, CHINA_SHP_DIR]:
    d.mkdir(parents=True, exist_ok=True)

# ── Study period ────────────────────────────────────────────────────────────
YEAR_BASELINE = 2019       # t1
YEAR_LOCKDOWN = 2020       # t2
PERIOD_START_MD = (1, 23)  # January 23
PERIOD_END_MD = (3, 10)    # March 10
# Fallback when March 2020 PM2.5 data unavailable (4TU dataset ends Feb 29)
PERIOD_END_MD_FALLBACK = (2, 29)  # February 29

# ── Spatial domain (China) ──────────────────────────────────────────────────
LON_RANGE = (73.0, 135.0)
LAT_RANGE = (18.0, 54.0)

# ── Meteorological binning ──────────────────────────────────────────────────
# Wind speed bins (m/s): [0,3), [3,6), [6,inf)
WS_BINS = [0, 3, 6, np.inf]
WS_LABELS = ["0–3", "3–6", ">6"]

# Wind direction bins (degrees): NE [0,90), SE [90,180), SW [180,270), NW [270,360)
WD_BINS = [0, 90, 180, 270, 360]
WD_LABELS = ["NE", "SE", "SW", "NW"]

# Temperature bins (°C): 10-degree intervals spanning the typical winter range
TEMP_BINS = [-40, -30, -20, -10, 0, 10, 20, 30]
TEMP_LABELS = ["-40–-30", "-30–-20", "-20–-10", "-10–0", "0–10", "10–20", "20–30"]

# Relative humidity bins (%): 20% intervals
RH_BINS = [0, 20, 40, 60, 80, 100.01]
RH_LABELS = ["0–20", "20–40", "40–60", "60–80", "80–100"]

# Coarser bins for 4D decomposition to reduce matrix sparsity
# (with ~300 obs/period, 360 cells → <1 obs/cell; 96 cells → ~3 obs/cell)
TEMP_BINS_4D = [-30, -10, 10, 30]
RH_BINS_4D = [0, 33, 67, 100.01]

# 4D bin mode: cân bằng residue vs phân tách met/non-met
# - "ultra": 24 ô, L cao nhưng có thể sai lệch non-met (Bắc Kinh)
# - "medium": 54 ô, ~5 obs/ô, phân tách tốt hơn (khuyến nghị)
# - "fine": 108 ô, residue lớn
# Paper: Bắc Kinh PM2.5 tăng 2/2020 do khí tượng; non-met (lockdown) phải âm
BIN_MODE_4D = "medium"  # "ultra" | "medium" | "fine"

# Ultra (24 ô): 3×2×2×2
WD_BINS_4D_ULTRA = [0, 180, 360]
TEMP_BINS_4D_ULTRA = [-30, 5, 30]
RH_BINS_4D_ULTRA = [0, 50, 100.01]

# Medium (54 ô): 3×3×3×2
WD_BINS_4D_MEDIUM = [0, 120, 240, 360]
TEMP_BINS_4D_MEDIUM = [-30, -5, 20, 30]
RH_BINS_4D_MEDIUM = [0, 50, 100.01]

# Temperature bins for Figure S8 (1D temp-based pollution & frequency matrices)
TEMP_BINS_FIGS8 = [-20, -10, 0, 10, 20]

# ── Matching radius (km) for assigning AQ stations to met stations ──────────
AQ_MET_RADIUS_KM = 50.0

# ── Linear index confidence thresholds ──────────────────────────────────────
CONFIDENCE_LEVELS = {0.98: "99%", 0.93: "95%", 0.87: "90%"}

# ── NOAA ISD-Lite base URL ──────────────────────────────────────────────────
ISD_LITE_BASE = "https://www.ncei.noaa.gov/pub/data/noaa/isd-lite"
ISD_HISTORY_URL = "https://www.ncei.noaa.gov/pub/data/noaa/isd-history.csv"

# ── Province GeoJSON source ─────────────────────────────────────────────────
CHINA_GEOJSON_URL = (
    "https://raw.githubusercontent.com/GaryBikworworworworworworcom/"
    "china-bindgins/master/china.json"  # fallback handled in code
)
