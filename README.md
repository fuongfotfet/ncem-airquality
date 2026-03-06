# Meteorology-Pollution Decomposition (NCEM)

Reimplementation of **Song et al. (2021)**: *"An improved decomposition method to differentiate meteorological and anthropogenic effects on air pollution: A national study in China during the COVID-19 lockdown period"*, Atmospheric Environment, 250, 118270.

## Method

The paper proposes a **4D meteorology-pollution decomposition** framework to separate PM2.5 changes into meteorological and anthropogenic (non-meteorological) contributions:

```
Δc = C_M,1 · (F_M,2 − F_M,1) + F_M,1 · (C_M,2 − C_M,1) + ε_M
      ─────────────────────   ─────────────────────────   ───
       meteorological effect     non-meteorological effect  residue
```

Where:
- **F_M**: 4D normalized frequency distribution of (wind speed, wind direction, temperature, relative humidity)
- **C_M**: 4D average PM2.5 concentration as a function of meteorological factors
- **L**: linear index quantifying decomposition confidence

## Data Structure (Paper)

| Data | Paper | Implementation |
|------|-------|----------------|
| Met stations | 216 WMO stations, 3h | NOAA ISD-Lite, ~391 stations |
| PM2.5 at met | Avg of AQ stations within 50 km | Same |
| Study period | Jan 23 – Mar 10, 2019 & 2020 | Jan 23 – Feb 29 when Mar 2020 unavailable |

### March 2020 PM2.5 Limitation

The 4TU CNEMC dataset (`China_20200101-20200229`) **does not include March 2020**. The dataset structure/filenames show 2020 data ending Feb 29. To match the paper's Jan 23 – Mar 10 period, you would need PM2.5 from CNEMC directly or another source with March 2020 coverage.

## Data Sources

### Meteorological Data (automatic download)
- **Source**: NOAA Integrated Surface Database (ISD-Lite)
- **URL**: https://www.ncei.noaa.gov/pub/data/noaa/isd-lite/
- **Variables**: wind speed, wind direction, temperature, dew point → relative humidity
- **Resolution**: hourly (resampled to 3-hourly)

### PM2.5 Data (manual download required)
- **Source**: CNEMC via 4TU.ResearchData
- **URL**: https://data.4tu.nl/datasets/5ff58ac3-d1c7-4848-92cd-4a724d4072c0
- **Coverage**: January 2018 – February 2020, ~1500 stations across China
- **Format**: CSV

**Alternative PM2.5 sources:**
- PANGAEA (homogenized daily PM2.5 2015-2019): https://doi.org/10.1594/PANGAEA.917557
- Direct from CNEMC: http://www.cnemc.cn/ (requires web scraping)

## Setup

```bash
cd NCEM
pip install -r requirements.txt
```

### Optional: Place PM2.5 data
1. Download from [4TU.ResearchData](https://data.4tu.nl/datasets/5ff58ac3-d1c7-4848-92cd-4a724d4072c0)
2. Extract CSV file(s) into `data/air_quality/`

## Usage

```bash
# Demo mode (synthetic PM2.5 data — tests the full pipeline)
python main.py --demo

# Full analysis with real PM2.5 data
python main.py

# Skip re-downloading meteorological data (uses cache)
python main.py --skip-download

# Include Monte Carlo uncertainty analysis for Beijing
python main.py --monte-carlo
```

## Output

### Console
- National summary statistics (met/non-met effects, linear indices)
- Key province decomposition results table

### Figures (saved to `figures/`)
| File | Description | Paper Figure |
|------|-------------|-------------|
| `fig1_pm25_change_map.png` | PM2.5 change 2019→2020 | Fig 1 |
| `fig2_*_effect_map.png` | Wind/temp/humidity effects | Fig 2 |
| `fig3a_met_effect_map.png` | Combined meteorological effect | Fig 3a |
| `fig3b_nonmet_effect_map.png` | Non-meteorological effect | Fig 3b |
| `fig4_key_provinces.png` | Key province bar chart | Fig 4 |
| `figS6_beijing_wind_pollution_rose.png` | Wind/pollution roses | Fig S6 |
| `linear_index_*_map.png` | Linear index maps | Fig S7c, S9c, etc. |

### CSV Results (saved to `data/processed/`)
- `station_results.csv` — per-station decomposition results
- `provincial_results.csv` — provincial averages

## Project Structure

```
NCEM/
├── main.py              # Main analysis pipeline
├── config.py            # Configuration (paths, bins, study period)
├── download_data.py     # Data download and loading
├── decomposition.py     # Core decomposition methods
├── visualization.py     # Plotting functions
├── requirements.txt     # Python dependencies
├── README.md            # This file
├── data/
│   ├── meteorological/  # NOAA ISD-Lite cache
│   ├── air_quality/     # PM2.5 CSVs (user-provided)
│   └── processed/       # Analysis outputs
└── figures/             # Generated plots
```

## Reference

Song, Y., Lin, C., Li, Y., Lau, A.K.H., Fung, J.C.H., Lu, X., Guo, C., Ma, J., Lao, X.Q. (2021).
An improved decomposition method to differentiate meteorological and anthropogenic effects on air pollution:
A national study in China during the COVID-19 lockdown period.
*Atmospheric Environment*, 250, 118270. https://doi.org/10.1016/j.atmosenv.2021.118270
