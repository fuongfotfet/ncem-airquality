"""
4D Meteorology-Pollution Decomposition Method.

Implements the decomposition framework from Song et al. (2021):
  Δc = C_M,1 · (F_M,2 − F_M,1) + F_M,1 · (C_M,2 − C_M,1) + ε_M

Where:
  - F_M = normalized frequency distribution of meteorological factors
  - C_M = average PM2.5 concentration as a function of meteorological factors
  - Subscripts 1, 2 refer to the baseline and lockdown periods
"""
from dataclasses import dataclass

import numpy as np
import pandas as pd

import config


@dataclass
class DecompositionResult:
    """Result of a meteorology-pollution decomposition."""
    delta_c: float           # total PM2.5 change (c2 - c1)
    met_effect: float        # ΔcM,1: meteorological effect
    non_met_effect: float    # ΔcM,2: non-meteorological effect
    residue: float           # εM: unresolved residue
    linear_index: float      # L: confidence metric [0, 1]
    c1: float                # mean PM2.5 in period 1
    c2: float                # mean PM2.5 in period 2


def _build_matrices(
    df: pd.DataFrame,
    met_columns: list[str],
    bin_edges_list: list[list[float]],
) -> tuple[np.ndarray, np.ndarray]:
    """Build the frequency (F) and pollution (C) matrices.

    Args:
        df: DataFrame with meteorological columns and 'pm25'.
        met_columns: list of column names for the meteorological variables.
        bin_edges_list: list of bin edge arrays, one per met variable.

    Returns:
        F: normalized frequency matrix (shape = product of bin counts)
        C: average PM2.5 matrix (same shape)
    """
    n_dims = len(met_columns)
    shape = tuple(len(edges) - 1 for edges in bin_edges_list)
    F = np.zeros(shape, dtype=np.float64)
    C_sum = np.zeros(shape, dtype=np.float64)
    C_count = np.zeros(shape, dtype=np.float64)

    # Digitize each meteorological variable
    indices = []
    for col, edges in zip(met_columns, bin_edges_list):
        vals = df[col].values
        idx = np.digitize(vals, edges) - 1
        idx = np.clip(idx, 0, len(edges) - 2)
        indices.append(idx)

    pm25 = df["pm25"].values

    # Fill the matrices
    for row_idx in range(len(df)):
        cell = tuple(indices[d][row_idx] for d in range(n_dims))
        if np.isnan(pm25[row_idx]):
            continue
        F[cell] += 1
        C_sum[cell] += pm25[row_idx]
        C_count[cell] += 1

    total = F.sum()
    if total > 0:
        F = F / total

    with np.errstate(divide="ignore", invalid="ignore"):
        C = np.where(C_count > 0, C_sum / C_count, 0.0)

    return F, C


def decompose(
    df1: pd.DataFrame,
    df2: pd.DataFrame,
    met_columns: list[str],
    bin_edges_list: list[list[float]],
) -> DecompositionResult:
    """Run the decomposition between two periods.

    Args:
        df1: data for baseline period (t1) with met columns + 'pm25'.
        df2: data for lockdown period (t2) with met columns + 'pm25'.
        met_columns: meteorological variable column names.
        bin_edges_list: bin edges for each meteorological variable.

    Returns:
        DecompositionResult with all decomposition components.
    """
    F1, C1 = _build_matrices(df1, met_columns, bin_edges_list)
    F2, C2 = _build_matrices(df2, met_columns, bin_edges_list)

    c1 = np.sum(F1 * C1)
    c2 = np.sum(F2 * C2)
    delta_c = c2 - c1

    delta_F = F2 - F1
    delta_C = C2 - C1

    met_effect = np.sum(C1 * delta_F)       # Eq 8.1
    non_met_effect = np.sum(F1 * delta_C)   # Eq 8.2
    residue = np.sum(delta_F * delta_C)     # Eq 8.3

    denom = abs(met_effect) + abs(non_met_effect) + abs(residue)
    linear_index = 1.0 - abs(residue) / denom if denom > 0 else 0.0

    return DecompositionResult(
        delta_c=delta_c,
        met_effect=met_effect,
        non_met_effect=non_met_effect,
        residue=residue,
        linear_index=linear_index,
        c1=c1,
        c2=c2,
    )


# ═══════════════════════════════════════════════════════════════════════════════
# Convenience wrappers for each decomposition type
# ═══════════════════════════════════════════════════════════════════════════════

def wind_decomposition(df1: pd.DataFrame, df2: pd.DataFrame) -> DecompositionResult:
    """2D decomposition using wind speed and direction."""
    return decompose(
        df1, df2,
        met_columns=["wind_speed", "wind_direction"],
        bin_edges_list=[config.WS_BINS, config.WD_BINS],
    )


def temperature_decomposition(df1: pd.DataFrame, df2: pd.DataFrame) -> DecompositionResult:
    """1D decomposition using temperature."""
    return decompose(
        df1, df2,
        met_columns=["air_temp"],
        bin_edges_list=[config.TEMP_BINS],
    )


def humidity_decomposition(df1: pd.DataFrame, df2: pd.DataFrame) -> DecompositionResult:
    """1D decomposition using relative humidity."""
    return decompose(
        df1, df2,
        met_columns=["relative_humidity"],
        bin_edges_list=[config.RH_BINS],
    )


def combined_4d_decomposition(df1: pd.DataFrame, df2: pd.DataFrame) -> DecompositionResult:
    """4D decomposition using wind speed, direction, temperature, and humidity.

    BIN_MODE_4D: "ultra" (24 ô) | "medium" (54 ô) | "fine" (108 ô)
    - ultra: L cao nhưng có thể sai non-met (Bắc Kinh dương)
    - medium: cân bằng phân tách met/non-met (khuyến nghị)
    - fine: residue lớn
    """
    mode = getattr(config, "BIN_MODE_4D", "medium")
    if mode == "ultra":
        bin_edges = [
            config.WS_BINS,
            config.WD_BINS_4D_ULTRA,
            config.TEMP_BINS_4D_ULTRA,
            config.RH_BINS_4D_ULTRA,
        ]
    elif mode == "medium":
        bin_edges = [
            config.WS_BINS,
            config.WD_BINS_4D_MEDIUM,
            config.TEMP_BINS_4D_MEDIUM,
            config.RH_BINS_4D_MEDIUM,
        ]
    else:
        bin_edges = [
            config.WS_BINS,
            config.WD_BINS,
            config.TEMP_BINS_4D,
            config.RH_BINS_4D,
        ]
    return decompose(
        df1, df2,
        met_columns=["wind_speed", "wind_direction", "air_temp", "relative_humidity"],
        bin_edges_list=bin_edges,
    )


# ═══════════════════════════════════════════════════════════════════════════════
# Run all decompositions for one station
# ═══════════════════════════════════════════════════════════════════════════════

def full_station_analysis(
    df1: pd.DataFrame, df2: pd.DataFrame
) -> dict[str, DecompositionResult]:
    """Run wind, temperature, humidity, and combined 4D decompositions."""
    return {
        "wind": wind_decomposition(df1, df2),
        "temperature": temperature_decomposition(df1, df2),
        "humidity": humidity_decomposition(df1, df2),
        "combined_4d": combined_4d_decomposition(df1, df2),
    }


# ═══════════════════════════════════════════════════════════════════════════════
# Monte Carlo uncertainty estimation
# ═══════════════════════════════════════════════════════════════════════════════

def monte_carlo_uncertainty(
    df1: pd.DataFrame,
    df2: pd.DataFrame,
    n_trials: int = 1000,
    temp_std: float = 0.1,
    rh_std: float = 3.0,
    ws_std: float = 0.5,
    pm25_std: float = 2.0,
    seed: int = 42,
) -> dict[str, tuple[float, float]]:
    """Estimate uncertainty via Monte Carlo simulation (Section 4 of paper).

    Returns dict mapping component name to (mean, std) of the 4D decomposition.
    """
    rng = np.random.RandomState(seed)
    met_effects = []
    non_met_effects = []

    for _ in range(n_trials):
        d1 = df1.copy()
        d2 = df2.copy()
        for d in [d1, d2]:
            d["air_temp"] = d["air_temp"] + rng.normal(0, temp_std, len(d))
            d["relative_humidity"] = (
                d["relative_humidity"] + rng.normal(0, rh_std, len(d))
            ).clip(0, 100)
            d["wind_speed"] = (
                d["wind_speed"] + rng.normal(0, ws_std, len(d))
            ).clip(0)
            d["pm25"] = (
                d["pm25"] + rng.normal(0, pm25_std, len(d))
            ).clip(0)

        res = combined_4d_decomposition(d1, d2)
        met_effects.append(res.met_effect)
        non_met_effects.append(res.non_met_effect)

    return {
        "met_effect": (np.mean(met_effects), np.std(met_effects)),
        "non_met_effect": (np.mean(non_met_effects), np.std(non_met_effects)),
    }
