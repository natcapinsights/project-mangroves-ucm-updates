"""Validate the UCM water-body extension against the FAIRUrbTemp air temperatures.

Compares the stock UCM and the water-body extension (post-processed) air
temperatures with FAIRUrbTemp (Amini et al. 2025): street-level (2-4 m) air
temperatures from 12 European urban networks, quality controlled and
aggregated to hourly values. Values flagged by the QC are dropped.

Each city is run once per scenario in the config's ``scenarios`` block
(``day`` and ``night`` by default; see ``scripts/fairurbtemp.py``), and each
scenario is scored against its own ``validation_periods``: by default the
daytime run (``cc_method`` 'factors') against the day and all-hours
observations, and the night-time run (``cc_method`` 'intensity') against the
night and all-hours observations. The observations are read once per city.

The method is the one in ``scripts/validate_madisonwi.py``, applied to each
city and scenario on its own:

1. **Observed anomaly.** For each hour in the chosen months (and years) and
   time-of-day period (local clock time), each station's temperature minus
   the median of the city's stations reporting at that hour, averaged over
   the hours. Stations with less than ``min_coverage`` of the period's hours
   are dropped.
2. **Modelled anomaly.** The model raster at each station, minus the mean
   over the stations being scored.
3. **Scores.** Pearson r, Spearman rho, RMSE and MAE of the anomalies, the
   slope of observed on modelled anomaly (1 = the model's spatial range is
   right) and the RMSE left after a linear fit. Stations within
   ``near_water_m`` of water are also scored on their own.

Scores are calculated per city and for all cities pooled. For the pooled
scores, each city's anomalies are centred on that city's mean first, so they
measure how well the model ranks places within a city, not differences
between cities.

Two analyses compare the stock UCM with the extension:

* **Change in Pearson r.** For each city, the pooled stations, each period
  and each station subset: the extension's r minus the stock UCM's r, with a
  95% confidence interval from a paired bootstrap over stations (both models
  are scored on the same resample). ``bootstrap_samples`` and
  ``bootstrap_seed`` in the config set the number of resamples and the seed.
* **Anomaly by distance to water.** Observed and modelled anomalies (each
  city centred on its own mean) averaged in bands of distance to water,
  ``distance_bands_m`` in the config.

**Actual temperatures.** In parallel with the anomalies, the model's T_air
at each station is compared with the station's mean temperature over the
period, without removing any mean: bias (model - observed), MAE, RMSE, the
RMSE left once the bias is removed, Pearson r and slope. Per city, pooled
over every station, and over the city means (one point per city, so it
tests whether the model gets the differences between cities). The model's
level is set by ``t_ref`` plus up to ``uhi_max`` (by default the lowest
WorldClim August mean temperature in the AOI, and the highest summer UHI
magnitude of 2018, daytime or night-time by scenario). Both are recorded
per city and scenario, from the run's ``run_args.yml``, with the median of
the temperature raster in the AOI (``t_ref_median``) for comparison.

Outputs (every table has a ``scenario`` column):

* ``<target_folder>/<city>/<scenario>/validation/``: ``station_values.csv``,
  ``metrics.csv``, ``absolute_metrics.csv``, ``scatter_<period>.png`` and
  ``residual_vs_water_<period>.png``, as for Madison. Points are coloured by
  the LULC class at the station.
* ``<target_folder>/validation/<scenario>/``: ``metrics.csv`` (every city
  and the pooled scores), ``lulc_class_means.csv``, ``summary_pearson_r.png``,
  ``delta_r_bootstrap.csv``, ``anomaly_by_water_distance.csv`` and ``.png``,
  ``absolute_metrics.csv`` and ``absolute_city_means.png``.
* ``<target_folder>/validation/``: ``station_values.csv``, ``metrics.csv``,
  ``delta_r_bootstrap.csv`` and ``absolute_metrics.csv`` for every scenario
  together.

Usage::

    python scripts/validate_fairurbtemp.py [configs/fairurbtemp.yml] [--cities Bern Zurich] [--scenarios night] [--skip-run]

``--skip-run`` reuses the model outputs already in each city's scenario
workspaces.
"""

import argparse
import logging
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.stats  # noqa: E402

REPO_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_DIR / "src"))
sys.path.insert(0, str(REPO_DIR / "scripts"))
from natcap.invest.file_registry import FileRegistry  # noqa: E402

import fairurbtemp  # noqa: E402
from model_spec import MODEL_SPEC  # noqa: E402
from validate_madisonwi import (  # noqa: E402
    DIAGNOSTIC_OUTPUTS,
    MODEL_OUTPUTS,
    sample_raster,
    score,
    station_anomalies,
)

LOGGER = logging.getLogger(__name__)

# ESA WorldCover classes, for labelling the LULC at each station
ESA_CLASSES = {
    10: "Tree cover",
    20: "Shrubland",
    30: "Grassland",
    40: "Cropland",
    50: "Built-up",
    60: "Bare",
    70: "Snow and ice",
    80: "Water",
    90: "Wetland",
    95: "Mangroves",
    100: "Moss and lichen",
}
# Categorical colours, assigned in this fixed order (never cycled)
SERIES_COLOURS = [
    "#257de0", "#f47230", "#00b894", "#f2a600",
    "#ee7fac", "#008a17", "#6a4ce2", "#ec4647",
]
CLASS_COLOURS = dict(zip(ESA_CLASSES.values(), SERIES_COLOURS + ["#8a8a8a"] * 3))
MODEL_COLOURS = {"stock": "#f47230", "water": "#257de0"}
# The model pairs compared by the bootstrap: name -> (stock UCM, extension)
MODEL_PAIRS = {
    "t_air": ("stock_t_air", "water_t_air"),
    "t_air_nomix": ("stock_t_air_nomix", "water_t_air_nomix"),
}
# Fewest stations for which the change in r is calculated
MIN_BOOTSTRAP_STATIONS = 5
TEXT_SECONDARY = "#666666"
GRID = "#e7e7e7"


# ----------------------------------------------------------------------
# Model outputs
# ----------------------------------------------------------------------
def model_registry(config: dict, city: str, scenario: str, skip_run: bool) -> dict:
    """Run a city's model for a scenario, or find the outputs of an earlier run."""
    if not skip_run:
        return fairurbtemp.run_city(config, city, scenario)
    _, workspace = fairurbtemp.city_folders(config, city, scenario)
    registry = FileRegistry(MODEL_SPEC.outputs, str(workspace), config.get("results_suffix") or "")
    missing = [rid for rid in MODEL_OUTPUTS.values() if not Path(registry[rid]).exists()]
    if missing:
        raise FileNotFoundError(
            f"--skip-run, but {missing} are missing from {workspace}; run without"
            " --skip-run first"
        )
    return {rid: registry[rid] for rid in [*MODEL_OUTPUTS.values(), *DIAGNOSTIC_OUTPUTS.values()]}


# ----------------------------------------------------------------------
# Plots
# ----------------------------------------------------------------------
def _scenario_note(scenario: str) -> str:
    return f", {scenario} model" if scenario else ""


def _style(ax) -> None:
    ax.grid(color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(TEXT_SECONDARY)
    ax.tick_params(colors=TEXT_SECONDARY, labelsize=8)


def _centred(table: pd.DataFrame, obs_col: str, label: str) -> tuple[pd.Series, pd.Series, pd.DataFrame]:
    ok = table[obs_col].notna() & table[label].notna()
    sub = table[ok]
    return sub[label] - sub[label].mean(), sub[obs_col] - sub[obs_col].mean(), sub


def plot_scatter(table: pd.DataFrame, city: str, period: str, path: Path) -> None:
    """Observed vs modelled anomaly for each model output, by LULC class."""
    fig, axes = plt.subplots(2, 2, figsize=(10, 9), sharey=True)
    classes = [c for c in CLASS_COLOURS if c in set(table["lulc_class"])]
    for ax, label in zip(axes.ravel(), MODEL_OUTPUTS):
        mod, obs, sub = _centred(table, f"obs_anomaly_{period}", label)
        _style(ax)
        ax.set_xlabel("modelled anomaly (°C)")
        ax.set_ylabel("observed anomaly (°C)")
        if len(sub) < 3:
            ax.set_title(f"{label}: too few stations ({len(sub)})", fontsize=9)
            continue
        for lulc_class in classes:
            m = sub["lulc_class"] == lulc_class
            if m.any():
                ax.scatter(mod[m], obs[m], s=24, color=CLASS_COLOURS[lulc_class],
                           edgecolor="white", linewidth=0.8, label=lulc_class, zorder=3)
        lim = max(np.nanmax(np.abs(np.concatenate([mod, obs]))) * 1.05, 0.1)
        ax.plot([-lim, lim], [-lim, lim], color=TEXT_SECONDARY, lw=0.8, ls="--", label="1:1")
        slope, intercept = np.polyfit(mod, obs, 1)
        ax.plot([-lim, lim], [slope * -lim + intercept, slope * lim + intercept],
                color="black", lw=1.5, label="linear fit")
        r = scipy.stats.pearsonr(mod, obs)[0]
        ax.set_title(f"{label}: r = {r:.2f}, slope = {slope:.2f}, n = {len(sub)}", fontsize=9)
        ax.set_xlim(-lim, lim)
    axes[0, 0].legend(fontsize=7, ncol=2, frameon=False)
    fig.suptitle(f"FAIRUrbTemp stations, {city}, period '{period}'")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_residual_vs_water(table: pd.DataFrame, city: str, period: str, path: Path) -> None:
    """Residual (observed - fitted) against distance to water."""
    fig, ax = plt.subplots(figsize=(7, 4.5))
    _style(ax)
    for label, colour in (("stock_t_air", MODEL_COLOURS["stock"]),
                          ("water_t_air", MODEL_COLOURS["water"])):
        mod, obs, sub = _centred(table, f"obs_anomaly_{period}", label)
        if len(sub) < 3:
            continue
        slope, intercept = np.polyfit(mod, obs, 1)
        residual = obs - (slope * mod + intercept)
        distance = sub["water_distance_m"].fillna(sub["water_distance_m"].max())
        ax.scatter(distance, residual, s=20, color=colour, alpha=0.8,
                   edgecolor="white", linewidth=0.6, label=label)
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xlabel("distance to water (m; beyond the cut-off shown at the max)")
    ax.set_ylabel("observed - fitted anomaly (°C)")
    ax.set_title(f"{city}: residuals after a linear fit, period '{period}'", fontsize=10)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_water_distance(table: pd.DataFrame, periods: list[str], bands_m: list[float],
                        path: Path, scenario: str = "") -> None:
    """Observed (per period) and modelled T_air anomaly by distance to water.

    Uses the stations with an observation in every period, so each line is
    averaged over the same stations.
    """
    obs_cols = [f"obs_anomaly_{period}" for period in periods]
    model_cols = ["stock_t_air", "water_t_air"]
    ok = table[obs_cols + model_cols].notna().all(axis=1)
    sub = table[ok]
    cols = obs_cols + model_cols
    centred = sub[cols] - sub.groupby("city")[cols].transform("mean")
    centred["band"] = distance_band(sub["water_distance_m"], bands_m)
    groups = centred.groupby("band", observed=False)
    means, n = groups[cols].mean(), groups.size()
    keep = n > 0
    means, n = means[keep], n[keep]

    series = [(col, f"Observed, {period}", SERIES_COLOURS[2 + i], "-")
              for i, (col, period) in enumerate(zip(obs_cols, periods))]
    series += [("stock_t_air", "Stock UCM T_air", MODEL_COLOURS["stock"], "--"),
               ("water_t_air", "Water-body extension T_air", MODEL_COLOURS["water"], "--")]
    fig, ax = plt.subplots(figsize=(8.5, 4.8))
    _style(ax)
    x = np.arange(len(means))
    for col, label, colour, ls in series:
        ax.plot(x, means[col], ls=ls, lw=2, color=colour, marker="o", ms=8,
                mec="white", mew=1.5, label=label, zorder=3)
    ax.axhline(0, color=TEXT_SECONDARY, lw=0.8)
    ax.set_xticks(x, [f"{band} m\n(n={count})" for band, count in n.items()], fontsize=8)
    ax.set_ylabel("anomaly from city mean (°C)")
    ax.set_xlabel("distance from station to nearest water")
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    ax.set_title(f"Anomaly by distance to water, {len(sub)} stations"
                 f" (each city centred on its own mean){_scenario_note(scenario)}",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_summary(metrics: pd.DataFrame, periods: list[str], path: Path,
                 scenario: str = "") -> None:
    """Pearson r of T_air per city, stock UCM vs extension, one panel per period."""
    sub = metrics[(metrics["stations"] == "all")
                  & metrics["model"].isin(["stock_t_air", "water_t_air"])]
    cities = [c for c in sub["city"].unique() if c != "pooled"] + ["pooled"]
    y = {city: i for i, city in enumerate(reversed(cities))}
    fig, axes = plt.subplots(1, len(periods), figsize=(3.6 * len(periods), 0.35 * len(cities) + 1.6),
                             sharey=True, squeeze=False)
    for ax, period in zip(axes[0], periods):
        _style(ax)
        p = sub[sub["period"] == period].pivot(index="city", columns="model", values="pearson_r")
        for city, row in p.iterrows():
            ax.plot([row.get("stock_t_air"), row.get("water_t_air")], [y[city]] * 2,
                    color=GRID, lw=2, zorder=1)
        for model, key in (("stock_t_air", "stock"), ("water_t_air", "water")):
            if model in p:
                ax.scatter(p[model], [y[c] for c in p.index], s=40, color=MODEL_COLOURS[key],
                           edgecolor="white", linewidth=1, zorder=3,
                           label="stock UCM" if key == "stock" else "water-body extension")
        ax.axvline(0, color=TEXT_SECONDARY, lw=0.8)
        ax.axhline(0.5, color=TEXT_SECONDARY, lw=0.6, ls=":")
        ax.set_xlim(-1, 1)
        ax.set_title(f"period '{period}'", fontsize=10)
        ax.set_xlabel("Pearson r, T_air vs observed anomaly")
    n = sub[sub["model"] == "water_t_air"].groupby("city")["n"].max()
    axes[0, 0].set_yticks(list(y.values()), [f"{c} (n={n.get(c, 0)})" for c in y])
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, fontsize=9, ncol=2,
               loc="upper center", bbox_to_anchor=(0.5, 0.93))
    fig.suptitle(f"Spatial skill of T_air per FAIRUrbTemp city{_scenario_note(scenario)}\n"
                 "(pooled: every city, each centred on its own mean)", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.86))
    fig.savefig(path, dpi=150)
    plt.close(fig)


# ----------------------------------------------------------------------
# Per city
# ----------------------------------------------------------------------
def scenario_periods(config: dict, scenario: str) -> list[str]:
    """The observed periods a scenario is scored against."""
    periods = list(config["validation"]["periods"])
    chosen = config["scenarios"][scenario].get("validation_periods") or periods
    unknown = sorted(set(chosen) - set(periods))
    if unknown:
        raise ValueError(f"Scenario {scenario!r}: validation_periods {unknown} are not in"
                         f" validation.periods {periods}")
    return list(chosen)


def read_observations(config: dict, city: str) -> pd.DataFrame:
    """A city's stations, with their observed anomaly, mean temperature and
    coverage for every period in ``validation.periods``."""
    vcfg = config["validation"]
    city_cfg = config["cities"][city] or {}
    months = city_cfg.get("months", vcfg["months"])
    years = city_cfg.get("years", vcfg.get("years"))
    table = fairurbtemp.read_stations(Path(vcfg["data_folder"]), city)
    LOGGER.info("%s: reading %d stations' hourly temperatures...", city, len(table))
    obs = fairurbtemp.read_hourly_temperatures(table, city_cfg["timezone"], months, years)
    if obs.empty:
        raise ValueError(f"{city}: no observations in months {months}, years {years}")
    table["years_used"] = ",".join(sorted(obs["timestep"].str[:4].unique()))
    for period, hours in vcfg["periods"].items():
        anomalies = station_anomalies(obs, tuple(hours), vcfg["min_coverage"])
        table[f"obs_anomaly_{period}"] = anomalies["anomaly"]
        table[f"obs_mean_{period}"] = anomalies["mean_temp"]
        table[f"obs_coverage_{period}"] = anomalies["coverage"]
    return table.drop(columns="file")


def validate_city(config: dict, city: str, scenarios: list[str],
                  skip_run: bool) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Run (or reuse) a city's model for each scenario and score it.

    Scenarios that fail are logged and skipped.

    Returns:
        tuple: the city's station table and metrics table (every scenario,
        with a ``scenario`` column), and {scenario: error} for the failures.
    """
    observations = read_observations(config, city)
    tables, metrics, failed = [], [], {}
    for scenario in scenarios:
        try:
            table, scenario_metrics = validate_city_scenario(
                config, city, scenario, observations, skip_run)
        except Exception as error:  # keep going with the other scenarios
            LOGGER.exception("%s, %s failed", city, scenario)
            failed[scenario] = repr(error)
            continue
        tables.append(table)
        metrics.append(scenario_metrics)
    if not tables:
        raise RuntimeError(f"{city}: every scenario failed: {failed}")
    return pd.concat(tables), pd.concat(metrics, ignore_index=True), failed


def validate_city_scenario(config: dict, city: str, scenario: str,
                           observations: pd.DataFrame,
                           skip_run: bool) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Run (or reuse) a city's model for one scenario and score it.

    Returns:
        tuple: the station table and metrics table, with a ``scenario`` column.
    """
    vcfg = config["validation"]
    periods = scenario_periods(config, scenario)
    _, workspace = fairurbtemp.city_folders(config, city, scenario)
    out_dir = workspace / "validation"
    out_dir.mkdir(parents=True, exist_ok=True)

    registry = model_registry(config, city, scenario, skip_run)
    table = observations.copy()

    # Model outputs at the stations
    lon, lat = table["longitude"].to_numpy(), table["latitude"].to_numpy()
    radius = float(vcfg.get("sample_radius_m", 0))
    for label, rid in {**MODEL_OUTPUTS, **DIAGNOSTIC_OUTPUTS}.items():
        if rid in registry and Path(registry[rid]).exists():
            # LULC is categorical, so always sampled at the pixel
            table[label] = sample_raster(registry[rid], lon, lat, 0 if rid == "lulc" else radius)
    outside = table[list(MODEL_OUTPUTS)].isna().all(axis=1)
    if outside.any():
        LOGGER.warning("%s, %s: %d stations have no model value (outside the AOI or on"
                       " nodata): %s", city, scenario, outside.sum(),
                       list(table.index[outside])[:10])
    for column in ("lulc", "water_distance_m"):
        if column not in table:
            LOGGER.warning("%s, %s: no '%s' raster in the model outputs", city, scenario, column)
            table[column] = np.nan
    table["lulc_class"] = table["lulc"].map(ESA_CLASSES).fillna("Unknown")
    table.insert(0, "scenario", scenario)
    table.insert(0, "city", city)
    for key, value in city_baseline(config, city, scenario).items():
        table[key] = value
    table.to_csv(out_dir / "station_values.csv")

    # Scores
    rows = []
    title = f"{city}, {scenario} model"
    for period in periods:
        obs_col = f"obs_anomaly_{period}"
        for subset, mask in _subsets(table, vcfg["near_water_m"]).items():
            for label in MODEL_OUTPUTS:
                rows.append({"scenario": scenario, "city": city, "period": period,
                             "stations": subset, "model": label,
                             **score(table.loc[mask, obs_col], table.loc[mask, label])})
        plot_scatter(table, title, period, out_dir / f"scatter_{period}.png")
        if table["water_distance_m"].notna().any():
            plot_residual_vs_water(table, title, period, out_dir / f"residual_vs_water_{period}.png")
    metrics = pd.DataFrame(rows)
    metrics.to_csv(out_dir / "metrics.csv", index=False)
    absolute = absolute_metrics(table, periods, vcfg["near_water_m"])
    absolute.insert(0, "scenario", scenario)
    absolute.to_csv(out_dir / "absolute_metrics.csv", index=False)
    return table, metrics


def _subsets(table: pd.DataFrame, near_water_m: float) -> dict[str, pd.Series]:
    near_water = table["water_distance_m"] <= float(near_water_m)
    return {
        "all": pd.Series(True, index=table.index),
        f"within_{near_water_m}m_of_water": near_water,
        f"beyond_{near_water_m}m_of_water": ~near_water,
    }


def centre_by_city(table: pd.DataFrame, period: str) -> pd.DataFrame:
    """Centre each city's observed and modelled anomalies on the city's mean.

    Only stations with an observation and every model output are kept, so
    each model is centred over the same stations.
    """
    obs_col = f"obs_anomaly_{period}"
    ok = table[obs_col].notna() & table[list(MODEL_OUTPUTS)].notna().all(axis=1)
    sub = table[ok]
    cols = [obs_col, *MODEL_OUTPUTS]
    centred = sub[cols] - sub.groupby("city")[cols].transform("mean")
    return centred.join(sub[["city", "lulc_class", "water_distance_m"]])


# ----------------------------------------------------------------------
# Statistics
# ----------------------------------------------------------------------
def _pearson_rows(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Pearson r along the last axis."""
    a = a - a.mean(axis=-1, keepdims=True)
    b = b - b.mean(axis=-1, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        return (a * b).sum(axis=-1) / np.sqrt((a * a).sum(axis=-1) * (b * b).sum(axis=-1))


def bootstrap_delta_r(observed, stock, water, n_samples: int, seed: int) -> dict:
    """Change in Pearson r from the stock UCM to the extension, with a 95% CI.

    Stations are resampled with replacement and both models are scored on
    the same resample, so the interval is of the paired difference.
    Resamples where either r is undefined (a constant resample) are dropped.

    Args:
        observed, stock, water: the observed and modelled anomalies at the
            same stations. Stations missing any of the three are dropped.
        n_samples (int): the number of bootstrap resamples.
        seed (int): the random seed.

    Returns:
        dict: n, stock_r, water_r, delta_r, ci_low, ci_high, p_bootstrap
        (two-sided: twice the share of resamples on the far side of zero)
        and significant (the interval excludes zero). Only n if there are
        fewer than ``MIN_BOOTSTRAP_STATIONS`` stations.
    """
    x = np.column_stack([observed, stock, water]).astype(float)
    x = x[~np.isnan(x).any(axis=1)]
    n = len(x)
    if n < MIN_BOOTSTRAP_STATIONS or np.ptp(x[:, 1]) == 0 or np.ptp(x[:, 2]) == 0:
        return {"n": n}
    stock_r = float(_pearson_rows(x[:, 1], x[:, 0]))
    water_r = float(_pearson_rows(x[:, 2], x[:, 0]))
    rng = np.random.default_rng(seed)
    deltas = []
    # In chunks, to bound memory for the pooled stations
    for start in range(0, n_samples, 500):
        resample = x[rng.integers(0, n, size=(min(500, n_samples - start), n))]
        deltas.append(_pearson_rows(resample[..., 2], resample[..., 0])
                      - _pearson_rows(resample[..., 1], resample[..., 0]))
    deltas = np.concatenate(deltas)
    deltas = deltas[np.isfinite(deltas)]
    ci_low, ci_high = np.percentile(deltas, [2.5, 97.5])
    p = min(1.0, 2 * min(np.mean(deltas <= 0), np.mean(deltas >= 0)))
    return {
        "n": n,
        "stock_r": stock_r,
        "water_r": water_r,
        "delta_r": water_r - stock_r,
        "ci_low": float(ci_low),
        "ci_high": float(ci_high),
        "p_bootstrap": float(p),
        "significant": bool(ci_low > 0 or ci_high < 0),
    }


def compare_models(table: pd.DataFrame, periods: list[str], near_water_m: float,
                   n_samples: int = 4000, seed: int = 42) -> pd.DataFrame:
    """Bootstrap the change in r for each city, the pooled stations, period,
    station subset and model pair in ``MODEL_PAIRS``.

    Each comparison starts from the same seed, so its result does not depend
    on which other cities are run.
    """
    rows = []
    for period in periods:
        centred = centre_by_city(table, period)
        obs_col = f"obs_anomaly_{period}"
        groups = [*centred.groupby("city"), ("pooled", centred)]
        for city, group in groups:
            for subset, mask in _subsets(group, near_water_m).items():
                sub = group[mask]
                for pair, (stock, water) in MODEL_PAIRS.items():
                    rows.append({
                        "city": city, "period": period, "stations": subset, "model": pair,
                        **bootstrap_delta_r(sub[obs_col], sub[stock], sub[water],
                                            n_samples, seed),
                    })
    return pd.DataFrame(rows)


def distance_band(distance_m: pd.Series, bands_m: list[float]) -> pd.Series:
    """Label each distance to water with its band, e.g. '0–50' or '>1000'.

    Missing distances (beyond the model's distance cut-off) go in the last band.
    """
    edges = [0, *bands_m]
    labels = [f"{a:g}–{b:g}" for a, b in zip(edges[:-1], edges[1:])] + [f">{edges[-1]:g}"]
    return pd.cut(distance_m.fillna(np.inf), [-np.inf, *bands_m, np.inf], labels=labels)


def anomaly_by_water_distance(table: pd.DataFrame, periods: list[str],
                              bands_m: list[float]) -> pd.DataFrame:
    """Mean observed and modelled anomaly per band of distance to water.

    Each city is centred on its own mean (see ``centre_by_city``). The
    observed anomaly's standard error is also given.
    """
    rows = []
    for period in periods:
        centred = centre_by_city(table, period)
        obs_col = f"obs_anomaly_{period}"
        groups = centred.groupby(distance_band(centred["water_distance_m"], bands_m),
                                 observed=False)
        means = groups[[obs_col, *MODEL_OUTPUTS]].mean().rename(columns={obs_col: "observed"})
        means.insert(0, "observed_se", groups[obs_col].sem())
        means.insert(0, "n", groups.size())
        means.insert(0, "period", period)
        rows.append(means.rename_axis("water_distance_band_m").reset_index())
    columns = ["period", "water_distance_band_m", "n", "observed", "observed_se", *MODEL_OUTPUTS]
    return pd.concat(rows)[columns]


# ----------------------------------------------------------------------
# Actual temperatures
# ----------------------------------------------------------------------
def city_baseline(config: dict, city: str, scenario: str) -> dict:
    """The t_ref and uhi_max a city's scenario was run with.

    From the run's ``run_args.yml``, with the median of the temperature
    raster in the AOI (``t_ref_median``) for comparison: in hilly AOIs the
    minimum is set by cold uplands, far below the city's own temperature.
    NaN if they cannot be read.
    """
    baseline = {"t_ref": np.nan, "t_ref_median": np.nan, "uhi_max": np.nan}
    try:
        args = fairurbtemp.read_run_args(config, city, scenario)
        baseline["t_ref"] = float(args["t_ref"])
        baseline["uhi_max"] = float(args["uhi_max"])
        baseline["t_ref_median"] = fairurbtemp.raster_statistic(
            args["temperature_raster_path"], "median")
    except Exception as error:  # the comparison still runs without them
        LOGGER.warning("%s, %s: could not read t_ref and uhi_max (%r)", city, scenario, error)
    return baseline


def score_absolute(observed: pd.Series, modelled: pd.Series) -> dict:
    """Score modelled against observed temperatures, without removing a mean.

    ``rmse_c**2 = bias_c**2 + centred_rmse_c**2``: the centred RMSE is the
    error left once the bias is removed.
    """
    ok = observed.notna() & modelled.notna()
    obs, mod = observed[ok].to_numpy(float), modelled[ok].to_numpy(float)
    n = len(obs)
    if n == 0:
        return {"n": 0}
    error = mod - obs
    row = {
        "n": n,
        "observed_mean_c": float(obs.mean()),
        "modelled_mean_c": float(mod.mean()),
        "bias_c": float(error.mean()),
        "mae_c": float(np.abs(error).mean()),
        "rmse_c": float(np.sqrt(np.mean(error**2))),
        "centred_rmse_c": float(error.std(ddof=0)),
    }
    if n >= 3 and np.ptp(mod) > 0 and np.ptp(obs) > 0:
        row["pearson_r"] = float(scipy.stats.pearsonr(mod, obs)[0])
        row["slope"] = float(np.polyfit(mod, obs, 1)[0])
    return row


def absolute_metrics(table: pd.DataFrame, periods: list[str], near_water_m: float,
                     pooled: bool = False) -> pd.DataFrame:
    """Score each model output's T_air against the observed mean temperature.

    Per city and station subset; with ``pooled``, also every station
    together (``city='pooled'``) and the city means (``stations='city_means'``,
    one point per city).
    """
    rows = []
    for period in periods:
        obs_col = f"obs_mean_{period}"
        groups = list(table.groupby("city"))
        if pooled:
            groups.append(("pooled", table))
        for city, group in groups:
            for subset, mask in _subsets(group, near_water_m).items():
                for label in MODEL_OUTPUTS:
                    rows.append({"city": city, "period": period, "stations": subset,
                                 "model": label,
                                 **score_absolute(group.loc[mask, obs_col],
                                                  group.loc[mask, label])})
        if pooled:
            for label in MODEL_OUTPUTS:
                ok = table[obs_col].notna() & table[label].notna()
                means = table[ok].groupby("city")[[obs_col, label]].mean()
                rows.append({"city": "pooled", "period": period, "stations": "city_means",
                             "model": label, **score_absolute(means[obs_col], means[label])})
    out = pd.DataFrame(rows)
    columns = [c for c in ("t_ref", "t_ref_median", "uhi_max") if c in table]
    baseline = table.groupby("city")[columns].first() if columns else None
    if baseline is not None:
        out = out.join(baseline, on="city")
    return out


def plot_absolute(table: pd.DataFrame, periods: list[str], path: Path,
                  scenario: str = "") -> None:
    """Modelled T_air against observed mean temperature, per period.

    Faint dots are stations (extension's T_air); the large dots are city
    means for the stock UCM and the extension, with the city named.
    """
    fig, axes = plt.subplots(1, len(periods), figsize=(4.8 * len(periods), 5.6), squeeze=False)
    for ax, period in zip(axes[0], periods):
        _style(ax)
        obs_col = f"obs_mean_{period}"
        ok = table[obs_col].notna() & table[["stock_t_air", "water_t_air"]].notna().all(axis=1)
        sub = table[ok]
        ax.scatter(sub[obs_col], sub["water_t_air"], s=6, color=GRID, zorder=1,
                   label="stations (extension)")
        means = sub.groupby("city")[[obs_col, "stock_t_air", "water_t_air"]].mean()
        for model, key, name in (("stock_t_air", "stock", "stock UCM, city mean"),
                                 ("water_t_air", "water", "water-body extension, city mean")):
            ax.scatter(means[obs_col], means[model], s=40, color=MODEL_COLOURS[key],
                       edgecolor="white", linewidth=1, zorder=3, label=name)
        for city, row in means.iterrows():
            ax.annotate(city, (row[obs_col], row["water_t_air"]), xytext=(4, -3),
                        textcoords="offset points", fontsize=7, color=TEXT_SECONDARY)
        values = np.concatenate([sub[obs_col], sub["stock_t_air"], sub["water_t_air"]])
        lo, hi = np.nanmin(values) - 0.5, np.nanmax(values) + 0.5
        ax.plot([lo, hi], [lo, hi], color=TEXT_SECONDARY, lw=0.8, ls="--", label="1:1")
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_xlabel(f"observed mean temperature, '{period}' (°C)")
        ax.set_ylabel("modelled T_air (°C)")
        bias = (means["water_t_air"] - means[obs_col]).mean()
        ax.set_title(f"period '{period}': mean city bias {bias:+.1f} °C", fontsize=10)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, fontsize=9, ncol=4,
               loc="upper center", bbox_to_anchor=(0.5, 0.94))
    fig.suptitle("Modelled vs observed actual temperatures, FAIRUrbTemp cities"
                 f"{_scenario_note(scenario)}", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.88))
    fig.savefig(path, dpi=150)
    plt.close(fig)


# ----------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------
def summarise_scenario(table: pd.DataFrame, city_metrics: pd.DataFrame, scenario: str,
                       periods: list[str], vcfg: dict,
                       out_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Pooled scores, the stock vs extension comparison and the actual
    temperatures for one scenario, over every city.

    Returns:
        tuple: the metrics (every city and pooled), bootstrap and
        actual-temperature tables, each with a ``scenario`` column.
    """
    out_dir.mkdir(parents=True, exist_ok=True)

    # Pooled scores, each city centred on its own mean
    pooled_rows, class_rows = [], []
    for period in periods:
        centred = centre_by_city(table, period)
        obs_col = f"obs_anomaly_{period}"
        for subset, mask in _subsets(centred, vcfg["near_water_m"]).items():
            for label in MODEL_OUTPUTS:
                pooled_rows.append({"scenario": scenario, "city": "pooled", "period": period,
                                    "stations": subset, "model": label,
                                    **score(centred.loc[mask, obs_col], centred.loc[mask, label])})
        means = centred.groupby("lulc_class")[[obs_col, *MODEL_OUTPUTS]].mean()
        means = means.rename(columns={obs_col: "observed"})
        means.insert(0, "n", centred.groupby("lulc_class").size())
        means.insert(0, "period", period)
        class_rows.append(means.reset_index())
    metrics = pd.concat([city_metrics, pd.DataFrame(pooled_rows)], ignore_index=True)
    metrics.to_csv(out_dir / "metrics.csv", index=False)
    pd.concat(class_rows).to_csv(out_dir / "lulc_class_means.csv", index=False)
    plot_summary(metrics, periods, out_dir / "summary_pearson_r.png", scenario)

    # Stock UCM vs extension: bootstrap change in r, and anomaly by distance to water
    LOGGER.info("%s: bootstrapping the change in r...", scenario)
    deltas = compare_models(table, periods, vcfg["near_water_m"],
                            int(vcfg.get("bootstrap_samples", 4000)),
                            int(vcfg.get("bootstrap_seed", 42)))
    deltas.insert(0, "scenario", scenario)
    deltas.to_csv(out_dir / "delta_r_bootstrap.csv", index=False)
    bands_m = vcfg.get("distance_bands_m", [50, 150, 300, 500, 1000])
    anomaly_by_water_distance(table, periods, bands_m).to_csv(
        out_dir / "anomaly_by_water_distance.csv", index=False)
    plot_water_distance(table, periods, bands_m, out_dir / "anomaly_by_water_distance.png",
                        scenario)

    # Actual temperatures, no mean removed
    absolute = absolute_metrics(table, periods, vcfg["near_water_m"], pooled=True)
    absolute.insert(0, "scenario", scenario)
    absolute.to_csv(out_dir / "absolute_metrics.csv", index=False)
    plot_absolute(table, periods, out_dir / "absolute_city_means.png", scenario)
    return metrics, deltas, absolute


def main(config_path: str | Path = fairurbtemp.DEFAULT_CONFIG,
         cities: list[str] | None = None, scenarios: list[str] | None = None,
         skip_run: bool = False) -> pd.DataFrame:
    """Run (or reuse) each city's models, then score them against FAIRUrbTemp.

    Cities and scenarios that fail are logged and skipped.

    Returns:
        pandas.DataFrame: the metrics table for every scenario, city and the
        pooled scores.
    """
    config = fairurbtemp.load_config(config_path)
    vcfg = config["validation"]
    scenarios = fairurbtemp.scenario_names(config, scenarios)
    for scenario in scenarios:
        scenario_periods(config, scenario)  # fail early on a bad config
    out_dir = Path(config["target_folder"]) / "validation"
    out_dir.mkdir(parents=True, exist_ok=True)

    tables, metrics, failed = [], [], {}
    for city in cities or list(config["cities"]):
        try:
            table, city_metrics, city_failed = validate_city(config, city, scenarios, skip_run)
        except Exception as error:  # keep going with the other cities
            LOGGER.exception("%s failed", city)
            failed[city] = repr(error)
            continue
        failed.update({f"{city}, {s}": e for s, e in city_failed.items()})
        tables.append(table)
        metrics.append(city_metrics)
    if not tables:
        raise RuntimeError(f"Every city failed: {failed}")
    table = pd.concat(tables)
    metrics = pd.concat(metrics, ignore_index=True)
    table.to_csv(out_dir / "station_values.csv")

    all_metrics, all_deltas, all_absolute = [], [], []
    for scenario in scenarios:
        mask = table["scenario"] == scenario
        if not mask.any():
            continue
        results = summarise_scenario(
            table[mask], metrics[metrics["scenario"] == scenario], scenario,
            scenario_periods(config, scenario), vcfg, out_dir / scenario)
        all_metrics.append(results[0])
        all_deltas.append(results[1])
        all_absolute.append(results[2])
    metrics = pd.concat(all_metrics, ignore_index=True)
    deltas = pd.concat(all_deltas, ignore_index=True)
    absolute = pd.concat(all_absolute, ignore_index=True)
    metrics.to_csv(out_dir / "metrics.csv", index=False)
    deltas.to_csv(out_dir / "delta_r_bootstrap.csv", index=False)
    absolute.to_csv(out_dir / "absolute_metrics.csv", index=False)

    with pd.option_context("display.width", 220, "display.max_columns", 20,
                           "display.float_format", "{:.3f}".format):
        pooled = (metrics["city"] == "pooled") & (metrics["stations"] == "all")
        cols = ["scenario", "period", "model", "n", "pearson_r", "spearman_rho",
                "rmse_c", "slope", "fit_rmse_c"]
        print("Pooled spatial scores:")
        print(metrics.loc[pooled, cols].to_string(index=False))
        print("\nChange in r of T_air, extension minus stock UCM (95% bootstrap CI):")
        cols = ["scenario", "city", "period", "n", "stock_r", "water_r", "delta_r",
                "ci_low", "ci_high", "significant"]
        mask = (deltas["stations"] == "all") & (deltas["model"] == "t_air")
        print(deltas.loc[mask, cols].to_string(index=False))
        print("\nActual temperatures, pooled, T_air vs observed mean (°C):")
        cols = ["scenario", "period", "stations", "model", "n", "observed_mean_c",
                "modelled_mean_c", "bias_c", "rmse_c", "centred_rmse_c", "pearson_r"]
        mask = ((absolute["city"] == "pooled")
                & absolute["stations"].isin(["all", "city_means"])
                & absolute["model"].isin(["stock_t_air", "water_t_air"]))
        print(absolute.loc[mask, cols].to_string(index=False))
    if failed:
        LOGGER.warning("Cities or scenarios that failed: %s", failed)
    LOGGER.info("Validation outputs in %s", out_dir)
    return metrics


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("config", nargs="?", default=fairurbtemp.DEFAULT_CONFIG)
    parser.add_argument("--cities", nargs="+", help="cities to validate (default: all in the config)")
    parser.add_argument("--scenarios", nargs="+",
                        help="scenarios to run and validate (default: all in the config)")
    parser.add_argument("--skip-run", action="store_true",
                        help="reuse the model outputs already in each city's scenario workspaces")
    args = parser.parse_args()
    main(args.config, args.cities, args.scenarios, skip_run=args.skip_run)
