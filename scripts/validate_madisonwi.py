"""Validate the UCM water-body extension against Madison, WI air temperatures.

Compares the stock UCM and the water-body extension (post-processed) air
temperatures with the Water Sustainability and Climate (WSC) network: about
150 HOBO sensors on poles 3.5 m above ground in and around Madison, logging
every 15 minutes since 2012 (Schatz, Ziter, Kucharik & Berg; EDI
knb-lter-ntl.324, doi:10.6073/pasta/c081cf30530984ef2a96c3202655ab9f).

The UCM gives one temperature map, not a time series, and its absolute level
is set by ``t_ref`` and ``uhi_max``. The comparison is therefore spatial:

1. **Observed anomaly.** For each time step in the chosen months and hours,
   each station's temperature minus the median of all stations reporting at
   that time step. Averaged over time steps, this gives each station's
   typical difference from the network, robust to gaps in the record.
   Stations with less than ``min_coverage`` of the time steps are dropped.
2. **Modelled anomaly.** The model raster at each station (the station's
   pixel, or the mean within ``sample_radius_m``), minus the mean over the
   stations being scored.
3. **Scores.** Pearson r and Spearman rho, RMSE and MAE of the anomalies,
   the slope of observed on modelled anomaly (1 means the model's spatial
   range is right), and the RMSE left after a linear fit (the best RMSE any
   ``t_ref``/``uhi_max`` could give). Stations within ``near_water_m`` of
   water are also scored on their own.

The scores are calculated for the stock UCM and the extension, with (T_air)
and without (T_air_nomix) air mixing, for each time-of-day period.

Station ID suffixes are kept as a ``station_type`` column. The dataset does
not define them; from their locations they appear to be R rural, U urban,
P park, W wetland, and L/LU/LR lakeshore.

Outputs (in ``<target_folder>/validation``):

* ``station_values.csv``: one row per station, with observed anomalies per
  period and the sampled model rasters.
* ``metrics.csv``: scores per period, model output and station subset.
* ``station_type_means.csv``: mean observed and modelled anomaly per
  station type.
* ``scatter_<period>.png`` and ``residual_vs_water_<period>.png``.

Usage::

    python scripts/validate_madisonwi.py [configs/madisonwi.yml] [--skip-run]

``--skip-run`` reuses the model outputs already in the workspace.
"""

import argparse
import logging
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.stats  # noqa: E402
from osgeo import gdal, osr  # noqa: E402

REPO_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_DIR / "src"))
sys.path.insert(0, str(REPO_DIR / "scripts"))
from natcap.invest.file_registry import FileRegistry  # noqa: E402

import madisonwi  # noqa: E402
from model_spec import MODEL_SPEC  # noqa: E402

gdal.UseExceptions()
LOGGER = logging.getLogger(__name__)

# Model outputs compared with the observations: label -> registry id
MODEL_OUTPUTS = {
    "stock_t_air": "t_air",
    "water_t_air": "postprocessed_t_air",
    "stock_t_air_nomix": "t_air_nomix",
    "water_t_air_nomix": "postprocessed_t_air_nomix",
}
# Other rasters sampled at the stations, for diagnosis
DIAGNOSTIC_OUTPUTS = {
    "stock_hm": "hm",
    "water_hm": "postprocessed_hm",
    "cc": "cc",
    "cc_water_park": "cc_water_park",
    "water_distance_m": "water_distance",
    "water_body_area_ha": "water_body_area",
    "lulc": "lulc",
}
# Rows in the 2024 and 2025 files: the Excel sheet limit, so truncated
_EXCEL_ROW_LIMIT = 1_048_576
_PLAUSIBLE_RANGE_C = (-50.0, 60.0)


# ----------------------------------------------------------------------
# Observations
# ----------------------------------------------------------------------
def temperature_files(data_folder: Path, years: list[int]) -> dict[int, Path]:
    """Find the WSC temperature CSV for each year.

    File names vary (``WSC_TempC2012.csv``, ``WSC_Temp2024_v2.csv``,
    ``WSC_Temp_2025.csv``), so the year is read from the name.
    """
    files = {}
    for path in sorted(data_folder.glob("WSC_Temp*.csv")):
        match = re.search(r"(20\d\d)", path.name)
        if match and int(match.group(1)) in years:
            files[int(match.group(1))] = path
    missing = sorted(set(years) - set(files))
    if missing:
        raise FileNotFoundError(f"No WSC temperature file for years {missing}")
    return files


def read_temperatures(path: Path, months: list[int]) -> pd.DataFrame:
    """Read one year of WSC temperatures, keeping the chosen months.

    Returns:
        pandas.DataFrame: columns ``timestep`` (str), ``hour`` (int),
        ``SID`` (str) and ``VALUE`` (float, degC).
    """
    df = pd.read_csv(
        path,
        dtype={"sample_date": str, "sample_time": "Int64", "SID": str},
        na_values=["NA", ""],
    )
    if len(df) + 1 == _EXCEL_ROW_LIMIT:  # +1 for the header row
        LOGGER.warning(
            "%s has %d rows, the Excel row limit; it is probably truncated",
            path.name,
            len(df) + 1,
        )
    df = df.dropna(subset=["sample_date", "sample_time", "VALUE"])
    low, high = _PLAUSIBLE_RANGE_C
    df = df[(df["VALUE"] > low) & (df["VALUE"] < high)]
    month = df["sample_date"].str.slice(5, 7).astype(int)
    df = df[month.isin(months)]
    hhmm = df["sample_time"].astype(int)
    return pd.DataFrame(
        {
            "timestep": df["sample_date"] + "T" + hhmm.map("{:04d}".format),
            "hour": (hhmm // 100).to_numpy(),
            "SID": df["SID"].str.strip(),
            "VALUE": df["VALUE"].astype(float),
        }
    )


def station_anomalies(
    obs: pd.DataFrame, hours: tuple[int, int], min_coverage: float
) -> pd.DataFrame:
    """Calculate each station's mean difference from the network median.

    Args:
        obs (pandas.DataFrame): output of ``read_temperatures``.
        hours (tuple): ``[start, end)`` hours (CST) to keep.
        min_coverage (float): fraction of the period's time steps a station
            must report in to be kept.

    Returns:
        pandas.DataFrame: indexed by SID, with ``anomaly`` (degC),
        ``mean_temp`` (degC) and ``coverage`` (0-1).
    """
    sub = obs[(obs["hour"] >= hours[0]) & (obs["hour"] < hours[1])]
    sub = sub.drop_duplicates(["timestep", "SID"])
    median = sub.groupby("timestep")["VALUE"].transform("median")
    sub = sub.assign(anomaly=sub["VALUE"] - median)
    n_timesteps = sub["timestep"].nunique()
    stats = sub.groupby("SID").agg(
        anomaly=("anomaly", "mean"),
        mean_temp=("VALUE", "mean"),
        n=("VALUE", "size"),
    )
    stats["coverage"] = stats["n"] / max(n_timesteps, 1)
    return stats[stats["coverage"] >= min_coverage].drop(columns="n")


# ----------------------------------------------------------------------
# Model outputs
# ----------------------------------------------------------------------
def sample_raster(
    raster_path: str, lon: np.ndarray, lat: np.ndarray, radius_m: float
) -> np.ndarray:
    """Sample a raster at lon/lat points.

    Args:
        raster_path (str): single-band raster in a projected CRS (metres).
        lon, lat (numpy.ndarray): point coordinates (WGS 84).
        radius_m (float): 0 samples the pixel each point falls in; otherwise
            the mean of the valid pixels whose centres are within this
            distance.

    Returns:
        numpy.ndarray: sampled values; NaN outside the raster or on nodata.
    """
    ds = gdal.OpenEx(raster_path, gdal.OF_RASTER)
    band = ds.GetRasterBand(1)
    nodata = band.GetNoDataValue()
    x0, dx, _, y0, _, dy = ds.GetGeoTransform()
    wgs84 = osr.SpatialReference()
    wgs84.ImportFromEPSG(4326)
    wgs84.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    target = osr.SpatialReference(wkt=ds.GetProjection())
    target.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    transform = osr.CoordinateTransformation(wgs84, target)
    xy = np.array(transform.TransformPoints(np.column_stack([lon, lat])))[:, :2]

    r_px = int(np.ceil(radius_m / abs(dx))) if radius_m > 0 else 0
    values = np.full(len(xy), np.nan)
    for i, (x, y) in enumerate(xy):
        col, row = int(np.floor((x - x0) / dx)), int(np.floor((y - y0) / dy))
        c0, r0 = max(col - r_px, 0), max(row - r_px, 0)
        c1 = min(col + r_px + 1, ds.RasterXSize)
        r1 = min(row + r_px + 1, ds.RasterYSize)
        if c0 >= c1 or r0 >= r1 or not (0 <= col < ds.RasterXSize) or not (
            0 <= row < ds.RasterYSize
        ):
            continue
        window = band.ReadAsArray(c0, r0, c1 - c0, r1 - r0).astype(float)
        valid = np.isfinite(window)
        if nodata is not None:
            valid &= ~np.isclose(window, nodata)
        if r_px:
            rr, cc = np.mgrid[r0:r1, c0:c1]
            valid &= np.hypot((rr - row) * dy, (cc - col) * dx) <= radius_m
        if valid.any():
            values[i] = window[valid].mean()
    return values


def model_registry(config: dict, skip_run: bool) -> dict:
    """Run the model, or find the outputs of an earlier run."""
    if not skip_run:
        return madisonwi.main(config["_config_path"])
    workspace = config["target_folder"]
    registry = FileRegistry(MODEL_SPEC.outputs, workspace, config.get("results_suffix") or "")
    missing = [
        rid for rid in MODEL_OUTPUTS.values() if not Path(registry[rid]).exists()
    ]
    if missing:
        raise FileNotFoundError(
            f"--skip-run, but {missing} are missing from {workspace}; run without"
            " --skip-run first"
        )
    return {rid: registry[rid] for rid in [*MODEL_OUTPUTS.values(), *DIAGNOSTIC_OUTPUTS.values()]}


# ----------------------------------------------------------------------
# Scores
# ----------------------------------------------------------------------
def score(observed: pd.Series, modelled: pd.Series) -> dict:
    """Score modelled against observed anomalies over the same stations."""
    ok = observed.notna() & modelled.notna()
    obs = observed[ok] - observed[ok].mean()
    mod = modelled[ok] - modelled[ok].mean()
    n = int(ok.sum())
    if n < 3 or mod.std() == 0:
        return {"n": n}
    slope, intercept = np.polyfit(mod, obs, 1)
    fit_residual = obs - (slope * mod + intercept)
    return {
        "n": n,
        "pearson_r": scipy.stats.pearsonr(mod, obs)[0],
        "spearman_rho": scipy.stats.spearmanr(mod, obs)[0],
        "rmse_c": float(np.sqrt(np.mean((mod - obs) ** 2))),
        "mae_c": float(np.mean(np.abs(mod - obs))),
        "slope": slope,
        "fit_rmse_c": float(np.sqrt(np.mean(fit_residual**2))),
        "observed_sd_c": float(obs.std(ddof=0)),
        "modelled_sd_c": float(mod.std(ddof=0)),
    }


def plot_scatter(table: pd.DataFrame, period: str, path: Path) -> None:
    """Observed vs modelled anomaly, stock UCM and extension side by side."""
    labels = list(MODEL_OUTPUTS)
    fig, axes = plt.subplots(2, 2, figsize=(10, 9), sharey=True)
    obs_col = f"obs_anomaly_{period}"
    types = sorted(table["station_type"].unique())
    colours = dict(zip(types, plt.cm.tab10(np.arange(len(types)))))
    for ax, label in zip(axes.ravel(), labels):
        ok = table[obs_col].notna() & table[label].notna()
        sub = table[ok]
        mod = sub[label] - sub[label].mean()
        obs = sub[obs_col] - sub[obs_col].mean()
        for station_type in types:
            m = sub["station_type"] == station_type
            ax.scatter(mod[m], obs[m], s=18, color=colours[station_type], label=station_type)
        lim = np.nanmax(np.abs(np.concatenate([mod, obs]))) * 1.05
        ax.plot([-lim, lim], [-lim, lim], color="grey", lw=0.8, ls="--", label="1:1")
        if len(sub) >= 3:
            slope, intercept = np.polyfit(mod, obs, 1)
            ax.plot([-lim, lim], [slope * -lim + intercept, slope * lim + intercept],
                    color="black", lw=1, label="fit")
            r = scipy.stats.pearsonr(mod, obs)[0]
            ax.set_title(f"{label}: r = {r:.2f}, slope = {slope:.2f}, n = {len(sub)}")
        ax.set_xlabel("modelled anomaly (°C)")
        ax.set_ylabel("observed anomaly (°C)")
        ax.set_xlim(-lim, lim)
    axes[0, 0].legend(fontsize=7, ncol=2)
    fig.suptitle(f"Madison WSC stations, period '{period}'")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_residual_vs_water(table: pd.DataFrame, period: str, path: Path) -> None:
    """Residual (observed - fitted) against distance to water."""
    obs_col = f"obs_anomaly_{period}"
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for label, colour in (("stock_t_air", "tab:grey"), ("water_t_air", "tab:blue")):
        ok = table[obs_col].notna() & table[label].notna()
        sub = table[ok]
        mod = sub[label] - sub[label].mean()
        obs = sub[obs_col] - sub[obs_col].mean()
        if len(sub) < 3:
            continue
        slope, intercept = np.polyfit(mod, obs, 1)
        residual = obs - (slope * mod + intercept)
        distance = sub["water_distance_m"].fillna(sub["water_distance_m"].max())
        ax.scatter(distance, residual, s=14, color=colour, alpha=0.7, label=label)
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xlabel("distance to water (m; beyond the cut-off shown at the max)")
    ax.set_ylabel("observed - fitted anomaly (°C)")
    ax.set_title(f"Residuals after a linear fit, period '{period}'")
    ax.legend()
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


# ----------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------
def main(config_path: str | Path, skip_run: bool = False) -> pd.DataFrame:
    """Run (or reuse) the model, then score it against the WSC network.

    Returns:
        pandas.DataFrame: the metrics table.
    """
    config = madisonwi.load_config(config_path)
    config["_config_path"] = str(config_path)
    vcfg = config["validation"]
    data_folder = Path(vcfg["data_folder"])
    out_dir = Path(config["target_folder"]) / "validation"
    out_dir.mkdir(parents=True, exist_ok=True)

    registry = model_registry(config, skip_run)

    # Observations
    stations = pd.read_csv(data_folder / madisonwi.STATIONS_FILENAME)
    stations["SID"] = stations["SID"].str.strip()
    stations["station_type"] = stations["SID"].str.extract(r"\.([A-Z]+)$")[0]
    files = temperature_files(data_folder, vcfg["years"])
    LOGGER.info("Reading %d years of observations...", len(files))
    obs = pd.concat(
        [read_temperatures(path, vcfg["months"]) for path in files.values()],
        ignore_index=True,
    )
    table = stations.set_index("SID")
    for period, hours in vcfg["periods"].items():
        anomalies = station_anomalies(obs, tuple(hours), vcfg["min_coverage"])
        table[f"obs_anomaly_{period}"] = anomalies["anomaly"]
        table[f"obs_mean_{period}"] = anomalies["mean_temp"]
        table[f"obs_coverage_{period}"] = anomalies["coverage"]
    del obs

    # Model outputs at the stations
    lon, lat = table["LONGITUDE"].to_numpy(), table["LATITUDE"].to_numpy()
    radius = float(vcfg.get("sample_radius_m", 0))
    for label, rid in {**MODEL_OUTPUTS, **DIAGNOSTIC_OUTPUTS}.items():
        if Path(registry[rid]).exists():
            # LULC is categorical, so always sampled at the pixel
            r = 0 if rid == "lulc" else radius
            table[label] = sample_raster(registry[rid], lon, lat, r)
    table.to_csv(out_dir / "station_values.csv")

    # Scores
    near_water = table["water_distance_m"] <= float(vcfg["near_water_m"])
    subsets = {
        "all": pd.Series(True, index=table.index),
        f"within_{vcfg['near_water_m']}m_of_water": near_water,
        f"beyond_{vcfg['near_water_m']}m_of_water": ~near_water,
    }
    rows = []
    for period in vcfg["periods"]:
        obs_col = f"obs_anomaly_{period}"
        for subset, mask in subsets.items():
            for label in MODEL_OUTPUTS:
                rows.append(
                    {
                        "period": period,
                        "stations": subset,
                        "model": label,
                        **score(table.loc[mask, obs_col], table.loc[mask, label]),
                    }
                )
        plot_scatter(table, period, out_dir / f"scatter_{period}.png")
        plot_residual_vs_water(table, period, out_dir / f"residual_vs_water_{period}.png")
    metrics = pd.DataFrame(rows)
    metrics.to_csv(out_dir / "metrics.csv", index=False)

    # Mean anomaly per station type (each centred over the scored stations)
    type_rows = []
    for period in vcfg["periods"]:
        obs_col = f"obs_anomaly_{period}"
        ok = table[obs_col].notna() & table[list(MODEL_OUTPUTS)].notna().all(axis=1)
        sub = table[ok]
        centred = pd.DataFrame(
            {
                "observed": sub[obs_col] - sub[obs_col].mean(),
                **{m: sub[m] - sub[m].mean() for m in MODEL_OUTPUTS},
                "station_type": sub["station_type"],
            }
        )
        means = centred.groupby("station_type").mean()
        means.insert(0, "n", centred.groupby("station_type").size())
        means.insert(0, "period", period)
        type_rows.append(means.reset_index())
    pd.concat(type_rows).to_csv(out_dir / "station_type_means.csv", index=False)

    with pd.option_context("display.width", 200, "display.max_columns", 20,
                           "display.float_format", "{:.3f}".format):
        print(metrics[metrics["stations"] == "all"].to_string(index=False))
        print()
        print(metrics[metrics["stations"] != "all"].to_string(index=False))
    LOGGER.info("Validation outputs in %s", out_dir)
    return metrics


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("config", nargs="?", default=madisonwi.DEFAULT_CONFIG)
    parser.add_argument(
        "--skip-run",
        action="store_true",
        help="reuse the model outputs already in the workspace",
    )
    args = parser.parse_args()
    main(args.config, skip_run=args.skip_run)
