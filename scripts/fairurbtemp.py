"""Run the InVEST Urban Cooling Model and water-body post-processing for the FAIRUrbTemp cities.

FAIRUrbTemp (Amini et al. 2025) holds street-level (2-4 m) air temperatures
from 12 European urban networks, in the Station Exchange Format (SEF). Each
city gets its own model run, over an AOI that covers its stations (the
station extent, buffered, in the city's UTM zone). The comparison with the
observations is in ``scripts/validate_fairurbtemp.py``.

Each city is run once per scenario in the config's ``scenarios`` block
(``day`` and ``night`` by default), into ``<target_folder>/<city>/<scenario>``.
A scenario sets its own UCM args (e.g. ``cc_method``: ``factors`` by day,
``intensity`` at night), its datasets (e.g. the daytime or night-time UHI
magnitude), how ``t_ref`` and ``uhi_max`` are taken from them, and its
water-body post-processing args (e.g. a negative ``water_cooling_capacity``
for water that warms at night). Downloads are shared by the scenarios.

This module also reads the FAIRUrbTemp station locations and SEF files, for
the validation script.

Usage::

    python scripts/fairurbtemp.py [configs/fairurbtemp.yml] [--cities Bern Zurich] [--scenarios night]
"""

import argparse
import logging
import re
import sys
import unicodedata
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import pygeoprocessing
import yaml
from shapely.geometry import box

import nci
import nci_data_library
from nci_data_library.models import UCM
import data_extractor

# src/ is not a package: its modules import each other by name (e.g.
# ``from model_spec import ...``), so put src/ itself on the path.
REPO_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_DIR / "src"))
sys.path.insert(0, str(REPO_DIR / "scripts"))
import waterbody_postprocessing  # noqa: E402
from madisonwi import (  # noqa: E402
    POSTPROCESSING_KEYS,
    biophysical_table_with_water,
    load_config,
)

LOGGER = logging.getLogger(__name__)

DEFAULT_CONFIG = REPO_DIR / "configs" / "fairurbtemp.yml"
_HOURLY_FILE = re.compile(r"_AirTemp_hourly_UTC\.tsv$", re.IGNORECASE)
_PLAUSIBLE_RANGE_C = (-50.0, 60.0)
# The args of each run, written to its workspace
RUN_ARGS_FILE = "run_args.yml"


# ----------------------------------------------------------------------
# FAIRUrbTemp data
# ----------------------------------------------------------------------
def _nfc(text: str) -> str:
    """Normalise to NFC: macOS file names are NFD, the metadata NFC."""
    return unicodedata.normalize("NFC", str(text)).strip()


def hourly_files(fair_folder: Path, city: str) -> dict[str, Path]:
    """Find a city's hourly quality-controlled SEF files.

    Most cities keep them in ``SEF_output/Hourly``; Ghent and Rennes keep
    them in ``SEF_output/QC``. RAW folders are skipped.

    Returns:
        dict: station ID (from the file name, NFC) -> file path.
    """
    files = {}
    for path in sorted((fair_folder / city / "SEF_output").rglob("*.tsv")):
        if not _HOURLY_FILE.search(path.name):
            continue
        if any(part.lower() == "raw" for part in path.parts):
            continue
        station_id = _nfc(re.split(r"_AirTemp_", path.name, flags=re.IGNORECASE)[0])
        files[station_id] = path
    if not files:
        raise FileNotFoundError(f"No hourly SEF files for {city} in {fair_folder}")
    return files


def read_sef_header(path: Path) -> tuple[dict, int]:
    """Read an SEF file's header.

    Returns:
        tuple: the header (``ID``, ``Lat``, ``Lon``, ... -> str) and the
        number of lines before the column header.
    """
    header = {}
    with open(path, encoding="utf-8", errors="replace") as f:
        for n_header, line in enumerate(f):
            if line.startswith("Year\t"):
                return header, n_header
            key, _, value = line.rstrip("\n").partition("\t")
            header[key] = value.strip()
    raise ValueError(f"{path} has no 'Year' column header")


def read_sef(path: Path) -> tuple[dict, pd.DataFrame]:
    """Read an SEF file.

    Returns:
        tuple: the header (see ``read_sef_header``) and the data, with
        columns Year, Month, Day, Hour, Minute, Period, Value, Meta (all str).
    """
    header, n_header = read_sef_header(path)
    data = pd.read_csv(
        path, sep="\t", skiprows=n_header, dtype=str, keep_default_na=False
    )
    return header, data


def read_stations(fair_folder: Path, city: str) -> pd.DataFrame:
    """Read a city's station locations.

    Coordinates come from the station metadata, which are more precise than
    the SEF headers (2-3 decimals); the header is used for stations missing
    from the metadata. A warning is logged when the metadata location does
    not round to the header's.

    Returns:
        pandas.DataFrame: indexed by station ID, with ``latitude``,
        ``longitude``, ``location_source`` and ``file``.
    """
    files = hourly_files(fair_folder, city)
    meta_files = sorted(
        (fair_folder / "_Final_Metadata" / city).glob("station_metadata_*.tsv")
    )
    if meta_files:
        meta = pd.read_csv(meta_files[0], sep="\t", dtype={"station_id": str})
        meta["station_id"] = meta["station_id"].map(_nfc)
        meta = meta.drop_duplicates("station_id").set_index("station_id")
    else:
        LOGGER.warning("%s: no station metadata; using the SEF headers", city)
        meta = pd.DataFrame(columns=["latitude", "longitude"])

    rows = []
    for station_id, path in files.items():
        header, _ = read_sef_header(path)
        header_lat, header_lon = _to_float(header.get("Lat")), _to_float(
            header.get("Lon")
        )
        if station_id in meta.index and pd.notna(meta.at[station_id, "latitude"]):
            lat = float(meta.at[station_id, "latitude"])
            lon = float(meta.at[station_id, "longitude"])
            source = "metadata"
            if not (
                _rounds_to(lat, header.get("Lat"))
                and _rounds_to(lon, header.get("Lon"))
            ):
                LOGGER.warning(
                    "%s %s: metadata location (%.5f, %.5f) does not match the SEF"
                    " header (%s, %s); using the metadata",
                    city,
                    station_id,
                    lat,
                    lon,
                    header.get("Lat"),
                    header.get("Lon"),
                )
        else:
            lat, lon, source = header_lat, header_lon, "sef_header"
            LOGGER.info(
                "%s %s: not in the metadata; using the SEF header location",
                city,
                station_id,
            )
        rows.append(
            {
                "station_id": station_id,
                "latitude": lat,
                "longitude": lon,
                "location_source": source,
                "file": str(path),
            }
        )
    stations = pd.DataFrame(rows).set_index("station_id")
    missing = stations[["latitude", "longitude"]].isna().any(axis=1)
    if missing.any():
        LOGGER.warning(
            "%s: no location for %s; dropped", city, list(stations.index[missing])
        )
    return stations[~missing]


def read_hourly_temperatures(
    stations: pd.DataFrame,
    timezone: str,
    months: list[int],
    years: list[int] | None = None,
) -> pd.DataFrame:
    """Read the hourly temperatures of a city's stations.

    Values flagged by the FAIRUrbTemp QC (a ``qc=...`` Meta entry; the files
    keep the value) and values outside a plausible range are dropped. Months,
    years and hours are in local clock time.

    Args:
        stations (pandas.DataFrame): output of ``read_stations``.
        timezone (str): IANA time zone of the city, e.g. "Europe/Zurich".
        months (list): months to keep.
        years (list or None): years to keep; None keeps all.

    Returns:
        pandas.DataFrame: columns ``timestep`` (UTC, str), ``hour`` (local,
        int), ``SID`` (str) and ``VALUE`` (float, degC), as used by
        ``validate_madisonwi.station_anomalies``.
    """
    frames = []
    n_flagged = 0
    for station_id, path in stations["file"].items():
        _, df = read_sef(Path(path))
        value = pd.to_numeric(df["Value"].str.strip(), errors="coerce")
        flagged = df["Meta"].str.contains("qc=", regex=False)
        n_flagged += int((flagged & value.notna()).sum())
        low, high = _PLAUSIBLE_RANGE_C
        keep = value.notna() & ~flagged & (value > low) & (value < high)
        df, value = df[keep], value[keep]
        if df.empty:
            continue
        utc = pd.to_datetime(
            df[["Year", "Month", "Day", "Hour", "Minute"]]
            .astype(int)
            .rename(columns=str.lower),
            utc=True,
        )
        local = utc.dt.tz_convert(timezone)
        keep = local.dt.month.isin(months)
        if years:
            keep &= local.dt.year.isin(years)
        if not keep.any():
            continue
        frames.append(
            pd.DataFrame(
                {
                    "timestep": utc[keep].dt.strftime("%Y-%m-%dT%H%M").to_numpy(),
                    "hour": local[keep].dt.hour.to_numpy(),
                    "SID": station_id,
                    "VALUE": value[keep].astype(float).to_numpy(),
                }
            )
        )
    LOGGER.info("Dropped %d QC-flagged hourly values", n_flagged)
    if not frames:
        return pd.DataFrame(columns=["timestep", "hour", "SID", "VALUE"])
    return pd.concat(frames, ignore_index=True)


def _to_float(text) -> float:
    try:
        return float(text)
    except (TypeError, ValueError):
        return np.nan


def _rounds_to(value: float, text) -> bool:
    """Whether ``value`` rounds to the decimal number written in ``text``.

    True if ``text`` is missing, so stations without a header location are
    not flagged.
    """
    header_value = _to_float(text)
    if np.isnan(header_value):
        return True
    decimals = len(str(text).strip().partition(".")[2])
    return abs(value - header_value) <= 0.5 * 10**-decimals + 1e-9


# ----------------------------------------------------------------------
# Model inputs and run
# ----------------------------------------------------------------------
def make_station_aoi(
    stations: pd.DataFrame, aoi_path: Path, buffer_m: float, name: str
) -> Path:
    """Write an AOI covering the stations' bounding box plus a buffer.

    The AOI is in the UTM zone of the stations. Kept if it already exists.
    """
    if aoi_path.exists():
        return aoi_path
    points = gpd.GeoSeries(
        gpd.points_from_xy(stations["longitude"], stations["latitude"]),
        crs="EPSG:4326",
    )
    points = points.to_crs(points.estimate_utm_crs())
    aoi = gpd.GeoDataFrame(
        {"name": [name]},
        geometry=[box(*points.total_bounds).buffer(buffer_m, join_style="mitre")],
        crs=points.crs,
    )
    aoi_path.parent.mkdir(parents=True, exist_ok=True)
    aoi.to_file(aoi_path, driver="GPKG")
    return aoi_path


def scenario_names(config: dict, scenarios: list[str] | None = None) -> list[str]:
    """The scenarios to run: ``scenarios``, or every one in the config."""
    names = list(config["scenarios"])
    if scenarios:
        unknown = sorted(set(scenarios) - set(names))
        if unknown:
            raise ValueError(f"Unknown scenarios {unknown}; the config has {names}")
        return list(scenarios)
    return names


def city_folders(config: dict, city: str, scenario: str) -> tuple[Path, Path]:
    """Return a city's (data folder, model workspace for the scenario).

    The data folder is shared by the scenarios; each scenario gets its own
    workspace, ``<target_folder>/<city>/<scenario>``.
    """
    return (
        Path(config["data_folder"]) / city,
        Path(config["target_folder"]) / city / scenario,
    )


def raster_statistic(raster_path: str | Path, statistic: str | float) -> float:
    """``statistic`` (min, median, mean or max) of a raster's valid pixels.

    A number is returned as it is, so a config can give a fixed value.
    """
    if not isinstance(statistic, str):
        return float(statistic)
    functions = {"min": np.min, "median": np.median, "mean": np.mean, "max": np.max}
    if statistic not in functions:
        raise ValueError(
            f"Unknown statistic {statistic!r}; use one of {list(functions)}"
            " or a number"
        )
    values = pygeoprocessing.raster_to_numpy_array(str(raster_path)).astype(float)
    nodata = pygeoprocessing.get_raster_info(str(raster_path))["nodata"][0]
    valid = np.isfinite(values)
    if nodata is not None:
        valid &= values != nodata
    if not valid.any():
        raise ValueError(f"{raster_path} has no valid pixels")
    return float(functions[statistic](values[valid]))


def build_ucm_args(config: dict, city: str, scenario: str) -> dict:
    """Download a city's data and build the post-processing args for a scenario.

    Returns:
        dict: args for ``waterbody_postprocessing.execute``.
    """
    scfg = config["scenarios"][scenario]
    data_folder, target_folder = city_folders(config, city, scenario)
    data_folder.mkdir(parents=True, exist_ok=True)
    vcfg = config["validation"]

    stations = read_stations(Path(vcfg["data_folder"]), city)
    aoi_vector_path = make_station_aoi(
        stations,
        data_folder / "aoi_stations_buffer.gpkg",
        float(config.get("aoi_buffer_m", 3000)),
        f"{city.lower()}_fairurbtemp_stations",
    )
    lulc_raster_path = data_extractor.get_esa_worldcover(
        aoi_vector_path,
        city.lower(),
        data_folder,
        year=int(config.get("esa_worldcover_year", 2021)),
    )
    biophysical_table_path = biophysical_table_with_water(
        Path(scfg.get("biophysical_table_path") or config["biophysical_table_path"]),
        data_folder,
        config.get("water_lucodes", [80]),
    )

    ucm_input_args = {
        **(scfg.get("ucm_args") or {}),
        "workspace_dir": str(target_folder),
        "lulc": str(lulc_raster_path),
        "aoi_vector_path": str(aoi_vector_path),
        "bio-table": str(biophysical_table_path),
        "t_ref": 0,  # placeholder, set from the temperature raster below
        "uhi_max": 0,  # placeholder, set from the UHI raster below
    }
    ucm_args = nci_data_library.model_package_downloaders.get_model_data(
        UCM,
        aoi_vector_path,
        data_folder,
        data_index_keys=scfg.get("data_index_keys") or None,
        model_args=ucm_input_args,
    )  # TODO Update to new data library method

    # t_ref and uhi_max from the downloaded rasters
    ucm_args["t_ref"] = str(
        raster_statistic(ucm_args["temperature_raster_path"], scfg.get("t_ref", "min"))
    )
    ucm_args["uhi_max"] = str(
        raster_statistic(
            ucm_args["uhi_magnitude_raster_path"], scfg.get("uhi_max", "max")
        )
    )

    # Fill gaps in ET0 (e.g. over water) with the nearest value
    ref_et0_raster_path = Path(ucm_args["ref_eto_raster_path"])
    interpolated_et0_raster = ref_et0_raster_path.with_stem(
        f"{ref_et0_raster_path.stem}_interpolated_nearest"
    )
    if not interpolated_et0_raster.exists():
        nci.raster.interpolate_raster(
            ref_et0_raster_path,
            interpolated_et0_raster,
            aoi_vector_path=aoi_vector_path,
            fill_value=0,
            target_nodata=0,
        )
    ucm_args["ref_eto_raster_path"] = str(interpolated_et0_raster)

    postprocessing = scfg.get("postprocessing") or {}
    unknown = sorted(set(postprocessing) - set(POSTPROCESSING_KEYS))
    if unknown:
        raise ValueError(
            f"Scenario {scenario!r}: unknown postprocessing keys {unknown}"
        )
    for key, value in postprocessing.items():
        if value is not None:
            ucm_args[key] = value
    return ucm_args


def run_city(config: dict, city: str, scenario: str) -> dict:
    """Run the UCM and post-processing for one city and scenario.

    The args used are written to ``<workspace>/run_args.yml``, so the
    validation can find ``t_ref`` and ``uhi_max``.

    Returns:
        dict: the merged UCM and post-processing file registry.
    """
    ucm_args = build_ucm_args(config, city, scenario)
    workspace = Path(ucm_args["workspace_dir"])
    workspace.mkdir(parents=True, exist_ok=True)
    with open(workspace / RUN_ARGS_FILE, "w") as f:
        yaml.safe_dump(
            {"scenario": scenario, **{k: _plain(v) for k, v in ucm_args.items()}},
            f,
            sort_keys=False,
        )
    LOGGER.info(
        "%s, %s: running the Urban Cooling Model and post-processing...", city, scenario
    )
    file_registry = waterbody_postprocessing.execute(ucm_args)
    LOGGER.info("%s, %s: done. Workspace: %s", city, scenario, workspace)
    return file_registry


def read_run_args(config: dict, city: str, scenario: str) -> dict:
    """The args of a city and scenario's last run, from ``run_args.yml``."""
    _, workspace = city_folders(config, city, scenario)
    path = workspace / RUN_ARGS_FILE
    if not path.exists():
        raise FileNotFoundError(f"{path} not found; run the scenario first")
    with open(path) as f:
        return yaml.safe_load(f)


def _plain(value):
    """A value as YAML can write it safely."""
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, np.generic):
        return value.item()
    return value


def main(
    config_path: str | Path = DEFAULT_CONFIG,
    cities: list[str] | None = None,
    scenarios: list[str] | None = None,
) -> dict:
    """Run the UCM and post-processing for each city and scenario.

    Returns:
        dict: (city, scenario) -> file registry.
    """
    config = load_config(config_path)
    return {
        (city, scenario): run_city(config, city, scenario)
        for city in cities or list(config["cities"])
        for scenario in scenario_names(config, scenarios)
    }


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format=nci.LOGGER_FORMAT)
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("config", nargs="?", default=DEFAULT_CONFIG)
    parser.add_argument(
        "--cities", nargs="+", help="cities to run (default: all in the config)"
    )
    parser.add_argument(
        "--scenarios", nargs="+", help="scenarios to run (default: all in the config)"
    )
    args = parser.parse_args()
    main(args.config, args.cities, args.scenarios)
